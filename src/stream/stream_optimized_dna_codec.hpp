#pragma once

#include "detail/bytes.hpp"
#include "stream/packed_2bit_block.hpp"
#include "v4zip/ontology/historical_sequence_port.hpp"
#include "v4zip/ontology/sequence_ontology.hpp"
#include "v4zip/v4.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <vector>
#include <zstd.h>

namespace v4zip::stream {

class StreamOptimizedDnaCodec {
    enum SubBlockMode : std::uint8_t {
        kModeRaw2Bit = 0u,
        kModeZstd2Bit = 1u,
        kModeV4Homology = 2u
    };

    struct LocalAnchorSlot {
        std::uint32_t word = 0u;
        std::uint32_t end_tr = 0u;
    };

    struct LocalAnchorBucket {
        LocalAnchorSlot slots[2]{};
        void push(std::uint32_t w, std::uint32_t et) noexcept {
            slots[1] = slots[0];
            slots[0] = {w, et};
        }
    };

    static std::uint32_t mix32(std::uint32_t x) noexcept {
        x ^= x >> 16u;
        x *= 0x7feb352du;
        x ^= x >> 15u;
        x *= 0x846ca68bu;
        x ^= x >> 16u;
        return x;
    }

    static Bytes encode_v4_subblock(
        const std::uint8_t* sub_dna,
        std::size_t n,
        ZSTD_CCtx* cctx,
        const ontology::HistoricalSequenceStorePort* history_store,
        std::uint64_t founder_limit,
        const FounderAnchorLookupFn* founder_lookup) {
        constexpr unsigned K16 = ontology::MdlAdmissionPolicy::kMotifLength;
        if (n < K16) return {};
        constexpr std::size_t kLocalBuckets = std::size_t{1} << 13;
        std::vector<LocalAnchorBucket> local_tbl(kLocalBuckets);

        Bytes tokens;
        Bytes literals;
        tokens.reserve(n / 64u + 32u);
        literals.reserve(n);

        std::size_t lit_start = 0u;
        std::size_t match_bases = 0u;
        auto flush_lits = [&](std::size_t upto) {
            if (upto <= lit_start) return;
            tokens.push_back(0u);
            detail::varint(tokens, upto - lit_start);
            literals.insert(literals.end(), sub_dna + lit_start, sub_dna + upto);
            lit_start = upto;
        };

        const std::uint64_t mask16 = word_mask(K16);
        std::uint64_t w16 = 0ull;
        std::size_t i = 0u;
        while (i < n) {
            w16 = ((w16 << 2u) | (sub_dna[i] & 3u)) & mask16;
            const bool has16 = (i + 1u >= K16) && (i + 1u - K16 >= lit_start);
            if (!has16) {
                if (i + 1u >= K16 && ((i + 1u) & 3u) == 0u) {
                    const auto c16 = canonical_word(w16, K16);
                    const auto w32 = static_cast<std::uint32_t>(c16.word);
                    local_tbl[mix32(w32) & (kLocalBuckets - 1u)].push(
                        w32, static_cast<std::uint32_t>(((i + 1u) << 2u) | c16.transform));
                }
                ++i;
                continue;
            }

            const std::size_t start16 = i + 1u - K16;
            const auto c16 = canonical_word(w16, K16);
            const auto w32 = static_cast<std::uint32_t>(c16.word);
            const std::uint32_t h = mix32(w32);

            std::size_t best_start = 0u, best_len = 0u;
            std::uint64_t best_arg = 0ull;
            std::uint8_t best_kind = 0u;
            std::int32_t best_gain = 0;

            if (history_store != nullptr && founder_limit >= K16 && founder_lookup != nullptr && *founder_lookup) {
                std::array<FounderAnchorQueryHit, 4> hits{};
                const std::size_t nhits = (*founder_lookup)(w32, hits);
                for (std::size_t hi = 0; hi < nhits; ++hi) {
                    const std::uint64_t prev_end = hits[hi].end_global;
                    if (prev_end < K16 || prev_end > founder_limit) continue;
                    const unsigned rel = static_cast<unsigned>(c16.transform) ^ hits[hi].transform;
                    const bool rev_dir = (rel & 1u) != 0u;
                    const unsigned comp = (rel & 2u) ? 3u : 0u;
                    std::uint64_t src_g = rev_dir ? (prev_end - 1ull) : (prev_end - K16);
                    std::size_t tgt_l = start16;

                    while (tgt_l > lit_start) {
                        if (!rev_dir) {
                            if (src_g == 0ull || ((history_store->get_base(src_g - 1ull) ^ comp) & 3u) != (sub_dna[tgt_l - 1u] & 3u)) break;
                            --src_g;
                            --tgt_l;
                        } else {
                            if (src_g + 1ull >= founder_limit || ((history_store->get_base(src_g + 1ull) ^ comp) & 3u) != (sub_dna[tgt_l - 1u] & 3u)) break;
                            ++src_g;
                            --tgt_l;
                        }
                    }

                    const std::uint64_t max_src = rev_dir ? (src_g + 1ull) : (founder_limit - src_g);
                    const std::size_t cap = static_cast<std::size_t>(
                        std::min<std::uint64_t>({32768ull, static_cast<std::uint64_t>(n - tgt_l), max_src}));
                    if (cap < K16) continue;

                    std::size_t ext = 0u;
                    while (ext < cap) {
                        const std::uint64_t s_idx = rev_dir ? (src_g - ext) : (src_g + ext);
                        if (((history_store->get_base(s_idx) ^ comp) & 3u) != (sub_dna[tgt_l + ext] & 3u)) break;
                        ++ext;
                    }
                    if (tgt_l + ext <= i || ext < 20u) continue;
                    const std::int32_t gain = static_cast<std::int32_t>(ext) * 2 - 40;
                    if (gain > best_gain) {
                        best_gain = gain;
                        best_start = tgt_l;
                        best_len = ext;
                        best_arg = src_g;
                        best_kind = static_cast<std::uint8_t>(5u + rel);
                    }
                }
            }

            if (best_gain < 256) {
                const auto& bucket = local_tbl[h & (kLocalBuckets - 1u)];
                for (const auto& slot : bucket.slots) {
                    if (slot.end_tr == 0u || slot.word != w32) continue;
                    const std::size_t prev_end = static_cast<std::size_t>(slot.end_tr >> 2u);
                    if (prev_end < K16 || prev_end - K16 >= start16) continue;

                    const unsigned rel = static_cast<unsigned>(c16.transform) ^ (slot.end_tr & 3u);
                    const bool rev_dir = (rel & 1u) != 0u;
                    const unsigned comp = (rel & 2u) ? 3u : 0u;
                    std::size_t src_l = rev_dir ? (prev_end - 1u) : (prev_end - K16);
                    if (src_l >= start16) continue;

                    std::size_t tgt_l = start16;
                    while (tgt_l > lit_start) {
                        if (!rev_dir) {
                            if (src_l == 0u || ((sub_dna[src_l - 1u] ^ comp) & 3u) != (sub_dna[tgt_l - 1u] & 3u)) break;
                            --src_l;
                            --tgt_l;
                        } else {
                            if (src_l + 1u >= tgt_l - 1u || ((sub_dna[src_l + 1u] ^ comp) & 3u) != (sub_dna[tgt_l - 1u] & 3u)) break;
                            ++src_l;
                            --tgt_l;
                        }
                    }

                    const std::size_t dist = tgt_l - src_l;
                    const std::size_t max_src = rev_dir ? (src_l + 1u) : std::min<std::size_t>(dist, n - src_l);
                    const std::size_t cap = std::min<std::size_t>({32768u, n - tgt_l, max_src});
                    if (cap < K16) continue;

                    std::size_t ext = 0u;
                    while (ext < cap) {
                        const std::size_t s_idx = rev_dir ? (src_l - ext) : (src_l + ext);
                        if (((sub_dna[s_idx] ^ comp) & 3u) != (sub_dna[tgt_l + ext] & 3u)) break;
                        ++ext;
                    }
                    if (tgt_l + ext <= i || ext < ontology::MdlAdmissionPolicy::kMinExactHomologyLength) continue;
                    const std::int32_t gain = ontology::MdlAdmissionPolicy::exact_homology_gain(ext, dist);
                    if (gain > best_gain) {
                        best_gain = gain;
                        best_start = tgt_l;
                        best_len = ext;
                        best_arg = dist;
                        best_kind = static_cast<std::uint8_t>(1u + rel);
                    }
                }
            }

            if (best_len > 0u) {
                flush_lits(best_start);
                tokens.push_back(best_kind);
                detail::varint(tokens, best_arg);
                detail::varint(tokens, best_len);
                match_bases += best_len;

                const std::size_t match_end = best_start + best_len;
                for (std::size_t j = i; j < match_end; ++j) {
                    if (j > i) w16 = ((w16 << 2u) | (sub_dna[j] & 3u)) & mask16;
                    if (((j + 1u) & 3u) == 0u || j == i) {
                        const auto lc = canonical_word(w16, K16);
                        const auto lw32 = static_cast<std::uint32_t>(lc.word);
                        local_tbl[mix32(lw32) & (kLocalBuckets - 1u)].push(
                            lw32, static_cast<std::uint32_t>(((j + 1u) << 2u) | lc.transform));
                    }
                }
                i = match_end;
                lit_start = i;
                continue;
            }

            local_tbl[h & (kLocalBuckets - 1u)].push(
                w32, static_cast<std::uint32_t>(((i + 1u) << 2u) | c16.transform));
            ++i;
        }

        if (match_bases < 32u) return {};
        flush_lits(n);

        const Bytes packed_lits = pack_2bit_bases(literals.data(), literals.size());
        Bytes frame_raw;
        frame_raw.reserve(24u + tokens.size() + packed_lits.size());
        detail::varint(frame_raw, literals.size());
        detail::varint(frame_raw, tokens.size());
        frame_raw.insert(frame_raw.end(), tokens.begin(), tokens.end());
        frame_raw.insert(frame_raw.end(), packed_lits.begin(), packed_lits.end());

        Bytes compressed(ZSTD_compressBound(frame_raw.size()));
        const auto csz = ZSTD_compress2(
            cctx, compressed.data(), compressed.size(), frame_raw.data(), frame_raw.size());
        if (ZSTD_isError(csz)) detail::fail("zstd compression failed");
        compressed.resize(csz);
        return compressed;
    }

    static void decode_v4_subblock(
        ZSTD_DCtx* dctx,
        const std::uint8_t* comp_ptr,
        std::size_t comp_len,
        std::uint8_t* dst,
        std::size_t expected_bases,
        const ontology::HistoricalSequenceStorePort* history_store,
        std::uint64_t founder_limit,
        Bytes& scratch_frame,
        Bytes& scratch_lits) {
        const auto raw_frame_sz64 = ZSTD_getFrameContentSize(comp_ptr, comp_len);
        if (raw_frame_sz64 == ZSTD_CONTENTSIZE_ERROR ||
            raw_frame_sz64 == ZSTD_CONTENTSIZE_UNKNOWN ||
            raw_frame_sz64 > expected_bases * 3ull + 128ull) {
            detail::fail("invalid stream-optimized V4 sub-block content size");
        }
        const auto raw_frame_sz = static_cast<std::size_t>(raw_frame_sz64);
        scratch_frame.resize(raw_frame_sz);
        detail::unpack_into_dctx(dctx, comp_ptr, comp_len, scratch_frame.data(), raw_frame_sz);

        std::size_t pos = 0u;
        const std::size_t lit_count = detail::read_size_raw(scratch_frame.data(), raw_frame_sz, pos);
        const std::size_t tok_len = detail::read_size_raw(scratch_frame.data(), raw_frame_sz, pos);
        if (lit_count > expected_bases || tok_len > raw_frame_sz - pos) {
            detail::fail("corrupt stream-optimized V4 sub-block header");
        }
        const std::uint8_t* tok_ptr = scratch_frame.data() + pos;
        pos += tok_len;
        scratch_lits.resize(lit_count);
        unpack_2bit_bases(scratch_frame.data() + pos, raw_frame_sz - pos, scratch_lits.data(), lit_count);

        std::size_t tp = 0u, lp = 0u, out_pos = 0u;
        while (tp < tok_len) {
            const unsigned kind = tok_ptr[tp++];
            if (kind == 0u) {
                const std::size_t run = detail::read_varint_raw(tok_ptr, tok_len, tp);
                if (run > lit_count - lp || run > expected_bases - out_pos) detail::fail("invalid stream-optimized literal run");
                std::memcpy(dst + out_pos, scratch_lits.data() + lp, run);
                lp += run;
                out_pos += run;
            } else if (kind >= 1u && kind <= 4u) {
                const unsigned flags = kind - 1u;
                const bool rev_dir = (flags & 1u) != 0u;
                const unsigned comp = (flags & 2u) ? 3u : 0u;
                const std::size_t dist = detail::read_varint_raw(tok_ptr, tok_len, tp);
                const std::size_t mlen = detail::read_varint_raw(tok_ptr, tok_len, tp);
                if (dist == 0u || dist > out_pos || mlen > expected_bases - out_pos) detail::fail("invalid stream-optimized local V4 copy");
                const std::size_t src_l = out_pos - dist;
                if (!rev_dir) {
                    if (mlen > dist) detail::fail("overlapping stream-optimized V4 copy");
                    if (comp == 0u) {
                        std::memcpy(dst + out_pos, dst + src_l, mlen);
                    } else {
                        for (std::size_t k = 0; k < mlen; ++k) dst[out_pos + k] = static_cast<std::uint8_t>((dst[src_l + k] ^ 3u) & 3u);
                    }
                } else {
                    if (mlen > src_l + 1u) detail::fail("reverse stream-optimized V4 copy underflow");
                    for (std::size_t k = 0; k < mlen; ++k) dst[out_pos + k] = static_cast<std::uint8_t>((dst[src_l - k] ^ comp) & 3u);
                }
                out_pos += mlen;
            } else if (kind >= 5u && kind <= 8u) {
                if (history_store == nullptr) detail::fail("missing founder history store for stream-optimized delta sub-block");
                const unsigned flags = kind - 5u;
                const bool rev_dir = (flags & 1u) != 0u;
                const std::uint64_t comp_mask = (flags & 2u) ? 0xFFFFFFFFFFFFFFFFull : 0ull;
                const std::uint64_t src_g = detail::read_size_raw(tok_ptr, tok_len, tp);
                const std::size_t mlen = detail::read_varint_raw(tok_ptr, tok_len, tp);
                if (mlen > expected_bases - out_pos || src_g >= founder_limit) detail::fail("invalid stream-optimized founder V4 copy");
                if (!rev_dir) {
                    if (mlen > founder_limit - src_g) detail::fail("stream-optimized founder forward copy exceeds history");
                    for (std::size_t done = 0u; done < mlen;) {
                        const unsigned step = static_cast<unsigned>(std::min<std::size_t>(32u, mlen - done));
                        unpack_word32_bases(history_store->slice32_forward(src_g + done, step) ^ comp_mask, step, dst + out_pos + done);
                        done += step;
                    }
                } else {
                    if (mlen > src_g + 1ull) detail::fail("stream-optimized founder reverse copy underflow");
                    for (std::size_t done = 0u; done < mlen;) {
                        const unsigned step = static_cast<unsigned>(std::min<std::size_t>(32u, mlen - done));
                        unpack_word32_bases(history_store->slice32_reverse(src_g - done, step) ^ comp_mask, step, dst + out_pos + done);
                        done += step;
                    }
                }
                out_pos += mlen;
            } else {
                detail::fail("unknown stream-optimized V4 token");
            }
        }
        if (lp != lit_count || out_pos != expected_bases) detail::fail("stream-optimized V4 sub-block length mismatch");
    }

public:
    static Bytes encode(
        const Bytes& bases,
        const ontology::HistoricalSequenceStorePort* history_store = nullptr,
        const FounderAnchorLookupFn* founder_lookup = nullptr,
        std::size_t subblock_bases = kDefaultStreamSubBlockBases) {
        Bytes result{kStreamOptimizedStrategyTag};
        if (bases.empty()) return result;
        if (subblock_bases < kMinStreamSubBlockBases ||
            subblock_bases > kMaxStreamSubBlockBases ||
            (subblock_bases & 3u) != 0u) {
            detail::fail("invalid stream-optimized sub-block base count");
        }

        std::unique_ptr<ZSTD_CCtx, decltype(&ZSTD_freeCCtx)> cctx(ZSTD_createCCtx(), &ZSTD_freeCCtx);
        if (!cctx) detail::fail("zstd initialization failed");
        ZSTD_CCtx_setParameter(cctx.get(), ZSTD_c_compressionLevel, 6);
        ZSTD_CCtx_setParameter(cctx.get(), ZSTD_c_windowLog, 18);

        const std::uint64_t founder_limit = history_store ? history_store->total_bases() : 0ull;
        const std::size_t num_blocks = (bases.size() + subblock_bases - 1u) / subblock_bases;
        std::vector<std::uint8_t> block_modes(num_blocks, kModeRaw2Bit);
        std::vector<Bytes> block_payloads(num_blocks);

        for (std::size_t b = 0; b < num_blocks; ++b) {
            const std::size_t off = b * subblock_bases;
            const std::size_t blk_n = std::min<std::size_t>(subblock_bases, bases.size() - off);
            const std::uint8_t* blk_ptr = bases.data() + off;

            Bytes raw_2bit = pack_2bit_bases(blk_ptr, blk_n);
            std::uint8_t best_mode = kModeRaw2Bit;
            Bytes best_payload = raw_2bit;

            Bytes zstd_2bit(ZSTD_compressBound(raw_2bit.size()));
            const auto zsz = ZSTD_compress2(
                cctx.get(), zstd_2bit.data(), zstd_2bit.size(), raw_2bit.data(), raw_2bit.size());
            if (ZSTD_isError(zsz)) detail::fail("zstd compression failed");
            zstd_2bit.resize(zsz);
            if (zstd_2bit.size() < best_payload.size()) {
                best_mode = kModeZstd2Bit;
                best_payload = std::move(zstd_2bit);
            }

            Bytes v4_payload = encode_v4_subblock(
                blk_ptr, blk_n, cctx.get(), history_store, founder_limit, founder_lookup);
            if (!v4_payload.empty() && v4_payload.size() < best_payload.size()) {
                best_mode = kModeV4Homology;
                best_payload = std::move(v4_payload);
            }

            block_modes[b] = best_mode;
            block_payloads[b] = std::move(best_payload);
        }

        detail::varint(result, subblock_bases);
        detail::varint(result, num_blocks);
        std::size_t total_payload_bytes = 0u;
        for (std::size_t b = 0; b < num_blocks; ++b) {
            result.push_back(block_modes[b]);
            detail::varint(result, block_payloads[b].size());
            total_payload_bytes += block_payloads[b].size();
        }
        result.reserve(result.size() + total_payload_bytes);
        for (const auto& p : block_payloads) result.insert(result.end(), p.begin(), p.end());
        return result;
    }

    static Bytes decode_slice(
        const std::uint8_t* payload,
        std::size_t payload_len,
        std::size_t total_dna,
        std::size_t slice_start_base,
        std::size_t slice_base_count,
        const ontology::HistoricalSequenceStorePort* history_store = nullptr) {
        if (slice_start_base > total_dna || slice_base_count > total_dna - slice_start_base) {
            detail::fail("stream-optimized slice out of range");
        }
        if (total_dna == 0u) {
            if (payload_len != 0u) detail::fail("unexpected payload in empty stream-optimized DNA");
            return {};
        }

        std::size_t pos = 0u;
        const std::size_t subblock_bases = detail::read_varint_raw(payload, payload_len, pos);
        if (subblock_bases < kMinStreamSubBlockBases ||
            subblock_bases > kMaxStreamSubBlockBases ||
            (subblock_bases & 3u) != 0u) {
            detail::fail("invalid stream-optimized sub-block size in header");
        }
        const std::size_t expected_blocks = (total_dna + subblock_bases - 1u) / subblock_bases;
        const std::size_t num_blocks = detail::read_varint_raw(payload, payload_len, pos);
        if (num_blocks != expected_blocks) detail::fail("stream-optimized sub-block count mismatch");

        std::vector<std::uint8_t> modes(num_blocks);
        std::vector<std::size_t> sizes(num_blocks), offsets(num_blocks);
        std::size_t running = 0u;
        for (std::size_t b = 0; b < num_blocks; ++b) {
            if (pos >= payload_len) detail::fail("truncated stream-optimized sub-block directory");
            modes[b] = payload[pos++];
            if (modes[b] > kModeV4Homology) detail::fail("unsupported stream-optimized sub-block mode");
            sizes[b] = detail::read_varint_raw(payload, payload_len, pos);
            offsets[b] = running;
            if (sizes[b] > payload_len - running) detail::fail("stream-optimized sub-block size overflow");
            running += sizes[b];
        }
        if (running != payload_len - pos) detail::fail("stream-optimized payload length mismatch");
        if (slice_base_count == 0u) return {};

        const std::uint8_t* data_base = payload + pos;
        std::unique_ptr<ZSTD_DCtx, decltype(&ZSTD_freeDCtx)> dctx(ZSTD_createDCtx(), &ZSTD_freeDCtx);
        if (!dctx || ZSTD_isError(ZSTD_DCtx_setParameter(dctx.get(), ZSTD_d_windowLogMax, 21))) {
            detail::fail("zstd initialization failed");
        }

        const std::uint64_t founder_limit = history_store ? history_store->total_bases() : 0ull;
        const std::size_t first_blk = slice_start_base / subblock_bases;
        const std::size_t last_blk = (slice_start_base + slice_base_count - 1u) / subblock_bases;
        const bool full_decode = (slice_start_base == 0u && slice_base_count == total_dna);
        Bytes out(slice_base_count), scratch_2bit, scratch_frame, scratch_lits, scratch_blk;

        for (std::size_t b = first_blk; b <= last_blk; ++b) {
            const std::size_t blk_base_off = b * subblock_bases;
            const std::size_t blk_n = std::min<std::size_t>(subblock_bases, total_dna - blk_base_off);
            const std::uint8_t* blk_comp = data_base + offsets[b];
            const std::size_t blk_comp_len = sizes[b];
            std::uint8_t* target_ptr = full_decode ? (out.data() + blk_base_off) : (scratch_blk.resize(blk_n), scratch_blk.data());

            if (modes[b] == kModeRaw2Bit) {
                unpack_2bit_bases(blk_comp, blk_comp_len, target_ptr, blk_n);
            } else if (modes[b] == kModeZstd2Bit) {
                const std::size_t packed_sz = (blk_n + 3u) >> 2u;
                scratch_2bit.resize(packed_sz);
                detail::unpack_into_dctx(dctx.get(), blk_comp, blk_comp_len, scratch_2bit.data(), packed_sz);
                unpack_2bit_bases(scratch_2bit.data(), packed_sz, target_ptr, blk_n);
            } else {
                decode_v4_subblock(
                    dctx.get(), blk_comp, blk_comp_len, target_ptr, blk_n,
                    history_store, founder_limit, scratch_frame, scratch_lits);
            }

            if (!full_decode) {
                const std::size_t copy_lo = std::max<std::size_t>(slice_start_base, blk_base_off);
                const std::size_t copy_hi = std::min<std::size_t>(slice_start_base + slice_base_count, blk_base_off + blk_n);
                std::memcpy(
                    out.data() + (copy_lo - slice_start_base),
                    target_ptr + (copy_lo - blk_base_off),
                    copy_hi - copy_lo);
            }
        }
        return out;
    }
};

}
