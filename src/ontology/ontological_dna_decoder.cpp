#include "ontology/ontological_dna_codec.hpp"
#include "ontology/persistent_homology_session.hpp"
#include "detail/predictor_v3.hpp"
#include "detail/range.hpp"
#include "ontology/snp_residual_coder.hpp"
#include "v4zip/ontology/sequence_ontology.hpp"
#include "v4zip/v4.hpp"
#include <cstdint>
#include <memory>
#include <vector>

namespace v4zip::ontology {

Bytes PersistentHomologyContext::decode_page_ontological(
    const Bytes& payload,
    std::size_t expected_dna,
    const HistoricalSequenceStorePort* history_store) {
    constexpr unsigned K16 = MdlAdmissionPolicy::kMotifLength;
    const std::uint64_t page_offset = history_store ? history_store->total_bases() : 0ull;

    std::size_t pos = 0;
    const std::size_t dict_size = detail::read_size(payload, pos);
    if (dict_size > MdlAdmissionPolicy::kMaxDictionaryEntries) detail::fail("ontological dict exceeds bound");
    std::vector<std::uint64_t> dict(dict_size);
    for (std::size_t d = 0; d < dict_size; ++d) {
        dict[d] = detail::read_size(payload, pos);
        if (dict[d] > 0xFFFFFFFFull) detail::fail("invalid ontological 16-mer word");
    }

    const std::size_t lit_count = detail::read_size(payload, pos);
    const std::size_t tok_raw_sz = detail::read_size(payload, pos);
    const std::size_t tok_enc_sz = detail::read_size(payload, pos);
    const std::size_t snp_total_count = detail::read_size(payload, pos);
    const std::size_t gap_enc_sz = detail::read_size(payload, pos);
    const std::size_t mut_enc_sz = detail::read_size(payload, pos);

    if (lit_count > expected_dna || snp_total_count > expected_dna) detail::fail("ontological counts exceed DNA size");
    if (tok_raw_sz > expected_dna * 3u + 128u) detail::fail("ontological token stream exceeds cap");
    if (tok_enc_sz > payload.size() - pos ||
        gap_enc_sz > payload.size() - pos - tok_enc_sz ||
        mut_enc_sz > payload.size() - pos - tok_enc_sz - gap_enc_sz) {
        detail::fail("truncated ontological stream payload");
    }

    const Bytes tokens = detail::unpack(payload.data() + pos, tok_enc_sz, tok_raw_sz);
    pos += tok_enc_sz;
    const Bytes gap_payload(payload.begin() + static_cast<std::ptrdiff_t>(pos),
                            payload.begin() + static_cast<std::ptrdiff_t>(pos + gap_enc_sz));
    pos += gap_enc_sz;
    const Bytes mut_payload(payload.begin() + static_cast<std::ptrdiff_t>(pos),
                            payload.begin() + static_cast<std::ptrdiff_t>(pos + mut_enc_sz));
    pos += mut_enc_sz;
    const Bytes lit_payload(payload.begin() + static_cast<std::ptrdiff_t>(pos), payload.end());

    if ((snp_total_count == 0 && !mut_payload.empty()) || (snp_total_count > 0 && mut_payload.empty())) {
        detail::fail("inconsistent SNP mutation stream presence");
    }
    SnpGapStreamReader gap_reader(gap_payload, snp_total_count, expected_dna);

    Bytes literals;
    literals.reserve(lit_count);
    detail::RangeDecoder lit_dec(lit_payload);
    detail::PredictorV3 literal_model(detail::DnaStrategy::coding_large);
    for (std::size_t j = 0; j < lit_count; ++j) {
        const auto base = lit_dec.get(literal_model.predict(literals, j));
        literals.push_back(static_cast<std::uint8_t>(base));
        literal_model.observe(base, j);
    }
    lit_dec.finish();

    std::unique_ptr<detail::RangeDecoder> mut_dec;
    if (snp_total_count > 0) mut_dec = std::make_unique<detail::RangeDecoder>(mut_payload);
    TernaryMutationModel mut_model;

    Bytes out;
    out.reserve(expected_dna);
    std::size_t tp = 0, lp = 0;

    auto get_ref_base = [&](std::uint64_t g_idx) -> std::uint8_t {
        if (g_idx < page_offset) return history_store->get_base(g_idx);
        return out[static_cast<std::size_t>(g_idx - page_offset)];
    };

    while (tp < tokens.size()) {
        const unsigned kind = tokens[tp++];
        if (kind == 0u) {
            const std::size_t run = detail::read_varint(tokens, tp);
            if (run > lit_count - lp || run > expected_dna - out.size()) detail::fail("invalid ontological literal run");
            out.insert(out.end(),
                       literals.begin() + static_cast<std::ptrdiff_t>(lp),
                       literals.begin() + static_cast<std::ptrdiff_t>(lp + run));
            lp += run;
        } else if (kind >= 1u && kind <= 4u) {
            const unsigned flags = kind - 1u;
            const bool rev_dir = (flags & 1u) != 0;
            const unsigned comp = (flags & 2u) ? 3u : 0u;
            const std::uint64_t dist = detail::read_varint(tokens, tp);
            const std::size_t mlen = detail::read_varint(tokens, tp);
            const std::uint64_t cur_global = page_offset + out.size();
            if (dist == 0ull || dist > cur_global || mlen > expected_dna - out.size()) {
                detail::fail("invalid exact homology token");
            }
            const std::uint64_t src_global = cur_global - dist;
            if (!rev_dir) {
                for (std::size_t k = 0; k < mlen; ++k) {
                    out.push_back(static_cast<std::uint8_t>((get_ref_base(src_global + k) ^ comp) & 3u));
                }
            } else {
                if (mlen > src_global + 1ull) detail::fail("reverse exact homology underflow");
                for (std::size_t k = 0; k < mlen; ++k) {
                    out.push_back(static_cast<std::uint8_t>((get_ref_base(src_global - k) ^ comp) & 3u));
                }
            }
        } else if (kind >= 5u && kind <= 8u) {
            const std::size_t d_idx = detail::read_size(tokens, tp);
            if (d_idx >= dict.size() || K16 > expected_dna - out.size()) detail::fail("invalid dictionary motif token");
            const std::uint64_t w = transform_word(dict[d_idx], K16, kind - 5u);
            for (unsigned k = 0; k < K16; ++k) {
                out.push_back(static_cast<std::uint8_t>((w >> (2u * (K16 - 1u - k))) & 3u));
            }
        } else if (kind >= 9u && kind <= 12u) {
            const unsigned flags = kind - 9u;
            const bool rev_dir = (flags & 1u) != 0;
            const unsigned comp = (flags & 2u) ? 3u : 0u;
            const std::uint64_t dist = detail::read_varint(tokens, tp);
            const std::size_t mlen = detail::read_varint(tokens, tp);
            const std::size_t snp_cnt = detail::read_varint(tokens, tp);
            const std::uint64_t cur_global = page_offset + out.size();
            if (dist == 0ull || dist > cur_global || mlen > expected_dna - out.size() ||
                snp_cnt == 0u || snp_cnt > mlen) {
                detail::fail("invalid approximate homology token");
            }
            const std::uint64_t src_global = cur_global - dist;
            if (!rev_dir) {
                if (mlen > dist) detail::fail("overlapping approximate homology prohibited");
            } else {
                if (mlen > src_global + 1ull) detail::fail("reverse approximate homology underflow");
            }

            std::size_t seen_snps = 0;
            std::size_t next_mm_k = gap_reader.next_gap(true);
            if (next_mm_k >= mlen) detail::fail("SNP gap exceeds homology span");

            for (std::size_t k = 0; k < mlen; ++k) {
                const std::uint64_t s_idx = rev_dir ? (src_global - k) : (src_global + k);
                const unsigned ref_b = static_cast<unsigned>((get_ref_base(s_idx) ^ comp) & 3u);
                unsigned out_b = ref_b;
                if (k == next_mm_k) {
                    const auto cdf = mut_model.build_cdf(ref_b);
                    const unsigned mut_code = mut_dec->get(cdf);
                    if (mut_code > 2u) detail::fail("invalid ternary SNP code");
                    mut_model.observe(ref_b, mut_code);
                    out_b = MdlAdmissionPolicy::decode_transition_transversion(ref_b, mut_code);
                    ++seen_snps;
                    if (seen_snps < snp_cnt) {
                        const std::size_t step = gap_reader.next_gap(false);
                        if (step >= mlen - k - 1u) detail::fail("subsequent SNP gap exceeds homology span");
                        next_mm_k = k + 1u + step;
                    } else {
                        next_mm_k = mlen;
                    }
                }
                out.push_back(static_cast<std::uint8_t>(out_b));
            }
            if (seen_snps != snp_cnt) detail::fail("unconsumed SNPs in approximate homology span");
        } else if (kind == 13u) {
            const std::size_t loop_gap = detail::read_varint(tokens, tp);
            const std::size_t stem_len = detail::read_varint(tokens, tp);
            if (loop_gap < MdlAdmissionPolicy::kMinHairpinLoopGap ||
                loop_gap > MdlAdmissionPolicy::kMaxHairpinLoopGap ||
                stem_len < MdlAdmissionPolicy::kMinHairpinStemLength ||
                loop_gap + stem_len > out.size() ||
                stem_len > expected_dna - out.size()) {
                detail::fail("invalid stem-loop hairpin token");
            }
            const std::size_t src_last = out.size() - loop_gap - 1u;
            for (std::size_t k = 0; k < stem_len; ++k) {
                out.push_back(static_cast<std::uint8_t>(out[src_last - k] ^ 3u));
            }
        } else {
            detail::fail("unknown ontological token kind");
        }
    }

    gap_reader.finish();
    if (mut_dec) mut_dec->finish();
    if (lp != lit_count || out.size() != expected_dna) {
        detail::fail("ontological DNA reconstruction length mismatch");
    }
    return out;
}

Bytes OntologicalDnaCodec::decode(const Bytes& payload, std::size_t expected_dna) {
    return PersistentHomologyContext::decode_page_ontological(payload, expected_dna, nullptr);
}

}
