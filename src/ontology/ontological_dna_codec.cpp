#include "ontology/ontological_dna_codec.hpp"
#include "compute/cpu_motif_scanner.hpp"
#include "detail/predictor_v3.hpp"
#include "detail/range.hpp"
#include "ontology/motif_dictionary.hpp"
#include "ontology/snp_residual_coder.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace v4zip::ontology {

OntologicalDnaCodec::OntologicalDnaCodec(std::shared_ptr<const compute::MotifScannerPort> scanner)
    : scanner_(std::move(scanner)) {}

Bytes OntologicalDnaCodec::encode(const Bytes& dna, const detail::DnaConfig&) const {
    const std::size_t n = dna.size();
    constexpr unsigned K16 = MdlAdmissionPolicy::kMotifLength;
    constexpr unsigned K12 = 12u;
    const std::uint64_t mask16 = word_mask(K16);
    const std::uint64_t mask12 = word_mask(K12);

    std::vector<std::uint64_t> dict;
    if (n >= K16) {
        OpenCountTable16 counter(19);
        std::uint64_t rw = 0;
        for (std::size_t j = 0; j < n; ++j) {
            rw = ((rw << 2u) | (dna[j] & 3u)) & mask16;
            if (j + 1u >= K16) counter.increment(canonical_word(rw, K16).word);
        }
        dict = counter.top_admitted(MdlAdmissionPolicy::kMaxDictionaryEntries);
    }
    const FlatMotifLookup dict_lookup(dict);
    compute::PackedDnaSequence packed_dna(dna);

    const std::size_t tbl16_size = std::size_t{1} << 21;
    const std::size_t tbl12_size = std::size_t{1} << 20;
    std::vector<AnchorBucket8> tbl16(tbl16_size);
    std::vector<AnchorBucket8> tbl12(tbl12_size);

    const std::size_t max_gpu_cands = 4194304u;
    const std::size_t diag_step = (n > 8388608u) ? std::max<std::size_t>(256u, n / 262144u) : 128u;
    std::vector<compute::AlignmentCandidate> gpu_candidates;
    gpu_candidates.reserve(std::min<std::size_t>(n / 8u + 1024u, max_gpu_cands));

    struct ActiveDiag {
        std::int64_t diag = 0;
        std::uint8_t flags = 255u;
        std::size_t valid_until = 0;
    };
    std::array<ActiveDiag, 32> active_diags{};
    unsigned diag_rr = 0;

    auto try_push_gpu_candidate = [&](const compute::AlignmentCandidate& cand) {
        const bool rev_dir = (cand.v4_flags & 1u) != 0;
        const std::int64_t diag = rev_dir
            ? static_cast<std::int64_t>(cand.target_pos) + static_cast<std::int64_t>(cand.source_pos)
            : static_cast<std::int64_t>(cand.target_pos) - static_cast<std::int64_t>(cand.source_pos);
        for (const auto& ad : active_diags) {
            if (ad.flags == cand.v4_flags && ad.diag == diag && cand.target_pos < ad.valid_until) {
                return;
            }
        }
        gpu_candidates.push_back(cand);
        active_diags[diag_rr] = {diag, cand.v4_flags, static_cast<std::size_t>(cand.target_pos) + diag_step};
        diag_rr = (diag_rr + 1u) & 31u;
    };

    std::uint64_t w16 = 0;
    for (std::size_t j = 0; j < n; ++j) {
        const unsigned b = dna[j] & 3u;
        w16 = ((w16 << 2u) | b) & mask16;

        if (j + 1u >= K16 && gpu_candidates.size() < max_gpu_cands) {
            const std::size_t cur_start = j + 1u - K16;
            const auto c16 = canonical_word(w16, K16);
            auto& b16 = tbl16[detail::hash_word(c16.word) & (tbl16_size - 1u)];
            if (b16.tag == c16.word) {
                for (auto pk : b16.pos) {
                    compute::AlignmentCandidate cand{};
                    if (make_candidate_from_anchor(cur_start, K16, c16.transform, pk, n, cand)) {
                        try_push_gpu_candidate(cand);
                    }
                }
            }
            b16.push(c16.word, (std::uint64_t(j + 1u) << 2u) | c16.transform);
        }
    }

    std::vector<compute::AlignmentSpanResult> gpu_results;
    scanner_->evaluate_batch(packed_dna, gpu_candidates, gpu_results);
    std::fill(tbl16.begin(), tbl16.end(), AnchorBucket8{});
    std::fill(tbl12.begin(), tbl12.end(), AnchorBucket8{});

    struct SpanCommand {
        std::uint8_t kind = 0;
        std::size_t a = 0;
        std::size_t b = 0;
        std::size_t c = 0;
    };
    std::vector<SpanCommand> raw_cmds;
    raw_cmds.reserve(n / 64u + 64u);

    std::vector<std::uint32_t> snp_gaps;
    std::vector<std::uint8_t> snp_first_flags;
    std::vector<std::uint8_t> snp_refs;
    std::vector<std::uint8_t> snp_muts;

    std::size_t lit_start = 0;
    auto flush_lits = [&](std::size_t upto) {
        if (upto <= lit_start) return;
        raw_cmds.push_back({static_cast<std::uint8_t>(OntologicalTokenKind::LiteralRun), lit_start, upto - lit_start, 0u});
        lit_start = upto;
    };

    auto index_position = [&](std::size_t pos_idx, std::uint64_t word16_val, std::uint64_t word12_val) {
        if (pos_idx + 1u >= K16) {
            const auto c16 = canonical_word(word16_val, K16);
            auto& r16 = tbl16[detail::hash_word(c16.word) & (tbl16_size - 1u)];
            r16.push(c16.word, (std::uint64_t(pos_idx + 1u) << 2u) | c16.transform);
        }
        if (pos_idx + 1u >= K12) {
            const auto c12 = canonical_word(word12_val, K12);
            auto& r12 = tbl12[detail::hash_word(c12.word) & (tbl12_size - 1u)];
            r12.push(c12.word, (std::uint64_t(pos_idx + 1u) << 2u) | c12.transform);
        }
    };

    w16 = 0;
    std::uint64_t w12 = 0;
    std::size_t gpu_cursor = 0;
    std::size_t i = 0;

    while (i < n) {
        w16 = ((w16 << 2u) | (dna[i] & 3u)) & mask16;
        w12 = ((w12 << 2u) | (dna[i] & 3u)) & mask12;

        if (i + 1u < K12 || i + 1u - K12 < lit_start) {
            index_position(i, w16, w12);
            ++i;
            continue;
        }

        const bool has16 = (i + 1u >= K16) && (i + 1u - K16 >= lit_start);
        const std::size_t start16 = has16 ? (i + 1u - K16) : 0u;
        const std::size_t start12 = i + 1u - K12;
        const std::size_t query_lo = has16 ? start16 : start12;

        compute::AlignmentCandidate best_cand{};
        compute::AlignmentSpanResult best_res{};
        bool found_homology = false;
        bool best_from_gpu = false;

        while (gpu_cursor < gpu_candidates.size() && gpu_candidates[gpu_cursor].target_pos < lit_start) {
            ++gpu_cursor;
        }
        std::size_t gk = gpu_cursor;
        const std::size_t gpu_hi = std::min<std::size_t>(n, start12 + 4u);
        while (gk < gpu_candidates.size() && gpu_candidates[gk].target_pos <= gpu_hi) {
            if (gpu_candidates[gk].target_pos >= lit_start &&
                static_cast<std::size_t>(gpu_candidates[gk].target_pos) + gpu_results[gk].aligned_len > i &&
                gpu_results[gk].net_bit_savings > best_res.net_bit_savings) {
                best_res = gpu_results[gk];
                best_cand = gpu_candidates[gk];
                found_homology = true;
                best_from_gpu = true;
            }
            ++gk;
        }
        while (gpu_cursor < gpu_candidates.size() && gpu_candidates[gpu_cursor].target_pos < query_lo) {
            ++gpu_cursor;
        }

        if (!found_homology && has16) {
            const auto c16 = canonical_word(w16, K16);
            const auto& r16 = tbl16[detail::hash_word(c16.word) & (tbl16_size - 1u)];
            if (r16.tag == c16.word) {
                for (auto pk : r16.pos) {
                    compute::AlignmentCandidate cand{};
                    if (!make_candidate_from_anchor(start16, K16, c16.transform, pk, n, cand)) continue;
                    extend_candidate_left(dna, lit_start, n, cand);
                    const auto res = compute::evaluate_single_candidate_cpu(packed_dna, cand);
                    if (res.net_bit_savings > best_res.net_bit_savings) {
                        best_res = res;
                        best_cand = cand;
                        found_homology = true;
                        best_from_gpu = false;
                    }
                }
            }
        }

        if (!found_homology || best_res.net_bit_savings < 24) {
            const auto c12 = canonical_word(w12, K12);
            const auto& r12 = tbl12[detail::hash_word(c12.word) & (tbl12_size - 1u)];
            if (r12.tag == c12.word) {
                for (auto pk : r12.pos) {
                    compute::AlignmentCandidate cand{};
                    if (!make_candidate_from_anchor(start12, K12, c12.transform, pk, n, cand)) continue;
                    if (cand.target_pos - cand.source_pos > 8192u) continue;
                    if (has16) extend_candidate_left(dna, lit_start, n, cand);
                    const auto res = compute::evaluate_single_candidate_cpu(packed_dna, cand);
                    if (res.net_bit_savings > best_res.net_bit_savings) {
                        best_res = res;
                        best_cand = cand;
                        found_homology = true;
                        best_from_gpu = false;
                    }
                }
            }
        }

        if (found_homology && best_from_gpu) {
            const bool rev_dir = (best_cand.v4_flags & 1u) != 0;
            const unsigned comp = (best_cand.v4_flags & 2u) ? 3u : 0u;
            while (best_cand.target_pos > lit_start) {
                if (!rev_dir) {
                    if (best_cand.source_pos == 0u ||
                        best_res.aligned_len >= (best_cand.target_pos - best_cand.source_pos)) break;
                    if (((dna[best_cand.source_pos - 1u] ^ comp) & 3u) != (dna[best_cand.target_pos - 1u] & 3u)) break;
                    --best_cand.target_pos;
                    --best_cand.source_pos;
                    ++best_res.aligned_len;
                    best_res.net_bit_savings += 2;
                } else {
                    if (static_cast<std::size_t>(best_cand.source_pos) + 1u >=
                        static_cast<std::size_t>(best_cand.target_pos) - 1u) break;
                    if (((dna[best_cand.source_pos + 1u] ^ comp) & 3u) != (dna[best_cand.target_pos - 1u] & 3u)) break;
                    --best_cand.target_pos;
                    ++best_cand.source_pos;
                    ++best_res.aligned_len;
                    best_res.net_bit_savings += 2;
                }
            }
        }

        if (found_homology && best_res.snp_count == 0u && !(best_cand.v4_flags & 1u)) {
            const unsigned comp = (best_cand.v4_flags & 2u) ? 3u : 0u;
            std::uint32_t ext = best_res.aligned_len;
            while (best_cand.target_pos + ext < n &&
                   (dna[best_cand.source_pos + ext] ^ comp) == dna[best_cand.target_pos + ext]) {
                ++ext;
            }
            if (ext > best_res.aligned_len) {
                best_res.aligned_len = ext;
                best_res.net_bit_savings = MdlAdmissionPolicy::exact_homology_gain(
                    ext, best_cand.target_pos - best_cand.source_pos);
            }
        }

        const bool progresses_cursor = found_homology &&
            best_cand.target_pos >= lit_start &&
            (static_cast<std::size_t>(best_cand.target_pos) + best_res.aligned_len > i);

        const bool accepts_exact = progresses_cursor && best_res.snp_count == 0u &&
            (best_res.aligned_len >= MdlAdmissionPolicy::kMinExactHomologyLength ||
             (best_res.aligned_len >= MdlAdmissionPolicy::kMinShortLocalHomologyLength &&
              (best_cand.target_pos - best_cand.source_pos) < MdlAdmissionPolicy::kShortLocalDistanceCap));

        const bool accepts_approx = progresses_cursor && best_res.snp_count > 0u &&
            best_res.aligned_len >= MdlAdmissionPolicy::kMinApproxHomologyLength &&
            best_res.net_bit_savings >= 18;

        if (accepts_exact || accepts_approx) {
            const std::size_t match_start = best_cand.target_pos;
            const std::size_t match_len = best_res.aligned_len;
            flush_lits(match_start);

            const bool rev_dir = (best_cand.v4_flags & 1u) != 0;
            const unsigned comp = (best_cand.v4_flags & 2u) ? 3u : 0u;
            const std::size_t dist = match_start - best_cand.source_pos;

            if (best_res.snp_count == 0u) {
                raw_cmds.push_back({static_cast<std::uint8_t>(1u + best_cand.v4_flags), dist, match_len, 0u});
            } else {
                raw_cmds.push_back({static_cast<std::uint8_t>(9u + best_cand.v4_flags), dist, match_len, best_res.snp_count});
                std::size_t prev_mm_next = 0;
                std::uint32_t recorded_snps = 0;
                for (std::size_t k = 0; k < match_len; ++k) {
                    const std::size_t s_idx = rev_dir ? (best_cand.source_pos - k) : (best_cand.source_pos + k);
                    const unsigned ref_b = static_cast<unsigned>((dna[s_idx] ^ comp) & 3u);
                    const unsigned tgt_b = static_cast<unsigned>(dna[match_start + k] & 3u);
                    if (ref_b != tgt_b) {
                        snp_gaps.push_back(static_cast<std::uint32_t>(k - prev_mm_next));
                        snp_first_flags.push_back(recorded_snps == 0u ? 1u : 0u);
                        snp_refs.push_back(static_cast<std::uint8_t>(ref_b));
                        snp_muts.push_back(static_cast<std::uint8_t>(
                            MdlAdmissionPolicy::encode_transition_transversion(ref_b, tgt_b)));
                        prev_mm_next = k + 1u;
                        ++recorded_snps;
                    }
                }
                if (recorded_snps != best_res.snp_count) {
                    detail::fail("internal approximate homology SNP count mismatch");
                }
            }

            const std::size_t match_end = match_start + match_len;
            for (std::size_t j = i; j < match_end; ++j) {
                if (j > i) {
                    const unsigned nb = dna[j] & 3u;
                    w16 = ((w16 << 2u) | nb) & mask16;
                    w12 = ((w12 << 2u) | nb) & mask12;
                }
                if (((j + 1u) & 3u) == 0u || j == i) index_position(j, w16, w12);
            }
            i = match_end;
            lit_start = i;
            continue;
        }

        unsigned hp_gap = 0;
        const unsigned hp_len = measure_stem_loop_hairpin(packed_dna, start12, hp_gap);
        if (hp_len >= MdlAdmissionPolicy::kMinHairpinStemLength && MdlAdmissionPolicy::hairpin_gain(hp_len) > 0) {
            flush_lits(start12);
            raw_cmds.push_back({static_cast<std::uint8_t>(OntologicalTokenKind::StemLoopHairpin), hp_gap, hp_len, 0u});
            const std::size_t hp_end = start12 + hp_len;
            for (std::size_t j = i; j < hp_end; ++j) {
                if (j > i) {
                    const unsigned nb = dna[j] & 3u;
                    w16 = ((w16 << 2u) | nb) & mask16;
                    w12 = ((w12 << 2u) | nb) & mask12;
                }
                index_position(j, w16, w12);
            }
            i = hp_end;
            lit_start = i;
            continue;
        }

        if (has16) {
            const auto c16 = canonical_word(w16, K16);
            const int d_idx = dict_lookup.find(c16.word);
            if (d_idx >= 0) {
                flush_lits(start16);
                raw_cmds.push_back({static_cast<std::uint8_t>(5u + c16.transform), static_cast<std::size_t>(d_idx), start16, 0u});
                index_position(i, w16, w12);
                i = start16 + K16;
                lit_start = i;
                continue;
            }
        }

        index_position(i, w16, w12);
        ++i;
    }

    flush_lits(n);
    tbl16.clear(); tbl16.shrink_to_fit();
    tbl12.clear(); tbl12.shrink_to_fit();
    gpu_candidates.clear(); gpu_candidates.shrink_to_fit();
    gpu_results.clear(); gpu_results.shrink_to_fit();

    std::vector<std::uint32_t> dict_freq(dict.size(), 0u);
    for (const auto& cmd : raw_cmds) {
        if (cmd.kind >= 5u && cmd.kind <= 8u && cmd.a < dict_freq.size()) {
            ++dict_freq[cmd.a];
        }
    }
    std::vector<std::pair<std::uint32_t, std::size_t>> surviving;
    for (std::size_t d = 0; d < dict.size(); ++d) {
        if (dict_freq[d] >= 3u) surviving.emplace_back(dict_freq[d], d);
    }
    std::sort(surviving.begin(), surviving.end(), [](const auto& x, const auto& y) {
        if (x.first != y.first) return x.first > y.first;
        return x.second < y.second;
    });
    std::vector<int> dict_remap(dict.size(), -1);
    std::vector<std::uint64_t> final_dict;
    final_dict.reserve(surviving.size());
    for (std::size_t ni = 0; ni < surviving.size(); ++ni) {
        dict_remap[surviving[ni].second] = static_cast<int>(ni);
        final_dict.push_back(dict[surviving[ni].second]);
    }

    Bytes tokens;
    Bytes literals;
    std::size_t pending_lit_run = 0;
    auto flush_pending_lits = [&]() {
        if (pending_lit_run == 0u) return;
        tokens.push_back(static_cast<std::uint8_t>(OntologicalTokenKind::LiteralRun));
        detail::varint(tokens, pending_lit_run);
        pending_lit_run = 0u;
    };

    for (const auto& cmd : raw_cmds) {
        if (cmd.kind == 0u) {
            literals.insert(literals.end(),
                            dna.begin() + static_cast<std::ptrdiff_t>(cmd.a),
                            dna.begin() + static_cast<std::ptrdiff_t>(cmd.a + cmd.b));
            pending_lit_run += cmd.b;
        } else if (cmd.kind >= 5u && cmd.kind <= 8u && dict_remap[cmd.a] < 0) {
            literals.insert(literals.end(),
                            dna.begin() + static_cast<std::ptrdiff_t>(cmd.b),
                            dna.begin() + static_cast<std::ptrdiff_t>(cmd.b + K16));
            pending_lit_run += K16;
        } else {
            flush_pending_lits();
            tokens.push_back(cmd.kind);
            if (cmd.kind >= 1u && cmd.kind <= 4u) {
                detail::varint(tokens, cmd.a);
                detail::varint(tokens, cmd.b);
            } else if (cmd.kind >= 5u && cmd.kind <= 8u) {
                detail::varint(tokens, static_cast<std::size_t>(dict_remap[cmd.a]));
            } else if (cmd.kind >= 9u && cmd.kind <= 12u) {
                detail::varint(tokens, cmd.a);
                detail::varint(tokens, cmd.b);
                detail::varint(tokens, cmd.c);
            } else if (cmd.kind == 13u) {
                detail::varint(tokens, cmd.a);
                detail::varint(tokens, cmd.b);
            }
        }
    }
    flush_pending_lits();

    detail::PredictorV3 literal_model(detail::DnaStrategy::coding_large);
    detail::RangeEncoder lit_enc;
    for (std::size_t j = 0; j < literals.size(); ++j) {
        const auto cdf = literal_model.predict(literals, j);
        lit_enc.put(literals[j], cdf);
        literal_model.observe(literals[j], j);
    }
    const Bytes enc_lits = lit_enc.finish();
    const Bytes enc_toks = detail::pack(tokens);
    const Bytes enc_gaps = SnpGapStreamCodec::encode_gaps(snp_gaps, snp_first_flags);

    Bytes enc_muts;
    if (!snp_muts.empty()) {
        detail::RangeEncoder mut_enc;
        TernaryMutationModel mut_model;
        for (std::size_t m = 0; m < snp_muts.size(); ++m) {
            const auto cdf = mut_model.build_cdf(snp_refs[m]);
            mut_enc.put(snp_muts[m], cdf);
            mut_model.observe(snp_refs[m], snp_muts[m]);
        }
        enc_muts = mut_enc.finish();
    }

    Bytes out;
    detail::varint(out, final_dict.size());
    for (auto word : final_dict) detail::varint(out, word);
    detail::varint(out, literals.size());
    detail::varint(out, tokens.size());
    detail::varint(out, enc_toks.size());
    detail::varint(out, snp_gaps.size());
    detail::varint(out, enc_gaps.size());
    detail::varint(out, enc_muts.size());
    out.insert(out.end(), enc_toks.begin(), enc_toks.end());
    out.insert(out.end(), enc_gaps.begin(), enc_gaps.end());
    out.insert(out.end(), enc_muts.begin(), enc_muts.end());
    out.insert(out.end(), enc_lits.begin(), enc_lits.end());
    return out;
}

}
