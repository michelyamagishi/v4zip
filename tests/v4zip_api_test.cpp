#include "compute/motif_scanner_factory.hpp"
#include "ontology/persistent_homology_session.hpp"
#include "stream/stream_optimized_dna_codec.hpp"
#include "v4zip/archive.hpp"
#include <cstdint>
#include <future>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void check(bool cond, const char* msg) {
    if (!cond) {
        throw std::runtime_error(std::string("API test assertion failed: ") + msg);
    }
}

v4zip::Bytes to_bytes(const std::string& s) {
    return v4zip::Bytes(s.begin(), s.end());
}

std::string make_strain_fasta(unsigned strain_id, std::size_t bases_len) {
    static constexpr char kBases[4] = {'A', 'C', 'G', 'T'};
    std::mt19937 rng(777u);
    std::string motif;
    motif.reserve(32768u);
    for (std::size_t i = 0; i < 32768u; ++i) {
        motif.push_back(kBases[rng() & 3u]);
    }

    std::string seq;
    seq.reserve(bases_len);
    while (seq.size() < bases_len) {
        const std::size_t take = std::min<std::size_t>(motif.size(), bases_len - seq.size());
        seq.append(motif, 0u, take);
    }

    for (std::size_t i = strain_id * 13u; i < seq.size(); i += 149u) {
        if (strain_id > 0u) {
            const char c = seq[i];
            seq[i] = (c == 'A') ? 'G' : (c == 'G' ? 'A' : (c == 'C' ? 'T' : 'C'));
        }
        if ((i + strain_id) % 307u == 0u) {
            seq[i] = static_cast<char>(seq[i] - 'A' + 'a');
        }
        if ((i + strain_id) % 701u == 0u) {
            seq[i] = 'N';
        }
    }

    std::string out = ">strain_" + std::to_string(strain_id) + " chr=1\n";
    for (std::size_t p = 0; p < seq.size(); p += 80u) {
        out.append(seq, p, std::min<std::size_t>(80u, seq.size() - p));
        out.push_back('\n');
    }
    return out;
}

std::string make_fastq_sample(unsigned count) {
    static constexpr char kBases[4] = {'A', 'C', 'G', 'T'};
    static constexpr char kQuals[5] = {'!', '5', '?', 'F', 'I'};
    std::mt19937 rng(12345u);
    std::string out;
    for (unsigned r = 0; r < count; ++r) {
        out += "@READ_" + std::to_string(r) + " lane=1\n";
        std::string s(120u, 'A');
        std::string q(120u, 'I');
        for (unsigned j = 0; j < 120u; ++j) {
            if (j == 53u && (r % 11u == 0u)) {
                s[j] = 'N';
                q[j] = '!';
            } else {
                s[j] = kBases[(rng() + j) & 3u];
                q[j] = kQuals[(rng() + r) % 5u];
            }
        }
        out += s + "\n+\n" + q + "\n";
    }
    return out;
}

void test_profile_headers_and_default_identity() {
    const v4zip::Bytes fa = to_bytes(make_strain_fasta(0u, 320000u));
    const v4zip::Bytes fq = to_bytes(make_fastq_sample(600u));

    const v4zip::Bytes fa_default = v4zip::compress_archive(fa, false);
    const v4zip::Bytes fa_max = v4zip::compress_archive(fa, false, v4zip::CompressionProfile::MaxCompression);
    check(fa_default == fa_max, "FASTA default and MaxCompression must be byte-identical");

    const v4zip::Bytes fq_default = v4zip::compress_archive(fq, true);
    const v4zip::Bytes fq_max = v4zip::compress_archive(fq, true, v4zip::CompressionProfile::MaxCompression);
    check(fq_default == fq_max, "FASTQ default and MaxCompression must be byte-identical");

    const auto hdr_max = v4zip::inspect_archive_frame_header(fa_max.data(), fa_max.size());
    check(hdr_max.version == 5u, "MaxCompression frame version 5");
    check(hdr_max.profile == v4zip::CompressionProfile::MaxCompression, "MaxCompression header profile flag");

    const v4zip::Bytes fa_stream = v4zip::compress_archive(fa, false, v4zip::CompressionProfile::StreamOptimized);
    const auto hdr_stream = v4zip::inspect_archive_frame_header(fa_stream.data(), fa_stream.size());
    check(hdr_stream.version == 5u, "StreamOptimized frame version 5");
    check(hdr_stream.profile == v4zip::CompressionProfile::StreamOptimized, "StreamOptimized header profile flag");
    check(v4zip::decompress_archive(fa_stream, fa.size() + 1024u) == fa, "StreamOptimized FASTA round-trip");

    const v4zip::Bytes fq_stream = v4zip::compress_archive(fq, true, v4zip::CompressionProfile::StreamOptimized);
    const auto hdr_fq_stream = v4zip::inspect_archive_frame_header(fq_stream.data(), fq_stream.size());
    check(hdr_fq_stream.fastq, "StreamOptimized FASTQ header flag");
    check(hdr_fq_stream.profile == v4zip::CompressionProfile::StreamOptimized, "StreamOptimized FASTQ profile flag");
    check(v4zip::decompress_archive(fq_stream, fq.size() + 1024u) == fq, "StreamOptimized FASTQ round-trip");
}

void test_reusable_decoded_founder_store_1hop(v4zip::CompressionProfile profile) {
    const v4zip::Bytes founder_raw = to_bytes(make_strain_fasta(0u, 300000u));
    const v4zip::Bytes delta1_raw = to_bytes(make_strain_fasta(1u, 300000u));
    const v4zip::Bytes delta2_raw = to_bytes(make_strain_fasta(2u, 300000u));
    const v4zip::Bytes delta3_raw = to_bytes(make_strain_fasta(3u, 300000u));

    const v4zip::FounderEncodingSession encoder_session(founder_raw, false, false, profile);
    check(encoder_session.profile() == profile, "FounderEncodingSession records active profile");
    const v4zip::Bytes& founder_frame = encoder_session.founder_frame();

    const v4zip::DecodedFounderStore cached_founder =
        v4zip::build_decoded_founder_store(founder_frame, founder_raw.size() + 1024u);
    check(cached_founder.is_frozen(), "cached founder store must be frozen");
    check(cached_founder.total_bases() == encoder_session.founder_store().total_bases(), "founder base count parity");
    check(
        cached_founder.packed_memory_bytes() == ((cached_founder.total_bases() + 31ull) / 32ull) * 8ull,
        "cached founder store uses compact 2-bit word packing");

    auto enc1 = std::async(std::launch::async, [&] {
        return encoder_session.compress_delta_frame(delta1_raw, false, false, false);
    });
    auto enc2 = std::async(std::launch::async, [&] {
        return encoder_session.compress_delta_frame(delta2_raw, false, false, false);
    });
    auto enc3 = std::async(std::launch::async, [&] {
        return encoder_session.compress_delta_frame(delta3_raw, false, false, false);
    });
    const v4zip::Bytes delta1_frame = enc1.get();
    const v4zip::Bytes delta2_frame = enc2.get();
    const v4zip::Bytes delta3_frame = enc3.get();

    const v4zip::Bytes standalone_d1 = v4zip::compress_archive_frame(delta1_raw, false, false, false, nullptr, profile);
    check(delta1_frame.size() < standalone_d1.size(), "1-hop founder delta frame shrinks homologous strain");

    auto f1 = std::async(std::launch::async, [&] {
        return v4zip::decompress_archive_frame_with_founder(delta1_frame, delta1_raw.size() + 1024u, cached_founder);
    });
    auto f2 = std::async(std::launch::async, [&] {
        return v4zip::decompress_archive_frame_with_founder(delta2_frame, delta2_raw.size() + 1024u, cached_founder);
    });
    auto f3 = std::async(std::launch::async, [&] {
        return v4zip::decompress_archive_frame_with_founder(delta3_frame, delta3_raw.size() + 1024u, cached_founder);
    });

    check(f1.get() == delta1_raw, "concurrent 1-hop delta 1 exact decode");
    check(f2.get() == delta2_raw, "concurrent 1-hop delta 2 exact decode");
    check(f3.get() == delta3_raw, "concurrent 1-hop delta 3 exact decode");

    v4zip::DecodedFounderStore copy_store = cached_founder;
    const std::uint64_t before_bases = copy_store.total_bases();
    const std::uint8_t dummy[4]{0u, 1u, 2u, 3u};
    copy_store.append_bases(dummy, 4u);
    check(copy_store.total_bases() == before_bases, "frozen DecodedFounderStore ignores append_bases");
    check(
        v4zip::decompress_archive_frame(delta2_frame, delta2_raw.size() + 1024u, &copy_store) == delta2_raw,
        "mutable HistoricalSequenceStorePort* overload also works with frozen DecodedFounderStore");
}

void test_stream_optimized_seekable_subblock_slicing() {
    std::mt19937 rng(2026u);
    v4zip::Bytes bases(410003u);
    for (std::size_t i = 0; i < bases.size(); ++i) {
        if (i >= 200000u && i < 205000u) {
            bases[i] = static_cast<std::uint8_t>(bases[150000u + (i - 200000u)] ^ 3u);
        } else {
            bases[i] = static_cast<std::uint8_t>(rng() & 3u);
        }
    }
    const v4zip::Bytes enc = v4zip::stream::StreamOptimizedDnaCodec::encode(bases);
    check(!enc.empty() && enc[0] == v4zip::stream::kStreamOptimizedStrategyTag, "strategy tag 6 header");

    const std::size_t slice_off = 120000u;
    const std::size_t slice_len = 160000u;
    const v4zip::Bytes sub = v4zip::stream::StreamOptimizedDnaCodec::decode_slice(
        enc.data() + 1, enc.size() - 1u, bases.size(), slice_off, slice_len, nullptr);
    const v4zip::Bytes expected(
        bases.begin() + static_cast<std::ptrdiff_t>(slice_off),
        bases.begin() + static_cast<std::ptrdiff_t>(slice_off + slice_len));
    check(sub == expected, "seekable sub-block range decode matches exact DNA slice");
}

}

int main() {
    try {
        test_profile_headers_and_default_identity();
        test_reusable_decoded_founder_store_1hop(v4zip::CompressionProfile::MaxCompression);
        test_reusable_decoded_founder_store_1hop(v4zip::CompressionProfile::StreamOptimized);
        test_stream_optimized_seekable_subblock_slicing();
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
    return 0;
}
