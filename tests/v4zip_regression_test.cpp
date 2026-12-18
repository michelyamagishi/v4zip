#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

void require_true(bool cond, const std::string& msg) {
    if (!cond) {
        throw std::runtime_error("test assertion failed: " + msg);
    }
}

void write_bytes(const fs::path& p, const std::string& data) {
    std::ofstream out(p, std::ios::binary);
    require_true(static_cast<bool>(out), "open write " + p.string());
    out.write(data.data(), static_cast<std::streamsize>(data.size()));
    require_true(static_cast<bool>(out), "flush write " + p.string());
}

void write_raw(const fs::path& p, const std::uint8_t* ptr, std::size_t n) {
    std::ofstream out(p, std::ios::binary);
    require_true(static_cast<bool>(out), "open raw write " + p.string());
    out.write(reinterpret_cast<const char*>(ptr), static_cast<std::streamsize>(n));
    require_true(static_cast<bool>(out), "flush raw write " + p.string());
}

std::string read_bytes(const fs::path& p) {
    std::ifstream in(p, std::ios::binary);
    require_true(static_cast<bool>(in), "open read " + p.string());
    return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}

std::string quote_arg(const std::string& s) {
    return "\"" + s + "\"";
}

int run_cli(const std::string& bin, const std::vector<std::string>& args) {
    std::string cmd = quote_arg(bin);
    for (const auto& a : args) {
        cmd += " " + quote_arg(a);
    }
#if defined(_WIN32)
    cmd = "\"" + cmd + "\"";
#endif
    return std::system(cmd.c_str());
}

std::string make_synthetic_pangenome_fasta(std::size_t strain_len, unsigned strains) {
    static constexpr char bases[4] = {'A', 'C', 'G', 'T'};
    std::mt19937 rng(424242u);
    std::string seed;
    seed.reserve(60000u);
    for (std::size_t i = 0; i < 60000u; ++i) {
        seed.push_back(bases[rng() & 3u]);
    }
    std::string founder;
    founder.reserve(strain_len);
    while (founder.size() < strain_len) {
        const std::size_t take = std::min<std::size_t>(seed.size(), strain_len - founder.size());
        founder.append(seed, 0u, take);
    }
    std::string out;
    for (unsigned s = 0; s < strains; ++s) {
        out += ">strain_" + std::to_string(s) + " [gene=recA_" + std::to_string(s) + "] [locus_tag=B00" + std::to_string(s) + "]\n";
        std::string seq = founder;
        for (std::size_t i = 0; i < seq.size(); i += 97u) {
            const char c = seq[i];
            if (s > 0 && ((i + s) % 3u == 0u)) {
                seq[i] = (c == 'A') ? 'G' : (c == 'G' ? 'A' : (c == 'C' ? 'T' : 'C'));
            }
            if ((i + s) % 211u == 0u) {
                seq[i] = static_cast<char>(seq[i] - 'A' + 'a');
            }
            if ((i + s) % 509u == 0u) {
                seq[i] = 'N';
            }
        }
        for (std::size_t pos = 0; pos < seq.size(); pos += 80u) {
            const std::size_t take = std::min<std::size_t>(80u, seq.size() - pos);
            out.append(seq, pos, take);
            out += (s % 2u == 0u) ? "\n" : "\r\n";
        }
    }
    return out;
}

std::string make_synthetic_fastq(unsigned reads) {
    static constexpr char bases[4] = {'A', 'C', 'G', 'T'};
    static constexpr char quals[6] = {'!', '#', '5', '?', 'F', 'I'};
    std::mt19937 rng(9001u);
    std::string out;
    for (unsigned r = 1; r <= reads; ++r) {
        out += "@ERR000589." + std::to_string(r) + " IL40_2446:5:1:" +
               std::to_string(100 + (r / 16u)) + ":" + std::to_string(500 + (r * 37u) % 900u) + "/1\n";
        std::string seq(100u, 'A');
        std::string q(100u, 'I');
        for (unsigned i = 0; i < 100u; ++i) {
            if (i == 41u && (r % 17u == 0u)) {
                seq[i] = 'N';
                q[i] = '!';
            } else {
                seq[i] = bases[(rng() + i) & 3u];
                q[i] = quals[(rng() + (i / 20u)) % 6u];
            }
        }
        out += seq + "\n+\n" + q + "\n";
    }
    return out;
}

const std::array<std::uint8_t, 429> kFormat4Fixture = {
    0x56u, 0x34u, 0x5au, 0x49u, 0x50u, 0x4eu, 0x45u, 0x57u, 0x04u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x41u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x24u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x81u, 0xadu, 0x68u, 0xdcu, 0x08u, 0x00u, 0x00u, 0x00u, 0x36u, 0xbbu, 0xe9u, 0xb0u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x01u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x24u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x0fu, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0xf5u, 0x66u, 0x22u, 0x4au, 0x00u, 0x00u, 0x00u, 0x00u,
    0x02u, 0x00u, 0x00u, 0x00u, 0x01u, 0x00u, 0x00u, 0x00u, 0x0au, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x13u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x3fu, 0xf1u, 0x76u, 0xaau, 0x00u, 0x00u, 0x00u, 0x00u,
    0x03u, 0x00u, 0x00u, 0x00u, 0x01u, 0x00u, 0x00u, 0x00u, 0x16u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x1fu, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x8au, 0x3fu, 0x77u, 0x36u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x04u, 0x00u, 0x00u, 0x00u, 0x01u, 0x00u, 0x00u, 0x00u, 0x05u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x0eu, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x3fu, 0x36u, 0x4fu, 0x6cu, 0x00u, 0x00u, 0x00u, 0x00u,
    0x05u, 0x00u, 0x00u, 0x00u, 0x01u, 0x00u, 0x00u, 0x00u, 0x06u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x0fu, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0xbeu, 0xd8u, 0x0au, 0x35u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x06u, 0x00u, 0x00u, 0x00u, 0x01u, 0x00u, 0x00u, 0x00u, 0x04u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x0du, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x7bu, 0x80u, 0xc7u, 0x40u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x07u, 0x00u, 0x00u, 0x00u, 0x01u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x09u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x57u, 0xeau, 0xccu, 0x11u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x08u, 0x00u, 0x00u, 0x00u, 0x01u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x09u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x00u, 0x57u, 0xeau, 0xccu, 0x11u, 0x00u, 0x00u, 0x00u, 0x00u,
    0x04u, 0x00u, 0x3cu, 0x68u, 0x92u, 0x0cu, 0xe6u, 0x81u, 0x1cu, 0xdbu, 0x6au, 0x36u, 0xc2u, 0x9du, 0xdeu, 0x28u,
    0xb5u, 0x2fu, 0xfdu, 0x20u, 0x0au, 0x51u, 0x00u, 0x00u, 0x00u, 0x11u, 0x01u, 0x16u, 0x14u, 0x00u, 0x05u, 0x01u,
    0x10u, 0x10u, 0x28u, 0xb5u, 0x2fu, 0xfdu, 0x20u, 0x16u, 0xb1u, 0x00u, 0x00u, 0x3eu, 0x73u, 0x65u, 0x71u, 0x31u,
    0x20u, 0x5bu, 0x67u, 0x65u, 0x6eu, 0x65u, 0x3du, 0x64u, 0x6eu, 0x61u, 0x41u, 0x5du, 0x3eu, 0x73u, 0x65u, 0x71u,
    0x32u, 0x28u, 0xb5u, 0x2fu, 0xfdu, 0x20u, 0x05u, 0x29u, 0x00u, 0x00u, 0xf2u, 0x00u, 0x00u, 0x00u, 0x00u, 0x28u,
    0xb5u, 0x2fu, 0xfdu, 0x20u, 0x06u, 0x31u, 0x00u, 0x00u, 0x04u, 0x01u, 0x6eu, 0x00u, 0x01u, 0x4eu, 0x28u, 0xb5u,
    0x2fu, 0xfdu, 0x20u, 0x04u, 0x21u, 0x00u, 0x00u, 0x01u, 0x02u, 0x01u, 0x01u, 0x28u, 0xb5u, 0x2fu, 0xfdu, 0x20u,
    0x00u, 0x01u, 0x00u, 0x00u, 0x28u, 0xb5u, 0x2fu, 0xfdu, 0x20u, 0x00u, 0x01u, 0x00u, 0x00u
};

}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: v4zip_regression_test <path-to-v4zip>\n";
        return 1;
    }
    const std::string bin = argv[1];
    const auto nonce = std::chrono::steady_clock::now().time_since_epoch().count();
    const fs::path work = fs::temp_directory_path() / ("v4zip_ctest_regression_" + std::to_string(nonce));
    fs::remove_all(work);
    fs::create_directories(work);

    try {
        const fs::path f4_arc = work / "legacy_v4.v4z";
        const fs::path f4_out = work / "legacy_v4.fa";
        write_raw(f4_arc, kFormat4Fixture.data(), kFormat4Fixture.size());
        require_true(run_cli(bin, {"decompress", f4_arc.string(), f4_out.string()}) == 0, "Format 4 backward decode");
        require_true(
            read_bytes(f4_out) == ">seq1 [gene=dnaA]\nAcGTnNacgtACGTACGTACGT\r\n>seq2\nTTTTAAAACCCCGGGG\n",
            "Format 4 exact payload");

        const std::string pan = make_synthetic_pangenome_fasta(2400000u, 2u);
        const fs::path pan_in = work / "pan.fna";
        write_bytes(pan_in, pan);

        const fs::path paged_arc = work / "pan_paged.v4z";
        const fs::path paged_out = work / "pan_paged_out.fna";
        require_true(
            run_cli(bin, {"compress", pan_in.string(), paged_arc.string(), "--page-size", "1M", "--non-interactive"}) == 0,
            "paged FASTA compress");
        require_true(run_cli(bin, {"decompress", paged_arc.string(), paged_out.string()}) == 0, "paged FASTA decompress");
        require_true(read_bytes(paged_out) == pan, "paged FASTA byte-exact");

        const fs::path swap_arc = work / "pan_swap.v4z";
        const fs::path swap_out = work / "pan_swap_out.fna";
        require_true(
            run_cli(bin, {"compress", pan_in.string(), swap_arc.string(), "--page-size", "1M", "--disk-swap", "--non-interactive"}) == 0,
            "disk-swap FASTA compress");
        require_true(run_cli(bin, {"decompress", swap_arc.string(), swap_out.string()}) == 0, "disk-swap FASTA auto decompress");
        require_true(read_bytes(swap_out) == pan, "disk-swap FASTA byte-exact");
        require_true(fs::file_size(swap_arc) < fs::file_size(paged_arc), "disk-swap improves cross-page pan-genome ratio");

        std::string giant_chr = ">chr_single\n";
        giant_chr.append(pan.size(), 'A');
        for (std::size_t i = 20; i < giant_chr.size(); i += 79u) giant_chr[i] = '\n';
        const fs::path chr_in = work / "chr.fna";
        const fs::path chr_arc = work / "chr.v4z";
        const fs::path chr_out = work / "chr_out.fna";
        write_bytes(chr_in, giant_chr);
        require_true(
            run_cli(bin, {"compress", chr_in.string(), chr_arc.string(), "--page-size", "1M", "--non-interactive"}) == 0,
            "continuation FASTA compress");
        require_true(run_cli(bin, {"decompress", chr_arc.string(), chr_out.string()}) == 0, "continuation FASTA decompress");
        require_true(read_bytes(chr_out) == giant_chr, "continuation FASTA byte-exact");

        const std::string fq = make_synthetic_fastq(400u);
        const fs::path fq_in = work / "reads.fastq";
        const fs::path fq_arc = work / "reads.v4zq";
        const fs::path fq_out = work / "reads_out.fastq";
        write_bytes(fq_in, fq);
        require_true(run_cli(bin, {"fastq", "compress", fq_in.string(), fq_arc.string()}) == 0, "FASTQ Format 5 compress");
        require_true(run_cli(bin, {"fastq", "decompress", fq_arc.string(), fq_out.string()}) == 0, "FASTQ Format 5 decompress");
        require_true(read_bytes(fq_out) == fq, "FASTQ Format 5 byte-exact");

        const fs::path sp_arc = work / "split.v4z";
        const fs::path sp_v1 = work / "split.v4z.001";
        const fs::path sp_out = work / "split_out.fastq";
        require_true(
            run_cli(bin, {"fastq", "compress", fq_in.string(), sp_arc.string(), "--split", "8K"}) == 0,
            "FASTQ --split compress");
        require_true(run_cli(bin, {"fastq", "decompress", sp_v1.string(), sp_out.string()}) == 0, "FASTQ --split decompress");
        require_true(read_bytes(sp_out) == fq, "FASTQ --split byte-exact");

        const fs::path mf_arc = work / "chunked.v4zm";
        const fs::path mf_out = work / "chunked_out.fastq";
        require_true(
            run_cli(bin, {"fastq", "compress", fq_in.string(), mf_arc.string(), "--chunk-size", "16K"}) == 0,
            "FASTQ --chunk-size compress");
        require_true(run_cli(bin, {"fastq", "decompress", mf_arc.string(), mf_out.string()}) == 0, "FASTQ --chunk-size decompress");
        require_true(read_bytes(mf_out) == fq, "FASTQ --chunk-size byte-exact");

        const fs::path cap_out = work / "cap_blocked.fastq";
        require_true(
            run_cli(bin, {"fastq", "decompress", fq_arc.string(), cap_out.string(), "--max-output", "1K"}) != 0,
            "--max-output rejects oversized archive");
        require_true(!fs::exists(cap_out), "rejected --max-output leaves no file");
        require_true(run_cli(bin, {"fastq", "decompress", fq_arc.string(), fq_out.string()}) != 0, "refuses to overwrite destination");

        const fs::path max_fa_arc = work / "pan_explicit_max.v4z";
        require_true(
            run_cli(bin, {"compress", pan_in.string(), max_fa_arc.string(), "--profile", "max-compression", "--page-size", "1M", "--non-interactive"}) == 0,
            "explicit --profile max-compression FASTA");
        require_true(read_bytes(max_fa_arc) == read_bytes(paged_arc), "default FASTA compress is bit-identical to --profile max-compression");

        const fs::path max_fq_arc = work / "reads_explicit_max.v4zq";
        require_true(
            run_cli(bin, {"fastq", "compress", fq_in.string(), max_fq_arc.string(), "--profile", "max-compression"}) == 0,
            "explicit --profile max-compression FASTQ");
        require_true(read_bytes(max_fq_arc) == read_bytes(fq_arc), "default FASTQ compress is bit-identical to --profile max-compression");

        const fs::path stream_fa_arc = work / "pan_stream_opt.v4z";
        const fs::path stream_fa_out = work / "pan_stream_opt_out.fna";
        require_true(
            run_cli(bin, {"compress", pan_in.string(), stream_fa_arc.string(), "--profile", "stream-optimized", "--page-size", "1M", "--non-interactive"}) == 0,
            "stream-optimized paged FASTA compress");
        require_true(
            run_cli(bin, {"decompress", stream_fa_arc.string(), stream_fa_out.string()}) == 0,
            "stream-optimized paged FASTA auto decompress");
        require_true(read_bytes(stream_fa_out) == pan, "stream-optimized paged FASTA byte-exact");

        const fs::path stream_swap_arc = work / "pan_stream_swap.v4z";
        const fs::path stream_swap_out = work / "pan_stream_swap_out.fna";
        require_true(
            run_cli(bin, {"compress", pan_in.string(), stream_swap_arc.string(), "--profile", "stream-optimized", "--page-size", "1M", "--disk-swap", "--non-interactive"}) == 0,
            "stream-optimized disk-swap FASTA compress");
        require_true(
            run_cli(bin, {"decompress", stream_swap_arc.string(), stream_swap_out.string()}) == 0,
            "stream-optimized disk-swap FASTA auto decompress");
        require_true(read_bytes(stream_swap_out) == pan, "stream-optimized disk-swap FASTA byte-exact");
        require_true(
            fs::file_size(stream_swap_arc) < fs::file_size(stream_fa_arc),
            "stream-optimized disk-swap exploits cross-page founder V4 homology");

        const fs::path stream_fq_arc = work / "reads_stream_opt.v4zq";
        const fs::path stream_fq_out = work / "reads_stream_opt_out.fastq";
        require_true(
            run_cli(bin, {"fastq", "compress", fq_in.string(), stream_fq_arc.string(), "--profile", "stream-optimized"}) == 0,
            "stream-optimized FASTQ compress");
        require_true(
            run_cli(bin, {"fastq", "decompress", stream_fq_arc.string(), stream_fq_out.string()}) == 0,
            "stream-optimized FASTQ auto decompress");
        require_true(read_bytes(stream_fq_out) == fq, "stream-optimized FASTQ byte-exact");

        const fs::path bad_prof_arc = work / "bad_prof.v4z";
        require_true(
            run_cli(bin, {"compress", fq_in.string(), bad_prof_arc.string(), "--profile", "invalid-mode"}) != 0,
            "invalid --profile rejected");
        require_true(
            run_cli(bin, {"decompress", stream_fa_arc.string(), (work / "bad_dec.fa").string(), "--profile", "stream-optimized"}) != 0,
            "--profile rejected on decompress");
    } catch (const std::exception& e) {
        fs::remove_all(work);
        std::cerr << e.what() << "\n";
        return 1;
    }

    fs::remove_all(work);
    return 0;
}
