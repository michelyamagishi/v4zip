# v4zip

`v4zip` is a lossless FASTA and FASTQ compressor built on Klein four-group ($V_4$) DNA symmetry, biological sequence and instrument ontology, GPU acceleration, and bounded-memory streaming. It restores every file byte for byte, including headers, letter case, ambiguity codes, line endings, and FASTQ quality scores.

> **New in `v3.2` (Format 5):** User-selectable `--profile <max-compression|stream-optimized>` (`max-compression` default), reusable 2-bit `DecodedFounderStore` for `1-hop` delta caching, approximate $V_4$ homology across SNPs, cross-stream DNA-to-Phred quality coding, FASTQ/FASTA header schemas, heterogeneous GPU compute (`Metal`, `CUDA`, `Vulkan`, `CPU`), tiered memory paging (`1 TB+`), `--disk-swap` persistent homology, low-disk prompts, and machine-checked **SPOCK + Lean 4** formal proofs. Start with **[What Is Ontology in `v4zip`?](docs/ontology-overview.md)**, **[Formal Verification (`SPOCK` & `Lean 4`)](docs/formal-verification.md)**, or **[Ontological Sequence Modeling and GPU Architecture](docs/ontological-gpu-architecture.md)**.

## Quick Start

Build `v4zip` first (see [Build and Install](#build-and-install)), then run these commands with unused output filenames:

```sh
printf '>example\nAcGTNN\n' > example.fa
./build/v4zip compress example.fa example.v4z
./build/v4zip decompress example.v4z restored.fa
cmp example.fa restored.fa
```

For FASTQ files, place `fastq` before `compress` or `decompress`:

```sh
printf '@read1\nAcGT\n+read1\n!I~#\n' > example.fastq
./build/v4zip fastq compress example.fastq example.v4zq
./build/v4zip fastq decompress example.v4zq restored.fastq
cmp example.fastq restored.fastq
```

### Compression Profiles (`max-compression` vs. `stream-optimized`)

`v4zip compress` defaults to `--profile max-compression` for maximum source compression ratio (`OntologicalDnaCodec` + `OntologicalPredictorV5`). Pass `--profile stream-optimized` when downstream streaming or random block readers require fast (`> 300 MB/s`), low-memory (`<= 20 MB` RSS) decompression. `v4zip decompress` detects the active profile automatically from the Format 5 frame header:

```sh
./build/v4zip compress genome.fa genome_stream.v4z --profile stream-optimized
./build/v4zip decompress genome_stream.v4z restored_genome.fa
```

### Large Files, Memory Paging, and `--disk-swap`

`v4zip` streams large inputs in automatic RAM/VRAM-bounded pages (`16 MiB` on `<= 4 GiB` RAM, `64 MiB` on `4..12 GiB` RAM, `256 MiB` on `> 12 GiB` RAM). To keep cross-page homology across the full file without increasing page RAM, add `--disk-swap`:

```sh
./build/v4zip compress transcriptome.fa transcriptome.v4z --disk-swap
./build/v4zip decompress transcriptome.v4z restored.fa --max-output 2T
```

To slice an archive into fixed-size output volumes (`.001`, `.002`, ...), pass `--split SIZE`:

```sh
./build/v4zip compress genome.fa genome.v4z --split 20M
./build/v4zip decompress genome.v4z.001 restored.fa
```

To compress independent record-aligned parts in parallel with a `.v4zm` manifest, pass `--chunk-size SIZE`:

```sh
./build/v4zip fastq compress reads.fastq reads.v4zm --chunk-size 32M
./build/v4zip fastq decompress reads.v4zm restored.fastq
```

## Build and Install

Requirements: 64-bit macOS, Linux, or Windows; a C++17 compiler; CMake `3.16+`; and `libzstd`.

- **macOS**: Enables **Apple Metal** automatically (`Unified Memory` zero-copy on Apple Silicon; VRAM sub-batching on discrete GPUs).
- **Linux and Windows**: Builds **Vulkan Compute** (`libvulkan.so.1` / `vulkan-1.dll` loaded at runtime; no Vulkan SDK needed at build time). Pass `-DV4ZIP_ENABLE_CUDA=ON` on NVIDIA CUDA workstations to compile the native `__popcll` CUDA backend alongside Vulkan.
- **Decompression**: Runs strictly on CPU and requires no GPU.

**Linux (Debian / Ubuntu)**

```sh
sudo apt-get update
sudo apt-get install build-essential cmake libzstd-dev
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
./build/v4zip --version
```

**macOS (Xcode Command Line Tools + Homebrew)**

```sh
brew install cmake zstd
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$(brew --prefix zstd)"
cmake --build build --parallel 2
./build/v4zip --version
```

To install the CLI binary, static library (`libv4zip_core.a`), and C++17 headers (`include/v4zip/`) under `./install`, run `cmake --install build --prefix "$PWD/install"`. See **[Embedding `v4zip` as a Library](docs/library-integration.md)** for CMake (`v4zip::core`), C, and Rust FFI (`v4stream` / `v4agent`) integration.

## Benchmark Summary

All runs below restore the original file with 100% SHA-256 parity (`1 MB = 1,000,000 bytes`). Full results across `Apple M5` (`32 GiB`) and `Raspberry Pi 4` (`8 GiB`) appear in **[Benchmarks](docs/benchmarks.md)**.

| Dataset (NCBI RefSeq / ENA) | Input (MB) | `gzip -9` (MB) | `zstd -19` (MB) | `v3.1` (MB) | `v3.2` (MB) | Change vs. `v3.1` (%) |
|---|---:|---:|---:|---:|---:|---:|
| *H. sapiens* + *B. taurus* mRNA | 1,350.00 | 230.51 | 146.56 | 75.88 | 69.21 | -8.8% |
| *H. sapiens* RefSeq mRNA (`--disk-swap`) | 600.00 | 123.48 | 68.50 | 35.73 | 32.79 | -8.2% |
| *E. coli* 8-strain pan-genome | 38.85 | 11.45 | 3.87 | 2.26 | 1.86 | -17.6% |
| ENA `ERR000589_1` FASTQ (`200k` reads) | 29.64 | 12.18 | 10.92 | 8.43 | 7.87 | -6.6% |
| *H. sapiens* RefSeq mRNA subset | 25.00 | 5.42 | 4.26 | 3.38 | 3.28 | -2.9% |
| *S. cerevisiae* S288C genome | 12.31 | 3.84 | 3.38 | 2.92 | 2.91 | -0.4% |

Key hardware findings from [Benchmarks](docs/benchmarks.md):

- **Paged RAM vs. `--disk-swap`**: On `600 MB` human mRNA (`256 MiB` pages), `--disk-swap` reduces Peak Encode RAM from `3,893 MiB` to `2,688 MiB` and shrinks the archive from `39.17 MB` (paged without swap) to `32.79 MB`.
- **Constrained `8 GiB` Hardware (`Raspberry Pi 4`)**: `Apple M5` and `Raspberry Pi 4` emit byte-identical archives (`0` bytes difference) for matching page sizes. On `155.4 MB` multi-strain FASTA, `--disk-swap` on `16 MiB` pages holds Peak RAM at `731 MiB` and reduces archive size by `-16.1%` vs. `v3.1`.
- **GPU vs. CPU Selection**: Apple M5 Metal evaluates `32,768` $V_4$ SNP candidates `6.53x` faster than CPU (`2.68 ms` vs. `17.52 ms`). On low-clock SBC GPUs where `64`-bit CPU is faster, `v4zip` selects CPU automatically at startup.

## Compatibility and Resource Governance

- **Format Support**: `v3.2` writes Format 5 and reads Formats 1, 2 (`v2.1`), 3 (`v3.0`), 4 (`v3.1`), and 5. Legacy `v4zip 1.x` archives require the original executable.
- **Memory and Page Controls**: Override automatic RAM or page limits with `--memory-limit SIZE` (minimum `656M`) and `--page-size SIZE` (minimum `1M`).
- **Disk-Space Protection**: `v4zip` checks free disk space before every write and on `ENOSPC`. If free space falls below estimated remaining output plus headroom (`--disk-headroom SIZE`), `v4zip` prompts to `[P]ause`, `[C]ontinue`, or `[A]bort` with automatic cleanup (`--non-interactive` disables prompts).
- **Decompression Limit**: Decompression defaults to `--max-output 1G`. Pass `--max-output SIZE` (`K`, `M`, `G`, `T`) for larger restored files.

## How Compression Works

A DNA word, its reverse, its complement, and its reverse complement form a four-element orbit under the Klein group ($V_4$). `v4zip 3.2` extends $V_4$ matching with four domain mechanisms:

1. **Approximate $V_4$ Homology (`OntologicalDnaCodec`)**: Bridges homologous spans across SNPs, pins founder anchors (`AnchorBucket8` / `GlobalFounderSet8`), prunes a `256`-entry 16-mer motif dictionary via post-pass MDL, and range-codes Kimura transition/transversion residuals.
2. **40-Expert Sequence Mixing (`OntologicalPredictorV5`)**: Combines Markov, codon-phase, reverse-complement, stem-loop hairpin, 5'-prefix, and dual consensus/lead homology models.
3. **Cross-Stream Instrument and Header Codecs**: Conditions Phred quality scores on decoded DNA bases (`ActiveQualityCodec`), deduplicates FASTQ/FASTA header schemas (`HeaderOntologyCodec`), and omits invariant-redundant line lengths (`ColumnarStructureCodec`).
4. **Deterministic GPU Acceleration (`MotifScannerPort`)**: Runs integer bit-parallel candidate scoring on `Metal`, `CUDA`, `Vulkan`, or `CPU` with bit-exact parity.

## Documentation

- [Release Notes (`v3.2.0`)](docs/release-notes-v3.2.0.md) — Summary of Format 5 features, CLI flags, formal verification, and compatibility.
- [Embedding `v4zip` as a Library (`C++17`, `C`, and `Rust` FFI)](docs/library-integration.md) — `v4zip::core` static library, `CompressionProfile`, `FounderEncodingSession`, `DecodedFounderStore`, and FFI bindings for projects such as `v4stream` and `v4agent`.
- [Ontology in `v4zip`: Overview, Application, and Benefits](docs/ontology-overview.md) — Plain-language introduction to ontology, how `v3.2` models biological and instrument rules, and gains vs. `v2.1`–`v3.1`.
- [Formal Verification (`SPOCK` and `Lean 4`)](docs/formal-verification.md) — Machine-checked protocol specifications (`spec/*.spock`) and Lean 4 bitvector/algebraic proofs (`formal/lean4/`).
- [Ontological Sequence Modeling and GPU Architecture](docs/ontological-gpu-architecture.md) — Format 5 bounded contexts, ontology codecs, GPU adapters, memory paging, and `--disk-swap`.
- [Benchmarks](docs/benchmarks.md) — `Apple M5` and `Raspberry Pi 4` measurements, paging vs. `--disk-swap`, and historical baselines.
- [Formats and Compatibility](docs/formats-and-compatibility.md) — Format 1–5 matrix, frame flags, and decoder safety limits.
- [User Guide](docs/user-guide.md) — CLI usage by dataset type and size.
- [Partitioning](docs/partitioning.md) — `--split` volumes and `--chunk-size` parallel manifests (`.v4zm`).
- [Architecture (`v3.0`–`v3.1`)](docs/architecture.md) — Baseline `GenomeProfiler`, `PredictorV3`, and `RepeatDnaCodec`.

## Citation

If you use `v4zip` in research, please cite: [Publisher record](https://doi.org/10.1007/978-3-319-62689-5)

```bibtex
@book{yamagishi2017mathematical,
  title     = {Mathematical Grammar of Biology},
  author    = {Yamagishi, Michel Eduardo Beleza},
  year      = {2017},
  publisher = {Springer International Publishing},
  series    = {SpringerBriefs in Mathematics},
  doi       = {10.1007/978-3-319-62689-5},
  isbn      = {978-3-319-62689-5}
}
```

## License

MIT
