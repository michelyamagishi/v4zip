# Release Notes — `v4zip 3.2.0` (Archive Format 5)

`v4zip 3.2.0` introduces **Archive Format 5**. Format 5 combines Klein four-group ($V_4$) DNA symmetry with biological and instrument ontology, heterogeneous GPU acceleration, bounded-memory streaming (`1 TB+`), disk-backed homology swap (`--disk-swap`), interactive low-disk protection, and machine-checked formal proofs (`SPOCK` and `Lean 4`).

`v4zip 3.2.0` restores all inputs byte for byte (`SHA-256` verified) and reads legacy Format 1 through Format 4 archives (`v2.1` to `v3.1`) without modification.

---

## Highlights

1. **Biological and Instrument Ontology**:
   - **Approximate $V_4$ Homology (`OntologicalDnaCodec`)**: Extends homologous matches across SNPs under all four $V_4$ orientations, codes mutations with Kimura transition/transversion probabilities, pins founder sequences (`AnchorBucket8`), prunes a `256`-entry 16-mer motif dictionary via post-pass Minimum Description Length (MDL), and encodes gapped RNA/DNA stem-loop hairpins.
   - **40-Expert Statistical Mixing (`OntologicalPredictorV5`)**: Adds dual consensus/lead homology (`MatchModelV5`), `StemLoopHairpinExpert`, `RecordStartPrefixExpert`, and FASTA transcript boundary resets.
   - **Cross-Stream FASTQ and Header Codecs**: Conditions Phred quality scores on decoded DNA bases (`ActiveQualityCodec`), deduplicates FASTQ flowcell coordinates (`hi/lo` byte-plane MDL) and FASTA key-value tags (`HeaderOntologyCodec`), and omits redundant FASTQ quality line lengths (`ColumnarStructureCodec`).
   - Guide: [Ontology Overview](ontology-overview.md) and [Ontological and GPU Architecture](ontological-gpu-architecture.md).

2. **Heterogeneous GPU Acceleration (`macOS`, `Linux`, `Windows`)**:
   - **Apple Metal**: Zero-copy `MTLResourceStorageModeShared` Unified Memory kernel on Apple Silicon (`6.53x` faster candidate scoring than CPU on Apple M5) plus discrete VRAM sub-batching.
   - **Vulkan Compute**: Zero-SDK-dependency runtime `dlopen`/`LoadLibrary` adapter with an embedded `64`-thread `32`-bit SPIR-V kernel and automatic startup throughput calibration against `64`-bit CPU SIMD.
   - **NVIDIA CUDA**: Optional native `__popcll` backend (`-DV4ZIP_ENABLE_CUDA=ON`) with `cudaMemGetInfo` PCIe VRAM sub-batching.
   - **Bit-Exact Parity**: `Metal`, `CUDA`, `Vulkan`, and `CPU` emit byte-identical archives. Decompression runs strictly on CPU and requires no GPU.

3. **Bounded-Memory Paging (`1 TB+`), `--disk-swap`, and Low-Disk Protection**:
   - **Tiered Paging (`HeterogeneousMemoryGovernor`)**: Streams automatic pages (`16 MiB` on `<= 4 GiB` RAM, `64 MiB` on `4..12 GiB` RAM, `256 MiB` on `> 12 GiB` RAM; override with `--page-size` and `--memory-limit`), including mid-chromosome FASTA continuation frames (`flags` bit `0`).
   - **Persistent Cross-Page Homology (`--disk-swap`)**: Spills completed pages to a `2`-bit temporary disk file (`pread` + fixed `32 MiB` 4-way LRU cache) and maintains [`GlobalFounderSet8`](../src/ontology/global_sequence_view.hpp) (`128 MiB` fixed RAM, `16,777,216` exact bijective 16-mer anchors). Decompression detects `flags` bit `1` automatically.
   - **Interactive Disk-Space Governor (`DiskSpaceGovernor`)**: Checks free volume space before every write and on `ENOSPC`, prompting on `/dev/tty` to `[P]ause`, `[C]ontinue`, or `[A]bort` with automatic temporary-file rollback (`--disk-headroom`, `--non-interactive`).

4. **User-Selectable Compression Profiles and Reusable `1-Hop` Founder Cache**:
   - **Profiles (`--profile <max-compression|stream-optimized>`)**: Defaults to `max-compression` (`CompressionProfile::MaxCompression`) with zero ratio loss and byte-identical Format 5 output. Passing `--profile stream-optimized` (`CompressionProfile::StreamOptimized`, `flags` bit `2`, DNA strategy tag `6`) encodes independent `128 KiB` seekable 2-bit/$V_4$ sub-blocks for `> 300 MB/s` decode throughput within `<= 20 MB` Peak RSS.
   - **Reusable C++ `1-Hop` APIs & Static Library ([`archive.hpp`](../include/v4zip/archive.hpp), `v4zip::core`)**: Exposes `FounderEncodingSession`, `DecodedFounderStore` (`0.25` B/base), `build_decoded_founder_store`, and `decompress_archive_frame_with_founder` for lock-free concurrent `1-hop` delta frame reads (`10.9x` faster warm `1 MiB` delta reads in `MaxCompression`), plus an installable `libv4zip_core.a` CMake target (`v4zip::core`). Guide: [Embedding `v4zip` as a Library](library-integration.md).

5. **Formal Verification (`SPOCK` and `Lean 4`)**:
   - **SPOCK `0.18.0` ([`spec/`](../spec/))**: `10/10` protocol models and `169/169` unbounded Z3 SMT inductive obligations proved (`0` warnings), covering $V_4$/Kimura algebra, `--disk-swap` LRU cache coherence, `DiskSpaceGovernor` rollback, Format 5 profile flags, and immutable `DecodedFounderStore` reuse.
   - **Lean `4.37.0` ([`formal/lean4/`](../formal/lean4/))**: `31` kernel-verified `BitVec` theorems (`0` `sorry`) proving $V_4$ 16-mer orbit invariance, Kimura ternary bijection, zero false positives in `GlobalFounderSet8`, `64`-bit SWAR `reverse_32_dibits`, Format 5 flag orthogonality, and `DecodedFounderStore` 64-bit lane non-interference.
   - Guide: [Formal Verification](formal-verification.md).

---

## Compression Summary (`SHA-256` Verified)

Sizes use decimal megabytes (`1 MB = 1,000,000 bytes`). Full results across `Apple M5` (`32 GiB`) and `Raspberry Pi 4` (`8 GiB`) appear in [Benchmarks](benchmarks.md).

| Dataset (NCBI RefSeq / ENA) | Input (MB) | `zstd -19` (MB) | `v3.1` (MB) | `v3.2` (MB) | Change vs. `v3.1` (%) |
|---|---:|---:|---:|---:|---:|
| *H. sapiens* + *B. taurus* mRNA | 1,350.00 | 146.56 | 75.88 | 69.21 | -8.8% |
| *H. sapiens* RefSeq mRNA (`--disk-swap`) | 600.00 | 68.50 | 35.73 | 32.79 | -8.2% |
| *E. coli* 8-strain pan-genome | 38.85 | 3.87 | 2.26 | 1.86 | -17.6% |
| ENA `ERR000589_1` FASTQ (`200k` reads) | 29.64 | 10.92 | 8.43 | 7.87 | -6.6% |
| *H. sapiens* RefSeq mRNA subset | 25.00 | 4.26 | 3.38 | 3.28 | -2.9% |
| *S. cerevisiae* S288C genome | 12.31 | 3.38 | 2.92 | 2.91 | -0.4% |

---

## New CLI Options

| Flag | Default | Description |
|---|---|---|
| `--profile NAME` | `max-compression` | Selects `max-compression` (maximum ratio) or `stream-optimized` (`> 300 MB/s`, `<= 20 MB` RSS decode; auto-detected on `decompress`). |
| `--disk-swap` | Off | Retains cross-page `2`-bit DNA homology on disk across paged streams (`compress`; auto-detected on `decompress`). |
| `--page-size SIZE` | Auto (`16M` / `64M` / `256M`) | Sets maximum uncompressed streaming page size (`>= 1M`). |
| `--memory-limit SIZE` | Auto (`RAM` + `VRAM`) | Caps host RAM budget (`>= 656M`). |
| `--disk-headroom SIZE` | Auto (`64M..512M`) | Sets free disk safety margin before triggering low-disk protection. |
| `--non-interactive` | Off | Disables `/dev/tty` low-disk prompts and aborts cleanly (exit code `2`) on hard shortfall. |
| `--max-output SIZE` | `1G` | Accepts `K`, `M`, `G`, `T` suffixes for multi-gigabyte or terabyte decompression. |

---

## Compatibility Notes

- Archives written by `v4zip 3.2.0` use **Format 5** and require `v4zip 3.2.0` or later to decompress.
- `v4zip 3.2.0` decompresses Format 1, Format 2 (`v2.1`), Format 3 (`v3.0`), Format 4 (`v3.1`), and Format 5 archives bit for bit.
