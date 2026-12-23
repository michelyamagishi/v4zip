# Ontological Sequence Modeling and GPU Architecture (`v3.2` / Format 5)

`v4zip 3.2.0` introduces Archive Format 5. Format 5 combines Klein four-group ($V_4$) symmetry with biological ontology, heterogeneous GPU compute, paged memory governance, and disk-backed homology swap.

All Format 5 operations preserve reference-free, byte-exact restoration. The `v3.2.0` decoder also reads Format 1 through Format 4 archives without modification. For a concise introduction to what ontology means, see [Ontology in `v4zip`: Overview, Application, and Benefits](ontology-overview.md). For the machine-checked **SPOCK** protocol models and **Lean 4** bitvector proofs of Format 5 invariants, see [Formal Verification (`SPOCK` and `Lean 4`)](formal-verification.md).

---

## 1. Domain Architecture (Ports and Adapters)

`v3.1` matched only exact repeats (`>= 16` bp) and processed DNA, quality scores, headers, and line lengths as independent streams. `v3.2` separates the compressor into six Domain-Driven Design (DDD) bounded contexts:

```mermaid
flowchart TD
    subgraph IoBC["Streaming I/O and Swap Store (v4zip::io)"]
        MAIN["src/main.cpp (CLI Root)"]
        PIPE["src/io/archive_stream_pipeline.cpp (Paged Pipeline)"]
        CHK["src/io/record_stream_chunker.hpp (Page Chunker)"]
        AFS["src/io/atomic_file_stream.cpp (Reader and Atomic Writer)"]
        SWAP["src/io/disk_sequence_swap_store.cpp (2-Bit Disk Swap and 32 MiB LRU)"]
    end

    subgraph GovBC["Resource Governance (v4zip::governance)"]
        GOV["include/v4zip/governance/resource_governance.hpp (RAM, VRAM and Disk Governors)"]
        OSA["src/governance/os_resource_adapters.cpp (macOS, Linux and Windows Adapters)"]
    end

    subgraph AppLayer["Archive Frame Layer"]
        ARC["src/archive.cpp and src/archive2.cpp (Format 1..5 Codec)"]
        DNA["src/dna.cpp (MDL Strategy Selector)"]
    end

    subgraph OntologyBC["Sequence Ontology (v4zip::ontology)"]
        ODC["src/ontology/ontological_dna_codec.cpp (Intra-Page Homology)"]
        PHS["src/ontology/persistent_homology_session.cpp (Cross-Page GlobalFounderSet8)"]
        SRC["src/ontology/snp_residual_coder.hpp (Kimura Mutation Residuals)"]
        OP5["src/ontology/ontological_predictor_v5.hpp (40-Expert Predictor)"]
    end

    subgraph FastqBC["Instrument and Header Ontology (v4zip::fastq)"]
        AQC["src/fastq/active_quality_codec.hpp (Cross-Stream DNA to Phred)"]
        HOC["src/fastq/header_ontology_codec.hpp (FASTQ and FASTA Header Schemas)"]
        CSC["src/fastq/columnar_structure_codec.hpp (Line-Type Structure Codec)"]
    end

    subgraph ComputeBC["Compute Port and Adapters (v4zip::compute)"]
        PORT["include/v4zip/compute/motif_alignment.hpp (MotifScannerPort)"]
        FAC["src/compute/motif_scanner_factory.cpp (Backend Calibration)"]
        MTL["src/compute/metal_motif_scanner.mm (Apple Metal)"]
        CUDA["src/compute/cuda_motif_scanner.cu (NVIDIA CUDA)"]
        VK["src/compute/vulkan_motif_scanner.cpp (Dynamic Vulkan SPIR-V)"]
        CPU["src/compute/cpu_motif_scanner.cpp (64-Bit CPU Fallback)"]
    end

    MAIN --> PIPE
    PIPE --> CHK
    PIPE --> AFS
    PIPE --> SWAP
    PIPE --> GOV
    OSA -.-> GOV
    PIPE --> ARC
    ARC --> DNA
    ARC --> AQC
    ARC --> HOC
    ARC --> CSC
    DNA --> ODC
    DNA --> PHS
    DNA --> OP5
    PHS --> SWAP
    ODC --> SRC
    PHS --> SRC
    ODC --> PORT
    PHS --> PORT
    FAC --> PORT
    MTL -.-> PORT
    CUDA -.-> PORT
    VK -.-> PORT
    CPU -.-> PORT
```

---

## 2. Biological Sequence Ontology (`v4zip::ontology`)

### 2.1 Approximate $V_4$ Homology and Kimura Mutation Coding

[`OntologicalDnaCodec`](../src/ontology/ontological_dna_codec.cpp) aligns homologous spans across single-nucleotide polymorphisms (SNPs) under all four $V_4$ transformations (identity, reverse, complement, reverse complement).

- [`MdlAdmissionPolicy`](../include/v4zip/ontology/sequence_ontology.hpp) admits a span only when net savings exceed literal coding by at least `18` bits (`aligned_len >= 20`).
- [`TernaryMutationModel`](../src/ontology/snp_residual_coder.hpp) separates transitions (`A<->G`, `C<->T`) from transversions (`~1.45` bits per SNP).
- [`SnpGapStreamCodec`](../src/ontology/snp_residual_coder.hpp) range-codes distances between adjacent SNPs.

### 2.2 Founder-Pinned Indexing and Post-Pass Motif Pruning

- [`AnchorBucket8`](../src/ontology/motif_dictionary.hpp) keeps `8` positions per canonical 16-mer and pins slot `7` to the first occurrence. Later strains align directly to the founder sequence instead of drifting across derived strains.
- [`OpenCountTable16`](../src/ontology/motif_dictionary.hpp) admits up to `256` frequent 16-mers. After homology matching, the encoder demotes motifs used fewer than `3` times back into literal runs.
- `StemLoopHairpin` tokens (`kind = 13`) encode inverted-complement RNA and DNA stems (`>= 10` bp) across `3..16` nt unpaired loops.
- [`OntologicalPredictorV5`](../src/ontology/ontological_predictor_v5.hpp) mixes `40` statistical experts, including [`MatchModelV5`](../src/ontology/homology_experts_v5.hpp) and [`RecordStartPrefixExpert`](../src/ontology/homology_experts_v5.hpp).

---

## 3. Sequencing Instrument and Annotation Ontology (`v4zip::fastq`)

1. **Cross-Stream Quality (`ActiveQualityCodec`)**: [`src/fastq/active_quality_codec.hpp`](../src/fastq/active_quality_codec.hpp) tracks exact read positions across `N` bases, restricts range coding to active Phred symbols via a `16`-byte bitmap, and conditions quality scores on the decoded DNA dinucleotide and homopolymer length.
2. **Header Schemas (`HeaderOntologyCodec`)**: [`src/fastq/header_ontology_codec.hpp`](../src/fastq/header_ontology_codec.hpp) deduplicates FASTQ coordinate templates and selects per-column `hi/lo` byte-plane split, 1st-order delta, or 2nd-order delta via Minimum Description Length (MDL). [`src/fastq/fasta_header_ontology.hpp`](../src/fastq/fasta_header_ontology.hpp) models NCBI/GenBank key-value tags (`[gene=...]`, `[locus_tag=...]`).
3. **Invariant Structure (`ColumnarStructureCodec`)**: [`src/fastq/columnar_structure_codec.hpp`](../src/fastq/columnar_structure_codec.hpp) omits redundant FASTQ quality line lengths and retains the modal FASTA wrap width across records.

---

## 4. Heterogeneous GPU Compute (`v4zip::compute`)

[`PackedDnaSequence`](../include/v4zip/compute/motif_alignment.hpp) packs `32` bases into each `64`-bit integer (`2` bits per base) and counts mismatches across `32` bases in parallel with bitwise `XOR` and hardware population count.

[`MotifScannerFactory`](../src/compute/motif_scanner_factory.cpp) selects an implementation of [`MotifScannerPort`](../include/v4zip/compute/motif_alignment.hpp) at runtime:

- **`MetalMotifScannerAdapter`** ([`src/compute/metal_motif_scanner.mm`](../src/compute/metal_motif_scanner.mm)): Uses zero-copy `MTLResourceStorageModeShared` buffers on Apple Unified Memory and sub-batches discrete VRAM on PCIe/eGPU Macs.
- **`CudaMotifScannerAdapter`** ([`src/compute/cuda_motif_scanner.cu`](../src/compute/cuda_motif_scanner.cu)): Runs `__popcll` kernels on NVIDIA GPUs and bounds sub-batches with `cudaMemGetInfo`.
- **`VulkanMotifScannerAdapter`** ([`src/compute/vulkan_motif_scanner.cpp`](../src/compute/vulkan_motif_scanner.cpp)): Dynamically loads `libvulkan` (`vulkan-1.dll` on Windows) without build-time SDK dependencies and executes an embedded `64`-thread `32`-bit SPIR-V kernel. At startup, `MotifScannerFactory` benchmarks the Vulkan device against the host CPU on `2,048` synthetic candidates and falls back to CPU automatically when an embedded mobile GPU is slower than `64`-bit CPU SIMD.
- **`CpuMotifScannerAdapter`** ([`src/compute/cpu_motif_scanner.cpp`](../src/compute/cpu_motif_scanner.cpp)): Executes portable `64`-bit bit-parallel integer operations on any CPU.

All four backends use identical integer MDL rules and emit bit-identical compressed output. Decompression runs strictly on the CPU and requires no GPU.

---

## 5. Paged Memory Governance, `--disk-swap`, and Disk Protection

### 5.1 Tiered Paged Streaming (`HeterogeneousMemoryGovernor`)

[`ArchiveStreamPipeline`](../src/io/archive_stream_pipeline.cpp) never loads whole multi-gigabyte or terabyte files into RAM. [`HeterogeneousMemoryGovernor`](../include/v4zip/governance/resource_governance.hpp) queries available host RAM and discrete GPU VRAM, then streams record-aligned pages:

| Host Physical RAM | Default Page Cap | Override Flags |
|---|---:|---|
| `<= 4 GiB` | `16 MiB` | `--page-size SIZE`, `--memory-limit SIZE` |
| `> 4 GiB` to `12 GiB` | `64 MiB` | `--page-size SIZE`, `--memory-limit SIZE` |
| `> 12 GiB` | `256 MiB` | `--page-size SIZE`, `--memory-limit SIZE` |

Each page flushes immediately to disk as a self-delimiting Format 5 frame. Single FASTA sequences larger than one page split on line boundaries with `flags` bit `0` (`0x01`).

### 5.2 Disk-Backed 2-Bit Homology Swap (`--disk-swap`)

Standard paging resets homology history at each page boundary. Passing `--disk-swap` preserves cross-page homology across the entire file without increasing page RAM:

1. [`DiskBacked2BitSequenceAdapter`](../src/io/disk_sequence_swap_store.cpp) appends each completed page to an unlinked temporary swap file at `2` bits per base (`25%` of raw DNA size). It serves random cross-page reads through `pread` and a fixed `32 MiB` 4-way LRU cache in RAM (avoiding `mmap` page-cache growth).
2. [`PersistentHomologyContext`](../src/ontology/persistent_homology_session.cpp) maintains [`GlobalFounderSet8`](../src/ontology/global_sequence_view.hpp), a fixed `128 MiB` 8-way set-associative index (`2,097,152` sets x `8` bijective `64`-bit slots = `16,777,216` exact 16-mer anchors with founder pinning in slot `7`).
3. Format 5 records `flags` bit `1` (`0x02`) in the frame header. During `decompress`, `v4zip` opens its own bounded 2-bit swap file automatically with no extra CLI flag.

### 5.3 Interactive Disk-Space Governance (`DiskSpaceGovernor`)

[`DiskSpaceGovernor`](../include/v4zip/governance/resource_governance.hpp) checks free volume space (`statvfs` on POSIX, `GetDiskFreeSpaceEx` on Windows) before every output or swap write, and catches `ENOSPC` mid-write. When free space drops below the projected remaining bytes plus safety headroom (`--disk-headroom SIZE`), `v4zip` prompts on `/dev/tty` to **`[P]ause`** (clean disk and re-check), **`[C]ontinue`**, or **`[A]bort`** (exit code `2` with automatic temporary-file deletion; use `--non-interactive` in batch jobs).
