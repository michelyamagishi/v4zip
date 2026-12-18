# v4zip Benchmarks

Every test below restores the original file byte for byte (verified with SHA-256). One compiled `v4zip 3.2.0` binary executed all runs on each host without per-dataset recompilation.

## Test Hosts

| Host | CPU / GPU | Memory | Compiler | Default Page Cap |
|---|---|---|---|---:|
| Apple M5 | 10-core Apple Silicon + Metal GPU | `32 GiB` Unified | AppleClang 21 (`-O3`) | `256 MiB` |
| Raspberry Pi 4 | 4-core ARM Cortex-A72 + VideoCore VI (`V3D 4.2` Vulkan 1.3) | `8 GiB` LPDDR4 | GCC 14.2 (`-O3`) | `64 MiB` |

---

## 1. Compression by Dataset Type (`Apple M5`)

Sizes are in megabytes (`1 MB = 1,000,000 bytes`). Negative percentages mean smaller archives than `v4zip 3.1.0`.

| Dataset | Input (MB) | `gzip -9` (MB) | `zstd -19` (MB) | `v3.1` (MB) | `v3.2` (MB) | Change vs. `v3.1` (%) | `v3.2` Encode (s) | `v3.2` Decode (s) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| *H. sapiens* + *B. taurus* mRNA | 1,350.00 | 230.51 | 146.56 | 75.88 | 69.21 | -8.8% | 557.3 | 441.5 |
| *H. sapiens* RefSeq mRNA (`--disk-swap`) | 600.00 | 123.48 | 68.50 | 35.73 | 32.79 | -8.2% | 199.6 | 138.8 |
| *E. coli* 8-strain pan-genome | 38.85 | 11.45 | 3.87 | 2.26 | 1.86 | -17.6% | 10.8 | 7.6 |
| ENA `ERR000589_1` FASTQ (`200k` reads) | 29.64 | 12.18 | 10.92 | 8.43 | 7.87 | -6.6% | 17.9 | 23.6 |
| *H. sapiens* RefSeq mRNA subset | 25.00 | 5.42 | 4.26 | 3.38 | 3.28 | -2.9% | 17.6 | 14.1 |
| *S. cerevisiae* S288C genome | 12.31 | 3.84 | 3.38 | 2.92 | 2.91 | -0.4% | 25.0 | 23.6 |

---

## 2. Effect of Memory Paging and `--disk-swap`

Standard paging bounds RAM by resetting homology history at each page boundary. Passing `--disk-swap` writes packed `2`-bit DNA history to temporary disk swap and keeps a fixed `128 MiB` founder-pinned index (`GlobalFounderSet8`) across pages.

### 2.1 `600.00 MB` *H. sapiens* RefSeq mRNA (`Apple M5`)

| Mode | Pages | Archive (MB) | Change vs. `v3.1` (%) | Encode (s) | Decode (s) | Peak Encode RAM (MiB) | Peak Decode RAM (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `v3.1` whole-file RAM | 1 | 35.73 | 0.0% | 187.6 | 175.1 | 3,387 | 2,010 |
| `v3.2` single page (`--page-size 1536M`) | 1 | 33.83 | -5.3% | 244.3 | 195.4 | 3,893 | 2,027 |
| `v3.2` auto `256 MiB` pages | 3 | 39.17 | +9.6% | 250.8 | 192.8 | 2,616 | 1,521 |
| `v3.2` auto `256 MiB` pages + `--disk-swap` | 3 | 32.79 | -8.2% | 199.6 | 138.8 | 2,688 | 1,545 |

On `600 MB` human mRNA, `--disk-swap` uses `1,205 MiB` less encode RAM than single-page mode, finishes `44.6 s` faster, and produces a `1.04 MB` smaller archive.

### 2.2 `155.41 MB` *E. coli* 32-Strain Pan-Genome (`Raspberry Pi 4`, `8 GiB` RAM)

| Mode | Pages | Archive (MB) | Change vs. `v3.1` (%) | Encode (s) | Decode (s) | Peak Encode RAM (MiB) | Peak Decode RAM (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `v3.1` whole-file RAM | 1 | 2.26 | 0.0% | 107.4 | 95.2 | 900 | 550 |
| `v3.2` auto `64 MiB` pages | 3 | 5.58 | +146.9% | 666.7 | 246.6 | 714 | 595 |
| `v3.2` auto `64 MiB` pages + `--disk-swap` | 3 | 1.88 | -16.9% | 216.8 | 95.5 | 836 | 596 |
| `v3.2` `16 MiB` pages + `--disk-swap` | 11 | 1.90 | -16.1% | 189.9 | 100.9 | 731 | 570 |

On the `8 GiB` Raspberry Pi 4, `--disk-swap` eliminates the `3.32 MB` paging penalty, beats `v3.1` whole-file compression by `-16.9%`, speeds up paged encoding by `3.1x` to `3.5x`, and keeps Peak RAM below `837 MiB`.

---

## 3. Cross-Device Determinism (`Apple M5` vs. `Raspberry Pi 4`)

For identical page boundaries, `Apple M5` and `Raspberry Pi 4` produce byte-identical archives (`0` bytes difference). On hosts with `<= 8 GiB` RAM, `v4zip` automatically serializes dual-trial codecs to reduce Peak RAM.

| Dataset | Input (B) | `Apple M5` Archive (B) | `Raspberry Pi 4` Archive (B) | Byte Difference | `M5` Encode RAM (MiB) | `RPi 4` Encode RAM (MiB) | `M5` / `RPi 4` Encode (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `err000589_200k.fastq` | 29,637,574 | 7,873,832 | 7,873,832 | 0 | 1,355 | 878 | 17.9 / 321.8 |
| `human_refseq_mrna_25mb.fna` | 24,996,754 | 3,281,698 | 3,281,698 | 0 | 784 | 661 | 17.6 / 179.5 |
| `e_coli_k12.fna` | 4,708,035 | 1,092,739 | 1,092,739 | 0 | 1,370 | 745 | 8.5 / 132.9 |
| `mg_5x_snp1.fna` | 2,942,075 | 167,127 | 167,127 | 0 | 623 | 518 | 1.2 / 17.9 |
| `mrna_transcripts.fna` | 1,587,941 | 333,171 | 333,171 | 0 | 1,337 | 735 | 2.4 / 38.5 |
| `err000589_10k.fastq` | 1,457,148 | 381,471 | 381,471 | 0 | 837 | 735 | 0.8 / 13.6 |
| `m_genitalium.fna` | 588,426 | 129,859 | 129,859 | 0 | 1,329 | 733 | 1.0 / 17.2 |
| `crispr_dyad_120k.fna` | 121,768 | 23,427 | 23,427 | 0 | 1,325 | 731 | 0.3 / 4.5 |

---

## 4. GPU vs. CPU Motif Kernel Calibration

`MotifScannerFactory` evaluates integer $V_4$ SNP candidates on GPU when the GPU beats `64`-bit CPU bit-parallel SIMD. All four compute adapters (`Metal`, `CUDA`, `Vulkan`, `CPU`) return identical span scores (`BIT_EXACT`).

| Host | Candidate Batch | GPU Time (ms) | CPU Time (ms) | Speedup | Default Runtime Selection | Output Parity |
|---|---:|---:|---:|---:|---|---|
| Apple M5 (`Metal` Unified Memory) | 32,768 | 2.68 | 17.52 | `6.53x` | Metal GPU | Bit-exact (`0` B diff) |
| Raspberry Pi 4 (`V3D 4.2` Vulkan 1.3) | 16,384 | 64.99 | 36.73 | `0.57x` | 64-bit CPU (auto-gated) | Bit-exact (`0` B diff) |

---

## 5. Compression Profiles and `1-Hop` Founder Cache (`Apple M5`)

`MaxCompression` (default) optimizes archival compression ratio. `StreamOptimized` (`--profile stream-optimized`) packs DNA in independent `128 KiB` (`131,072`-base) seekable sub-blocks without `PredictorV3` on the decode path. Omitting `--profile` emits byte-identical output (`0` B difference) to `--profile max-compression`.

### 5.1 Full `16.00 MB` Stream Comparison

| InputType | Profile | Archive (MB) | Ratio | EncodeSpeed (MB/s) | DecodeSpeed (MB/s) | CliDecodePeakRss (MB) |
|---|---|---:|---:|---:|---:|---:|
| FASTA (`16.00 MB`) | `max-compression` (default) | 0.46 | `34.69x` | 5.1 | 43.4 | 572.10 |
| FASTA (`16.00 MB`) | `stream-optimized` | 3.64 | `4.40x` | 71.1 | 342.6 | 17.40 |
| FASTQ (`16.00 MB`) | `max-compression` (default) | 2.13 | `7.50x` | 3.6 | 7.8 | 584.32 |
| FASTQ (`16.00 MB`) | `stream-optimized` | 3.61 | `4.44x` | 75.5 | 302.4 | 18.78 |

### 5.2 `1 MiB` Random Block-Read Latency with Reusable `DecodedFounderStore`

`DecodedFounderStore` caches a decoded founder frame in `2`-bit packed words (`0.25` B/base; `258.8 KB` for `1 MiB` FASTA) for lock-free reuse across `1-hop` delta frames.

| Profile | FounderSize (KB) | DeltaSize (KB) | FounderRead (ms) | Cold1HopRead (ms) | WarmCached1HopRead (ms) | WarmDecodeSpeed (MB/s) |
|---|---:|---:|---:|---:|---:|---:|
| `max-compression` | 86.27 | 37.44 | 252.68 | 274.64 | 25.19 | 41.6 |
| `stream-optimized` | 237.62 | 154.35 | 3.12 | 4.28 | 3.45 | 304.1 |

---

## 6. Historical Baselines (`v2.1` to `v3.1`)

Measurements below were recorded on an Intel Core i7-10700 (Linux x86-64, GCC 15.2.0, `libzstd 1.5.7`) during earlier releases. FASTA values are bits per ACGT base.

| Genome (FASTA, bits/base) | `v4zip 2.1` | `GeCo3 -l 9` (DNA only) | `gzip -9` | `xz -9` |
|---|---:|---:|---:|---:|
| *M. genitalium* | 1.8046 | 1.7942 | 2.2858 | 2.1136 |
| *E. coli* K-12 | 1.8928 | 1.8831 | 2.3769 | 2.1745 |
| *S. cerevisiae* | 1.9411 | 1.8166 | 2.5278 | 2.2000 |
| *H. sapiens* chr22 | 1.6669 | 1.6008 | 2.2792 | 1.9666 |
| *C. elegans* | 1.8960 | 1.7017 | 2.5284 | 2.1404 |
| *H. sapiens* chr1 | 1.6244 | 1.5684 | 2.2695 | 1.9018 |

| Illumina MT147 FASTQ (`231.5 MiB`) | Archive (MiB) | Compression Ratio |
|---|---:|---:|
| `v4zip 2.1` | 17.50 | `13.23x` |
| `xz -9` | 26.16 | `8.85x` |
| `zstd -19` | 30.70 | `7.54x` |
| `bzip2 -9` | 33.57 | `6.90x` |
| `gzip -9` | 39.89 | `5.80x` |
