# Ontology in `v4zip`: Overview, Application, and Benefits

This document explains what an ontology is, how `v4zip 3.2` applies it to FASTA and FASTQ data, and what measurable gains it delivers over earlier versions (`v2.1` to `v3.1`).

---

## 1. What Is an Ontology?

In computer science, an **ontology** is an explicit model of a domain. It defines:

1. **Entities**: What objects exist in the data (for example: codons, exons, point mutations, flowcell coordinates, Phred quality scores).
2. **Relationships**: How those objects influence one another (for example: a DNA homopolymer run lowers the next basecaller quality score).
3. **Invariants**: Rules that always hold true (for example: in FASTQ, every quality line has the exact same length as its sequence line).

General compressors (`gzip`, `zstd`) and earlier `v4zip` releases (`v2.1`–`v3.1`) are mostly **syntactic**. They search for repeated character strings without knowing what the characters mean.

`v4zip 3.2` adds a **domain ontology**. In information theory, better predictions require fewer bits. By modeling biological and instrument relationships directly, `v4zip 3.2` predicts symbols more accurately and produces smaller archives while remaining **100% lossless** (restoring every original byte).

```mermaid
flowchart LR
    subgraph Syntactic["Syntactic View (v2.1 - v3.1)"]
        S1["DNA Stream (exact repeats only)"]
        S2["Quality Stream (isolated ASCII)"]
        S3["Header Stream (flat text)"]
    end

    subgraph Ontological["Ontological View (v3.2 Format 5)"]
        O1["Evolution & Sequence (SNPs, Kimura bias, founder anchors, hairpins)"]
        O2["Instrument Physics (DNA -> Phred crosstalk, active bins, N-phase)"]
        O3["Typed Schemas (Flowcell X/Y coordinates & NCBI key=value tags)"]
        O1 -->|"Decoded bases inform quality"| O2
    end
```

---

## 2. How `v4zip 3.2` Applies Ontology

`v4zip 3.2` applies four domain concepts across FASTA and FASTQ streams:

### 2.1 Evolutionary Mutation Ontology (SNPs and Kimura Bias)

- **Previous behavior (`v3.1`)**: A single mutated letter (SNP) broke an exact sequence match and forced at least `16` literal bases plus a new offset token.
- **Ontological rule (`v3.2`)**: Homologous genes and splice isoforms remain aligned across point mutations. In natural evolution, **transitions** (`A <-> G` within purines, `C <-> T` within pyrimidines) occur far more frequently than **transversions**.
- **Application**: `OntologicalDnaCodec` bridges homologous spans across SNPs under all four Klein ($V_4$) symmetries and encodes mismatches with adaptive transition/transversion probabilities (`~1.45` bits per mutation).

### 2.2 Lineage Ontology (Founder vs. Derived Sequences)

- **Previous behavior (`v3.1`)**: Hash buckets kept only the `4` most recent occurrences of a 16-base word. In multi-strain files, later sequences evicted the first sequence.
- **Ontological rule (`v3.2`)**: Two derived strains diverge from each other roughly twice as much (`~2p`) as each diverges from their shared ancestor (`~p`).
- **Application**: `AnchorBucket8` and `GlobalFounderSet8` permanently pin the earliest founder occurrence alongside `7` recent occurrences, cutting mutation residuals across multi-strain cohorts and large gene families.

### 2.3 RNA Secondary-Structure Ontology (Stem-Loop Hairpins)

- **Previous behavior (`v3.1`)**: Detected only zero-gap mirror or reverse-complement palindromes.
- **Ontological rule (`v3.2`)**: Functional RNA hairpins and bacterial terminators fold an inverted-complement stem around an unpaired `3..16` nucleotide loop.
- **Application**: Format 5 encodes gapped stem-loop hairpins explicitly (`StemLoopHairpin` tokens and predictor expert).

### 2.4 Instrument and Annotation Ontology (FASTQ and Headers)

- **Previous behavior (`v3.1`)**: Compressed DNA, quality scores, headers, and line lengths separately. Ambiguous `N` bases shifted read-position tracking out of phase.
- **Ontological rule (`v3.2`)**:
  - **DNA-to-Phred coupling**: Optical and chemical basecallers lose confidence after homopolymer runs (`AAAA`) and specific dinucleotide transitions, and modern sequencers emit only a fixed subset of Phred bins.
  - **Typed headers**: FASTQ headers store tabular instrument coordinates (`lane`, `tile`, `x`, `y`), where `y` varies within bounded sensor ranges while read IDs increment by `1`. FASTA headers store structured tags (`[gene=...]`, `[locus_tag=...]`).
  - **Structural invariant**: Valid FASTQ quality lines always match the length of their sequence line.
- **Application**: `ActiveQualityCodec` decodes DNA first and conditions Phred probabilities on the DNA bases. `HeaderOntologyCodec` separates coordinate columns and tag keys. `ColumnarStructureCodec` omits duplicate FASTQ quality lengths altogether.

> **Zero-Regret Safety (Minimum Description Length):** Biological files vary widely. `v4zip 3.2` tests ontological encodings against raw/statistical fallbacks via Minimum Description Length (MDL) and emits an ontological token or stream only when it strictly saves bytes.

---

## 3. Benefits Over Earlier `v4zip` Versions

### 3.1 Functional Comparison (`v2.1`–`v3.1` vs. `v3.2`)

| Domain Area | `v2.1` – `v3.0` | `v3.1` | `v3.2` (Ontological) |
|---|---|---|---|
| Sequence homology | Exact $V_4$ matches (`4`-slot MRU) | Exact $V_4$ + `64` palindromic dyads | Approximate $V_4$ across SNPs + Kimura residuals + founder pinning |
| RNA / motif structure | Context Markov tables only | Zero-gap palindromes & CRISPR index | Gapped stem-loop hairpins + `256`-entry MDL-pruned motif dictionary |
| FASTQ quality scores | Isolated quality contexts (`96` ASCII symbols) | Same as `v3.0` | Active Phred bitmap + exact `N`-phase + cross-stream DNA conditioning |
| Record headers | Flat Zstd or generic token delta | Same as `v3.0` | Row-schema dedup, `hi/lo` byte-plane flowcell columns, FASTA `key=value` tags |
| Large-file memory | `v2.1`: `~4.0 GiB`; `v3.0`: whole-file RAM | Whole-file RAM | Paged RAM/VRAM streaming (`16`–`256 MiB` pages) + `--disk-swap` global history |

### 3.2 Measured Size Reductions (`v3.1` to `v3.2`, 100% Lossless)

All measurements below were verified with SHA-256 on restored files (`1 MB = 1,000,000 bytes`). See [Benchmarks](benchmarks.md) for full hardware details.

| Biological Workload | Input (MB) | `v3.1` (MB) | `v3.2` (MB) | Size Change | Primary Ontological Driver |
|---|---:|---:|---:|---:|---|
| *E. coli* 8-strain pan-genome | 38.85 | 2.26 | 1.86 | -17.6% | Approximate $V_4$ SNP spans + founder pinning + Kimura residuals |
| *H. sapiens* + *B. taurus* mRNA | 1,350.00 | 75.88 | 69.21 | -8.8% | Cross-species ortholog & splice-isoform SNP homology + FASTA tag schemas |
| *H. sapiens* RefSeq mRNA (`--disk-swap`) | 600.00 | 35.73 | 32.79 | -8.2% | Persistent `GlobalFounderSet8` isoform homology across `256 MiB` pages |
| ENA `ERR000589_1` Illumina FASTQ | 29.64 | 8.43 | 7.87 | -6.6% | DNA-to-Phred cross-stream quality + `hi/lo` flowcell coordinate ontology |
| *H. sapiens* RefSeq mRNA subset | 25.00 | 3.38 | 3.28 | -2.9% | 40-expert `OntologicalPredictorV5` + FASTA header & wrap-width ontology |

For implementation details of each bounded context and GPU compute adapter, see [Ontological Sequence Modeling and GPU Architecture](ontological-gpu-architecture.md).
