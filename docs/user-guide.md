# v4zip User Guide

Select the `v4zip 3.2` command and flags below based on dataset type, file size, and available RAM.

---

## 1. Command Selection Matrix

| Dataset Type | Typical Size | Recommended Command | Purpose |
|---|---|---|---|
| Viral, bacterial, or fungal genome | `< 50 MB` | `v4zip compress in.fna out.v4z` | Selects `coding_small` or `coding_large` (`OntologicalPredictorV5` + `OntologicalDnaCodec`). |
| Multi-strain pan-genome or transcriptome | `50 MB – 1 TB+` | `v4zip compress in.fna out.v4z --disk-swap` | Bounds RAM with automatic paging and preserves cross-page homology on disk. |
| Short-read FASTQ (`< 256 MB`) | `1 MB – 256 MB` | `v4zip fastq compress in.fastq out.v4zq` | Applies cross-stream DNA-to-Phred `ActiveQualityCodec` and `HeaderOntologyCodec`. |
| Large FASTQ cohort (parallel encoding) | `> 256 MB` | `v4zip fastq compress in.fastq out.v4zm --chunk-size 64M` | Encodes independent 4-line-aligned `.partXXXX.v4z` files in parallel. |
| Constrained RAM (`<= 8 GiB` SBC / VM) | Any | `v4zip compress in.fna out.v4z --page-size 16M --disk-swap` | Caps page working memory while keeping global cross-page compression ratio. |
| Fixed-size transfer volumes (email / S3) | Any | `v4zip compress in.fna out.v4z --disk-swap --split 20M` | Emits exact `20 MiB` `.001`, `.002` volumes without losing cross-record compression. |
| Fast low-RAM streaming and random block reads | Any | `v4zip compress in.fna out.v4z --profile stream-optimized` | Trades archival ratio for `> 300 MB/s` decode throughput and `<= 20 MB` decode Peak RSS. |

---

## 2. Common Workflows

### 2.1 Multi-Gigabyte or Terabyte FASTA (`--disk-swap` + `--max-output`)

`v4zip` streams pages automatically (`256 MiB` on `> 12 GiB` RAM; `64 MiB` on `4..12 GiB` RAM; `16 MiB` on `<= 4 GiB` RAM). Add `--disk-swap` to retain homology history across pages, and pass `--max-output` when restoring files larger than `1 GiB`:

```sh
./build/v4zip compress cohort.fna cohort.v4z --disk-swap --verbose
./build/v4zip decompress cohort.v4z restored.fna --max-output 2T --verbose
cmp cohort.fna restored.fna
```

`v4zip decompress` detects `--disk-swap` archives automatically from Format 5 `flags` bit `1`.

### 2.2 Strict RAM Ceiling (`--memory-limit` and `--page-size`)

To enforce an explicit host RAM ceiling or smaller page window:

```sh
./build/v4zip compress pangenome.fna pangenome.v4z --memory-limit 1G --page-size 16M --disk-swap
./build/v4zip decompress pangenome.v4z restored.fna --memory-limit 1G
```

### 2.3 Multi-Volume Transfer (`--split` vs. `--chunk-size`)

- **`--split SIZE`**: Slices one compressed stream into exact-size `.001`, `.002`, ... files. Use `--split` when cross-record homology matters (pan-genomes, splice isoforms, single chromosomes). Restore from `.001`:
  ```sh
  ./build/v4zip compress pangenome.fna pan.v4z --disk-swap --split 20M
  ./build/v4zip decompress pan.v4z.001 restored_pan.fna
  ```
- **`--chunk-size SIZE`**: Splits the uncompressed input at record boundaries and writes a `.v4zm` manifest plus independent `.partXXXX.v4z` files. Use `--chunk-size` for parallel multi-core FASTQ encoding and per-part network retries:
  ```sh
  ./build/v4zip fastq compress reads.fastq reads.v4zm --chunk-size 64M
  ./build/v4zip fastq decompress reads.v4zm restored.fastq --max-output 500G
  ```

### 2.4 Disk-Space Governance (`--disk-headroom` and `--non-interactive`)

`v4zip` checks free disk space before every write and on `ENOSPC`. Interactive terminals prompt to `[P]ause`, `[C]ontinue`, or `[A]bort`. For unattended CI or batch jobs, disable prompts so low-disk events fail immediately with exit code `2` and clean up temporary files:

```sh
./build/v4zip compress reads.fna reads.v4z --disk-headroom 1G --non-interactive
```

### 2.5 Compression Profiles (`--profile`)

Omitting `--profile` selects `max-compression` and produces byte-identical output to `--profile max-compression`. Select `stream-optimized` only when fast decode speed and low reader RAM outweigh maximum disk compression:

```sh
./build/v4zip compress genome.fna genome_max.v4z --profile max-compression
./build/v4zip compress genome.fna genome_fast.v4z --profile stream-optimized
./build/v4zip decompress genome_fast.v4z restored.fna
```

---

## 3. Integrity and Safety Rules

1. **No Overwrite**: `v4zip` never overwrites an existing output file, `.001` volume, `.partXXXX.v4z`, or `.v4zm` manifest.
2. **End-to-End Checksums**: Every Format 5 frame verifies header and per-stream CRC32 checksums before writing restored bytes.
3. **Atomic Publish**: Output files publish atomically only after all frames finish without error.
