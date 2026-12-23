# Archive Formats and Compatibility

`v4zip` restores FASTA and FASTQ inputs byte for byte across format versions 1 through 5. Every frame stores header and stream CRC32 checksums.

## Format Matrix

| Format | Emitted By | Read By `v3.2` | Capabilities |
|---:|---|:---:|---|
| 1 | Rewrite `v1.x` | Yes | `Predictor` (`v1`). |
| 2 | `v4zip 2.1.0` | Yes | `PredictorV2`. |
| 3 | `v4zip 3.0.0` | Yes | `PredictorV3Legacy` (34 experts) and `RepeatDnaCodec` (`v3` header). |
| 4 | `v4zip 3.1.0` | Yes | `PredictorV3` (37 experts) and `RepeatDnaCodec` (4-way CRISPR/palindrome index). |
| 5 | `v4zip 3.2.0` | Yes | `OntologicalDnaCodec` (`tag 5`), `StreamOptimizedDnaCodec` (`tag 6`, `128 KiB` seekable sub-blocks), `OntologicalPredictorV5` (40 experts), `ActiveQualityCodec`, `HeaderOntologyCodec`, `ColumnarStructureCodec`, paged multi-frame streaming (`flags` bit 0), `--disk-swap` / `1-hop` founder history (`flags` bit 1), and user-selectable compression profiles (`flags` bit 2). |

> Archives from the original `v4zip 1.x` tool use a legacy header and require that original executable.

## Format 5 Frame Flags

Format 5 uses the 32-bit `flags` field at byte offset `44` of each `304`-byte frame header:

- `0x01` (`fasta_continuation`): Marks a frame that continues a FASTA sequence across a page boundary without a leading `>` header.
- `0x02` (`disk_swap_history`): Marks a frame whose homology distances reference earlier frames through a `HistoricalSequenceStorePort` (`DiskBacked2BitSequenceAdapter` or reusable `DecodedFounderStore`). `v4zip decompress` detects this flag automatically.
- `0x04` (`stream_optimized`): Marks a frame encoded with `CompressionProfile::StreamOptimized` (`--profile stream-optimized`). Bit `0x04` equals `0` for `CompressionProfile::MaxCompression` (default), keeping default Format 5 headers and payloads bit-identical. `v4zip decompress` and `inspect_archive_frame_header` dispatch on bit `0x04` automatically without user flags.

## Backward Compatibility

Arithmetic range coding requires identical probability distributions on encode and decode. `v3.2` writes Format 5 in [`src/archive2.cpp`](../src/archive2.cpp) and keeps previous decoders unchanged:

- Format 3 uses [`src/detail/predictor_v3_legacy.hpp`](../src/detail/predictor_v3_legacy.hpp).
- Format 4 uses [`src/detail/predictor_v3.hpp`](../src/detail/predictor_v3.hpp), [`src/detail/repeat_codec.hpp`](../src/detail/repeat_codec.hpp), and [`src/detail/quality_coder.hpp`](../src/detail/quality_coder.hpp).

See [Ontological Sequence Modeling and GPU Architecture](ontological-gpu-architecture.md) for Format 5 design details.

## Decoder Safety Controls

`v4zip` enforces five limits before allocating or publishing output data:

1. **Output Limit (`--max-output`)**: Decompression rejects archives that exceed `--max-output` (default `1 GiB`; supports `K`, `M`, `G`, `T` suffixes).
2. **Dictionary Limit**: Format 4 caps motif dictionaries at `64` entries. Format 5 caps motif dictionaries at `256` entries (`32`-bit 16-mers).
3. **Stream Expansion Limit**: Token, SNP gap, header, and structure decoders validate decoded sizes against declared frame totals before allocation.
4. **Atomic Output and Low-Disk Rollback**: [`AtomicFileWriter`](../src/io/atomic_file_stream.cpp) writes to an exclusive temporary file, checks free space via [`DiskSpaceGovernor`](../include/v4zip/governance/resource_governance.hpp), and publishes without overwrite. Aborted runs delete all temporary files.
5. **Manifest Path Validation**: `.v4zm` manifests reject path separators and `..` segments, and verify per-part and total CRC32 checksums.
