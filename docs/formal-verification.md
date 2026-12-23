# Formal Specification and Machine-Checked Proofs (`SPOCK` and `Lean 4`)

`v4zip 3.2` pairs empirical `SHA-256` benchmarks with two complementary formal verification suites:

1. **SPOCK (`spec/*.spock`)**: Model-checks stateful streaming protocols and proves unbounded safety invariants by Z3 SMT induction.
2. **Lean 4 (`formal/lean4/V4ZipProofs.lean`)**: Proves bit-exact algebra, Kimura mutation bijections, and `64`-bit word permutations in the Lean 4 kernel (`bv_decide`).

---

## 1. Why Use Formal Verification in a Lossless Compressor?

Empirical tests validate finite sample files. Formal proofs cover **every possible bit pattern and execution interleaving**:

- **Zero Hash-Collision False Positives**: Proves that splitting a `32`-bit canonical 16-mer into a `21`-bit set index and an `11`-bit tag in `GlobalFounderSet8` never aliases two distinct DNA 16-mers across all $4^{16} = 4,294,967,296$ inputs.
- **Cache Coherence on Disk Swap**: Proves that `DiskBacked2BitSequenceAdapter` never serves stale `2`-bit DNA bytes when `pwrite` updates a cached block.
- **No Partial or Overwritten Files on Low Disk**: Proves across unbounded frame counts that `DiskSpaceGovernor` and `AtomicFileWriter` never overwrite an existing file and leave zero temporary files on `[A]bort` or `ENOSPC`.

---

## 2. SPOCK Protocol Specifications (`spec/`)

Run all `10` finite checks, negative fault-injection models, and unbounded inductive SMT proofs with `spock 0.18.0`:

```sh
spock check spec
spock lint spec
```

| Specification File | Models | Verification Method | Production C++ Target | Proven Invariants |
|---|---|---|---|---|
| [`spec/v4_ontology_algebra.spock`](../spec/v4_ontology_algebra.spock) | `check_v4_kimura_and_minimizer`, `prove_unbounded_minimizer_cover` | Exhaustive BFS (`9,984` states) + SMT induction (`22/22` obligations) | [`sequence_ontology.hpp`](../include/v4zip/ontology/sequence_ontology.hpp), [`persistent_homology_session.cpp`](../src/ontology/persistent_homology_session.cpp) | $V_4$ orbit invariance, Kimura ternary bijection, and `(4, 1)` stride-4 seed coverage under forward and reverse-complement orientations across all `Nat`. |
| [`spec/paged_disk_swap_protocol.spock`](../spec/paged_disk_swap_protocol.spock) | `verify_paged_disk_swap`, `bug_missing_cache_invalidation` | Exhaustive BFS (`1,037,536` states, `7.03M` transitions) + fault injection | [`disk_sequence_swap_store.cpp`](../src/io/disk_sequence_swap_store.cpp), [`archive_stream_pipeline.cpp`](../src/io/archive_stream_pipeline.cpp) | 4-way LRU block cache coherence with `pwrite` invalidation, Format 5 `flags` bit `1` auto-detection, and lossless multi-page reconstruction. |
| [`spec/disk_space_governor.spock`](../spec/disk_space_governor.spock) | `verify_disk_governor_finite`, `bug_allow_hard_continue`, `prove_disk_governor_unbounded` | Exhaustive BFS (`258` states) + fault injection + SMT induction (`135/135` obligations) | [`resource_governance.hpp`](../include/v4zip/governance/resource_governance.hpp), [`atomic_file_stream.cpp`](../src/io/atomic_file_stream.cpp) | Never overwrites an existing destination, blocks `[C]ontinue` on hard `ENOSPC` shortfalls, and leaves zero orphan files on `[A]bort`. |
| [`spec/compression_profile_founder_cache.spock`](../spec/compression_profile_founder_cache.spock) | `verify_compression_profile_and_founder_cache`, `bug_unfrozen_founder_store_corrupts_second_delta`, `prove_unbounded_1hop_founder_reuse` | Exhaustive BFS (`6,144` states) + fault injection + SMT induction (`12/12` obligations) | [`archive.hpp`](../include/v4zip/archive.hpp), [`decoded_founder_store.hpp`](../include/v4zip/ontology/decoded_founder_store.hpp) | Format 5 3-bit flag orthogonality (`MaxCompression` bit-identity with legacy flags) and immutable `DecodedFounderStore` reuse across unbounded `1-hop` delta reads. |

---

## 3. Lean 4 Kernel Proofs (`formal/lean4/`)

Compile and verify all `31` Lean 4 theorems (`Lean 4.37.0`, zero external dependencies, zero `sorry`):

```sh
cd formal/lean4
lake build
```

| Theorem Group in [`V4ZipProofs.lean`](../formal/lean4/V4ZipProofs.lean) | Domain | Production C++ Target | Kernel-Verified Statement |
|---|---|---|---|
| `v4_16mer_group_homomorphism`, `canonicalV4Word_orbit_invariant` | `BitVec 32` x `BitVec 2` | [`v4.hpp`](../include/v4zip/v4.hpp), [`motif_dictionary.hpp`](../src/ontology/motif_dictionary.hpp) | $V_4$ transformations form an involution group `(g1 ^^^ g2)` and `canonicalV4Word` is invariant across all four orbit elements. |
| `kimura_decode_encode_exact`, `kimura_encode_decode_exact` | `BitVec 2` | [`sequence_ontology.hpp`](../include/v4zip/ontology/sequence_ontology.hpp) | Kimura transition/transversion ternary encoding and decoding are exact mutual inverses for all `12` distinct base substitutions. |
| `bijectiveMix32_left_inverse`, `globalFounderSet8_zero_false_positives` | `BitVec 32` x `BitVec 64` | [`global_sequence_view.hpp`](../src/ontology/global_sequence_view.hpp) | `bijective_mix32` has an exact modular inverse (`0x1d69e2a5`, `0x43021123`), and `(setIndex21, slotTag11)` uniquely identifies every 32-bit 16-mer. |
| `pack_unpack_2bit_swap_exact`, `reverse32Dibits_involution`, `mismatchMask64_zero_iff_equal` | `BitVec 8`, `BitVec 64` | [`disk_sequence_swap_store.cpp`](../src/io/disk_sequence_swap_store.cpp), [`motif_alignment.hpp`](../include/v4zip/compute/motif_alignment.hpp) | `2`-bit byte packing is lossless, 64-bit SWAR `reverse_32_dibits` reverses 32 dibit lanes without bleed, and bit-parallel SNP masking detects all differences. |
| `format5Flags_maxCompression_bit_identical`, `format5Flags_orthogonal_roundtrip`, `decodedFounder_word_lane_roundtrip`, `decodedFounder_word_lane_non_interference` | `BitVec 32`, `BitVec 64` | [`archive2.cpp`](../src/archive2.cpp), [`decoded_founder_store.hpp`](../include/v4zip/ontology/decoded_founder_store.hpp) | `MaxCompression` leaves Format 5 flags unchanged, all three header flags round-trip without bit bleed, and 32-lane `64`-bit founder words isolate every 2-bit DNA lane. |
