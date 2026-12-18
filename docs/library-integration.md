# Embedding `v4zip` as a Library (`C++17`, `C`, and `Rust` FFI)

`v4zip` is a standalone lossless FASTA and FASTQ codec (`C++17` + `libzstd`, with optional `Metal`, `CUDA`, and `Vulkan` acceleration). It contains zero network, RPC, or LLM dependencies.

Downstream applications—such as native C/C++ bioinformatics tools, indexed streaming engines (`v4stream`), and agentic genomic runtimes (`v4agent`)—can embed `v4zip` directly as a frame-level library through [`include/v4zip/archive.hpp`](../include/v4zip/archive.hpp).

---

## 1. Public C++17 API Overview

Include [`v4zip/archive.hpp`](../include/v4zip/archive.hpp) to access frame inspection, profile-selectable compression, and `1-hop` founder delta caching.

### 1.1 Choosing a `CompressionProfile`

`v4zip` never hardcodes a tradeoff between disk compression ratio and streaming latency. Callers select the profile explicitly:

| Enum Value | Header Flag (`offset 44`) | Primary Use Case | Decode Speed | Decode RAM | Default |
|---|---|---|---:|---:|:---:|
| `CompressionProfile::MaxCompression` | Bit `0x04 = 0` | Archival WORM storage and maximum compression ratio (`OntologicalDnaCodec` + `OntologicalPredictorV5`) | `8–43 MB/s` | `~550 MB` | Yes |
| `CompressionProfile::StreamOptimized` | Bit `0x04 = 1` | Interactive streaming, random block reads, and low-RAM agentic pipelines (`128 KiB` seekable sub-blocks) | `> 300 MB/s` | `<= 20 MB` | No |

`decompress_archive` and `decompress_archive_frame` read Format 5 `flags` bit `2` (`0x04`) from the `304`-byte frame header and select the matching decoder automatically.

### 1.2 Single-Frame Encode, Header Inspection, and Decode

```cpp
#include "v4zip/archive.hpp"

v4zip::Bytes encode_and_read_frame(const v4zip::Bytes& fasta_chunk) {
    const v4zip::Bytes frame = v4zip::compress_archive_frame(
        fasta_chunk,
        false,
        false,
        false,
        nullptr,
        v4zip::CompressionProfile::StreamOptimized);

    const v4zip::ArchiveFrameHeaderInfo info =
        v4zip::inspect_archive_frame_header(frame.data(), frame.size());

    return v4zip::decompress_archive_frame(frame, info.original_bytes);
}
```

`inspect_archive_frame_header` requires at most `v4zip::kMaxArchiveHeaderBytes` (`304` bytes). An external indexer can scan a multi-frame stream in $O(\text{frames})$ by reading `304`-byte headers and advancing by `info.compressed_frame_bytes` without decompressing any payload.

### 1.3 `1-Hop` Keyframe Encoding and Reusable `DecodedFounderStore`

Sequential `--disk-swap` streams chain frame $N$ across all earlier frames $0 \dots N-1$. Random-access streaming engines (`v4stream`, `v4agent`) need $O(1)$ frame jumps without sacrificing cross-frame pan-genome or chromosome homology.

Use `FounderEncodingSession` and `DecodedFounderStore` to build **`1-hop` keyframe groups** where every delta frame references only one immutable **Founder frame**:

1. **Encode (`FounderEncodingSession`)**: Encodes the founder frame once, builds an immutable `16`-mer index, and exposes `const` thread-safe `compress_delta_frame(...)` across worker threads.
2. **Cache (`build_decoded_founder_store`)**: Extracts only the founder DNA stream into `2`-bit packed `64`-bit words (`0.25` bytes/base, e.g., `4 MiB` for a `16 Mbp` founder) and freezes the store.
3. **Concurrent Read (`decompress_archive_frame_with_founder`)**: Decodes any `1-hop` delta frame against `const DecodedFounderStore&` with zero mutation and zero locks (`10.9x` faster warm `1 MiB` delta reads in `MaxCompression`; `3.45 ms` per `1 MiB` block in `StreamOptimized`).

```cpp
#include "v4zip/archive.hpp"

void stream_1hop_blocks(
    const v4zip::Bytes& founder_fasta,
    const v4zip::Bytes& delta1_fasta,
    const v4zip::Bytes& delta2_fasta) {
    const v4zip::FounderEncodingSession session(
        founder_fasta, false, false, v4zip::CompressionProfile::StreamOptimized);

    const v4zip::Bytes founder_frame = session.founder_frame();
    const v4zip::Bytes delta1_frame = session.compress_delta_frame(delta1_fasta, false);
    const v4zip::Bytes delta2_frame = session.compress_delta_frame(delta2_fasta, false);

    const v4zip::DecodedFounderStore founder_cache =
        v4zip::build_decoded_founder_store(founder_frame, founder_fasta.size());

    const v4zip::Bytes restored_1 = v4zip::decompress_archive_frame_with_founder(
        delta1_frame, delta1_fasta.size(), founder_cache);
    const v4zip::Bytes restored_2 = v4zip::decompress_archive_frame_with_founder(
        delta2_frame, delta2_fasta.size(), founder_cache);
}
```

---

## 2. Integrating `v4zip` into Downstream Builds

### 2.1 CMake (`v4zip::core` / `libv4zip_core.a`)

`CMakeLists.txt` defines the static library target `v4zip_core` (aliased as `v4zip::core`) and installs both `libv4zip_core.a` and `include/v4zip/`.

To embed `v4zip` as a Git submodule or subdirectory in CMake:

```cmake
add_subdirectory(external/v4zip)
target_link_libraries(my_genomic_app PRIVATE v4zip::core)
```

To install the static library and headers into a local prefix:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
cmake --install build --prefix "$PWD/install"
```

This produces `install/include/v4zip/archive.hpp` and `install/lib/libv4zip_core.a` alongside `install/bin/v4zip`.

### 2.2 Rust FFI Crates (`v4zip-sys` for `v4stream` and `v4agent`)

Rust projects can bind `v4zip` through a `-sys` crate using `cc::Build` in `build.rs`:

1. Compile the `14` core C++17 translation units (`src/dna.cpp`, `src/archive.cpp`, `src/archive2.cpp`, `src/side_streams.cpp`, `src/compute/cpu_motif_scanner.cpp`, `src/compute/vulkan_motif_scanner.cpp`, `src/compute/motif_scanner_factory.cpp`, `src/governance/os_resource_adapters.cpp`, `src/io/atomic_file_stream.cpp`, `src/io/disk_sequence_swap_store.cpp`, `src/io/archive_stream_pipeline.cpp`, `src/ontology/ontological_dna_codec.cpp`, `src/ontology/ontological_dna_decoder.cpp`, and `src/ontology/persistent_homology_session.cpp`, plus `src/compute/metal_motif_scanner.mm` with `-fobjc-arc` and `-DV4ZIP_HAS_METAL=1` on macOS) and link `zstd`.
2. Wrap C++ calls inside `extern "C"` functions that catch `std::bad_alloc` and `std::exception` and return integer status codes (`0` = OK, negative = error).
3. Wrap `v4zip::FounderEncodingSession` and `v4zip::DecodedFounderStore` as opaque C pointers. Because `DecodedFounderStore` is frozen after construction (`is_frozen() == true`) and `decompress_archive_frame_with_founder` takes `const DecodedFounderStore&`, a Rust wrapper around `DecodedFounderStore` is safe to share across threads via `Arc` (`Send + Sync`).

### 2.3 Pure C Applications (`extern "C"` Adapter)

Pure C applications can link `libv4zip_core.a` (plus the platform C++ standard library and `libzstd`) through a thin `extern "C"` translation unit that exposes byte-buffer wrappers around `v4zip::inspect_archive_frame_header`, `v4zip::decompress_archive_frame`, `v4zip::build_decoded_founder_store`, and `v4zip::decompress_archive_frame_with_founder`.
