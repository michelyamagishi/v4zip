#include "io/archive_stream_pipeline.hpp"
#include "compute/motif_scanner_factory.hpp"
#include "detail/bytes.hpp"
#include "detail/partition.hpp"
#include "detail/rolling_crc32.hpp"
#include "io/atomic_file_stream.hpp"
#include "io/disk_sequence_swap_store.hpp"
#include "io/record_stream_chunker.hpp"
#include "ontology/persistent_homology_session.hpp"
#include "v4zip/archive.hpp"
#include <algorithm>
#include <filesystem>
#include <future>
#include <limits>
#include <memory>
#include <stdexcept>
#include <system_error>
#include <vector>

namespace v4zip::io {

namespace {

class MultiVolumeByteSource {
    std::vector<std::string> volume_paths_;
    std::size_t current_vol_ = 0;
    std::unique_ptr<BinaryFileReader> reader_;
    Bytes peek_buf_;
    std::uint64_t total_compressed_bytes_ = 0;
    std::uint64_t consumed_bytes_ = 0;

    void advance_volume_if_needed() {
        while ((!reader_ || reader_->eof()) && current_vol_ < volume_paths_.size()) {
            reader_ = std::make_unique<BinaryFileReader>(volume_paths_[current_vol_++]);
        }
    }

    void fill_peek(std::size_t min_bytes) {
        while (peek_buf_.size() < min_bytes) {
            advance_volume_if_needed();
            if (!reader_ || reader_->eof()) break;
            const std::size_t want = min_bytes - peek_buf_.size();
            const std::size_t old_sz = peek_buf_.size();
            peek_buf_.resize(old_sz + want);
            const std::size_t got = reader_->read_up_to(peek_buf_.data() + old_sz, want);
            peek_buf_.resize(old_sz + got);
            if (got == 0) break;
        }
    }

public:
    explicit MultiVolumeByteSource(std::vector<std::string> paths)
        : volume_paths_(std::move(paths)) {
        for (const auto& p : volume_paths_) {
            BinaryFileReader probe(p);
            if (probe.total_size() > std::numeric_limits<std::uint64_t>::max() - total_compressed_bytes_) {
                throw std::runtime_error("multi-volume archive size overflow");
            }
            total_compressed_bytes_ += probe.total_size();
        }
    }

    std::uint64_t total_bytes() const noexcept { return total_compressed_bytes_; }
    bool eof() {
        fill_peek(1);
        return peek_buf_.empty();
    }

    const Bytes& peek_header() {
        fill_peek(kMaxArchiveHeaderBytes);
        return peek_buf_;
    }

    Bytes read_exact_frame(std::uint64_t frame_bytes) {
        if (frame_bytes > static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
            throw std::runtime_error("archive frame exceeds platform memory size");
        }
        const auto need = static_cast<std::size_t>(frame_bytes);
        Bytes out(need);
        const std::size_t from_peek = std::min<std::size_t>(need, peek_buf_.size());
        if (from_peek > 0) {
            std::copy(peek_buf_.begin(), peek_buf_.begin() + static_cast<std::ptrdiff_t>(from_peek), out.begin());
            peek_buf_.erase(peek_buf_.begin(), peek_buf_.begin() + static_cast<std::ptrdiff_t>(from_peek));
        }
        std::size_t pos = from_peek;
        while (pos < need) {
            advance_volume_if_needed();
            if (!reader_ || reader_->eof()) {
                throw std::runtime_error("truncated archive stream");
            }
            const std::size_t got = reader_->read_up_to(out.data() + pos, need - pos);
            if (got == 0) throw std::runtime_error("truncated archive stream");
            pos += got;
        }
        consumed_bytes_ += frame_bytes;
        return out;
    }
};

class SplitVolumeSink {
    std::string base_path_;
    std::size_t split_size_ = 0;
    governance::DiskSpaceGovernor& disk_gov_;
    PublishedFileRollbackGuard& rollback_;
    std::size_t part_index_ = 1;
    std::size_t current_part_bytes_ = 0;
    std::unique_ptr<AtomicFileWriter> current_writer_;
    std::uint64_t total_written_ = 0;

    void open_next_part() {
        if (current_writer_) {
            current_writer_->commit();
            current_writer_.reset();
        }
        const std::string part_path = detail::split_part_path(base_path_, part_index_++);
        current_writer_ = std::make_unique<AtomicFileWriter>(part_path);
        rollback_.track(part_path);
        current_part_bytes_ = 0;
    }

public:
    SplitVolumeSink(
        std::string base_path,
        std::size_t split_size,
        governance::DiskSpaceGovernor& disk_gov,
        PublishedFileRollbackGuard& rollback)
        : base_path_(std::move(base_path)),
          split_size_(split_size),
          disk_gov_(disk_gov),
          rollback_(rollback) {}

    void write_frame(const Bytes& frame, std::uint64_t raw_input_bytes) {
        if (frame.empty()) return;
        std::size_t offset = 0;
        bool accounted_input = false;
        while (offset < frame.size()) {
            if (!current_writer_ || current_part_bytes_ >= split_size_) {
                open_next_part();
            }
            const std::size_t room = split_size_ - current_part_bytes_;
            const std::size_t slice = std::min<std::size_t>(room, frame.size() - offset);
            const std::uint64_t in_credit = (!accounted_input && offset + slice == frame.size())
                ? raw_input_bytes : 0ull;
            if (in_credit > 0) accounted_input = true;
            current_writer_->write_flushed(frame.data() + offset, slice, disk_gov_, in_credit);
            current_part_bytes_ += slice;
            total_written_ += slice;
            offset += slice;
        }
        if (!accounted_input && raw_input_bytes > 0) {
            disk_gov_.record_completed_flush(raw_input_bytes, 0);
        }
    }

    std::uint64_t finish() {
        if (!current_writer_) {
            open_next_part();
        }
        current_writer_->commit();
        current_writer_.reset();
        return total_written_;
    }
};

std::vector<std::string> discover_split_volumes(const std::string& first_part_path) {
    const std::string base = first_part_path.substr(0, first_part_path.size() - 4);
    std::vector<std::string> parts;
    for (std::size_t idx = 1; idx <= 1000000; ++idx) {
        const auto part_path = detail::split_part_path(base, idx);
        std::error_code ec;
        if (!std::filesystem::is_regular_file(part_path, ec)) {
            if (idx == 1) throw std::runtime_error("split part 1 not found");
            break;
        }
        parts.push_back(part_path);
    }
    return parts;
}

void stream_decompress_frames(
    MultiVolumeByteSource& source,
    AtomicFileWriter& writer,
    governance::DiskSpaceGovernor& disk_gov,
    std::size_t& remaining_max_output,
    bool allow_leading_continuation,
    detail::RollingCrc32* part_crc,
    detail::RollingCrc32* global_crc,
    PipelineStats& stats) {
    if (source.eof()) {
        throw std::runtime_error("not a new V4ZIP archive (legacy archives require the original tool)");
    }
    bool first_fastq = false;
    bool first_persistent = false;
    unsigned first_version = 0;
    std::size_t local_frame_idx = 0;
    std::unique_ptr<DiskBacked2BitSequenceAdapter> decode_swap;

    while (!source.eof()) {
        const auto& hdr = source.peek_header();
        if (local_frame_idx > 0 && hdr.size() < 12) {
            throw std::runtime_error("trailing archive data");
        }
        ArchiveFrameHeaderInfo info{};
        try {
            info = inspect_archive_frame_header(hdr.data(), hdr.size());
        } catch (...) {
            if (local_frame_idx > 0) throw std::runtime_error("trailing archive data");
            throw;
        }

        if (local_frame_idx == 0) {
            first_version = info.version;
            first_fastq = info.fastq;
            first_persistent = info.persistent_history;
            if (info.fasta_continuation && !allow_leading_continuation) {
                throw std::runtime_error("continuation frame cannot be first");
            }
            if (first_persistent) {
                decode_swap = std::make_unique<DiskBacked2BitSequenceAdapter>(writer.parent_directory(), &disk_gov);
            }
        } else {
            if (first_version < 5 || info.version != 5 || info.fastq != first_fastq ||
                info.persistent_history != first_persistent) {
                throw std::runtime_error("trailing archive data");
            }
        }

        if (info.original_bytes > remaining_max_output) {
            throw std::runtime_error("output exceeds --max-output");
        }

        Bytes frame_bytes = source.read_exact_frame(info.compressed_frame_bytes);
        const std::uint64_t comp_sz = frame_bytes.size();
        Bytes restored = decompress_archive_frame(frame_bytes, remaining_max_output, decode_swap.get());
        Bytes().swap(frame_bytes);

        if (part_crc) part_crc->update(restored);
        if (global_crc) global_crc->update(restored);

        writer.write_flushed(restored, disk_gov, comp_sz);
        remaining_max_output -= restored.size();
        stats.input_bytes += comp_sz;
        stats.output_bytes += restored.size();
        ++stats.frames_processed;
        ++local_frame_idx;
    }
}

}

PipelineStats ArchiveStreamPipeline::compress_file(
    const std::string& input_path,
    const std::string& output_path,
    const PipelineOptions& options) {
    BinaryFileReader reader(input_path);
    const auto host_mem = memory_port_.query_host_memory();
    const auto scanner = compute::MotifScannerFactory::create_default();
    const std::uint64_t effective_page_size =
        (options.profile == CompressionProfile::StreamOptimized && options.page_size_bytes == 0)
            ? (4ull << 20)
            : options.page_size_bytes;
    const auto budget = governance::HeterogeneousMemoryGovernor::plan(
        host_mem, scanner->memory_profile(), reader.total_size(),
        options.memory_limit_bytes, effective_page_size);

    PipelineStats stats{};
    stats.page_cap_bytes = budget.stream_window_bytes;
    disk_governor_.begin_job(reader.total_size(), false, 0);

    const auto effective_window = static_cast<std::size_t>(
        budget.requires_multi_frame_streaming
            ? budget.stream_window_bytes
            : std::max<std::uint64_t>(reader.total_size(), 4096ull));
    const auto ram_cap = static_cast<std::size_t>(budget.max_single_frame_input_bytes);

    const auto out_dir = std::filesystem::path(output_path).parent_path().string();
    std::unique_ptr<DiskBacked2BitSequenceAdapter> encode_swap;
    std::unique_ptr<ontology::PersistentHomologyContext> persistent_ctx;
    if (options.disk_swap && options.chunk_size_bytes == 0 && budget.requires_multi_frame_streaming) {
        encode_swap = std::make_unique<DiskBacked2BitSequenceAdapter>(out_dir, &disk_governor_);
        persistent_ctx = std::make_unique<ontology::PersistentHomologyContext>(*encode_swap, scanner);
    }

    if (options.split_size_bytes > 0) {
        PublishedFileRollbackGuard rollback;
        SplitVolumeSink sink(output_path, options.split_size_bytes, disk_governor_, rollback);
        RecordAlignedStreamChunker chunker(reader, options.fastq, effective_window, ram_cap);
        StreamedRecordWindow win;
        while (chunker.next_window(win)) {
            const std::uint64_t raw_sz = win.payload.size();
            Bytes frame = compress_archive_frame(
                win.payload, options.fastq, win.fasta_continuation,
                budget.low_memory_sequential_codec, persistent_ctx.get(), options.profile);
            Bytes().swap(win.payload);
            sink.write_frame(frame, raw_sz);
            stats.input_bytes += raw_sz;
            ++stats.frames_processed;
        }
        stats.output_bytes = sink.finish();
        rollback.release();
        return stats;
    }

    if (options.chunk_size_bytes > 0) {
        if (!detail::is_manifest_path(output_path)) {
            throw std::runtime_error("manifest output must end with .v4zm");
        }
        AtomicFileWriter manifest_writer(output_path);
        PublishedFileRollbackGuard rollback;
        const auto parent_dir = std::filesystem::path(output_path).parent_path();
        detail::Manifest manifest{options.fastq, 0, 0, {}};
        detail::RollingCrc32 total_crc;

        if (options.chunk_size_bytes <= ram_cap) {
            const std::uint64_t per_task_mem =
                1408ull * 1024ull * 1024ull + static_cast<std::uint64_t>(options.chunk_size_bytes) * 4ull;
            const unsigned batch_workers = budget.low_memory_sequential_codec
                ? 1u
                : static_cast<unsigned>(std::clamp<std::uint64_t>(budget.host_ceiling_bytes / per_task_mem, 1ull, 4ull));

            RecordAlignedStreamChunker chunker(reader, options.fastq, options.chunk_size_bytes, ram_cap);
            std::size_t part_idx = 1;
            for (;;) {
                std::vector<StreamedRecordWindow> batch;
                std::vector<std::uint32_t> batch_crcs;
                std::vector<std::size_t> batch_sizes;
                batch.reserve(batch_workers);
                for (unsigned w = 0; w < batch_workers; ++w) {
                    StreamedRecordWindow win;
                    if (!chunker.next_window(win)) break;
                    if (reader.total_size() > 0 && win.payload.empty()) break;
                    total_crc.update(win.payload);
                    batch_crcs.push_back(detail::crc32(win.payload));
                    batch_sizes.push_back(win.payload.size());
                    batch.push_back(std::move(win));
                    if (reader.total_size() == 0) break;
                }
                if (batch.empty()) break;

                std::vector<Bytes> compressed_parts(batch.size());
                if (batch.size() == 1) {
                    compressed_parts[0] = compress_archive_frame(
                        batch[0].payload, options.fastq, batch[0].fasta_continuation,
                        budget.low_memory_sequential_codec, nullptr, options.profile);
                    Bytes().swap(batch[0].payload);
                } else {
                    std::vector<std::future<Bytes>> tasks;
                    tasks.reserve(batch.size());
                    for (std::size_t j = 0; j < batch.size(); ++j) {
                        tasks.push_back(std::async(std::launch::async, [&, j] {
                            return compress_archive_frame(
                                batch[j].payload, options.fastq, batch[j].fasta_continuation,
                                false, nullptr, options.profile);
                        }));
                    }
                    for (std::size_t j = 0; j < batch.size(); ++j) {
                        compressed_parts[j] = tasks[j].get();
                        Bytes().swap(batch[j].payload);
                    }
                }

                for (std::size_t j = 0; j < compressed_parts.size(); ++j) {
                    const auto part_name = detail::chunk_part_name(output_path, part_idx++);
                    const auto part_path = parent_dir.empty() ? part_name : (parent_dir / part_name).string();
                    AtomicFileWriter part_writer(part_path);
                    part_writer.write_flushed(compressed_parts[j], disk_governor_, batch_sizes[j]);
                    part_writer.commit();
                    rollback.track(part_path);

                    stats.input_bytes += batch_sizes[j];
                    stats.output_bytes += compressed_parts[j].size();
                    ++stats.frames_processed;
                    manifest.parts.push_back({part_name, batch_sizes[j], batch_crcs[j]});
                    Bytes().swap(compressed_parts[j]);
                }
                if (reader.total_size() == 0) break;
            }
        } else {
            RecordAlignedStreamChunker chunker(
                reader, options.fastq, static_cast<std::size_t>(budget.stream_window_bytes), ram_cap);
            std::size_t part_idx = 1;
            std::unique_ptr<AtomicFileWriter> part_writer;
            std::string cur_part_name;
            std::string cur_part_path;
            std::size_t cur_part_raw = 0;
            detail::RollingCrc32 part_crc;

            auto flush_open_part = [&] {
                if (!part_writer) return;
                part_writer->commit();
                rollback.track(cur_part_path);
                manifest.parts.push_back({cur_part_name, cur_part_raw, part_crc.digest()});
                part_writer.reset();
                cur_part_raw = 0;
                part_crc.reset();
            };

            StreamedRecordWindow win;
            while (chunker.next_window(win)) {
                if (part_writer && cur_part_raw >= options.chunk_size_bytes && !win.fasta_continuation) {
                    flush_open_part();
                }
                if (!part_writer) {
                    cur_part_name = detail::chunk_part_name(output_path, part_idx++);
                    cur_part_path = parent_dir.empty() ? cur_part_name : (parent_dir / cur_part_name).string();
                    part_writer = std::make_unique<AtomicFileWriter>(cur_part_path);
                    part_crc.reset();
                    cur_part_raw = 0;
                }
                const std::size_t raw_sz = win.payload.size();
                total_crc.update(win.payload);
                part_crc.update(win.payload);
                Bytes frame = compress_archive_frame(
                    win.payload, options.fastq, win.fasta_continuation,
                    budget.low_memory_sequential_codec, nullptr, options.profile);
                Bytes().swap(win.payload);
                part_writer->write_flushed(frame, disk_governor_, raw_sz);
                cur_part_raw += raw_sz;
                stats.input_bytes += raw_sz;
                stats.output_bytes += frame.size();
                ++stats.frames_processed;
            }
            flush_open_part();
        }

        manifest.total_size = static_cast<std::size_t>(stats.input_bytes);
        manifest.total_crc = total_crc.digest();
        const Bytes man_bytes = detail::serialize_manifest(manifest);
        manifest_writer.write_flushed(man_bytes, disk_governor_, 0);
        manifest_writer.commit();
        stats.output_bytes += man_bytes.size();
        rollback.release();
        return stats;
    }

    AtomicFileWriter writer(output_path);
    RecordAlignedStreamChunker chunker(reader, options.fastq, effective_window, ram_cap);
    StreamedRecordWindow win;
    while (chunker.next_window(win)) {
        const std::uint64_t raw_sz = win.payload.size();
        Bytes frame = compress_archive_frame(
            win.payload, options.fastq, win.fasta_continuation,
            budget.low_memory_sequential_codec, persistent_ctx.get(), options.profile);
        Bytes().swap(win.payload);
        writer.write_flushed(frame, disk_governor_, raw_sz);
        stats.input_bytes += raw_sz;
        stats.output_bytes += frame.size();
        ++stats.frames_processed;
    }
    writer.commit();
    return stats;
}

PipelineStats ArchiveStreamPipeline::decompress_file(
    const std::string& input_path,
    const std::string& output_path,
    const PipelineOptions& options) {
    AtomicFileWriter writer(output_path);
    PipelineStats stats{};
    std::size_t remaining_limit = options.max_output_bytes;

    if (detail::is_split_first_part(input_path)) {
        auto volumes = discover_split_volumes(input_path);
        MultiVolumeByteSource source(std::move(volumes));
        const auto& hdr = source.peek_header();
        const auto first_info = inspect_archive_frame_header(hdr.data(), hdr.size());
        const std::uint64_t exact_out = (first_info.compressed_frame_bytes == source.total_bytes())
            ? first_info.original_bytes : 0ull;
        disk_governor_.begin_job(source.total_bytes(), true, exact_out);
        stream_decompress_frames(source, writer, disk_governor_, remaining_limit, false, nullptr, nullptr, stats);
        writer.commit();
        return stats;
    }

    if (detail::is_manifest_path(input_path)) {
        const Bytes man_data = read_small_control_file(input_path, 64u << 20);
        stats.input_bytes += man_data.size();
        const auto manifest = detail::parse_manifest(man_data);
        if (manifest.total_size > remaining_limit) {
            throw std::runtime_error("manifest total size exceeds limit");
        }
        const auto parent_dir = std::filesystem::path(input_path).parent_path();
        std::uint64_t total_comp_bytes = 0;
        std::vector<std::string> part_paths;
        part_paths.reserve(manifest.parts.size());
        for (const auto& entry : manifest.parts) {
            const auto p = parent_dir.empty() ? entry.filename : (parent_dir / entry.filename).string();
            BinaryFileReader probe(p);
            total_comp_bytes += probe.total_size();
            part_paths.push_back(p);
        }

        disk_governor_.begin_job(total_comp_bytes, true, manifest.total_size);
        detail::RollingCrc32 total_crc;
        for (std::size_t idx = 0; idx < manifest.parts.size(); ++idx) {
            const auto& entry = manifest.parts[idx];
            MultiVolumeByteSource part_source({part_paths[idx]});
            detail::RollingCrc32 part_crc;
            const std::uint64_t out_before = stats.output_bytes;
            stream_decompress_frames(
                part_source, writer, disk_governor_, remaining_limit,
                idx > 0, &part_crc, &total_crc, stats);
            const std::uint64_t part_raw_sz = stats.output_bytes - out_before;
            if (part_raw_sz != entry.raw_size) {
                throw std::runtime_error("chunk raw size mismatch");
            }
            if (part_crc.digest() != entry.raw_crc) {
                throw std::runtime_error("chunk crc mismatch");
            }
        }
        if (stats.output_bytes != manifest.total_size) {
            throw std::runtime_error("manifest total size mismatch");
        }
        if (total_crc.digest() != manifest.total_crc) {
            throw std::runtime_error("manifest total crc mismatch");
        }
        writer.commit();
        return stats;
    }

    MultiVolumeByteSource source({input_path});
    const auto& hdr = source.peek_header();
    const auto first_info = inspect_archive_frame_header(hdr.data(), hdr.size());
    const std::uint64_t exact_out = (first_info.compressed_frame_bytes == source.total_bytes())
        ? first_info.original_bytes : 0ull;
    disk_governor_.begin_job(source.total_bytes(), true, exact_out);
    stream_decompress_frames(source, writer, disk_governor_, remaining_limit, false, nullptr, nullptr, stats);
    writer.commit();
    return stats;
}

}
