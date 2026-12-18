#pragma once
#include "io/atomic_file_stream.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>

namespace v4zip::io {

struct StreamedRecordWindow {
    Bytes payload;
    bool fasta_continuation = false;
};

class RecordAlignedStreamChunker {
    BinaryFileReader& reader_;
    bool fastq_ = false;
    std::size_t target_window_bytes_ = 0;
    std::size_t ram_cap_bytes_ = 0;
    Bytes carry_;
    bool emitted_empty_ = false;
    bool next_is_continuation_ = false;

    void fill_up_to(Bytes& buf, std::size_t cap) {
        if (buf.size() >= cap || reader_.eof()) return;
        const std::size_t want = cap - buf.size();
        const std::size_t old_sz = buf.size();
        buf.resize(old_sz + want);
        const std::size_t got = reader_.read_up_to(buf.data() + old_sz, want);
        buf.resize(old_sz + got);
    }

public:
    RecordAlignedStreamChunker(
        BinaryFileReader& reader,
        bool fastq,
        std::size_t target_window_bytes,
        std::size_t ram_cap_bytes = 0)
        : reader_(reader),
          fastq_(fastq),
          target_window_bytes_(std::max<std::size_t>(4096u, target_window_bytes)),
          ram_cap_bytes_(std::max<std::size_t>(
              std::max<std::size_t>(4096u, target_window_bytes),
              ram_cap_bytes)) {}

    bool next_window(StreamedRecordWindow& out) {
        if (reader_.total_size() == 0) {
            if (emitted_empty_) return false;
            emitted_empty_ = true;
            out.payload.clear();
            out.fasta_continuation = false;
            return true;
        }

        Bytes window = std::move(carry_);
        carry_.clear();
        fill_up_to(window, target_window_bytes_);
        if (window.empty()) return false;

        const bool cur_cont = next_is_continuation_;

        if (reader_.eof()) {
            out.payload = std::move(window);
            out.fasta_continuation = cur_cont;
            next_is_continuation_ = false;
            return true;
        }

        if (!fastq_) {
            std::size_t cut = 0;
            for (std::size_t i = window.size(); i > 1; --i) {
                if (window[i - 2] == '\n' && window[i - 1] == '>') {
                    cut = i - 1;
                    break;
                }
            }
            while (cut == 0 && !reader_.eof() && window.size() < ram_cap_bytes_) {
                const std::size_t prev_sz = window.size();
                const std::size_t step_cap = std::min<std::size_t>(ram_cap_bytes_, prev_sz + (1u << 20));
                fill_up_to(window, step_cap);
                if (window.size() == prev_sz) break;
                const std::size_t start_scan = prev_sz > 1 ? prev_sz : 2;
                for (std::size_t i = start_scan; i <= window.size(); ++i) {
                    if (window[i - 2] == '\n' && window[i - 1] == '>') {
                        cut = i - 1;
                        break;
                    }
                }
            }
            if (cut == 0 && reader_.eof()) {
                out.payload = std::move(window);
                out.fasta_continuation = cur_cont;
                next_is_continuation_ = false;
                return true;
            }
            if (cut > 0) {
                carry_.assign(window.begin() + static_cast<std::ptrdiff_t>(cut), window.end());
                window.resize(cut);
                out.payload = std::move(window);
                out.fasta_continuation = cur_cont;
                next_is_continuation_ = false;
                return true;
            }

            for (std::size_t i = window.size(); i > 0; --i) {
                if (window[i - 1] == '\n') {
                    cut = i;
                    break;
                }
            }
            if (cut == 0) {
                cut = window.size();
                if (cut > 1 && window[cut - 1] == '\r') --cut;
            }
            if (cut < window.size()) {
                carry_.assign(window.begin() + static_cast<std::ptrdiff_t>(cut), window.end());
                window.resize(cut);
            }
            if (carry_.empty() && !reader_.eof()) {
                fill_up_to(carry_, 65536u);
            }
            out.payload = std::move(window);
            out.fasta_continuation = cur_cont;
            next_is_continuation_ = !carry_.empty() && (carry_[0] != '>');
            return true;
        }

        std::size_t lines = 0;
        std::size_t last_rec_end = 0;
        std::size_t scan_pos = 0;
        const std::size_t hard_cap = std::max<std::size_t>(ram_cap_bytes_, target_window_bytes_ + (32u << 20));
        for (;;) {
            while (scan_pos < window.size()) {
                if (window[scan_pos] == '\n') {
                    ++lines;
                    if (lines % 4 == 0) last_rec_end = scan_pos + 1;
                }
                ++scan_pos;
            }
            if (last_rec_end > 0 || reader_.eof()) break;
            if (window.size() >= hard_cap) {
                throw std::runtime_error("FASTQ 4-line record exceeds maximum streaming window bound");
            }
            const std::size_t next_cap = std::min<std::size_t>(hard_cap, window.size() + (1u << 20));
            const std::size_t before = window.size();
            fill_up_to(window, next_cap);
            if (window.size() == before) break;
        }

        if (last_rec_end > 0 && last_rec_end < window.size()) {
            carry_.assign(window.begin() + static_cast<std::ptrdiff_t>(last_rec_end), window.end());
            window.resize(last_rec_end);
        }
        out.payload = std::move(window);
        out.fasta_continuation = false;
        next_is_continuation_ = false;
        return true;
    }
};

}
