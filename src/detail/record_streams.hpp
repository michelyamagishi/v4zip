#pragma once

#include "detail/bytes.hpp"
#include "detail/dna_config.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace v4zip::detail {

inline constexpr std::size_t kArchiveStreamCount = 8;

enum ArchiveStreamId : std::size_t {
    dna_stream, structure_stream, identifier_stream, case_stream,
    ambiguity_stream, terminator_stream, separator_stream, quality_stream
};

struct RecordLine {
    std::size_t start;
    std::size_t content_end;
    std::size_t end;
};

inline RecordLine read_record_line(const Bytes& input, std::size_t& pos) {
    const auto start = pos;
    while (pos < input.size() && input[pos] != '\n') ++pos;
    auto content_end = pos;
    if (pos < input.size() && pos > start && input[pos - 1] == '\r') --content_end;
    if (pos < input.size()) ++pos;
    return {start, content_end, pos};
}

inline int acgt_symbol(std::uint8_t c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

struct RawRecordStreams {
    std::array<Bytes, kArchiveStreamCount> data;
    std::vector<std::size_t> identifiers, separators, quality_boundaries;
    std::vector<std::uint8_t> quality_ambig_mask;
    DnaConfig config;
};

inline RawRecordStreams decompose_records(const Bytes& input, bool fastq, bool fasta_continuation) {
    RawRecordStreams s;
    auto emit = [&](const RecordLine& line, unsigned type) {
        const auto length = line.content_end - line.start;
        auto& structure = s.data[structure_stream];
        structure.push_back(static_cast<std::uint8_t>(type));
        varint(structure, length);
        s.data[terminator_stream].push_back(static_cast<std::uint8_t>(line.end - line.content_end));
        if (type != 1) {
            if (type == 0 && !fastq) s.config.record_boundaries.push_back(s.data[dna_stream].size());
            const auto stream = type == 0 ? identifier_stream : (type == 2 ? separator_stream : quality_stream);
            auto& target = s.data[stream];
            target.insert(target.end(),
                          input.begin() + static_cast<std::ptrdiff_t>(line.start),
                          input.begin() + static_cast<std::ptrdiff_t>(line.content_end));
            if (type == 0) s.identifiers.push_back(length);
            else if (type == 2) s.separators.push_back(length);
            return;
        }
        auto& dna = s.data[dna_stream];
        const auto before = dna.size();
        if (fastq) {
            s.config.record_boundaries.push_back(before);
            s.quality_boundaries.push_back(s.quality_ambig_mask.size());
        }
        std::size_t previous = line.start;
        for (auto i = line.start; i < line.content_end;) {
            const auto base = acgt_symbol(input[i]);
            if (base >= 0) {
                auto& cases = s.data[case_stream];
                if (dna.size() % 8 == 0) cases.push_back(0);
                if (input[i] >= 'a' && input[i] <= 'z')
                    cases.back() |= static_cast<std::uint8_t>(1u << (dna.size() % 8));
                dna.push_back(static_cast<std::uint8_t>(base));
                if (fastq) s.quality_ambig_mask.push_back(0u);
                ++i;
            } else {
                const auto start = i++;
                while (i < line.content_end && input[i] == input[start]) ++i;
                auto& ambiguity = s.data[ambiguity_stream];
                varint(ambiguity, start - previous);
                varint(ambiguity, i - start);
                ambiguity.push_back(input[start]);
                if (fastq) s.quality_ambig_mask.insert(s.quality_ambig_mask.end(), i - start, 1u);
                previous = i;
            }
        }
        varint(structure, dna.size() - before);
    };

    std::size_t pos = 0;
    if (!fastq) {
        if (!fasta_continuation && !input.empty() && input[0] != '>') fail("FASTA must start with a header");
        while (pos < input.size()) {
            const auto line = read_record_line(input, pos);
            emit(line, (line.start < input.size() && input[line.start] == '>') ? 0 : 1);
        }
    } else {
        if (fasta_continuation) fail("FASTQ does not support continuation frames");
        while (pos < input.size()) {
            const auto header = read_record_line(input, pos);
            if (header.content_end == header.start || input[header.start] != '@' || pos == input.size())
                fail("invalid FASTQ header");
            const auto sequence = read_record_line(input, pos);
            if (pos == input.size()) fail("truncated FASTQ sequence");
            const auto separator = read_record_line(input, pos);
            if (separator.content_end == separator.start || input[separator.start] != '+' ||
                (pos == input.size() && (sequence.content_end != sequence.start || separator.end == separator.content_end)))
                fail("invalid FASTQ separator");
            const auto quality = read_record_line(input, pos);
            if (sequence.content_end - sequence.start != quality.content_end - quality.start)
                fail("FASTQ sequence and quality lengths differ");
            emit(header, 0);
            emit(sequence, 1);
            emit(separator, 2);
            emit(quality, 3);
        }
    }
    return s;
}

inline Bytes restore_records(
    const std::array<Bytes, kArchiveStreamCount>& data,
    std::size_t original,
    bool fastq) {
    static constexpr std::uint8_t kUpper[4]{'A', 'C', 'G', 'T'};
    static constexpr std::uint8_t kLower[4]{'a', 'c', 'g', 't'};
    Bytes result;
    result.reserve(original);
    std::size_t pos = 0, line = 0, base = 0, amb = 0;
    std::array<std::size_t, kArchiveStreamCount> cursor{};
    const auto& structure = data[structure_stream];
    const std::uint8_t* dna_ptr = data[dna_stream].data();
    const std::uint8_t* case_ptr = data[case_stream].data();
    auto emit_bases = [&](std::size_t n) {
        if (n == 0u) return;
        const std::size_t out_off = result.size();
        result.resize(out_off + n);
        std::uint8_t* dst = result.data() + out_off;
        std::size_t j = 0u;
        while (j < n && (base & 7u) != 0u) {
            const auto b = dna_ptr[base] & 3u;
            const bool lower = ((case_ptr[base >> 3u] >> (base & 7u)) & 1u) != 0u;
            dst[j++] = (lower ? kLower : kUpper)[b];
            ++base;
        }
        while (j + 8u <= n) {
            const std::uint8_t mask = case_ptr[base >> 3u];
            if (mask == 0u) {
                for (unsigned k = 0; k < 8u; ++k) dst[j + k] = kUpper[dna_ptr[base + k] & 3u];
            } else if (mask == 0xFFu) {
                for (unsigned k = 0; k < 8u; ++k) dst[j + k] = kLower[dna_ptr[base + k] & 3u];
            } else {
                for (unsigned k = 0; k < 8u; ++k) {
                    const bool lower = ((mask >> k) & 1u) != 0u;
                    dst[j + k] = (lower ? kLower : kUpper)[dna_ptr[base + k] & 3u];
                }
            }
            j += 8u;
            base += 8u;
        }
        while (j < n) {
            const auto b = dna_ptr[base] & 3u;
            const bool lower = ((case_ptr[base >> 3u] >> (base & 7u)) & 1u) != 0u;
            dst[j++] = (lower ? kLower : kUpper)[b];
            ++base;
        }
    };
    while (pos < structure.size()) {
        const auto type = structure[pos++];
        const auto length = read_size(structure, pos);
        if (type == 1) {
            const auto count = read_size(structure, pos);
            auto remaining = length - count;
            std::size_t emitted = 0;
            while (remaining) {
                const auto gap = read_size(data[ambiguity_stream], amb);
                const auto run = read_varint(data[ambiguity_stream], amb);
                emit_bases(gap);
                result.insert(result.end(), run, data[ambiguity_stream][amb++]);
                emitted += gap + run;
                remaining -= run;
            }
            emit_bases(length - emitted);
        } else {
            const auto stream = type == 0 ? identifier_stream : (type == 2 ? separator_stream : quality_stream);
            const auto& bytes = data[stream];
            if ((type == 0 && bytes[cursor[stream]] != (fastq ? '@' : '>')) ||
                (type == 2 && bytes[cursor[stream]] != '+'))
                fail("invalid restored identifier");
            const auto first = bytes.begin() + static_cast<std::ptrdiff_t>(cursor[stream]);
            result.insert(result.end(), first, first + static_cast<std::ptrdiff_t>(length));
            cursor[stream] += length;
        }
        const auto ending = data[terminator_stream][line++];
        if (ending == 2) result.push_back('\r');
        if (ending) result.push_back('\n');
    }
    return result;
}

}
