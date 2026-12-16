#pragma once
#include <cstddef>
#include <cstdint>

namespace v4zip::ontology {

enum class OntologicalTokenKind : std::uint8_t {
    LiteralRun = 0,
    ExactHomologyFwd = 1,
    ExactHomologyRev = 2,
    ExactHomologyComp = 3,
    ExactHomologyRevComp = 4,
    DictionaryMotifFwd = 5,
    DictionaryMotifRev = 6,
    DictionaryMotifComp = 7,
    DictionaryMotifRevComp = 8,
    ApproxHomologyFwd = 9,
    ApproxHomologyRev = 10,
    ApproxHomologyComp = 11,
    ApproxHomologyRevComp = 12,
    StemLoopHairpin = 13
};

struct MdlAdmissionPolicy {
    static constexpr unsigned kMotifLength = 16;
    static constexpr std::size_t kMaxDictionaryEntries = 256;
    static constexpr unsigned kMinMotifOccurrences = 4;
    static constexpr unsigned kMinExactHomologyLength = 18;
    static constexpr unsigned kMinShortLocalHomologyLength = 14;
    static constexpr std::size_t kShortLocalDistanceCap = 2048;
    static constexpr unsigned kMinApproxHomologyLength = 24;
    static constexpr unsigned kMinHairpinStemLength = 12;
    static constexpr unsigned kMinHairpinLoopGap = 2;
    static constexpr unsigned kMaxHairpinLoopGap = 24;

    static bool admits_motif(std::size_t occurrences) noexcept {
        return occurrences >= kMinMotifOccurrences && (occurrences * 18u > 44u);
    }

    static std::int32_t exact_homology_gain(std::size_t len, std::size_t dist) noexcept {
        const std::int32_t header_bits = dist < kShortLocalDistanceCap ? 24 : 36;
        return static_cast<std::int32_t>(len) * 2 - header_bits;
    }

    static std::int32_t hairpin_gain(unsigned stem_len) noexcept {
        return static_cast<std::int32_t>(stem_len) * 2 - 19;
    }

    static unsigned encode_transition_transversion(unsigned ref_base, unsigned target_base) noexcept {
        const unsigned diff = (ref_base ^ target_base) & 3u;
        if (diff == 2u) return 0u;
        return (diff == 1u) ? 1u : 2u;
    }

    static unsigned decode_transition_transversion(unsigned ref_base, unsigned mut_code) noexcept {
        const unsigned diff = (mut_code == 0u) ? 2u : ((mut_code == 1u) ? 1u : 3u);
        return (ref_base ^ diff) & 3u;
    }
};

}
