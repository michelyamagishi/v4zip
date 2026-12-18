#include "v4zip/dna.hpp"
#include "compute/motif_scanner_factory.hpp"
#include "detail/dna_config.hpp"
#include "detail/genome_profiler.hpp"
#include "detail/predictor.hpp"
#include "detail/predictor_v2.hpp"
#include "detail/predictor_v3.hpp"
#include "detail/predictor_v3_legacy.hpp"
#include "detail/repeat_codec.hpp"
#include "ontology/ontological_dna_codec.hpp"
#include "ontology/ontological_predictor_v5.hpp"
#include "ontology/persistent_homology_session.hpp"
#include "stream/stream_optimized_dna_codec.hpp"
#include <future>

namespace v4zip::detail {
namespace {
constexpr std::uint8_t kOntologicalStrategyTag = 5u;

void validate(const DnaConfig& config, std::size_t count) {
    if (config.format_version < 1 || config.format_version > 5) {
        throw std::runtime_error("unsupported DNA configuration");
    }
    if (!std::is_sorted(config.record_boundaries.begin(), config.record_boundaries.end()) ||
        (!config.record_boundaries.empty() && config.record_boundaries.back() > count) ||
        (config.format_version == 1 && !config.record_boundaries.empty())) {
        throw std::runtime_error("invalid DNA boundaries");
    }
}

Bytes encode_with_predictor_v3(const Bytes& bases, const DnaConfig& config, DnaStrategy strategy) {
    Bytes result{static_cast<std::uint8_t>(strategy)};
    RangeEncoder encoder;
    PredictorV3 model(strategy);
    std::size_t boundary = 0;
    for (std::size_t i = 0; i < bases.size(); ++i) {
        while (boundary < config.record_boundaries.size() && config.record_boundaries[boundary] == i) {
            model.reset();
            ++boundary;
        }
        encoder.put(bases[i], model.predict(bases, i));
        model.observe(bases[i], i);
    }
    const auto body = encoder.finish();
    result.insert(result.end(), body.begin(), body.end());
    return result;
}

Bytes encode_with_predictor_v5(const Bytes& bases, const DnaConfig& config, DnaStrategy strategy) {
    Bytes result{static_cast<std::uint8_t>(strategy)};
    RangeEncoder encoder;
    ontology::OntologicalPredictorV5 model(strategy);
    std::size_t boundary = 0;
    for (std::size_t i = 0; i < bases.size(); ++i) {
        while (boundary < config.record_boundaries.size() && config.record_boundaries[boundary] == i) {
            model.reset();
            ++boundary;
        }
        encoder.put(bases[i], model.predict(bases, i));
        model.observe(bases[i], i);
    }
    const auto body = encoder.finish();
    result.insert(result.end(), body.begin(), body.end());
    return result;
}
}

Bytes encode_dna(const Bytes& bases, const DnaConfig& config) {
    validate(config, bases.size());
    if (config.format_version < 2 || config.format_version > 5) {
        throw std::runtime_error("encoding requires format 2..5");
    }
    for (auto b : bases) {
        if (b > 3) throw std::runtime_error("DNA symbol is not in ACGT");
    }

    if (!bases.empty() && config.format_version == 5) {
        if (config.profile == CompressionProfile::StreamOptimized) {
            if (config.persistent_homology != nullptr) {
                Bytes out = config.persistent_homology->encode_page_stream_optimized(bases);
                config.persistent_homology->commit_page_bases(bases);
                return out;
            }
            return stream::StreamOptimizedDnaCodec::encode(bases);
        }

        const auto prof = analyze_genome(bases, config);
        if (config.persistent_homology) {
            Bytes ont_out{kOntologicalStrategyTag};
            const auto payload = config.persistent_homology->encode_page_ontological(bases, config);
            ont_out.insert(ont_out.end(), payload.begin(), payload.end());
            Bytes best = std::move(ont_out);
            if (prof.strategy != DnaStrategy::repeat_heavy && best.size() >= bases.size() / 6u) {
                Bytes pred_out = encode_with_predictor_v5(bases, config, prof.strategy);
                if (pred_out.size() < best.size()) best = std::move(pred_out);
            }
            config.persistent_homology->commit_page_bases(bases);
            return best;
        }
        if (prof.strategy == DnaStrategy::repeat_heavy) {
            ontology::OntologicalDnaCodec ont_codec(compute::MotifScannerFactory::create_default());
            Bytes ont_out{kOntologicalStrategyTag};
            const auto payload = ont_codec.encode(bases, config);
            ont_out.insert(ont_out.end(), payload.begin(), payload.end());
            return ont_out;
        }

        if (prof.strategy != DnaStrategy::short_reads) {
            if (config.low_memory_mode) {
                Bytes pred_out = encode_with_predictor_v5(bases, config, prof.strategy);
                ontology::OntologicalDnaCodec ont_codec(compute::MotifScannerFactory::create_default());
                Bytes ont_out{kOntologicalStrategyTag};
                const auto payload = ont_codec.encode(bases, config);
                ont_out.insert(ont_out.end(), payload.begin(), payload.end());
                return (ont_out.size() < pred_out.size()) ? ont_out : pred_out;
            }
            auto ont_future = std::async(std::launch::async, [&] {
                ontology::OntologicalDnaCodec ont_codec(compute::MotifScannerFactory::create_default());
                Bytes ont_out{kOntologicalStrategyTag};
                const auto payload = ont_codec.encode(bases, config);
                ont_out.insert(ont_out.end(), payload.begin(), payload.end());
                return ont_out;
            });
            Bytes pred_out = encode_with_predictor_v5(bases, config, prof.strategy);
            Bytes ont_out = ont_future.get();
            return (ont_out.size() < pred_out.size()) ? ont_out : pred_out;
        }

        return encode_with_predictor_v5(bases, config, prof.strategy);
    }

    if (!bases.empty() && (config.format_version == 3 || config.format_version == 4)) {
        const auto prof = analyze_genome(bases, config);
        if (prof.strategy == DnaStrategy::repeat_heavy) {
            Bytes result{static_cast<std::uint8_t>(prof.strategy)};
            const auto rep = RepeatDnaCodec::encode(bases, config);
            result.insert(result.end(), rep.begin(), rep.end());
            return result;
        }
        return encode_with_predictor_v3(bases, config, prof.strategy);
    }

    RangeEncoder encoder;
    if (!bases.empty()) {
        PredictorV2 model;
        std::size_t boundary = 0;
        for (std::size_t i = 0; i < bases.size(); ++i) {
            while (boundary < config.record_boundaries.size() && config.record_boundaries[boundary] == i) {
                model.reset();
                ++boundary;
            }
            encoder.put(bases[i], model.predict(bases, i));
            model.observe(bases[i], i);
        }
    }
    return encoder.finish();
}

Bytes decode_dna(const Bytes& encoded, std::size_t count, const DnaConfig& config) {
    validate(config, count);
    if (count && (config.format_version >= 3 && config.format_version <= 5)) {
        if (encoded.empty()) fail("missing DNA strategy header");
        const std::uint8_t tag = encoded[0];
        const ontology::HistoricalSequenceStorePort* active_history =
            config.read_only_history_store ? config.read_only_history_store : config.history_store;

        if (config.format_version == 5 && tag == stream::kStreamOptimizedStrategyTag) {
            auto out = stream::StreamOptimizedDnaCodec::decode_slice(
                encoded.data() + 1, encoded.size() - 1u, count, 0u, count, active_history);
            if (config.history_store && !out.empty()) {
                config.history_store->append_bases(out.data(), out.size());
            }
            return out;
        }

        const Bytes payload(encoded.begin() + 1, encoded.end());
        if (config.format_version == 5 && tag == kOntologicalStrategyTag) {
            auto out = ontology::PersistentHomologyContext::decode_page_ontological(
                payload, count, active_history);
            if (config.history_store && !out.empty()) {
                config.history_store->append_bases(out.data(), out.size());
            }
            return out;
        }
        if (tag > 4) fail("unsupported DNA strategy");
        const auto strategy = static_cast<DnaStrategy>(tag);
        if (strategy == DnaStrategy::repeat_heavy) {
            auto out = RepeatDnaCodec::decode(payload, count, config.format_version);
            if (config.history_store && !out.empty()) {
                config.history_store->append_bases(out.data(), out.size());
            }
            return out;
        }
        RangeDecoder decoder(payload);
        Bytes bases;
        bases.reserve(count);
        std::size_t boundary = 0;
        if (config.format_version == 3) {
            PredictorV3Legacy model(strategy);
            for (std::size_t i = 0; i < count; ++i) {
                while (boundary < config.record_boundaries.size() && config.record_boundaries[boundary] == i) {
                    model.reset();
                    ++boundary;
                }
                const auto b = decoder.get(model.predict(bases, i));
                bases.push_back(static_cast<std::uint8_t>(b));
                model.observe(b, i);
            }
        } else if (config.format_version == 4) {
            PredictorV3 model(strategy);
            for (std::size_t i = 0; i < count; ++i) {
                while (boundary < config.record_boundaries.size() && config.record_boundaries[boundary] == i) {
                    model.reset();
                    ++boundary;
                }
                const auto b = decoder.get(model.predict(bases, i));
                bases.push_back(static_cast<std::uint8_t>(b));
                model.observe(b, i);
            }
        } else {
            ontology::OntologicalPredictorV5 model(strategy);
            for (std::size_t i = 0; i < count; ++i) {
                while (boundary < config.record_boundaries.size() && config.record_boundaries[boundary] == i) {
                    model.reset();
                    ++boundary;
                }
                const auto b = decoder.get(model.predict(bases, i));
                bases.push_back(static_cast<std::uint8_t>(b));
                model.observe(b, i);
            }
        }
        decoder.finish();
        if (config.history_store && !bases.empty()) {
            config.history_store->append_bases(bases.data(), bases.size());
        }
        return bases;
    }

    RangeDecoder decoder(encoded);
    Bytes bases;
    bases.reserve(count);
    if (count && config.format_version == 1) {
        Predictor model;
        for (std::size_t i = 0; i < count; ++i) {
            const auto b = decoder.get(model.predict(bases, i));
            bases.push_back(static_cast<std::uint8_t>(b));
            model.observe(b, i);
        }
    } else if (count) {
        PredictorV2 model;
        std::size_t boundary = 0;
        for (std::size_t i = 0; i < count; ++i) {
            while (boundary < config.record_boundaries.size() && config.record_boundaries[boundary] == i) {
                model.reset();
                ++boundary;
            }
            const auto b = decoder.get(model.predict(bases, i));
            bases.push_back(static_cast<std::uint8_t>(b));
            model.observe(b, i);
        }
    }
    decoder.finish();
    return bases;
}
}

namespace v4zip {
Bytes encode_dna(const Bytes& bases) { return detail::encode_dna(bases, {}); }
Bytes decode_dna(const Bytes& encoded, std::size_t count) { return detail::decode_dna(encoded, count, {}); }
}
