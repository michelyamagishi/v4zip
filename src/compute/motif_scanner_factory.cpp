#include "compute/motif_scanner_factory.hpp"
#include "compute/cpu_motif_scanner.hpp"
#include "compute/vulkan_motif_scanner.hpp"
#if defined(V4ZIP_HAS_METAL)
#include "compute/metal_motif_scanner.hpp"
#endif
#if defined(V4ZIP_HAS_CUDA)
#include "compute/cuda_motif_scanner.hpp"
#endif
#include <chrono>
#include <cstdlib>
#include <string>
#include <vector>

namespace v4zip::compute {

namespace {

bool vulkan_outperforms_cpu(
    const VulkanMotifScannerAdapter& vk,
    const CpuMotifScannerAdapter& cpu) {
    if (!vk.is_available()) return false;
    std::vector<std::uint8_t> probe_dna(32768u, 0u);
    for (std::size_t i = 0; i < probe_dna.size(); ++i) {
        probe_dna[i] = static_cast<std::uint8_t>(((i * 1315423911ull) >> 4u) & 3u);
    }
    for (std::size_t i = 0; i < 8192u; ++i) {
        probe_dna[16384u + i] = ((i % 31u) == 5u) ? ((probe_dna[2048u + i] + 1u) & 3u) : probe_dna[2048u + i];
    }
    PackedDnaSequence packed(probe_dna);
    std::vector<AlignmentCandidate> cands(4096u);
    for (std::size_t i = 0; i < cands.size(); ++i) {
        const auto off = static_cast<std::uint32_t>((i * 3u) % 6144u);
        cands[i] = {16384u + off, 2048u + off, 1024u, static_cast<std::uint8_t>(i & 3u), 0, 0, 0};
    }
    std::vector<AlignmentSpanResult> r_vk, r_cpu;
    vk.evaluate_batch(packed, cands, r_vk);
    cpu.evaluate_batch(packed, cands, r_cpu);

    const auto t0 = std::chrono::steady_clock::now();
    vk.evaluate_batch(packed, cands, r_vk);
    const auto t1 = std::chrono::steady_clock::now();
    cpu.evaluate_batch(packed, cands, r_cpu);
    const auto t2 = std::chrono::steady_clock::now();
    return (t1 - t0) < (t2 - t1);
}

}

std::shared_ptr<const MotifScannerPort> MotifScannerFactory::create_default() {
    const char* env_choice = std::getenv("V4ZIP_BACKEND");
    const std::string forced = env_choice ? std::string(env_choice) : std::string();

    static const auto cpu_instance = std::make_shared<CpuMotifScannerAdapter>();
    if (forced == "cpu") {
        return cpu_instance;
    }
    static const auto vulkan_instance = std::make_shared<VulkanMotifScannerAdapter>();
    if (forced == "vulkan") {
        if (vulkan_instance->is_available()) return vulkan_instance;
        return cpu_instance;
    }
#if defined(V4ZIP_HAS_CUDA)
    if (forced.empty() || forced == "cuda") {
        static const auto cuda_instance = std::make_shared<CudaMotifScannerAdapter>();
        if (cuda_instance->is_available()) return cuda_instance;
    }
#endif
#if defined(V4ZIP_HAS_METAL)
    if (forced.empty() || forced == "metal") {
        static const auto metal_instance = std::make_shared<MetalMotifScannerAdapter>();
        if (metal_instance->is_available()) return metal_instance;
    }
#endif
    static const bool use_vulkan_by_default = vulkan_outperforms_cpu(*vulkan_instance, *cpu_instance);
    if (use_vulkan_by_default) {
        return vulkan_instance;
    }
    return cpu_instance;
}

}
