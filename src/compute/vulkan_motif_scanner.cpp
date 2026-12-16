#include "compute/vulkan_motif_scanner.hpp"
#include "compute/cpu_motif_scanner.hpp"
#include "compute/vulkan_abi.hpp"
#include "compute/vulkan_motif_spirv.hpp"
#include <algorithm>
#include <array>
#include <cstring>
#include <mutex>
#include <string>
#include <vector>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

namespace v4zip::compute {

namespace {

void* open_vulkan_library() noexcept {
#if defined(_WIN32)
    return reinterpret_cast<void*>(::LoadLibraryA("vulkan-1.dll"));
#elif defined(__APPLE__)
    static constexpr std::array<const char*, 4> names{
        "libvulkan.1.dylib",
        "/opt/homebrew/lib/libvulkan.1.dylib",
        "/usr/local/lib/libvulkan.1.dylib",
        "libMoltenVK.dylib"
    };
    for (const char* name : names) {
        if (void* h = ::dlopen(name, RTLD_NOW | RTLD_LOCAL)) return h;
    }
    return nullptr;
#else
    static constexpr std::array<const char*, 2> names{"libvulkan.so.1", "libvulkan.so"};
    for (const char* name : names) {
        if (void* h = ::dlopen(name, RTLD_NOW | RTLD_LOCAL)) return h;
    }
    return nullptr;
#endif
}

void close_vulkan_library(void* handle) noexcept {
    if (!handle) return;
#if defined(_WIN32)
    ::FreeLibrary(reinterpret_cast<HMODULE>(handle));
#else
    ::dlclose(handle);
#endif
}

void* load_symbol(void* handle, const char* name) noexcept {
#if defined(_WIN32)
    return reinterpret_cast<void*>(::GetProcAddress(reinterpret_cast<HMODULE>(handle), name));
#else
    return ::dlsym(handle, name);
#endif
}

}

struct VulkanMotifScannerAdapter::Impl {
    void* lib = nullptr;
    vk::PFN_vkGetInstanceProcAddr get_proc = nullptr;
    vk::PFN_vkDestroyInstance destroy_instance = nullptr;
    vk::PFN_vkDestroyDevice destroy_device = nullptr;
    vk::PFN_vkCreateBuffer create_buffer = nullptr;
    vk::PFN_vkDestroyBuffer destroy_buffer = nullptr;
    vk::PFN_vkGetBufferMemoryRequirements get_buf_reqs = nullptr;
    vk::PFN_vkAllocateMemory alloc_mem = nullptr;
    vk::PFN_vkFreeMemory free_mem = nullptr;
    vk::PFN_vkBindBufferMemory bind_buf_mem = nullptr;
    vk::PFN_vkMapMemory map_mem = nullptr;
    vk::PFN_vkUnmapMemory unmap_mem = nullptr;
    vk::PFN_vkDestroyShaderModule destroy_shader = nullptr;
    vk::PFN_vkDestroyDescriptorSetLayout destroy_dsl = nullptr;
    vk::PFN_vkDestroyPipelineLayout destroy_pl = nullptr;
    vk::PFN_vkDestroyPipeline destroy_pipe = nullptr;
    vk::PFN_vkDestroyDescriptorPool destroy_dp = nullptr;
    vk::PFN_vkUpdateDescriptorSets update_ds = nullptr;
    vk::PFN_vkDestroyCommandPool destroy_cp = nullptr;
    vk::PFN_vkBeginCommandBuffer begin_cb = nullptr;
    vk::PFN_vkEndCommandBuffer end_cb = nullptr;
    vk::PFN_vkCmdBindPipeline cmd_bind_pipe = nullptr;
    vk::PFN_vkCmdBindDescriptorSets cmd_bind_ds = nullptr;
    vk::PFN_vkCmdPushConstants cmd_push = nullptr;
    vk::PFN_vkCmdDispatch cmd_dispatch = nullptr;
    vk::PFN_vkDestroyFence destroy_fence = nullptr;
    vk::PFN_vkResetFences reset_fences = nullptr;
    vk::PFN_vkQueueSubmit queue_submit = nullptr;
    vk::PFN_vkWaitForFences wait_fences = nullptr;

    vk::VkInstance instance = nullptr;
    vk::VkPhysicalDevice phys_dev = nullptr;
    vk::VkDevice device = nullptr;
    vk::VkQueue queue = nullptr;
    vk::VkShaderModule shader = 0;
    vk::VkDescriptorSetLayout dsl = 0;
    vk::VkPipelineLayout pipe_layout = 0;
    vk::VkPipeline pipeline = 0;
    vk::VkDescriptorPool desc_pool = 0;
    vk::VkDescriptorSet desc_set = 0;
    vk::VkCommandPool cmd_pool = 0;
    vk::VkCommandBuffer cmd_buf = nullptr;
    vk::VkFence fence = 0;

    vk::VkPhysicalDeviceMemoryProperties mem_props{};
    AcceleratorMemoryProfile profile{};
    std::string backend_label = "vulkan-compute-gpu";
    std::uint32_t queue_family = 0;
    bool ready = false;
    mutable std::mutex mutex;

    template <typename Fn>
    bool load_fn(Fn& out, const char* name) noexcept {
        out = reinterpret_cast<Fn>(get_proc(instance, name));
        return out != nullptr;
    }

    Impl() {
        lib = open_vulkan_library();
        if (!lib) return;
        get_proc = reinterpret_cast<vk::PFN_vkGetInstanceProcAddr>(load_symbol(lib, "vkGetInstanceProcAddr"));
        if (!get_proc) return;
        auto create_inst = reinterpret_cast<vk::PFN_vkCreateInstance>(get_proc(nullptr, "vkCreateInstance"));
        if (!create_inst) return;

        vk::VkApplicationInfo app{
            vk::VK_STRUCTURE_TYPE_APPLICATION_INFO_VAL, nullptr, "v4zip", 1, "v4zip", 1, vk::VK_API_VERSION_1_0_VAL
        };
        const char* port_ext = "VK_KHR_portability_enumeration";
        vk::VkInstanceCreateInfo ici{
            vk::VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO_VAL, nullptr,
            vk::VK_INSTANCE_CREATE_ENUMERATE_PORTABILITY_BIT_KHR_VAL, &app, 0, nullptr, 1, &port_ext
        };
        if (create_inst(&ici, nullptr, &instance) != vk::VK_SUCCESS_CODE || !instance) {
            ici.flags = 0;
            ici.enabledExtensionCount = 0;
            ici.ppEnabledExtensionNames = nullptr;
            if (create_inst(&ici, nullptr, &instance) != vk::VK_SUCCESS_CODE || !instance) return;
        }

        vk::PFN_vkEnumeratePhysicalDevices enum_devs = nullptr;
        vk::PFN_vkGetPhysicalDeviceProperties get_props = nullptr;
        vk::PFN_vkGetPhysicalDeviceMemoryProperties get_mprops = nullptr;
        vk::PFN_vkGetPhysicalDeviceQueueFamilyProperties get_qprops = nullptr;
        vk::PFN_vkCreateDevice create_dev = nullptr;
        vk::PFN_vkGetDeviceQueue get_queue = nullptr;
        vk::PFN_vkCreateShaderModule create_shader = nullptr;
        vk::PFN_vkCreateDescriptorSetLayout create_dsl = nullptr;
        vk::PFN_vkCreatePipelineLayout create_pl = nullptr;
        vk::PFN_vkCreateComputePipelines create_pipes = nullptr;
        vk::PFN_vkCreateDescriptorPool create_dp = nullptr;
        vk::PFN_vkAllocateDescriptorSets alloc_ds = nullptr;
        vk::PFN_vkCreateCommandPool create_cp = nullptr;
        vk::PFN_vkAllocateCommandBuffers alloc_cb = nullptr;
        vk::PFN_vkCreateFence create_fence = nullptr;

        if (!load_fn(destroy_instance, "vkDestroyInstance") ||
            !load_fn(enum_devs, "vkEnumeratePhysicalDevices") ||
            !load_fn(get_props, "vkGetPhysicalDeviceProperties") ||
            !load_fn(get_mprops, "vkGetPhysicalDeviceMemoryProperties") ||
            !load_fn(get_qprops, "vkGetPhysicalDeviceQueueFamilyProperties") ||
            !load_fn(create_dev, "vkCreateDevice") ||
            !load_fn(destroy_device, "vkDestroyDevice") ||
            !load_fn(get_queue, "vkGetDeviceQueue") ||
            !load_fn(create_buffer, "vkCreateBuffer") ||
            !load_fn(destroy_buffer, "vkDestroyBuffer") ||
            !load_fn(get_buf_reqs, "vkGetBufferMemoryRequirements") ||
            !load_fn(alloc_mem, "vkAllocateMemory") ||
            !load_fn(free_mem, "vkFreeMemory") ||
            !load_fn(bind_buf_mem, "vkBindBufferMemory") ||
            !load_fn(map_mem, "vkMapMemory") ||
            !load_fn(unmap_mem, "vkUnmapMemory") ||
            !load_fn(create_shader, "vkCreateShaderModule") ||
            !load_fn(destroy_shader, "vkDestroyShaderModule") ||
            !load_fn(create_dsl, "vkCreateDescriptorSetLayout") ||
            !load_fn(destroy_dsl, "vkDestroyDescriptorSetLayout") ||
            !load_fn(create_pl, "vkCreatePipelineLayout") ||
            !load_fn(destroy_pl, "vkDestroyPipelineLayout") ||
            !load_fn(create_pipes, "vkCreateComputePipelines") ||
            !load_fn(destroy_pipe, "vkDestroyPipeline") ||
            !load_fn(create_dp, "vkCreateDescriptorPool") ||
            !load_fn(destroy_dp, "vkDestroyDescriptorPool") ||
            !load_fn(alloc_ds, "vkAllocateDescriptorSets") ||
            !load_fn(update_ds, "vkUpdateDescriptorSets") ||
            !load_fn(create_cp, "vkCreateCommandPool") ||
            !load_fn(destroy_cp, "vkDestroyCommandPool") ||
            !load_fn(alloc_cb, "vkAllocateCommandBuffers") ||
            !load_fn(begin_cb, "vkBeginCommandBuffer") ||
            !load_fn(end_cb, "vkEndCommandBuffer") ||
            !load_fn(cmd_bind_pipe, "vkCmdBindPipeline") ||
            !load_fn(cmd_bind_ds, "vkCmdBindDescriptorSets") ||
            !load_fn(cmd_push, "vkCmdPushConstants") ||
            !load_fn(cmd_dispatch, "vkCmdDispatch") ||
            !load_fn(create_fence, "vkCreateFence") ||
            !load_fn(destroy_fence, "vkDestroyFence") ||
            !load_fn(reset_fences, "vkResetFences") ||
            !load_fn(queue_submit, "vkQueueSubmit") ||
            !load_fn(wait_fences, "vkWaitForFences")) {
            return;
        }

        std::uint32_t dev_count = 0;
        if (enum_devs(instance, &dev_count, nullptr) != vk::VK_SUCCESS_CODE || dev_count == 0) return;
        std::vector<vk::VkPhysicalDevice> devs(dev_count);
        if (enum_devs(instance, &dev_count, devs.data()) != vk::VK_SUCCESS_CODE) return;

        vk::VkPhysicalDeviceProperties chosen_props{};
        int best_rank = 0;
        for (auto d : devs) {
            vk::VkPhysicalDeviceProperties p{};
            get_props(d, &p);
            if (p.deviceType == vk::VK_PHYSICAL_DEVICE_TYPE_CPU_VAL) continue;
            int rank = 1;
            if (p.deviceType == vk::VK_PHYSICAL_DEVICE_TYPE_DISCRETE_GPU_VAL) rank = 4;
            else if (p.deviceType == vk::VK_PHYSICAL_DEVICE_TYPE_INTEGRATED_GPU_VAL) rank = 3;
            else if (p.deviceType == vk::VK_PHYSICAL_DEVICE_TYPE_VIRTUAL_GPU_VAL) rank = 2;
            if (rank > best_rank) {
                best_rank = rank;
                phys_dev = d;
                chosen_props = p;
            }
        }
        if (!phys_dev) return;

        get_mprops(phys_dev, &mem_props);
        std::uint64_t local_bytes = 0;
        for (std::uint32_t i = 0; i < mem_props.memoryHeapCount; ++i) {
            if (mem_props.memoryHeaps[i].flags & vk::VK_MEMORY_HEAP_DEVICE_LOCAL_BIT_VAL) {
                local_bytes = std::max<std::uint64_t>(local_bytes, mem_props.memoryHeaps[i].size);
            }
        }
        const bool is_unified = (chosen_props.deviceType == vk::VK_PHYSICAL_DEVICE_TYPE_INTEGRATED_GPU_VAL) ||
                                (mem_props.memoryHeapCount == 1u);
        profile.topology = is_unified ? MemoryTopology::UnifiedHostDevice : MemoryTopology::DiscreteDeviceVram;
        profile.device_total_bytes = local_bytes;
        profile.device_available_bytes = (local_bytes * 3ull) / 4ull;
        profile.max_single_buffer_bytes = chosen_props.limits.maxStorageBufferRange > 0
            ? static_cast<std::uint64_t>(chosen_props.limits.maxStorageBufferRange)
            : 134217728ull;
        chosen_props.deviceName[255] = '\0';
        backend_label = std::string(is_unified ? "vulkan-integrated-gpu:" : "vulkan-discrete-gpu:") + chosen_props.deviceName;

        std::uint32_t qcount = 0;
        get_qprops(phys_dev, &qcount, nullptr);
        if (qcount == 0) return;
        std::vector<vk::VkQueueFamilyProperties> qprops(qcount);
        get_qprops(phys_dev, &qcount, qprops.data());
        bool found_q = false;
        for (std::uint32_t i = 0; i < qcount; ++i) {
            if ((qprops[i].queueFlags & vk::VK_QUEUE_COMPUTE_BIT_VAL) && qprops[i].queueCount > 0) {
                queue_family = i;
                found_q = true;
                break;
            }
        }
        if (!found_q) return;

        const float prio = 1.0f;
        vk::VkDeviceQueueCreateInfo qci{vk::VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO_VAL, nullptr, 0, queue_family, 1, &prio};
#if defined(__APPLE__)
        const char* dev_port_ext = "VK_KHR_portability_subset";
        vk::VkDeviceCreateInfo dci{
            vk::VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO_VAL, nullptr, 0, 1, &qci, 0, nullptr, 1, &dev_port_ext, nullptr
        };
#else
        vk::VkDeviceCreateInfo dci{
            vk::VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO_VAL, nullptr, 0, 1, &qci, 0, nullptr, 0, nullptr, nullptr
        };
#endif
        if (create_dev(phys_dev, &dci, nullptr, &device) != vk::VK_SUCCESS_CODE || !device) {
            dci.enabledExtensionCount = 0;
            dci.ppEnabledExtensionNames = nullptr;
            if (create_dev(phys_dev, &dci, nullptr, &device) != vk::VK_SUCCESS_CODE || !device) return;
        }
        get_queue(device, queue_family, 0, &queue);

        vk::VkShaderModuleCreateInfo smci{
            vk::VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO_VAL, nullptr, 0,
            kVulkanMotifSpirv.size() * sizeof(std::uint32_t), kVulkanMotifSpirv.data()
        };
        if (create_shader(device, &smci, nullptr, &shader) != vk::VK_SUCCESS_CODE) return;

        std::array<vk::VkDescriptorSetLayoutBinding, 4> bindings{};
        for (std::uint32_t b = 0; b < 4; ++b) {
            bindings[b] = {b, vk::VK_DESCRIPTOR_TYPE_STORAGE_BUFFER_VAL, 1, vk::VK_SHADER_STAGE_COMPUTE_BIT_VAL, nullptr};
        }
        vk::VkDescriptorSetLayoutCreateInfo dslci{
            vk::VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO_VAL, nullptr, 0, 4, bindings.data()
        };
        if (create_dsl(device, &dslci, nullptr, &dsl) != vk::VK_SUCCESS_CODE) return;

        vk::VkPushConstantRange pcr{vk::VK_SHADER_STAGE_COMPUTE_BIT_VAL, 0, 16};
        vk::VkPipelineLayoutCreateInfo plci{
            vk::VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO_VAL, nullptr, 0, 1, &dsl, 1, &pcr
        };
        if (create_pl(device, &plci, nullptr, &pipe_layout) != vk::VK_SUCCESS_CODE) return;

        vk::VkComputePipelineCreateInfo cpci{
            vk::VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO_VAL, nullptr, 0,
            {vk::VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO_VAL, nullptr, 0,
             vk::VK_SHADER_STAGE_COMPUTE_BIT_VAL, shader, "main", nullptr},
            pipe_layout, 0, -1
        };
        if (create_pipes(device, 0, 1, &cpci, nullptr, &pipeline) != vk::VK_SUCCESS_CODE) return;

        vk::VkDescriptorPoolSize dps{vk::VK_DESCRIPTOR_TYPE_STORAGE_BUFFER_VAL, 4};
        vk::VkDescriptorPoolCreateInfo dpci{vk::VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO_VAL, nullptr, 0, 1, 1, &dps};
        if (create_dp(device, &dpci, nullptr, &desc_pool) != vk::VK_SUCCESS_CODE) return;

        vk::VkDescriptorSetAllocateInfo dsai{vk::VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO_VAL, nullptr, desc_pool, 1, &dsl};
        if (alloc_ds(device, &dsai, &desc_set) != vk::VK_SUCCESS_CODE) return;

        vk::VkCommandPoolCreateInfo cp_info{
            vk::VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO_VAL, nullptr,
            vk::VK_COMMAND_POOL_CREATE_RESET_COMMAND_BUFFER_BIT_VAL, queue_family
        };
        if (create_cp(device, &cp_info, nullptr, &cmd_pool) != vk::VK_SUCCESS_CODE) return;

        vk::VkCommandBufferAllocateInfo cbai{
            vk::VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO_VAL, nullptr, cmd_pool,
            vk::VK_COMMAND_BUFFER_LEVEL_PRIMARY_VAL, 1
        };
        if (alloc_cb(device, &cbai, &cmd_buf) != vk::VK_SUCCESS_CODE) return;

        vk::VkFenceCreateInfo fci{vk::VK_STRUCTURE_TYPE_FENCE_CREATE_INFO_VAL, nullptr, 0};
        if (create_fence(device, &fci, nullptr, &fence) != vk::VK_SUCCESS_CODE) return;

        ready = true;
    }

    ~Impl() {
        if (device) {
            if (fence && destroy_fence) destroy_fence(device, fence, nullptr);
            if (cmd_pool && destroy_cp) destroy_cp(device, cmd_pool, nullptr);
            if (desc_pool && destroy_dp) destroy_dp(device, desc_pool, nullptr);
            if (pipeline && destroy_pipe) destroy_pipe(device, pipeline, nullptr);
            if (pipe_layout && destroy_pl) destroy_pl(device, pipe_layout, nullptr);
            if (dsl && destroy_dsl) destroy_dsl(device, dsl, nullptr);
            if (shader && destroy_shader) destroy_shader(device, shader, nullptr);
            if (destroy_device) destroy_device(device, nullptr);
        }
        if (instance && destroy_instance) destroy_instance(instance, nullptr);
        close_vulkan_library(lib);
    }

    bool find_host_visible_mem(std::uint32_t type_bits, std::uint32_t& out_idx) const noexcept {
        const vk::VkFlags req = vk::VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT_VAL | vk::VK_MEMORY_PROPERTY_HOST_COHERENT_BIT_VAL;
        for (std::uint32_t pass = 0; pass < 2; ++pass) {
            for (std::uint32_t i = 0; i < mem_props.memoryTypeCount; ++i) {
                if (!(type_bits & (1u << i))) continue;
                const auto flags = mem_props.memoryTypes[i].propertyFlags;
                if ((flags & req) != req) continue;
                if (pass == 0 && !(flags & vk::VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT_VAL)) continue;
                out_idx = i;
                return true;
            }
        }
        return false;
    }

    struct ScopedBuffer {
        const Impl* owner = nullptr;
        vk::VkBuffer buf = 0;
        vk::VkDeviceMemory mem = 0;
        ~ScopedBuffer() {
            if (owner && owner->device) {
                if (buf) owner->destroy_buffer(owner->device, buf, nullptr);
                if (mem) owner->free_mem(owner->device, mem, nullptr);
            }
        }
    };

    bool alloc_buffer(std::size_t byte_len, ScopedBuffer& out, const void* init_data = nullptr) const noexcept {
        out.owner = this;
        vk::VkBufferCreateInfo bci{
            vk::VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO_VAL, nullptr, 0,
            static_cast<vk::VkDeviceSize>(byte_len), vk::VK_BUFFER_USAGE_STORAGE_BUFFER_BIT_VAL,
            vk::VK_SHARING_MODE_EXCLUSIVE_VAL, 0, nullptr
        };
        if (create_buffer(device, &bci, nullptr, &out.buf) != vk::VK_SUCCESS_CODE) return false;
        vk::VkMemoryRequirements reqs{};
        get_buf_reqs(device, out.buf, &reqs);
        std::uint32_t mem_idx = 0;
        if (!find_host_visible_mem(reqs.memoryTypeBits, mem_idx)) return false;
        vk::VkMemoryAllocateInfo mai{vk::VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_INFO_VAL, nullptr, reqs.size, mem_idx};
        if (alloc_mem(device, &mai, nullptr, &out.mem) != vk::VK_SUCCESS_CODE) return false;
        if (bind_buf_mem(device, out.buf, out.mem, 0) != vk::VK_SUCCESS_CODE) return false;
        if (init_data) {
            void* mapped = nullptr;
            if (map_mem(device, out.mem, 0, byte_len, 0, &mapped) != vk::VK_SUCCESS_CODE || !mapped) return false;
            std::memcpy(mapped, init_data, byte_len);
            unmap_mem(device, out.mem);
        }
        return true;
    }
};

VulkanMotifScannerAdapter::VulkanMotifScannerAdapter()
    : impl_(std::make_shared<Impl>()) {}

bool VulkanMotifScannerAdapter::is_available() const noexcept {
    return impl_ && impl_->ready;
}

const char* VulkanMotifScannerAdapter::backend_name() const noexcept {
    if (is_available()) return impl_->backend_label.c_str();
    return "vulkan-compute-gpu";
}

AcceleratorMemoryProfile VulkanMotifScannerAdapter::memory_profile() const noexcept {
    return is_available() ? impl_->profile : AcceleratorMemoryProfile{};
}

void VulkanMotifScannerAdapter::evaluate_batch(
    const PackedDnaSequence& sequence,
    const std::vector<AlignmentCandidate>& candidates,
    std::vector<AlignmentSpanResult>& results) const {
    results.resize(candidates.size());
    if (candidates.empty()) return;

    if (!is_available() || candidates.size() < 512u || sequence.size() > 0xFFFFFFFFull) {
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
        }
        return;
    }

    const auto& fwd = sequence.forward_words();
    const auto& rev = sequence.reverse_words();
    const std::size_t fwd_bytes = fwd.size() * sizeof(std::uint64_t);
    const std::size_t rev_bytes = rev.size() * sizeof(std::uint64_t);
    const std::uint64_t seq_bytes = fwd_bytes + rev_bytes;

    if (fwd_bytes > impl_->profile.max_single_buffer_bytes ||
        (impl_->profile.device_available_bytes > 0 &&
         seq_bytes + 8388608ull > (impl_->profile.device_available_bytes * 7ull) / 10ull)) {
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
        }
        return;
    }

    std::lock_guard<std::mutex> lock(impl_->mutex);
    Impl::ScopedBuffer b_fwd, b_rev, b_cand, b_res;
    const std::uint64_t rem_vram = impl_->profile.device_available_bytes > seq_bytes
        ? (impl_->profile.device_available_bytes - seq_bytes) / 3ull : 33554432ull;
    const std::size_t max_subbatch = std::min<std::size_t>(
        candidates.size(),
        static_cast<std::size_t>(std::max<std::uint64_t>(
            4096ull, std::min<std::uint64_t>({262144ull, rem_vram / 28ull, impl_->profile.max_single_buffer_bytes / 16ull}))));

    if (!impl_->alloc_buffer(fwd_bytes, b_fwd, fwd.data()) ||
        !impl_->alloc_buffer(rev_bytes, b_rev, rev.data()) ||
        !impl_->alloc_buffer(max_subbatch * sizeof(AlignmentCandidate), b_cand) ||
        !impl_->alloc_buffer(max_subbatch * sizeof(AlignmentSpanResult), b_res)) {
        for (std::size_t i = 0; i < candidates.size(); ++i) {
            results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
        }
        return;
    }

    std::array<vk::VkDescriptorBufferInfo, 4> dbi{{
        {b_fwd.buf, 0, vk::VK_WHOLE_SIZE_VAL},
        {b_rev.buf, 0, vk::VK_WHOLE_SIZE_VAL},
        {b_cand.buf, 0, vk::VK_WHOLE_SIZE_VAL},
        {b_res.buf, 0, vk::VK_WHOLE_SIZE_VAL}
    }};
    std::array<vk::VkWriteDescriptorSet, 4> writes{};
    for (std::uint32_t i = 0; i < 4; ++i) {
        writes[i] = {
            vk::VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET_VAL, nullptr, impl_->desc_set,
            i, 0, 1, vk::VK_DESCRIPTOR_TYPE_STORAGE_BUFFER_VAL, nullptr, &dbi[i], nullptr
        };
    }
    impl_->update_ds(impl_->device, 4, writes.data(), 0, nullptr);

    for (std::size_t off = 0; off < candidates.size(); off += max_subbatch) {
        const std::size_t batch_n = std::min<std::size_t>(max_subbatch, candidates.size() - off);
        void* mapped = nullptr;
        if (impl_->map_mem(impl_->device, b_cand.mem, 0, batch_n * sizeof(AlignmentCandidate), 0, &mapped) != vk::VK_SUCCESS_CODE || !mapped) {
            for (std::size_t i = off; i < off + batch_n; ++i) results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
            continue;
        }
        std::memcpy(mapped, candidates.data() + off, batch_n * sizeof(AlignmentCandidate));
        impl_->unmap_mem(impl_->device, b_cand.mem);

        vk::VkCommandBufferBeginInfo cbbi{
            vk::VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO_VAL, nullptr,
            vk::VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT_VAL, nullptr
        };
        const std::array<std::uint32_t, 4> pc{{
            static_cast<std::uint32_t>(sequence.size() & 0xFFFFFFFFull),
            static_cast<std::uint32_t>(sequence.size() >> 32u),
            static_cast<std::uint32_t>(batch_n),
            0u
        }};
        if (impl_->begin_cb(impl_->cmd_buf, &cbbi) != vk::VK_SUCCESS_CODE) {
            for (std::size_t i = off; i < off + batch_n; ++i) results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
            continue;
        }
        impl_->cmd_bind_pipe(impl_->cmd_buf, vk::VK_PIPELINE_BIND_POINT_COMPUTE_VAL, impl_->pipeline);
        impl_->cmd_bind_ds(impl_->cmd_buf, vk::VK_PIPELINE_BIND_POINT_COMPUTE_VAL, impl_->pipe_layout, 0, 1, &impl_->desc_set, 0, nullptr);
        impl_->cmd_push(impl_->cmd_buf, impl_->pipe_layout, vk::VK_SHADER_STAGE_COMPUTE_BIT_VAL, 0, 16, pc.data());
        impl_->cmd_dispatch(impl_->cmd_buf, static_cast<std::uint32_t>((batch_n + 63u) / 64u), 1, 1);

        vk::VkSubmitInfo si{vk::VK_STRUCTURE_TYPE_SUBMIT_INFO_VAL, nullptr, 0, nullptr, nullptr, 1, &impl_->cmd_buf, 0, nullptr};
        const bool ok = (impl_->end_cb(impl_->cmd_buf) == vk::VK_SUCCESS_CODE) &&
                        (impl_->reset_fences(impl_->device, 1, &impl_->fence) == vk::VK_SUCCESS_CODE) &&
                        (impl_->queue_submit(impl_->queue, 1, &si, impl_->fence) == vk::VK_SUCCESS_CODE) &&
                        (impl_->wait_fences(impl_->device, 1, &impl_->fence, 1u, 30000000000ull) == vk::VK_SUCCESS_CODE) &&
                        (impl_->map_mem(impl_->device, b_res.mem, 0, batch_n * sizeof(AlignmentSpanResult), 0, &mapped) == vk::VK_SUCCESS_CODE) &&
                        (mapped != nullptr);
        if (ok) {
            std::memcpy(results.data() + off, mapped, batch_n * sizeof(AlignmentSpanResult));
            impl_->unmap_mem(impl_->device, b_res.mem);
        } else {
            for (std::size_t i = off; i < off + batch_n; ++i) results[i] = evaluate_single_candidate_cpu(sequence, candidates[i]);
        }
    }
}

}
