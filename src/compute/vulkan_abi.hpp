#pragma once
#include <cstddef>
#include <cstdint>

#if defined(_WIN32)
#define V4ZIP_VKAPI_PTR __stdcall
#else
#define V4ZIP_VKAPI_PTR
#endif

namespace v4zip::compute::vk {

using VkFlags = std::uint32_t;
using VkBool32 = std::uint32_t;
using VkDeviceSize = std::uint64_t;
using VkResult = std::int32_t;

using VkInstance = struct VkInstance_T*;
using VkPhysicalDevice = struct VkPhysicalDevice_T*;
using VkDevice = struct VkDevice_T*;
using VkQueue = struct VkQueue_T*;
using VkCommandBuffer = struct VkCommandBuffer_T*;

using VkDeviceMemory = std::uint64_t;
using VkBuffer = std::uint64_t;
using VkShaderModule = std::uint64_t;
using VkDescriptorSetLayout = std::uint64_t;
using VkPipelineLayout = std::uint64_t;
using VkPipelineCache = std::uint64_t;
using VkPipeline = std::uint64_t;
using VkDescriptorPool = std::uint64_t;
using VkDescriptorSet = std::uint64_t;
using VkCommandPool = std::uint64_t;
using VkFence = std::uint64_t;

inline constexpr VkResult VK_SUCCESS_CODE = 0;
inline constexpr std::uint32_t VK_API_VERSION_1_0_VAL = (1u << 22);
inline constexpr std::uint32_t VK_QUEUE_COMPUTE_BIT_VAL = 0x00000002u;
inline constexpr std::uint32_t VK_MEMORY_PROPERTY_DEVICE_LOCAL_BIT_VAL = 0x00000001u;
inline constexpr std::uint32_t VK_MEMORY_PROPERTY_HOST_VISIBLE_BIT_VAL = 0x00000002u;
inline constexpr std::uint32_t VK_MEMORY_PROPERTY_HOST_COHERENT_BIT_VAL = 0x00000004u;
inline constexpr std::uint32_t VK_MEMORY_HEAP_DEVICE_LOCAL_BIT_VAL = 0x00000001u;
inline constexpr std::uint32_t VK_BUFFER_USAGE_STORAGE_BUFFER_BIT_VAL = 0x00000020u;
inline constexpr std::uint32_t VK_SHARING_MODE_EXCLUSIVE_VAL = 0u;
inline constexpr std::uint32_t VK_DESCRIPTOR_TYPE_STORAGE_BUFFER_VAL = 7u;
inline constexpr std::uint32_t VK_SHADER_STAGE_COMPUTE_BIT_VAL = 0x00000020u;
inline constexpr std::uint32_t VK_PIPELINE_BIND_POINT_COMPUTE_VAL = 1u;
inline constexpr std::uint32_t VK_COMMAND_BUFFER_LEVEL_PRIMARY_VAL = 0u;
inline constexpr std::uint32_t VK_COMMAND_BUFFER_USAGE_ONE_TIME_SUBMIT_BIT_VAL = 0x00000001u;
inline constexpr std::uint32_t VK_COMMAND_POOL_CREATE_RESET_COMMAND_BUFFER_BIT_VAL = 0x00000002u;
inline constexpr std::uint32_t VK_PHYSICAL_DEVICE_TYPE_INTEGRATED_GPU_VAL = 1u;
inline constexpr std::uint32_t VK_PHYSICAL_DEVICE_TYPE_DISCRETE_GPU_VAL = 2u;
inline constexpr std::uint32_t VK_PHYSICAL_DEVICE_TYPE_VIRTUAL_GPU_VAL = 3u;
inline constexpr std::uint32_t VK_PHYSICAL_DEVICE_TYPE_CPU_VAL = 4u;
inline constexpr std::uint32_t VK_INSTANCE_CREATE_ENUMERATE_PORTABILITY_BIT_KHR_VAL = 0x00000001u;
inline constexpr std::uint64_t VK_WHOLE_SIZE_VAL = ~0ull;

inline constexpr std::int32_t VK_STRUCTURE_TYPE_APPLICATION_INFO_VAL = 0;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_INSTANCE_CREATE_INFO_VAL = 1;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_DEVICE_QUEUE_CREATE_INFO_VAL = 2;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_DEVICE_CREATE_INFO_VAL = 3;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_SUBMIT_INFO_VAL = 4;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_MEMORY_ALLOCATE_INFO_VAL = 5;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_FENCE_CREATE_INFO_VAL = 8;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_BUFFER_CREATE_INFO_VAL = 12;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_SHADER_MODULE_CREATE_INFO_VAL = 16;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_PIPELINE_SHADER_STAGE_CREATE_INFO_VAL = 18;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_COMPUTE_PIPELINE_CREATE_INFO_VAL = 29;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_PIPELINE_LAYOUT_CREATE_INFO_VAL = 30;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_DESCRIPTOR_SET_LAYOUT_CREATE_INFO_VAL = 32;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_DESCRIPTOR_POOL_CREATE_INFO_VAL = 33;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_DESCRIPTOR_SET_ALLOCATE_INFO_VAL = 34;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_WRITE_DESCRIPTOR_SET_VAL = 35;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_COMMAND_POOL_CREATE_INFO_VAL = 39;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_COMMAND_BUFFER_ALLOCATE_INFO_VAL = 40;
inline constexpr std::int32_t VK_STRUCTURE_TYPE_COMMAND_BUFFER_BEGIN_INFO_VAL = 42;

struct VkApplicationInfo {
    std::int32_t sType;
    const void* pNext;
    const char* pApplicationName;
    std::uint32_t applicationVersion;
    const char* pEngineName;
    std::uint32_t engineVersion;
    std::uint32_t apiVersion;
};

struct VkInstanceCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    const VkApplicationInfo* pApplicationInfo;
    std::uint32_t enabledLayerCount;
    const char* const* ppEnabledLayerNames;
    std::uint32_t enabledExtensionCount;
    const char* const* ppEnabledExtensionNames;
};

struct VkExtent3D { std::uint32_t width, height, depth; };

struct VkQueueFamilyProperties {
    VkFlags queueFlags;
    std::uint32_t queueCount;
    std::uint32_t timestampValidBits;
    VkExtent3D minImageTransferGranularity;
};

struct VkMemoryType { VkFlags propertyFlags; std::uint32_t heapIndex; };
struct VkMemoryHeap { VkDeviceSize size; VkFlags flags; };

struct VkPhysicalDeviceMemoryProperties {
    std::uint32_t memoryTypeCount;
    VkMemoryType memoryTypes[32];
    std::uint32_t memoryHeapCount;
    VkMemoryHeap memoryHeaps[16];
};

struct VkPhysicalDeviceLimits {
    std::uint32_t maxImageDimension1D, maxImageDimension2D, maxImageDimension3D, maxImageDimensionCube, maxImageArrayLayers;
    std::uint32_t maxTexelBufferElements, maxUniformBufferRange, maxStorageBufferRange, maxPushConstantsSize;
    std::uint32_t maxMemoryAllocationCount, maxSamplerAllocationCount;
    VkDeviceSize bufferImageGranularity, sparseAddressSpaceSize;
    std::uint32_t maxBoundDescriptorSets, maxPerStageDescriptorSamplers, maxPerStageDescriptorUniformBuffers;
    std::uint32_t maxPerStageDescriptorStorageBuffers, maxPerStageDescriptorSampledImages, maxPerStageDescriptorStorageImages;
    std::uint32_t maxPerStageDescriptorInputAttachments, maxPerStageResources;
    std::uint32_t maxDescriptorSetSamplers, maxDescriptorSetUniformBuffers, maxDescriptorSetUniformBuffersDynamic;
    std::uint32_t maxDescriptorSetStorageBuffers, maxDescriptorSetStorageBuffersDynamic;
    std::uint32_t maxDescriptorSetSampledImages, maxDescriptorSetStorageImages, maxDescriptorSetInputAttachments;
    std::uint32_t maxVertexInputAttributes, maxVertexInputBindings, maxVertexInputAttributeOffset, maxVertexInputBindingStride;
    std::uint32_t maxVertexOutputComponents, maxTessellationGenerationLevel, maxTessellationPatchSize;
    std::uint32_t maxTessellationControlPerVertexInputComponents, maxTessellationControlPerVertexOutputComponents;
    std::uint32_t maxTessellationControlPerPatchOutputComponents, maxTessellationControlTotalOutputComponents;
    std::uint32_t maxTessellationEvaluationInputComponents, maxTessellationEvaluationOutputComponents;
    std::uint32_t maxGeometryShaderInvocations, maxGeometryInputComponents, maxGeometryOutputComponents;
    std::uint32_t maxGeometryOutputVertices, maxGeometryTotalOutputComponents;
    std::uint32_t maxFragmentInputComponents, maxFragmentOutputAttachments, maxFragmentDualSrcAttachments, maxFragmentCombinedOutputResources;
    std::uint32_t maxComputeSharedMemorySize;
    std::uint32_t maxComputeWorkGroupCount[3];
    std::uint32_t maxComputeWorkGroupInvocations;
    std::uint32_t maxComputeWorkGroupSize[3];
    std::uint8_t trailing_pad[256];
};

struct VkPhysicalDeviceSparseProperties { VkBool32 flags[5]; };

struct VkPhysicalDeviceProperties {
    std::uint32_t apiVersion;
    std::uint32_t driverVersion;
    std::uint32_t vendorID;
    std::uint32_t deviceID;
    std::uint32_t deviceType;
    char deviceName[256];
    std::uint8_t pipelineCacheUUID[16];
    VkPhysicalDeviceLimits limits;
    VkPhysicalDeviceSparseProperties sparseProperties;
};

struct VkDeviceQueueCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    std::uint32_t queueFamilyIndex;
    std::uint32_t queueCount;
    const float* pQueuePriorities;
};

struct VkDeviceCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    std::uint32_t queueCreateInfoCount;
    const VkDeviceQueueCreateInfo* pQueueCreateInfos;
    std::uint32_t enabledLayerCount;
    const char* const* ppEnabledLayerNames;
    std::uint32_t enabledExtensionCount;
    const char* const* ppEnabledExtensionNames;
    const void* pEnabledFeatures;
};

struct VkBufferCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    VkDeviceSize size;
    VkFlags usage;
    std::uint32_t sharingMode;
    std::uint32_t queueFamilyIndexCount;
    const std::uint32_t* pQueueFamilyIndices;
};

struct VkMemoryRequirements {
    VkDeviceSize size;
    VkDeviceSize alignment;
    std::uint32_t memoryTypeBits;
};

struct VkMemoryAllocateInfo {
    std::int32_t sType;
    const void* pNext;
    VkDeviceSize allocationSize;
    std::uint32_t memoryTypeIndex;
};

struct VkShaderModuleCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    std::size_t codeSize;
    const std::uint32_t* pCode;
};

struct VkDescriptorSetLayoutBinding {
    std::uint32_t binding;
    std::uint32_t descriptorType;
    std::uint32_t descriptorCount;
    VkFlags stageFlags;
    const void* pImmutableSamplers;
};

struct VkDescriptorSetLayoutCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    std::uint32_t bindingCount;
    const VkDescriptorSetLayoutBinding* pBindings;
};

struct VkPushConstantRange {
    VkFlags stageFlags;
    std::uint32_t offset;
    std::uint32_t size;
};

struct VkPipelineLayoutCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    std::uint32_t setLayoutCount;
    const VkDescriptorSetLayout* pSetLayouts;
    std::uint32_t pushConstantRangeCount;
    const VkPushConstantRange* pPushConstantRanges;
};

struct VkPipelineShaderStageCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    VkFlags stage;
    VkShaderModule module;
    const char* pName;
    const void* pSpecializationInfo;
};

struct VkComputePipelineCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    VkPipelineShaderStageCreateInfo stage;
    VkPipelineLayout layout;
    VkPipeline basePipelineHandle;
    std::int32_t basePipelineIndex;
};

struct VkDescriptorPoolSize { std::uint32_t type; std::uint32_t descriptorCount; };

struct VkDescriptorPoolCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    std::uint32_t maxSets;
    std::uint32_t poolSizeCount;
    const VkDescriptorPoolSize* pPoolSizes;
};

struct VkDescriptorSetAllocateInfo {
    std::int32_t sType;
    const void* pNext;
    VkDescriptorPool descriptorPool;
    std::uint32_t descriptorSetCount;
    const VkDescriptorSetLayout* pSetLayouts;
};

struct VkDescriptorBufferInfo {
    VkBuffer buffer;
    VkDeviceSize offset;
    VkDeviceSize range;
};

struct VkWriteDescriptorSet {
    std::int32_t sType;
    const void* pNext;
    VkDescriptorSet dstSet;
    std::uint32_t dstBinding;
    std::uint32_t dstArrayElement;
    std::uint32_t descriptorCount;
    std::uint32_t descriptorType;
    const void* pImageInfo;
    const VkDescriptorBufferInfo* pBufferInfo;
    const void* pTexelBufferView;
};

struct VkCommandPoolCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    std::uint32_t queueFamilyIndex;
};

struct VkCommandBufferAllocateInfo {
    std::int32_t sType;
    const void* pNext;
    VkCommandPool commandPool;
    std::uint32_t level;
    std::uint32_t commandBufferCount;
};

struct VkCommandBufferBeginInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
    const void* pInheritanceInfo;
};

struct VkSubmitInfo {
    std::int32_t sType;
    const void* pNext;
    std::uint32_t waitSemaphoreCount;
    const void* pWaitSemaphores;
    const VkFlags* pWaitDstStageMask;
    std::uint32_t commandBufferCount;
    const VkCommandBuffer* pCommandBuffers;
    std::uint32_t signalSemaphoreCount;
    const void* pSignalSemaphores;
};

struct VkFenceCreateInfo {
    std::int32_t sType;
    const void* pNext;
    VkFlags flags;
};

using PFN_vkVoidFunction = void (V4ZIP_VKAPI_PTR*)();
using PFN_vkGetInstanceProcAddr = PFN_vkVoidFunction (V4ZIP_VKAPI_PTR*)(VkInstance, const char*);
using PFN_vkCreateInstance = VkResult (V4ZIP_VKAPI_PTR*)(const VkInstanceCreateInfo*, const void*, VkInstance*);
using PFN_vkDestroyInstance = void (V4ZIP_VKAPI_PTR*)(VkInstance, const void*);
using PFN_vkEnumeratePhysicalDevices = VkResult (V4ZIP_VKAPI_PTR*)(VkInstance, std::uint32_t*, VkPhysicalDevice*);
using PFN_vkGetPhysicalDeviceProperties = void (V4ZIP_VKAPI_PTR*)(VkPhysicalDevice, VkPhysicalDeviceProperties*);
using PFN_vkGetPhysicalDeviceMemoryProperties = void (V4ZIP_VKAPI_PTR*)(VkPhysicalDevice, VkPhysicalDeviceMemoryProperties*);
using PFN_vkGetPhysicalDeviceQueueFamilyProperties = void (V4ZIP_VKAPI_PTR*)(VkPhysicalDevice, std::uint32_t*, VkQueueFamilyProperties*);
using PFN_vkCreateDevice = VkResult (V4ZIP_VKAPI_PTR*)(VkPhysicalDevice, const VkDeviceCreateInfo*, const void*, VkDevice*);
using PFN_vkDestroyDevice = void (V4ZIP_VKAPI_PTR*)(VkDevice, const void*);
using PFN_vkGetDeviceQueue = void (V4ZIP_VKAPI_PTR*)(VkDevice, std::uint32_t, std::uint32_t, VkQueue*);
using PFN_vkCreateBuffer = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, const VkBufferCreateInfo*, const void*, VkBuffer*);
using PFN_vkDestroyBuffer = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkBuffer, const void*);
using PFN_vkGetBufferMemoryRequirements = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkBuffer, VkMemoryRequirements*);
using PFN_vkAllocateMemory = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, const VkMemoryAllocateInfo*, const void*, VkDeviceMemory*);
using PFN_vkFreeMemory = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkDeviceMemory, const void*);
using PFN_vkBindBufferMemory = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, VkBuffer, VkDeviceMemory, VkDeviceSize);
using PFN_vkMapMemory = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, VkDeviceMemory, VkDeviceSize, VkDeviceSize, VkFlags, void**);
using PFN_vkUnmapMemory = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkDeviceMemory);
using PFN_vkCreateShaderModule = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, const VkShaderModuleCreateInfo*, const void*, VkShaderModule*);
using PFN_vkDestroyShaderModule = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkShaderModule, const void*);
using PFN_vkCreateDescriptorSetLayout = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, const VkDescriptorSetLayoutCreateInfo*, const void*, VkDescriptorSetLayout*);
using PFN_vkDestroyDescriptorSetLayout = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkDescriptorSetLayout, const void*);
using PFN_vkCreatePipelineLayout = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, const VkPipelineLayoutCreateInfo*, const void*, VkPipelineLayout*);
using PFN_vkDestroyPipelineLayout = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkPipelineLayout, const void*);
using PFN_vkCreateComputePipelines = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, VkPipelineCache, std::uint32_t, const VkComputePipelineCreateInfo*, const void*, VkPipeline*);
using PFN_vkDestroyPipeline = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkPipeline, const void*);
using PFN_vkCreateDescriptorPool = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, const VkDescriptorPoolCreateInfo*, const void*, VkDescriptorPool*);
using PFN_vkDestroyDescriptorPool = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkDescriptorPool, const void*);
using PFN_vkAllocateDescriptorSets = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, const VkDescriptorSetAllocateInfo*, VkDescriptorSet*);
using PFN_vkUpdateDescriptorSets = void (V4ZIP_VKAPI_PTR*)(VkDevice, std::uint32_t, const VkWriteDescriptorSet*, std::uint32_t, const void*);
using PFN_vkCreateCommandPool = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, const VkCommandPoolCreateInfo*, const void*, VkCommandPool*);
using PFN_vkDestroyCommandPool = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkCommandPool, const void*);
using PFN_vkAllocateCommandBuffers = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, const VkCommandBufferAllocateInfo*, VkCommandBuffer*);
using PFN_vkBeginCommandBuffer = VkResult (V4ZIP_VKAPI_PTR*)(VkCommandBuffer, const VkCommandBufferBeginInfo*);
using PFN_vkEndCommandBuffer = VkResult (V4ZIP_VKAPI_PTR*)(VkCommandBuffer);
using PFN_vkCmdBindPipeline = void (V4ZIP_VKAPI_PTR*)(VkCommandBuffer, std::uint32_t, VkPipeline);
using PFN_vkCmdBindDescriptorSets = void (V4ZIP_VKAPI_PTR*)(VkCommandBuffer, std::uint32_t, VkPipelineLayout, std::uint32_t, std::uint32_t, const VkDescriptorSet*, std::uint32_t, const std::uint32_t*);
using PFN_vkCmdPushConstants = void (V4ZIP_VKAPI_PTR*)(VkCommandBuffer, VkPipelineLayout, VkFlags, std::uint32_t, std::uint32_t, const void*);
using PFN_vkCmdDispatch = void (V4ZIP_VKAPI_PTR*)(VkCommandBuffer, std::uint32_t, std::uint32_t, std::uint32_t);
using PFN_vkCreateFence = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, const VkFenceCreateInfo*, const void*, VkFence*);
using PFN_vkDestroyFence = void (V4ZIP_VKAPI_PTR*)(VkDevice, VkFence, const void*);
using PFN_vkResetFences = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, std::uint32_t, const VkFence*);
using PFN_vkQueueSubmit = VkResult (V4ZIP_VKAPI_PTR*)(VkQueue, std::uint32_t, const VkSubmitInfo*, VkFence);
using PFN_vkWaitForFences = VkResult (V4ZIP_VKAPI_PTR*)(VkDevice, std::uint32_t, const VkFence*, VkBool32, std::uint64_t);

}
