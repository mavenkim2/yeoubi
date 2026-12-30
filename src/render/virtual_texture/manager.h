#pragma once

#include "core/array.h"
#include "core/ring_buffer.h"
#include "core/tbb_helpers.h"
#include "device/device_memory.h"
#include "device/device_texture.h"
#include "render/virtual_texture/file.h"
#include "kernel/texture/types.h"
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace ybi
{

struct Device;
struct DeviceEvent;
struct DeviceKernel;
struct DeviceStream;
struct DeviceTexture;
struct DisplayDevice;
struct KernelParams;

struct PageAllocationInfo
{
    uint32_t textureIndex;
    uint32_t tileX;
    uint32_t tileY;
    uint32_t mip;

    DeviceTexture texture{};
    uint32_t pool;
    uint32_t layer;
    uint32_t lruIndex;
};

struct PageUploadCompletion
{
    uint32_t lruIndex;
};

// NOTE: instantiated once at startup
struct TextureDescriptor
{
    uint32_t pageDescriptorOffset;
    std::string tileFilename;
    VirtualTextureFileHeader tileFileHeader = {};
    Array<VirtualTexturePageEntry> pageEntries;
};

// NOTE: 1 to 1 with CPU page descriptors
struct LRUNode
{
    uint64_t textureObject;
    uint32_t pagePoolIndex;
    uint32_t layer;

    uint32_t pageDescriptorIndex;

    uint32_t lruPrev;
    uint32_t lruNext;
};

struct PagePool
{
    DeviceTexture texture{};
    Array<uint32_t> freeList;
    int lruIndexStart;
};

class VirtualTextureManager
{
    Device *device;
    DisplayDevice *displayDevice;

    DeviceBuffer<FeedbackRequest> feedback;

    std::unordered_map<std::string, uint32_t> filenameToDescriptorMap;

    // LRU
    Array<LRUNode> lruNodes;
    int lruHead;
    int lruTail;

    Array<PagePool> pagePools;
    Array<PageDescriptor> pageDescriptors;
    Array<TextureDescriptor> textureDescriptors;
    Array<uint32_t> udimTextureIndices;
    Array<DeviceTextureDescriptor> hostTextureDescriptors;
    size_t totalPhysicalAllocation;
    size_t physicalAllocationLimit;
    int pageSize;
    uint32_t feedbackCapacity;
    uint64_t residencyRevision = 0;

    // Device
    std::unique_ptr<DeviceKernel> updatePageDescriptors;
    DeviceBuffer<DeviceTextureDescriptor> deviceTextureDescriptors;
    DeviceBuffer<DeviceTexture> deviceTexturePools;
    DeviceBuffer<PageDescriptor> devicePageDescriptors;
    std::vector<DeviceBuffer<uint32_t>> pageDescriptorBits;
    std::vector<DeviceBuffer<FeedbackRequest>> hostPinnedFeedbackRequests;
    std::vector<DeviceBuffer<PageDescriptorUpdateRequest>> hostPinnedUpdateRequests;
    std::vector<DeviceBuffer<PageDescriptorUpdateRequest>> deviceUpdateRequests;

    // Synchronization
    AsyncJob feedbackJob;
    TaskPool uploadPool;
    std::vector<std::unique_ptr<DeviceStream>> uploadStreams;
    std::unordered_set<uint32_t> pendingPageUploads;
    RingBuffer<FeedbackRequest> ringBufferFeedbackRequests;
    RingBuffer<PageAllocationInfo> ringBufferPageAllocationInfos2;
    RingBuffer<PageAllocationInfo> ringBufferPageAllocationInfos;
    RingBuffer<PageUploadCompletion> ringBufferPageUploadCompletions;
    RingBuffer<PageDescriptorUpdateRequest> ringBufferUpdateRequests;

    int CalculatePageDescriptorIndex(uint32_t textureIndex,
                                     uint32_t tileX,
                                     uint32_t tileY,
                                     uint32_t mip) const;
    void UnlinkLRU(int entryIndex);
    void LinkLRU(int index);
    bool AllocatePage(uint32_t textureIndex, uint32_t &poolIndex, uint32_t &layer);

    void ProcessFeedback(Arena *arena,
                         View<PageUploadCompletion> completions,
                         View<FeedbackRequest> requests,
                         Array<PageAllocationInfo> &allocationInfos,
                         Array<PageDescriptorUpdateRequest> &updateRequests);

    void LoadPages(std::shared_ptr<DeviceEvent> pageTableUpdatesDone);

public:
    VirtualTextureManager(Arena &arena, Device *device, DisplayDevice *displayDevice);
    ~VirtualTextureManager();
    MaterialTextureHandle
    AddTexture(const std::vector<std::pair<std::string, uint32_t>> &filenames);
    void Finalize();
    void Update(KernelParams *params);
    void UpdateSync(KernelParams *params);
    void UpdateParams(KernelParams *params);
    void CopyFeedback();
    uint64_t GetResidencyRevision() const
    {
        return residencyRevision;
    }
};

} // namespace ybi
