#include "device/cpu_device.h"
#include "core/allocation.h"
#include "core/assert.h"
#include "core/bit.h"
#include "core/thread_context.h"
#include "kernel/backend/cpu/kernel.h"
#include "kernel/backend/cpu/texture_sampling.h"
#include "kernel/backend/cpu/types.h"
#include "scene/scene.h"
#include "tbb/blocked_range2d.h"
#include "tbb/parallel_for.h"
#include <memory>
#if defined(YBI_ENABLE_PATH_GUIDING)
#include "kernel/backend/cpu/guiding/dispatch.h"
#undef YBI_KERNEL
#undef YBI_SHARED
#undef YBI_ITERATE_WORK_ITEMS
#undef YBI_ITERATE_ELEMENTS
#undef YBI_END_ITERATE_WORK_ITEMS
#undef YBI_FIRST_THREAD
#endif
#include "kernel/backend/cpu/megakernel.h"
#include <cstring>

#ifdef YBI_ENABLE_EMBREE
#include <embree4/rtcore.h>
#include <embree4/rtcore_geometry.h>
#include <embree4/rtcore_scene.h>
#endif

namespace ybi
{

struct KernelEntry
{
    const char *name;
    void (*function)(void **arguments);
};

CPUDevice::CPUDevice(bool) : totalAllocated(0), bvhTotalAllocated(0), supportsClusterBVHs(false)
{
    static const KernelEntry entries[] = {
        {"Megakernel", DispatchKernelCPU<MegakernelParams, Megakernel>},
    };

    kernelMegakernel = std::make_unique<CPUDeviceKernel>(entries[0].function);

#ifdef YBI_ENABLE_EMBREE
    embreeDevice = rtcNewDevice(nullptr);
#endif
}

CPUDevice::~CPUDevice()
{
#ifdef YBI_ENABLE_EMBREE
    rtcReleaseDevice(embreeDevice);
#endif
}

std::unique_ptr<DeviceKernel> CPUDevice::CreateDeviceKernel(const DeviceKernelDesc &desc)
{
#if defined(YBI_ENABLE_PATH_GUIDING)
    static const KernelEntry entries[] = {
        {"ReturnRetiredRecordsKernel",
         DispatchKernelCPU<RadianceRecorder, ReturnRetiredRecordsKernel>},

        /************************************************************
         * Kd-tree
         ************************************************************/

        {"InitializePathGuidingSampleIndicesKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, InitializePathGuidingSampleIndicesKernel>},
        {"CollectVMMUpdateNodesKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, CollectVMMUpdateNodesKernel>},
        {"CreateKdTreeNodesKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, CreateKdTreeNodesKernel>},
        {"CreateKdTreeNodeItemsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, CreateKdTreeNodeItemsKernel>},
        {"CopySampleCountDistributionsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, CopySampleCountDistributionsKernel>},
        {"CreateKdTreeWorkItemsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, CreateKdTreeWorkItemsKernel>},
        {"CalculateNodeBoundsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, CalculateNodeBoundsKernel>},
        {"CalculateNodePositionStatisticsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, CalculateNodePositionStatisticsKernel>},
        {"CreateKdTreeReductionWorkItemsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, CreateKdTreeReductionWorkItemsKernel>},
        {"ReduceNodePositionStatisticsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, ReduceNodePositionStatisticsKernel>},
        {"AccumulateNodePositionStatisticsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, AccumulateNodePositionStatisticsKernel>},
        {"SelectNodeSplitsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, SelectNodeSplitsKernel>},
        {"PartitionCountKernel", DispatchKernelCPU<PathGuidingKdTreeParams, PartitionCountKernel>},
        {"PartitionExclusiveScanKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, PartitionExclusiveScanKernel>},
        {"PartitionSamplesKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, PartitionSamplesKernel>},

        /************************************************************
         * Lookahead
         ************************************************************/

        {"UpdateLookaheadCellKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, UpdateLookaheadCellKernel>},
        {"ReduceLookaheadStatisticsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, ReduceLookaheadStatisticsKernel>},
        {"AccumulateLookaheadCellsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, AccumulateLookaheadCellsKernel>},
        {"ShouldSplitGuidingCellKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, ShouldSplitGuidingCellKernel>},
        {"PromoteGuidingCellsKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, PromoteGuidingCellsKernel>},

        /************************************************************
         * VMM
         ************************************************************/

        {"UpdateVMMKernel", DispatchKernelCPU<PathGuidingKdTreeParams, UpdateVMMKernel>},
        {"PartialUpdateVMMKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, PartialUpdateVMMKernel>},
        {"SplitVMMKernel", DispatchKernelCPU<PathGuidingKdTreeParams, SplitVMMKernel>},
        {"MergeVMMKernel", DispatchKernelCPU<PathGuidingKdTreeParams, MergeVMMKernel>},

        /************************************************************
         * Parallax
         ************************************************************/

        {"ReprojectSamplesKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, ReprojectSamplesKernel>},
        {"UpdateComponentDistancesKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, UpdateComponentDistancesKernel>},
        {"ApplyParallaxShiftDispatchKernel",
         DispatchKernelCPU<PathGuidingKdTreeParams, ApplyParallaxShiftDispatchKernel>},
    };
    for (const KernelEntry &entry : entries)
    {
        if (desc.entryName == entry.name)
            return std::make_unique<CPUDeviceKernel>(entry.function);
    }
#endif
    return nullptr;
}

void CPUDevice::ExecuteKernel(DeviceKernel &kernel, const DeviceKernelLaunchDesc &desc)
{
    auto &cpuKernel = static_cast<CPUDeviceKernel &>(kernel);
    YBI_ASSERT(cpuKernel.function && desc.arguments);
    cpuKernel.function(desc.arguments);
}

void CPUDevice::WaitIdle()
{
#if 0
    YBI_ASSERT(false && "CPUDevice::WaitIdle is not implemented yet");
#endif
}

DeviceBuffer<std::byte> CPUDevice::AllocBytes(size_t bytes)
{
    if (bytes == 0)
        return {};
    void *ptr = AlignedAlloc(bytes, 64);
    YBI_ASSERT(ptr);
    if (!ptr)
        return {};
    totalAllocated += bytes;
    return DeviceBuffer<std::byte>(static_cast<std::byte *>(ptr), bytes);
}

void CPUDevice::FreeBytes(DeviceBuffer<std::byte> &buffer)
{
    if (!buffer)
        return;
    YBI_ASSERT(totalAllocated >= buffer.SizeInBytes());
    totalAllocated -= buffer.SizeInBytes();
    AlignedFree(buffer.Data());
    buffer = {};
}

DeviceBuffer<std::byte> CPUDevice::AllocHostBytes(size_t)
{
    YBI_ASSERT(false && "CPUDevice::AllocHost is not implemented yet");
    return {};
}

void CPUDevice::FreeHostBytes(DeviceBuffer<std::byte> &)
{
    YBI_ASSERT(false && "CPUDevice::FreeHost is not implemented yet");
}

DeviceExternalBuffer CPUDevice::ImportExternalBuffer(const DisplayBuffer &)
{
    YBI_ASSERT(false && "CPUDevice::ImportExternalBuffer is not implemented yet");
    return {};
}

void CPUDevice::FreeExternalBuffer(DeviceExternalBuffer &)
{
    YBI_ASSERT(false && "CPUDevice::FreeExternalBuffer is not implemented yet");
}

DeviceExternalSemaphore CPUDevice::ImportExternalSemaphore(const DisplaySemaphore &)
{
    YBI_ASSERT(false && "CPUDevice::ImportExternalSemaphore is not implemented yet");
    return {};
}

void CPUDevice::FreeExternalSemaphore(DeviceExternalSemaphore &)
{
    YBI_ASSERT(false && "CPUDevice::FreeExternalSemaphore is not implemented yet");
}

void CPUDevice::SignalExternalSemaphore(DeviceExternalSemaphore &)
{
    YBI_ASSERT(false && "CPUDevice::SignalExternalSemaphore is not implemented yet");
}

BVHHandle CPUDevice::BuildTriangleBVH(DataContainer *container, Mesh &mesh)
{
#ifdef YBI_ENABLE_EMBREE
    Array<Vec3f> &positions = container->GetMeshPositions(mesh);
    Array<int> &indices = container->GetMeshIndices(mesh);

    // NOTE: padding for embree's simd loads
    positions.Reserve(positions.size() + 1);
    indices.Reserve(indices.size() + 1);

    RTCScene rtScene = rtcNewScene(embreeDevice);
    RTCGeometry geometry = rtcNewGeometry(embreeDevice, RTC_GEOMETRY_TYPE_TRIANGLE);

    rtcSetSharedGeometryBuffer(geometry,
                               RTC_BUFFER_TYPE_VERTEX,
                               0,
                               RTC_FORMAT_FLOAT3,
                               positions.data(),
                               0,
                               sizeof(Vec3f),
                               positions.size());

    rtcSetSharedGeometryBuffer(geometry,
                               RTC_BUFFER_TYPE_INDEX,
                               0,
                               RTC_FORMAT_UINT3,
                               indices.data(),
                               0,
                               sizeof(int) * 3,
                               indices.size() / 3);

    rtcCommitGeometry(geometry);
    rtcAttachGeometry(rtScene, geometry);
    rtcReleaseGeometry(geometry);

    rtcCommitScene(rtScene);

    return BVHHandle(reinterpret_cast<uint64_t>(rtScene));

#else
    YBI_ASSERT(false && "CPUDevice::BuildTriangleBVH currently requires embree.");
    return {};
#endif
}

BVHHandle CPUDevice::BuildInstancesBVH(const Array<Instance> &instances,
                                       DataContainer *container,
                                       const Array<int> &objectToBVHIndex)
{
#ifdef YBI_ENABLE_EMBREE
    RTCScene tlas = rtcNewScene(embreeDevice);
    RTCGeometry geometry = rtcNewGeometry(embreeDevice, RTC_GEOMETRY_TYPE_INSTANCE_ARRAY);

    const Array<BVH> &bvhs = container->GetBVHs(GeometryType::Mesh);

    ScratchArena scratch;
    View<RTCScene> scenes = scratch.arena->PushArray<RTCScene>(bvhs.size());

    for (int i = 0; i < bvhs.size(); i++)
    {
        scenes[i] = reinterpret_cast<RTCScene>(bvhs[i].handle.handle);
    }

    rtcSetGeometryInstancedScenes(geometry, scenes.data(), scenes.size());
    rtcSetGeometryUserData(geometry, const_cast<Instance *>(instances.data()));

    uint32_t *indices = static_cast<uint32_t *>(rtcSetNewGeometryBuffer(
        geometry, RTC_BUFFER_TYPE_INDEX, 0, RTC_FORMAT_UINT, sizeof(uint32_t), instances.size()));

    for (size_t i = 0; i < instances.size(); i++)
    {
        const Instance &instance = instances[i];
        YBI_ASSERT(instance.handle.type == GeometryType::Mesh);

        int bvhIndex = objectToBVHIndex[instance.handle.index];
        YBI_ASSERT(bvhIndex >= 0 && size_t(bvhIndex) < bvhs.size());

        indices[i] = static_cast<uint32_t>(bvhIndex);
    }

    rtcSetSharedGeometryBuffer(geometry,
                               RTC_BUFFER_TYPE_TRANSFORM,
                               0,
                               RTC_FORMAT_FLOAT3X4_ROW_MAJOR,
                               instances.data(),
                               offsetof(Instance, transform),
                               sizeof(Instance),
                               instances.size());

    rtcCommitGeometry(geometry);
    rtcAttachGeometry(tlas, geometry);
    rtcReleaseGeometry(geometry);
    rtcCommitScene(tlas);

    return BVHHandle(reinterpret_cast<uint64_t>(tlas));

    return {};
#else
    YBI_ASSERT(false && "CPUDevice::BuildInstancesBVH currently requires embree.");
    return {};
#endif
}

std::unique_ptr<DeviceArena> CPUDevice::CreateArena()
{
    YBI_ASSERT(false && "CPUDevice::CreateArena is not implemented yet");
    return nullptr;
}

void CPUDevice::CopyToHost(void *dst, void *ptr, size_t size)
{
    if (size == 0)
        return;
    YBI_ASSERT(dst && ptr);
    std::memcpy(dst, ptr, size);
}

void CPUDevice::CopyToHostAsync(void *, void *, size_t)
{
    YBI_ASSERT(false && "CPUDevice::CopyToHostAsync is not implemented yet");
}

void CPUDevice::CopyToDevice(void *dst, const void *ptr, size_t size)
{
    if (size == 0)
        return;
    YBI_ASSERT(dst && ptr);
    std::memcpy(dst, ptr, size);
}

void CPUDevice::CopyToDeviceAsync(void *, void *, size_t)
{
    YBI_ASSERT(false && "CPUDevice::CopyToDeviceAsync is not implemented yet");
}

void CPUDevice::CopyDeviceToDeviceAsync(void *dst, void *ptr, size_t size)
{
    if (size == 0)
        return;
    YBI_ASSERT(dst && ptr);
    std::memcpy(dst, ptr, size);
}

void CPUDevice::Memzero(void *dst, size_t size)
{
    if (size == 0)
        return;
    YBI_ASSERT(dst);
    std::memset(dst, 0, size);
}

void CPUDevice::MemzeroAsync(void *, size_t)
{
    YBI_ASSERT(false && "CPUDevice::MemzeroAsync is not implemented yet");
}

bool CPUDevice::DispatchKernel(KernelType kernelType,
                               uint32_t numWorkItems,
                               uint32_t blockSize,
                               DeviceBuffer<std::byte> kernelParams)
{
    YBI_ASSERT(false && "CPUDevice::DispatchKernel is not implemented yet");
    return false;
}

bool CPUDevice::DispatchMegakernel(uint32_t width,
                                   uint32_t height,
                                   DeviceBuffer<KernelParams> kernelParams)
{
    using Range = tbb::blocked_range2d<uint32_t>;
    const uint32_t blockWidth = 8;

    tbb::parallel_for(Range(0, height, blockWidth, 0, width, blockWidth),
                      [this, width, height, kernelParams](const Range &r) {
                          MegakernelParams params;
                          params.params = kernelParams.Data();
                          params.outputSize = Vec2u(width, height);

                          for (uint32_t y = r.rows().begin(); y < r.rows().end(); ++y)
                          {
                              for (uint32_t x = r.cols().begin(); x < r.cols().end(); ++x)
                              {
                                  params.pixel = Vec2u(x, y);

                                  MegakernelParams *pointer = &params;
                                  void *arguments[] = {&pointer};
                                  kernelMegakernel->function(arguments);
                              }
                          }
                      });

    return true;
}

DeviceTexture CPUDevice::CreateTexture(const DeviceTextureInfo &info)
{
    YBI_ASSERT(info.width > 0);
    YBI_ASSERT(!(info.layers && info.depth));
    YBI_ASSERT(info.mips <= 1);

    const size_t height = Max(1u, info.height);
    const size_t depth = Max(1u, Max(info.layers, info.depth));
    const size_t bytes = size_t(info.width) * height * depth * GetTextureFormatSize(info.format);

    auto buffer = AllocBytes(bytes);
    if (!buffer)
        return {};

    auto descriptor = AllocBytes(sizeof(CPUTexture));
    if (!descriptor)
    {
        FreeBytes(buffer);
        return {};
    }
    const CPUTexture cpuTexture{buffer.Data(), info};
    std::memcpy(descriptor.Data(), &cpuTexture, sizeof(cpuTexture));

    DeviceTexture texture = {};
    texture.array = buffer.Address();
    texture.textureObject = descriptor.Address();
    texture.info = info;

    return texture;
}

void CPUDevice::DestroyTexture(DeviceTexture &texture)
{
    if (!texture.array)
        return;

    const DeviceTextureInfo &info = texture.info;
    const size_t height = Max(1u, info.height);
    const size_t depth = Max(1u, Max(info.layers, info.depth));
    const size_t bytes = size_t(info.width) * height * depth * GetTextureFormatSize(info.format);

    DeviceBuffer<std::byte> descriptor(texture.textureObject, sizeof(CPUTexture));
    FreeBytes(descriptor);
    DeviceBuffer<std::byte> buffer(texture.array, bytes);
    FreeBytes(buffer);
    texture = {};
}

std::unique_ptr<DeviceStream> CPUDevice::CreateDeviceStream()
{
    return nullptr;
}

std::shared_ptr<DeviceEvent> CPUDevice::CreateDeviceEvent()
{
    YBI_ASSERT(false && "CPUDevice::CreateDeviceEvent is not implemented yet");
    return nullptr;
}

void CPUDevice::SyncDeviceStream(DeviceStream *stream)
{
    YBI_ASSERT(stream == nullptr && "CPU device streams are not implemented yet");
}

void CPUDevice::RecordDeviceEvent(DeviceStream *, DeviceEvent &)
{
    YBI_ASSERT(false && "CPUDevice::RecordDeviceEvent is not implemented yet");
}

void CPUDevice::WaitDeviceEvent(DeviceStream &, DeviceEvent &)
{
    YBI_ASSERT(false && "CPUDevice::WaitDeviceEvent is not implemented yet");
}

void CPUDevice::CopyToDevice3D(DeviceTexture &texture, const DeviceTextureCopyDesc &copy)
{
    YBI_ASSERT(copy.depth == 1);
    YBI_ASSERT(copy.srcRowPitch == copy.widthInBytes);
    YBI_ASSERT(copy.dstX == 0 && copy.dstY == 0 && copy.dstZ == 0);
    YBI_ASSERT(copy.widthInBytes ==
               size_t(texture.info.width) * GetTextureFormatSize(texture.info.format));
    YBI_ASSERT(copy.height == texture.info.height);

    std::memcpy(
        reinterpret_cast<void *>(texture.array), copy.src, copy.widthInBytes * copy.height);
}

void CPUDevice::CopyToDevice3DAsync(DeviceStream &, DeviceTexture &, const DeviceTextureCopyDesc &)
{
    YBI_ASSERT(false && "CPUDevice::CopyToDevice3DAsync is not implemented yet");
}

void CPUDevice::CopyToDevice3DBatchAsync(DeviceStream &,
                                         const DeviceTextureBatchCopyDesc *,
                                         size_t)
{
    YBI_ASSERT(false && "CPUDevice::CopyToDevice3DBatchAsync is not implemented yet");
}

bool CPUDevice::CompileKernel(const std::string &, DeviceModule &)
{
    YBI_ASSERT(false && "CPUDevice::CompileKernel is not implemented yet");
    return false;
}

bool CPUDevice::RegisterDirectCallables(DeviceModule,
                                        const std::vector<std::string> &,
                                        std::vector<uint32_t> &)
{
    YBI_ASSERT(false && "CPUDevice::RegisterDirectCallables is not implemented yet");
    return false;
}

std::string CPUDevice::GetCallableFunctionSignature() const
{
    YBI_ASSERT(false && "CPUDevice::GetCallableFunctionSignature is not implemented yet");
    return {};
}

std::string CPUDevice::GetDirectCallablePrefix() const
{
    YBI_ASSERT(false && "CPUDevice::GetDirectCallablePrefix is not implemented yet");
    return {};
}

void CPUDevice::InitializeOptix(bool)
{
    YBI_ASSERT(false && "CPUDevice::InitializeOptix is not implemented yet");
}

bool CPUDevice::CreateOptixPipeline(const std::string &)
{
    YBI_ASSERT(false && "CPUDevice::CreateOptixPipeline is not implemented yet");
    return false;
}

void CPUDevice::DestroyOptixPipeline()
{
    YBI_ASSERT(false && "CPUDevice::DestroyOptixPipeline is not implemented yet");
}

bool CPUDevice::SupportsClusterBVHs() const
{
    return false;
}

BVHHandle CPUDevice::BuildClusterBVH(DataContainer *, const Mesh &, const MeshletClustersResult &)
{
    YBI_ASSERT(false && "CPUDevice::BuildClusterBVH is not implemented yet");
    return {};
}

size_t CPUDevice::GetBVHAllocationSize() const
{
    return 0;
}

void CPUDevice::StartProfiler() const
{
#if 0
    YBI_ASSERT(false && "CPUDevice::StartProfiler is not implemented yet");
#endif
}

void CPUDevice::StopProfiler() const
{
#if 0
    YBI_ASSERT(false && "CPUDevice::StopProfiler is not implemented yet");
#endif
}

void CPUDevice::CreatePipeline()
{
#if 0
    YBI_ASSERT(false && "CPUDevice::CreatePipeline is not implemented yet");
#endif
}

void CPUDevice::DestroyPipeline()
{
    YBI_ASSERT(false && "CPUDevice::DestroyPipeline is not implemented yet");
}

bool CPUDevice::CreatePipeline(MaterialBackend)
{
#if 0
    YBI_ASSERT(false && "CPUDevice::CreatePipeline is not implemented yet");
    return false;
#endif
    return true;
}

DeviceKind CPUDevice::GetDeviceKind() const
{
    return DeviceKind::CPU;
}

} // namespace ybi
