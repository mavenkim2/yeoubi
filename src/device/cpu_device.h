#pragma once

#include "device/device.h"

#ifdef YBI_ENABLE_EMBREE
struct RTCDeviceTy;
using RTCDevice = RTCDeviceTy *;
#endif

namespace ybi
{

struct CPUDeviceKernel : DeviceKernel
{
    void (*function)(void **arguments) = nullptr;

    explicit CPUDeviceKernel(void (*function)(void **arguments)) : function(function) {}
};

struct CPUDevice : Device
{
    size_t totalAllocated;
    size_t bvhTotalAllocated;
    bool supportsClusterBVHs;

    std::unique_ptr<CPUDeviceKernel> kernelMegakernel;

#ifdef YBI_ENABLE_EMBREE
    RTCDevice embreeDevice;
#endif

    explicit CPUDevice(bool createRendererPipeline = true);
    ~CPUDevice() override;
    void WaitIdle() override;
    DeviceBuffer<std::byte> AllocBytes(size_t bytes) override;
    void FreeBytes(DeviceBuffer<std::byte> &buffer) override;
    DeviceBuffer<std::byte> AllocHostBytes(size_t bytes) override;
    void FreeHostBytes(DeviceBuffer<std::byte> &buffer) override;
    DeviceExternalBuffer ImportExternalBuffer(const DisplayBuffer &buffer) override;
    void FreeExternalBuffer(DeviceExternalBuffer &buffer) override;
    DeviceExternalSemaphore ImportExternalSemaphore(const DisplaySemaphore &semaphore) override;
    void FreeExternalSemaphore(DeviceExternalSemaphore &semaphore) override;
    void SignalExternalSemaphore(DeviceExternalSemaphore &semaphore) override;
    BVHHandle BuildTriangleBVH(DataContainer *container, Mesh &mesh) override;
    BVHHandle BuildInstancesBVH(const Array<Instance> &instances,
                                DataContainer *container,
                                const Array<int> &objectToBVHIndex) override;
    std::unique_ptr<DeviceArena> CreateArena() override;
    void CopyToHost(void *dst, void *ptr, size_t size) override;
    void CopyToHostAsync(void *dst, void *ptr, size_t size) override;
    void CopyToDevice(void *dst, const void *ptr, size_t size) override;
    void CopyToDeviceAsync(void *dst, void *ptr, size_t size) override;
    void CopyDeviceToDeviceAsync(void *dst, void *ptr, size_t size) override;
    void Memzero(void *dst, size_t size) override;
    void MemzeroAsync(void *dst, size_t size) override;
    using Device::DispatchKernel;
    bool DispatchKernel(KernelType kernelType,
                        uint32_t numWorkItems,
                        uint32_t blockSize,
                        DeviceBuffer<std::byte> kernelParams) override;
    bool DispatchMegakernel(uint32_t width,
                            uint32_t height,
                            DeviceBuffer<KernelParams> kernelParams) override;

    DeviceTexture CreateTexture(const DeviceTextureInfo &info) override;
    void DestroyTexture(DeviceTexture &texture) override;
    std::unique_ptr<DeviceStream> CreateDeviceStream() override;
    std::shared_ptr<DeviceEvent> CreateDeviceEvent() override;
    using Device::SyncDeviceStream;
    void SyncDeviceStream(DeviceStream *stream = nullptr) override;
    void RecordDeviceEvent(DeviceStream *stream, DeviceEvent &event) override;
    void WaitDeviceEvent(DeviceStream &stream, DeviceEvent &event) override;
    void CopyToDevice3D(DeviceTexture &texture, const DeviceTextureCopyDesc &desc) override;
    void CopyToDevice3DAsync(DeviceStream &stream,
                             DeviceTexture &texture,
                             const DeviceTextureCopyDesc &desc) override;
    void CopyToDevice3DBatchAsync(DeviceStream &stream,
                                  const DeviceTextureBatchCopyDesc *descs,
                                  size_t numDescs) override;
    std::unique_ptr<DeviceKernel> CreateDeviceKernel(const DeviceKernelDesc &desc) override;
    bool CompileKernel(const std::string &source, DeviceModule &deviceModule) override;
    bool RegisterDirectCallables(DeviceModule deviceModule,
                                 const std::vector<std::string> &entryNames,
                                 std::vector<uint32_t> &callableIndices) override;
    std::string GetCallableFunctionSignature() const override;
    std::string GetDirectCallablePrefix() const override;
    void ExecuteKernel(DeviceKernel &kernel, const DeviceKernelLaunchDesc &desc) override;

    void InitializeOptix(bool createRendererPipeline);
    bool CreateOptixPipeline(const std::string &ptx);
    void DestroyOptixPipeline();

    // CLAS BVHs
    bool SupportsClusterBVHs() const override;
    BVHHandle BuildClusterBVH(DataContainer *container,
                              const Mesh &mesh,
                              const MeshletClustersResult &clusterResult) override;
    size_t GetBVHAllocationSize() const override;
    void StartProfiler() const override;
    void StopProfiler() const override;
    void CreatePipeline() override;
    void DestroyPipeline() override;
    bool CreatePipeline(MaterialBackend backend) override;
    DeviceKind GetDeviceKind() const override;
};

} // namespace ybi
