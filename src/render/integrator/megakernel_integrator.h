#pragma once

#include "core/vec3f.h"
#include "device/device_memory.h"
#include "render/integrator/integrator.h"

#ifdef YBI_ENABLE_OIDN
#include "render/denoiser/denoiser.h"
#endif

namespace ybi
{

struct Device;
struct KernelParams;

class MegakernelIntegrator : public Integrator
{
public:
    MegakernelIntegrator(Device *device, size_t pixelCount);
    ~MegakernelIntegrator() override;
    MegakernelIntegrator(const MegakernelIntegrator &) = delete;
    MegakernelIntegrator &operator=(const MegakernelIntegrator &) = delete;

    bool RenderSamples(const KernelParams &params, Vec2u outputSize) override;

    bool ExportGuidingCells(const std::string &path, std::string *error = nullptr) const override;
    void FinishGuidingTraining() override;

    void DenoiseVSPGBuffers(Vec2u outputSize);

private:
    DeviceBuffer<KernelParams> kernelParamsBuffer;
    DeviceBuffer<Vec3f> surfaceContributionBuffer;
    DeviceBuffer<Vec3f> volumeContributionBuffer;
    DeviceBuffer<float> vspBuffer;

    DeviceBuffer<Vec3f> surfaceAlbedoBuffer;
    DeviceBuffer<Vec3f> surfaceNormalBuffer;
    DeviceBuffer<Vec3f> volumeAlbedoBuffer;
    DeviceBuffer<Vec3f> volumeNormalBuffer;

    DeviceBuffer<Vec2u> sampleCountBuffer;

#ifdef YBI_ENABLE_OIDN
    Denoiser denoiser;
#endif
};

} // namespace ybi
