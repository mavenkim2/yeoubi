#pragma once

#include "device/device_memory.h"
#include "render/integrator/integrator.h"

namespace ybi
{

struct Device;
struct KernelParams;

class MegakernelIntegrator : public Integrator
{
public:
    MegakernelIntegrator(Device *device);
    ~MegakernelIntegrator() override;
    MegakernelIntegrator(const MegakernelIntegrator &) = delete;
    MegakernelIntegrator &operator=(const MegakernelIntegrator &) = delete;

    bool RenderSamples(const KernelParams &params, Vec2u outputSize) override;

    bool ExportGuidingCells(const std::string &path, std::string *error = nullptr) const override;
    void FinishGuidingTraining() override;

private:
    DeviceBuffer<KernelParams> kernelParamsBuffer;
};

} // namespace ybi
