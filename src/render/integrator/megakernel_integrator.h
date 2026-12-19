#pragma once

#include "render/integrator/integrator.h"

namespace ybi
{

struct Device;

class MegakernelIntegrator : public Integrator
{
public:
    MegakernelIntegrator(Device *device);
    ~MegakernelIntegrator() override = default;

    bool RenderSamples(const KernelParams &params, Vec2u outputSize) override;

    bool ExportGuidingCells(const std::string &path, std::string *error = nullptr) const override;
    void FinishGuidingTraining() override;

private:
};

} // namespace ybi
