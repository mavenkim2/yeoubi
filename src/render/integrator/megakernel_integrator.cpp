#include "render/integrator/megakernel_integrator.h"
#include "core/assert.h"
#include "kernel/launch/kernel_params.h"

namespace ybi
{

MegakernelIntegrator::MegakernelIntegrator(Device *device) : Integrator(device) {}

bool MegakernelIntegrator::RenderSamples(const KernelParams &params, Vec2u outputSize)
{
    return true;
}

bool MegakernelIntegrator::ExportGuidingCells(const std::string &path, std::string *error) const
{
    YBI_ERROR(0, "Path guiding not supported yet in megakernel integrator\n");
    return false;
}

void MegakernelIntegrator::FinishGuidingTraining()
{
    YBI_ERROR(0, "Path guiding not supported yet in megakernel integrator\n");
}

} // namespace ybi
