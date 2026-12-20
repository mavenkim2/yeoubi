#include "render/integrator/megakernel_integrator.h"
#include "core/assert.h"
#include "device/device.h"
#include "kernel/launch/kernel_params.h"

namespace ybi
{

MegakernelIntegrator::MegakernelIntegrator(Device *device) : Integrator(device)
{
    kernelParamsBuffer = device->Alloc<KernelParams>(1);
}

MegakernelIntegrator::~MegakernelIntegrator()
{
    if (kernelParamsBuffer)
        device->Free(kernelParamsBuffer);
}

bool MegakernelIntegrator::RenderSamples(const KernelParams &params, Vec2u outputSize)
{
    device->CopyToDevice(
        kernelParamsBuffer.Data(), static_cast<const void *>(&params), sizeof(params));
    return device->DispatchMegakernel(outputSize.x, outputSize.y, kernelParamsBuffer);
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
