#include "render/integrator/megakernel_integrator.h"
#include "core/assert.h"
#include "device/device.h"
#include "kernel/launch/kernel_params.h"

namespace ybi
{

MegakernelIntegrator::MegakernelIntegrator(Device *device, size_t pixelCount) : Integrator(device)
{
    kernelParamsBuffer = device->Alloc<KernelParams>(1);
    surfaceContributionBuffer = device->Alloc<Vec3f>(pixelCount);
    volumeContributionBuffer = device->Alloc<Vec3f>(pixelCount);
    sampleCountBuffer = device->Alloc<Vec2u>(pixelCount);
}

MegakernelIntegrator::~MegakernelIntegrator()
{
    if (sampleCountBuffer)
        device->Free(sampleCountBuffer);
    if (volumeContributionBuffer)
        device->Free(volumeContributionBuffer);
    if (surfaceContributionBuffer)
        device->Free(surfaceContributionBuffer);
    if (kernelParamsBuffer)
        device->Free(kernelParamsBuffer);
}

bool MegakernelIntegrator::RenderSamples(const KernelParams &params, Vec2u outputSize)
{
    if (params.accumulatedSamples == 0)
        device->Memzero(sampleCountBuffer.Data(), sampleCountBuffer.SizeInBytes());

    KernelParams launchParams = params;
    launchParams.vspgBuffers.surfaceContributionBuffer = surfaceContributionBuffer.Data();
    launchParams.vspgBuffers.volumeContributionBuffer = volumeContributionBuffer.Data();
    launchParams.vspgBuffers.sampleCountBuffer = sampleCountBuffer.Data();
    device->CopyToDevice(kernelParamsBuffer.Data(), &launchParams, sizeof(launchParams));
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
