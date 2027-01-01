#include "render/integrator/megakernel_integrator.h"
#include "core/assert.h"
#include "core/thread_context.h"
#include "device/device.h"
#include "kernel/guiding/vspg.h"
#include "kernel/launch/kernel_params.h"
#include <algorithm>
#include <cstdlib>
#include <tbb/blocked_range2d.h>
#include <tbb/parallel_for.h>

#ifdef YBI_ENABLE_OIDN
#include "render/denoiser/denoiser.h"
#endif

namespace ybi
{

MegakernelIntegrator::MegakernelIntegrator(Device *device, size_t pixelCount, Denoiser *denoiser)
    : Integrator(device), denoiser(denoiser)
{
    kernelParamsBuffer = device->Alloc<KernelParams>(1);
    surfaceContributionBuffer = device->Alloc<Vec3f>(pixelCount);
    volumeContributionBuffer = device->Alloc<Vec3f>(pixelCount);
    vspBuffer = device->Alloc<float>(pixelCount);
    surfaceAlbedoBuffer = device->Alloc<Vec3f>(pixelCount);
    surfaceNormalBuffer = device->Alloc<Vec3f>(pixelCount);
    volumeAlbedoBuffer = device->Alloc<Vec3f>(pixelCount);
    volumeNormalBuffer = device->Alloc<Vec3f>(pixelCount);
    sampleCountBuffer = device->Alloc<Vec2u>(pixelCount);
}

MegakernelIntegrator::~MegakernelIntegrator()
{
    if (sampleCountBuffer)
        device->Free(sampleCountBuffer);
    if (volumeNormalBuffer)
        device->Free(volumeNormalBuffer);
    if (volumeAlbedoBuffer)
        device->Free(volumeAlbedoBuffer);
    if (surfaceNormalBuffer)
        device->Free(surfaceNormalBuffer);
    if (surfaceAlbedoBuffer)
        device->Free(surfaceAlbedoBuffer);
    if (vspBuffer)
        device->Free(vspBuffer);
    if (volumeContributionBuffer)
        device->Free(volumeContributionBuffer);
    if (surfaceContributionBuffer)
        device->Free(surfaceContributionBuffer);
    if (kernelParamsBuffer)
        device->Free(kernelParamsBuffer);
}

bool MegakernelIntegrator::RenderSamples(const KernelParams &params, Vec2u outputSize)
{
    const uint32_t spp = params.accumulatedSamples;
    if (spp == 0)
    {
        device->Memzero(sampleCountBuffer.Data(), sampleCountBuffer.SizeInBytes());
        device->Memzero(surfaceContributionBuffer.Data(), surfaceContributionBuffer.SizeInBytes());
        device->Memzero(volumeContributionBuffer.Data(), volumeContributionBuffer.SizeInBytes());
        device->Memzero(surfaceAlbedoBuffer.Data(), surfaceAlbedoBuffer.SizeInBytes());
        device->Memzero(surfaceNormalBuffer.Data(), surfaceNormalBuffer.SizeInBytes());
        device->Memzero(volumeAlbedoBuffer.Data(), volumeAlbedoBuffer.SizeInBytes());
        device->Memzero(volumeNormalBuffer.Data(), volumeNormalBuffer.SizeInBytes());
        std::fill_n(vspBuffer.Data(), vspBuffer.Count(), 0.5f);
    }
#ifdef YBI_ENABLE_OIDN
    else if (denoiser && (spp & (spp - 1)) == 0)
    {
        DenoiseVSPGBuffers(outputSize);
    }
#endif

    KernelParams launchParams = params;
    launchParams.vspgBuffers.surfaceContributionBuffer = surfaceContributionBuffer.Data();
    launchParams.vspgBuffers.volumeContributionBuffer = volumeContributionBuffer.Data();
    launchParams.vspgBuffers.sampleCountBuffer = sampleCountBuffer.Data();
    launchParams.vspgBuffers.vspBuffer = vspBuffer.Data();
    launchParams.vspgBuffers.surfaceAlbedoBuffer = surfaceAlbedoBuffer.Data();
    launchParams.vspgBuffers.surfaceNormalBuffer = surfaceNormalBuffer.Data();
    launchParams.vspgBuffers.volumeAlbedoBuffer = volumeAlbedoBuffer.Data();
    launchParams.vspgBuffers.volumeNormalBuffer = volumeNormalBuffer.Data();
    device->CopyToDevice(kernelParamsBuffer.Data(), &launchParams, sizeof(launchParams));
    return device->DispatchMegakernel(outputSize.x, outputSize.y, kernelParamsBuffer);
}

void MegakernelIntegrator::DenoiseVSPGBuffers(Vec2u outputSize)
{
    // TODO: this is CPU only
#ifdef YBI_ENABLE_OIDN
    using Range = tbb::blocked_range2d<uint32_t>;

    if (device->GetDeviceKind() != DeviceKind::CPU)
        std::abort();

    ScratchArena scratch;

    View<float> pVol = scratch.arena->PushArray<float>(outputSize.x * outputSize.y);
    View<Vec3f> denoisedSurfaceContributionBuffer =
        scratch.arena->PushArray<Vec3f>(outputSize.x * outputSize.y);
    View<Vec3f> denoisedVolumeContributionBuffer =
        scratch.arena->PushArray<Vec3f>(outputSize.x * outputSize.y);
    View<float> denoisedPVolBuffer = scratch.arena->PushArray<float>(outputSize.x * outputSize.y);

    tbb::parallel_for(
        Range(0, outputSize.y, 8, 0, outputSize.x, 8), [this, outputSize, &pVol](const Range &r) {
            for (uint32_t y = r.rows().begin(); y < r.rows().end(); ++y)
            {
                for (uint32_t x = r.cols().begin(); x < r.cols().end(); ++x)
                {
                    Vec2u sampleCount = sampleCountBuffer.Data()[y * outputSize.x + x];
                    pVol.data()[y * outputSize.x + x] =
                        float(sampleCount.y) / float(sampleCount.x + sampleCount.y);
                }
            }
        });

    denoiser->Denoise(surfaceContributionBuffer.Data(),
                      denoisedSurfaceContributionBuffer.data(),
                      surfaceAlbedoBuffer.Data(),
                      surfaceNormalBuffer.Data(),
                      outputSize.x,
                      outputSize.y);

    denoiser->Denoise(volumeContributionBuffer.Data(),
                      denoisedVolumeContributionBuffer.data(),
                      volumeAlbedoBuffer.Data(),
                      volumeNormalBuffer.Data(),
                      outputSize.x,
                      outputSize.y);

    denoiser->Denoise(pVol.data(), denoisedPVolBuffer.data(), outputSize.x, outputSize.y);

    // Calculate VSP upfront
    // TODO: should execute on Device instead of CPU only

    tbb::parallel_for(Range(0, outputSize.y, 8, 0, outputSize.x, 8),
                      [this,
                       outputSize,
                       denoisedSurfaceContributionBuffer,
                       denoisedVolumeContributionBuffer,
                       denoisedPVolBuffer](const Range &r) {
                          for (uint32_t y = r.rows().begin(); y < r.rows().end(); ++y)
                          {
                              for (uint32_t x = r.cols().begin(); x < r.cols().end(); ++x)
                              {
                                  const uint32_t pixelIndex = y * outputSize.x + x;
                                  float vsp = PrimaryVolumeScatterProbability(
                                      denoisedSurfaceContributionBuffer[pixelIndex],
                                      denoisedVolumeContributionBuffer[pixelIndex],
                                      denoisedPVolBuffer[pixelIndex],
                                      true);
                                  vspBuffer.Data()[pixelIndex] = vsp;
                              }
                          }
                      });

#else
#endif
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
