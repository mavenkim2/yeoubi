#pragma once

#include "core/assert.h"
#include "core/atomic.h"
#include "core/math.h"
#include "core/vec2u.h"
#include "device/cuda_compat.h"
#include "device/device_texture.h"
#include "kernel/film/accumulate.h"
#include "kernel/guiding/vspg_types.h"
#include "kernel/launch/kernel_params.h"
#include "kernel/texture/sampling.h"

namespace ybi
{

// TODO: THIS ONLY WORKS FOR MEGAKERNEL
YBI_GPU void UpdateVSPGPrimaryBuffers(const VSPGBuffers &buffers,
                                  bool firstHitSurface,
                                  bool varianceGuiding,
                                  int pixelIndex,
                                  Vec3f radiance)
{
    Vec2u &counts = buffers.sampleCountBuffer[pixelIndex];
    uint32_t &count = firstHitSurface ? counts.x : counts.y;
    Vec3f *buffer =
        firstHitSurface ? buffers.surfaceContributionBuffer : buffers.volumeContributionBuffer;

    const Vec3f contribution = varianceGuiding ? radiance * radiance : radiance;
    AccumulateSamples(buffer + pixelIndex, count, contribution, 1);
    count++;
}

YBI_GPU float VolumeMajorantScale(float opticalDepth, float volumeScatterProbability)
{
    YBI_ASSERT(opticalDepth != 0.f);
    return Max(1.f, -log1pf(-volumeScatterProbability) / opticalDepth);
}

YBI_GPU float PrimaryVolumeScatterProbability(const KernelParams &params,
                                              uint32_t pixelIndex,
                                              bool varianceGuiding)
{
    const VSPGBuffers &buffers = params.vspgBuffers;

    const Vec2u counts = buffers.sampleCountBuffer[pixelIndex];
    const uint32_t total = counts.x + counts.y;

    if (total == 0)
        return 0.5f;

    const float pVol = float(counts.y) / float(total);
    const float pSurf = 1.f - pVol;

    Vec3f surface = counts.x > 0 ? buffers.surfaceContributionBuffer[pixelIndex] : Vec3f(0.f);

    Vec3f volume = counts.y > 0 ? buffers.volumeContributionBuffer[pixelIndex] : Vec3f(0.f);

    if (varianceGuiding)
    {
        surface = Sqrt(surface);
        volume = Sqrt(volume);
    }

    surface *= pSurf;
    volume *= pVol;

    const float denominator = (surface + volume).MaxComponent();

    return denominator > 0.f ? volume.MaxComponent() / denominator : 0.5f;
}

YBI_GPU float SecondaryVolumeScatterProbability(const KernelParams &params)
{
    return 0.f;
}

YBI_GPU float GetVolumeScatterProbability(const KernelParams &params,
                                          int pixelindex,
                                          bool varianceGuiding,
                                          uint32_t depth)
{
    float prob;
    if (depth == 0)
    {
        prob = PrimaryVolumeScatterProbability(params, pixelindex, varianceGuiding);
    }
    else
    {
        prob = SecondaryVolumeScatterProbability(params);
    }

    return Clamp(prob, 0.001f, 0.999f);
}

} // namespace ybi
