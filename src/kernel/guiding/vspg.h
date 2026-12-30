#pragma once

#include "core/assert.h"
#include "core/math.h"
#include "device/cuda_compat.h"
#include "kernel/launch/kernel_params.h"

namespace ybi
{

YBI_GPU float VolumeMajorantScale(float opticalDepth, float volumeScatterProbability)
{
    YBI_ASSERT(opticalDepth != 0.f);
    return Max(1.f, -log1pf(-volumeScatterProbability) / opticalDepth);
}

YBI_GPU float PrimaryVolumeScatterProbability(const KernelParams &params)
{
    float vsp = 0.5f;
    return vsp;
}

YBI_GPU float SecondaryVolumeScatterProbability(const KernelParams &params)
{
    return 0.f;
}

YBI_GPU float GetVolumeScatterProbability(const KernelParams &params, uint32_t depth)
{
    float prob;
    if (depth == 0)
    {
        prob = PrimaryVolumeScatterProbability(params);
    }
    else
    {
        prob = SecondaryVolumeScatterProbability(params);
    }

    return Clamp(prob, 0.001f, 0.999f);
}

} // namespace ybi
