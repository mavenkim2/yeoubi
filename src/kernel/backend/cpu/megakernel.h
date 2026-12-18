#pragma once

#include "kernel/backend/cpu/kernel.h"
#include "kernel/integrator/volume.h"
#include "kernel/launch/kernel_params.h"

namespace ybi
{

YBI_KERNEL Megakernel(KernelParams *params)
{
    const uint32_t sampleIndex = 0;
    MegakernelSampleState state;

    for (uint32_t depth = 0; depth < params->maxDepth; depth++)
    {
        VolumeRendering(*params, &state, sampleIndex);
    }
}

} // namespace ybi
