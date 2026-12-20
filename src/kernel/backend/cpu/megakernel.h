#pragma once

#include "kernel/backend/cpu/kernel.h"
#include "kernel/backend/cpu/types.h"
#include "kernel/integrator/generate_camera_ray.h"
#include "kernel/integrator/volume.h"
#include "kernel/launch/kernel_params.h"
#include "kernel/state/types.h"

namespace ybi
{

YBI_KERNEL Megakernel(MegakernelParams *params)
{
    const uint32_t sampleIndex = 0;
    const KernelParams &kernelParams = *params->params;

    MegakernelSampleState state;

    printf("chungus: %u %u\n", params->pixel.x, params->pixel.y);
#if 0
    GenerateCameraRay(kernelParams, state, params->outputSize, 0, params->pixel);

    for (uint32_t depth = 0; depth < kernelParams.maxDepth; depth++)
    {
        VolumeRendering(kernelParams, &state, sampleIndex);
    }
#endif
}

} // namespace ybi
