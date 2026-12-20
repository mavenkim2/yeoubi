#pragma once

#include "kernel/backend/cpu/kernel.h"
#include "kernel/backend/cpu/types.h"
#include "kernel/film/accumulate.h"
#include "kernel/integrator/generate_camera_ray.h"
#ifdef YBI_ENABLE_OPENVDB
#include "kernel/integrator/volume.h"
#endif
#include "kernel/launch/kernel_params.h"
#include "kernel/state/types.h"

namespace ybi
{

YBI_KERNEL Megakernel(MegakernelParams *params)
{
    const uint32_t sampleIndex = 0;
    const KernelParams &kernelParams = *params->params;

    MegakernelSampleState state;

    GenerateCameraRay(kernelParams, state, params->outputSize, sampleIndex, params->pixel);

#ifdef YBI_ENABLE_OPENVDB
    state.WriteT(sampleIndex, FLOAT_INFINITY);
    for (uint32_t depth = 0; depth < kernelParams.maxDepth; depth++)
    {
        VolumeRendering(kernelParams, &state, sampleIndex);
    }
#endif

    // TODO: move this out of here
    const uint32_t pixelIndex = state.ReadPixelIndex(sampleIndex);
    kernelParams.kernelOutput[pixelIndex] = state.ReadRadiance(sampleIndex);
    Accumulate(kernelParams, pixelIndex);
}

} // namespace ybi
