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
        bool intersectVolumes = VolumeRendering(kernelParams, &state, sampleIndex);

        if (!intersectVolumes)
        {
            // TODO: stop hardcoding this
            const Vec3f sky(0.03f, 0.07f, 0.23f);
            state.WriteRadiance(sampleIndex, state.ReadThroughput(sampleIndex) * sky);
            break;
        }
    }
#endif

    // TODO: move this out of here
    const uint32_t pixelIndex = state.ReadPixelIndex(sampleIndex);
    kernelParams.kernelOutput[pixelIndex] = state.ReadRadiance(sampleIndex);
    Accumulate(kernelParams, pixelIndex);
}

} // namespace ybi
