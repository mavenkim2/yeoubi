#pragma once

#include "kernel/backend/cpu/kernel.h"
#include "kernel/backend/cpu/types.h"
#include "kernel/film/accumulate.h"
#include "kernel/integrator/generate_camera_ray.h"

#define YBI_ONLY_USE_NATIVE_MATERIAL 
#include "kernel/integrator/indirect_lighting.h"
#undef YBI_ONLY_USE_NATIVE_MATERIAL 

#ifdef YBI_ENABLE_OPENVDB
#include "kernel/integrator/volume.h"
#include "kernel/light/visibility.h"
#endif
#include "kernel/launch/kernel_params.h"
#include "kernel/state/types.h"
#include "kernel/volume/hg.h"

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
        const Vec3f rayDirection = state.ReadRayDirection(sampleIndex);
        bool intersectVolumes = VolumeRendering(kernelParams, &state, sampleIndex);

        if (!intersectVolumes)
        {
            // TODO: stop hardcoding this
            const Vec3f sky(0.03f, 0.07f, 0.23f);
            Vec3f radiance = state.ReadRadiance(sampleIndex);
            radiance += state.ReadThroughput(sampleIndex) * sky;
            state.WriteRadiance(sampleIndex, radiance);
            break;
        }

        // TODO: move this volume NEE out and stop hardcoding
        const Vec3f sunDirection = Normalize(Vec3f(0.5826f, 0.7660f, 0.2717f));
        const Vec3f sunRadiance(2.6f, 2.5f, 2.3f);

        RNG rng = state.ReadRNG(sampleIndex);
        const float Tr = TraceTransmittance(
            kernelParams, state.ReadRayOrigin(sampleIndex), sunDirection, FLOAT_INFINITY, rng);
        state.WriteRNG(sampleIndex, rng);
        // TODO: don't hardcode g
        float phase = HenyeyGreenstein(Dot(-rayDirection, sunDirection), .877);

        Vec3f radiance = state.ReadRadiance(sampleIndex);
        radiance += phase * Tr * sunRadiance * state.ReadThroughput(sampleIndex);
        state.WriteRadiance(sampleIndex, radiance);

        // Indirect lighting
        // IndirectLighting(kernelParams, &state, sampleIndex);
    }
#endif

    // TODO: move this out of here
    const uint32_t pixelIndex = state.ReadPixelIndex(sampleIndex);
    kernelParams.kernelOutput[pixelIndex] = state.ReadRadiance(sampleIndex);
    Accumulate(kernelParams, pixelIndex);
}

} // namespace ybi
