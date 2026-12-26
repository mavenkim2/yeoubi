#pragma once

#include "kernel/backend/cpu/kernel.h"
#include "kernel/backend/cpu/types.h"
#include "kernel/film/accumulate.h"
#include "kernel/integrator/generate_camera_ray.h"
#include "kernel/integrator/intersect.h"
#include "kernel/integrator/terminate_path.h"
#include "kernel/launch/kernel_params.h"
#include "kernel/light/sample.h"
#include "kernel/raytracing/trace.h"
#include "kernel/state/types.h"
#include "kernel/volume/hg.h"

#define YBI_ONLY_USE_NATIVE_MATERIAL
#include "kernel/integrator/direct_lighting.h"
#include "kernel/integrator/indirect_lighting.h"
#include "kernel/integrator/shade_hit.h"
#undef YBI_ONLY_USE_NATIVE_MATERIAL

#ifdef YBI_ENABLE_OPENVDB
#include "kernel/integrator/volume.h"
#endif

namespace ybi
{

YBI_KERNEL Megakernel(MegakernelParams *params)
{
    const uint32_t sampleIndex = 0;
    const KernelParams &kernelParams = *params->params;

    MegakernelSampleState state;
    float closureData[MAX_CLOSURE_SIZE] = {};
    state.closureData = closureData;

    GenerateCameraRay(kernelParams, state, params->outputSize, sampleIndex, params->pixel);

    // TODO: read the phase asymmetry from the volume.
    const float g = 0.877f;
    state.WriteT(sampleIndex, FLOAT_INFINITY);

    for (;;)
    {
        KernelType type = state.ReadKernelType(sampleIndex);

        if (type == KERNEL_FINISHED)
            break;

        switch (type)
        {
            case KERNEL_INTERSECT:
            {
                Intersect(kernelParams, state, sampleIndex);
                break;
            }
            case KERNEL_SHADE_HIT:
            {
                ShadeHit(kernelParams, state, sampleIndex);
                break;
            }
            case KERNEL_DIRECT_LIGHTING:
            {
                if (state.ReadType(sampleIndex) == INTERSECTION_TYPE_VOLUME)
                    DirectLightingVolume(kernelParams, state, sampleIndex, g);
                else
                    DirectLighting(kernelParams, state, sampleIndex);
                break;
            }
            case KERNEL_INDIRECT_LIGHTING:
            {
                if (state.ReadType(sampleIndex) == INTERSECTION_TYPE_VOLUME)
                {
                    RNG rng = state.ReadRNG(sampleIndex);

                    float pdf;
                    const Vec3f rayDirection = state.ReadRayDirection(sampleIndex);
                    const Vec3f newRayDirection =
                        SampleHenyeyGreenstein(-rayDirection, g, rng.Uniform2D(), &pdf);

                    Vec3f volumePosition = state.ReadPosition(sampleIndex);

                    state.WriteRayOrigin(sampleIndex, volumePosition);
                    state.WriteRayDirection(sampleIndex, newRayDirection);
                    state.WritePreviousBsdfPdf(sampleIndex, pdf);
                    state.WritePreviousBsdfFlags(sampleIndex, 0u);
                    state.WritePreviousSurfacePosition(sampleIndex, volumePosition);
                    state.WriteRNG(sampleIndex, rng);
                    state.WriteDepth(sampleIndex, state.ReadDepth(sampleIndex) + 1);
                    state.WriteKernelType(sampleIndex, KERNEL_INTERSECT);
                }
                else
                {
                    IndirectLighting(kernelParams, state, sampleIndex);
                }
                break;
            }
        }
    }

    // TODO: move this out of here
    const uint32_t pixelIndex = state.ReadPixelIndex(sampleIndex);
    // kernelParams.kernelOutput[pixelIndex] = state.ReadRadiance(sampleIndex);
    Accumulate(kernelParams, pixelIndex);
}

} // namespace ybi
