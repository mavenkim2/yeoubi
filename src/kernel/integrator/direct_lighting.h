#pragma once

#include "core/assert.h"
#include "core/math.h"
#include "device/cuda_compat.h"
#include "kernel/bsdf/material_dispatch.h"
#include "kernel/volume/hg.h"
#if defined(YBI_ENABLE_PATH_GUIDING)
#include "kernel/guiding/api.h"
#endif
#include "kernel/integrator/mis.h"
#include "kernel/launch/kernel_params.h"
#include "kernel/light/sample.h"
#include "kernel/light/visibility.h"
#include "kernel/state/types.h"

namespace ybi
{

template <typename SampleState>
YBI_GPU void
DirectLighting(const KernelParams &params, SampleState &sampleState, uint32_t sampleIndex)
{
    sampleState.WriteKernelType(sampleIndex, KERNEL_INDIRECT_LIGHTING);

    const DeviceScene &scene = params.scene;
    if (GetLightCount(scene) == 0)
        return;

    const uint32_t materialIndex = sampleState.ReadMaterialIndex(sampleIndex);

    const MaterialHandle &handle = scene.materialHandles[materialIndex];
    const Vec3f position = sampleState.ReadPosition(sampleIndex);
    const Vec3f geometricNormal = sampleState.ReadGeometricNormal(sampleIndex);
    const Vec3f viewDirection = -sampleState.ReadRayDirection(sampleIndex);
    const Vec3f throughput = sampleState.ReadThroughput(sampleIndex);
    Vec3f radiance = sampleState.ReadRadiance(sampleIndex);
    RNG rng = sampleState.ReadRNG(sampleIndex);
    const ClosureEvaluationInfo closureInfo = sampleState.ReadClosureEvaluationInfo(sampleIndex);

    LightSample lightSample;
    if (SampleLight(scene, position, Vec3f(rng.Uniform(), rng.Uniform2D()), lightSample))
    {
        BsdfEvaluationProperties *evaluationProperties = nullptr;
#if defined(YBI_ENABLE_PATH_GUIDING)
        BsdfEvaluationProperties properties;
        evaluationProperties = &properties;
#endif
        float sampledLightBsdfPdf = 0.f;
        const Vec3f sampledLightBsdfWeight = EvaluateMaterial(params,
                                                              handle,
                                                              closureInfo,
                                                              viewDirection,
                                                              lightSample.direction,
                                                              sampledLightBsdfPdf,
                                                              evaluationProperties);
        if (sampledLightBsdfWeight.MaxComponent() != 0.f)
        {
            Vec3f contribution(0.f);
            Vec3f origin, direction;
            float tMax;
            float transmittance = 0.f;
            if (PrepareShadowRay(lightSample, position, geometricNormal, origin, direction, tMax))
                transmittance = TraceTransmittance(params, origin, direction, tMax, rng);
            if (transmittance > 0.f)
            {
                float continuationPdf = sampledLightBsdfPdf;
#if defined(YBI_ENABLE_PATH_GUIDING)
                continuationPdf = GuidingProposalPDF(
                    params.pathGuiding, position, lightSample.direction, sampledLightBsdfPdf);
#endif
                const float misWeight = PowerHeuristic(lightSample.pdf, continuationPdf);
                contribution = throughput * lightSample.radiance * sampledLightBsdfWeight *
                               transmittance * misWeight / lightSample.pdf;
                radiance += contribution;
            }
#if defined(YBI_ENABLE_PATH_GUIDING)
            const int parentRecordIndex = sampleState.ReadRadianceRecordIndex(sampleIndex);
            params.radianceRecorder.RecordDirectSample(position,
                                                       sampleState.ReadShadingNormal(sampleIndex),
                                                       lightSample.direction,
                                                       parentRecordIndex,
                                                       throughput * sampledLightBsdfWeight /
                                                           lightSample.pdf,
                                                       lightSample.pdf,
                                                       lightSample.distance,
                                                       contribution,
                                                       properties);
#endif
        }
    }

    sampleState.WriteRNG(sampleIndex, rng);
    sampleState.WriteRadiance(sampleIndex, radiance);
}

template <typename SampleState>
YBI_GPU void DirectLightingVolume(const KernelParams &params,
                                  SampleState &sampleState,
                                  uint32_t sampleIndex,
                                  float g)
{
    YBI_ASSERT(sampleState.ReadType(sampleIndex) == INTERSECTION_TYPE_VOLUME);
    sampleState.WriteKernelType(sampleIndex, KERNEL_INDIRECT_LIGHTING);
    if (GetLightCount(params.scene) == 0)
        return;

    const Vec3f position = sampleState.ReadPosition(sampleIndex);
    RNG rng = sampleState.ReadRNG(sampleIndex);
    LightSample lightSample;
    if (SampleLight(params.scene, position, Vec3f(rng.Uniform(), rng.Uniform2D()), lightSample))
    {
        // Volume events have no surface normal or origin offset.
        const float tMax = ShadowRayTMax(lightSample.distance);
        const float transmittance =
            TraceTransmittance(params, position, lightSample.direction, tMax, rng);
        if (transmittance > 0.f)
        {
            const Vec3f viewDirection = -sampleState.ReadRayDirection(sampleIndex);
            const float phase = HenyeyGreenstein(Dot(viewDirection, lightSample.direction), g);
            const float misWeight = PowerHeuristic(lightSample.pdf, phase);
            const Vec3f contribution = sampleState.ReadThroughput(sampleIndex) *
                                       lightSample.radiance * phase * transmittance * misWeight /
                                       lightSample.pdf;
            sampleState.WriteRadiance(sampleIndex,
                                      sampleState.ReadRadiance(sampleIndex) + contribution);
        }
    }
    sampleState.WriteRNG(sampleIndex, rng);
}

} // namespace ybi
