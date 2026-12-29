#pragma once

#include "core/math.h"
#include "core/vec3f.h"
#include "device/cuda_compat.h"
#include "device/device_texture.h"
#include "kernel/guiding/vspg.h"
#include "kernel/launch/kernel_params.h"
#include "kernel/sampling/rng.h"
#include "kernel/scene.h"
#include "kernel/state/types.h"
#include "kernel/volume/volume_iterator.h"

namespace ybi
{

template <typename SampleState>
YBI_GPU bool VolumeScatterProbabilityGuiding(const KernelParams &params,
                                             SampleState &sampleState,
                                             uint32_t sampleIndex)
{
    const DeviceVolume &volume = params.scene.volume;

    const Vec3f rayOrigin = sampleState.ReadRayOrigin(sampleIndex);
    RNG rng = sampleState.ReadRNG(sampleIndex);
    float currentT = sampleState.ReadT(sampleIndex);
    const Vec3f rayDirection = sampleState.ReadRayDirection(sampleIndex);
    const uint32_t depth = sampleState.ReadDepth(sampleIndex);

    VolumeIterator iterator(volume);

    if (!iterator.Init(rayOrigin, rayDirection, currentT))
        return false;

    const float volumeDistance = iterator.GetVolumeDistance();

    float transmittance = 1.f;
    float volumeScatterProbability = GetVolumeScatterProbability(params, depth);
    float majorantOpticalDepth = 0.f;

    do
    {
        float majorant = iterator.GetMajorant();
        float endT = iterator.GetEndT();
        majorantOpticalDepth += majorant * endT;

    } while (iterator.Next());

    if (majorantOpticalDepth == 0.f)
        return false;

    const float majorantScale =
        Max(1.f, -logf(1 - volumeScatterProbability) / majorantOpticalDepth);
    majorantOpticalDepth *= majorantScale;
    iterator.Init(rayOrigin, rayDirection, currentT);

    // Reservoir values
    float volumeT = 0.f;
    float reservoirWeightSum = 0.f;
    float reservoirU = rng.Uniform();
    do
    {
        float majorant = iterator.GetMajorant() * majorantScale;
        float endT = iterator.GetEndT();

        if (majorant <= 0.f)
        {
            continue;
        }

        float cellT = 0.f;

        for (;;)
        {
            cellT += logf(1.f - rng.Uniform()) / -majorant;
            if (cellT >= endT)
                break;

            const float density = iterator.GetDensity(cellT);
            const float scatterProb = density / majorant;
            const float weight = transmittance * scatterProb;

            transmittance *= 1.f - scatterProb;
            reservoirWeightSum += weight;

            if (weight == 0.f)
                continue;

            const float reservoirProb = weight / reservoirWeightSum;

            if (reservoirU < reservoirProb)
            {
                reservoirU /= reservoirProb;
                volumeT = iterator.GetGlobalT(cellT);
            }
            else
            {
                reservoirU = (reservoirU - reservoirProb) / (1.f - reservoirProb);
            }

            if (transmittance == 0.f)
            {
                sampleState.WritePosition(sampleIndex, rayOrigin + volumeT * rayDirection);
                sampleState.WriteT(sampleIndex, volumeT);
                sampleState.WriteRNG(sampleIndex, rng);
                return true;
            }
        }
    } while (iterator.Next());

    // If no volume candidate, sample surface
    if (reservoirWeightSum == 0.f)
    {
        sampleState.WriteRNG(sampleIndex, rng);
        return false;
    }

    volumeScatterProbability = Min(volumeScatterProbability / -expm1f(-majorantOpticalDepth), 1.f);

    // Defensive resampling
    const float alpha = 0.75f;
    reservoirWeightSum = alpha * volumeScatterProbability + (1.f - alpha) * reservoirWeightSum;
    const float defensiveVolumeScatterProbability = reservoirWeightSum;
    const float surfaceCandidateWeight =
        alpha * (1.f - volumeScatterProbability) + (1.f - alpha) * transmittance;
    reservoirWeightSum += surfaceCandidateWeight;
    const float reservoirProb = surfaceCandidateWeight / reservoirWeightSum;

    // Update throughput

    // TODO: i don't have a mathematical understanding of why the throughput changes like this.
    // it makes sense that the throughput changes, but why by this?
    IntersectionType type = INTERSECTION_TYPE_VOLUME;
    Vec3f throughput = sampleState.ReadThroughput(sampleIndex);
    if (reservoirU < reservoirProb)
    {
        type = INTERSECTION_TYPE_TRIANGLE;
        throughput *= transmittance / (1.f - defensiveVolumeScatterProbability);
    }
    else
    {
        throughput *= (1.f - transmittance) / defensiveVolumeScatterProbability;

        const Vec3f position = rayOrigin + volumeT * rayDirection;
        sampleState.WritePosition(sampleIndex, position);
        // TODO: do I need this?
        sampleState.WriteT(sampleIndex, volumeT);
    }

    sampleState.WriteRNG(sampleIndex, rng);
    sampleState.WriteThroughput(sampleIndex, throughput);

    return type == INTERSECTION_TYPE_VOLUME;
}

} // namespace ybi
