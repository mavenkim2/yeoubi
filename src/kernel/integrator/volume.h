#pragma once

#include "core/frame.h"
#include "core/math.h"
#include "core/vec3f.h"
#include "device/cuda_compat.h"
#include "kernel/launch/kernel_params.h"
#include "kernel/volume/volume_iterator.h"

namespace ybi
{

// TODO: only works on CPU currently
template <typename SampleState>
YBI_GPU bool
VolumeRendering(const KernelParams &params, SampleState &sampleState, uint32_t sampleIndex)
{
    const DeviceVolume &volume = params.scene.volume;

    // y = sigma * e^(-sigma t)
    // F(y) = 1 - e^(-sigma t)
    // t = 1 - e^(-sigma y)
    // ln(1 - t) = -sigmay
    // ln(1-t) / -sigma = y

    const Vec3f rayOrigin = sampleState.ReadRayOrigin(sampleIndex);
    RNG rng = sampleState.ReadRNG(sampleIndex);
    float currentT = sampleState.ReadT(sampleIndex);
    const Vec3f rayDirection = sampleState.ReadRayDirection(sampleIndex);

    VolumeIterator iterator(volume);

    if (!iterator.Init(rayOrigin, rayDirection, currentT))
        return false;

    bool escaped = true;
    do
    {
        float majorant = iterator.GetMajorant();
        float minorant = iterator.GetMinorant();
        float endT = iterator.GetEndT();

        if (majorant <= 0.f)
        {
            continue;
        }

        float cellT = 0.f;

        bool scatter = false;
        for (;;)
        {
            float u = rng.Uniform();
            // Sample distance
            float t = logf(1 - u) / -majorant;
            float newT = cellT + t;
            if (newT >= endT)
            {
                break;
            }
            u = rng.Uniform() * majorant;

            if (u < minorant || u < iterator.GetDensity(newT))
            {
                const Vec3f position = rayOrigin + iterator.GetGlobalT(newT) * rayDirection;
                sampleState.WritePosition(sampleIndex, position);
                scatter = true;
                break;
            }
            cellT = newT;
        }

        if (scatter)
        {
            escaped = false;
            break;
        }
    } while (iterator.Next());

    sampleState.WriteRNG(sampleIndex, rng);
    return !escaped;
}

} // namespace ybi
