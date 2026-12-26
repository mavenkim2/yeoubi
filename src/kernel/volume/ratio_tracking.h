#pragma once

#include "core/math.h"
#include "kernel/sampling/rng.h"
#include "kernel/volume/volume_iterator.h"

namespace ybi
{

inline float RatioTracking(const DeviceVolume &volume,
                           const Vec3f &origin,
                           const Vec3f &direction,
                           float tMax,
                           RNG &rng)
{
    VolumeIterator iterator(volume);
    if (!iterator.Init(origin, direction, tMax))
        return 1.f;

    float transmittance = 1.f;
    do
    {
        const float minorant = iterator.GetMinorant();
        const float residualMajorant = iterator.GetMajorant() - minorant;
        const float endT = iterator.GetEndT();

        // Integrate the constant part exactly and track only the residual density.
        transmittance *= Exp(-minorant * endT);
        if (transmittance == 0.f)
            return 0.f;
        if (residualMajorant <= 0.f)
            continue;

        float cellT = 0.f;
        for (;;)
        {
            cellT += logf(1.f - rng.Uniform()) / -residualMajorant;
            if (cellT >= endT)
                break;

            transmittance *= 1.f - (iterator.GetDensity(cellT) - minorant) / residualMajorant;

            const float threshold = 0.05f;
            if (transmittance < threshold)
            {
                if (rng.Uniform() >= transmittance / threshold)
                    return 0.f;
                transmittance = threshold;
            }
        }
    } while (iterator.Next());

    return transmittance;
}

} // namespace ybi
