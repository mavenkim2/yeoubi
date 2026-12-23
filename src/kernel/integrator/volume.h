#pragma once

#include "core/frame.h"
#include "core/math.h"
#include "core/vec3f.h"
#include "device/cuda_compat.h"
#include "kernel/launch/kernel_params.h"
#include "kernel/volume_iterator.h"

namespace ybi
{

YBI_GPU float HenyeyGreenstein(float cosTheta, float g)
{
    float denom = 1.f + Sqr(g) + 2.f * g * cosTheta;

    return (1.f - Sqr(g)) / (4.f * YBI_PI * denom * Sqrt(denom));
}

YBI_GPU Vec3f SampleHenyeyGreenstein(const Vec3f &wo, float g, const Vec2f &u)
{
    float cosTheta;
    if (Abs(g) < 1e-3f)
        cosTheta = 1 - 2 * u[0];
    else
        cosTheta = -1 / (2 * g) * (1 + Sqr(g) - Sqr((1 - Sqr(g)) / (1 + g - 2 * g * u[0])));

    float sinTheta = Sqrt(1 - Sqr(cosTheta));
    float phi = YBI_TWO_PI * u[1];

    Vec3f tangent, bitangent;
    BuildOrthonormalBasis(wo, tangent, bitangent);
    OrthonormalBasis basis(tangent, bitangent, wo);

    Vec3f wi = basis.LocalToWorld(Vec3f(sinTheta * Cos(phi), sinTheta * Sin(phi), cosTheta));

    // if (pdf)
    // {
    //     *pdf = HenyeyGreenstein(cosTheta, g);
    // }

    return wi;
}

// TODO: only works on CPU currently
// NOTE: returns false if ray does not intersect the AABB over all volumes, true otherwise
template <typename SampleState>
YBI_GPU bool
VolumeRendering(const KernelParams &params, SampleState *sampleState, uint32_t sampleIndex)
{
    const DeviceVolume &volume = params.scene.volume;

    // y = sigma * e^(-sigma t)
    // F(y) = 1 - e^(-sigma t)
    // t = 1 - e^(-sigma y)
    // ln(1 - t) = -sigmay
    // ln(1-t) / -sigma = y

    const Vec3f rayOrigin = sampleState->ReadRayOrigin(sampleIndex);
    RNG rng = sampleState->ReadRNG(sampleIndex);
    float currentT = sampleState->ReadT(sampleIndex);
    Vec3f rayDirection = sampleState->ReadRayDirection(sampleIndex);

    VolumeIterator iterator(volume.grid, volume.nodes, volume.boundsMin, volume.boundsMax);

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

            float probMass = minorant;

            // NOTE IMPORTANT: this only works when the minorant/majorant are strict bounds

            // Control scatter
            if (u < probMass)
            {
                const float g = .877;
                const Vec3f newRayDirection =
                    SampleHenyeyGreenstein(-rayDirection, g, rng.Uniform2D());

                sampleState->WriteRayOrigin(sampleIndex, iterator.GetGlobalRayPosition(newT));
                sampleState->WriteRayDirection(sampleIndex, newRayDirection);
                scatter = true;

                break;
            }

            float density = iterator.GetDensity(newT);
            probMass = density;

            if (u < probMass)
            {
                // Scatter
                // u /= scatterProb;

                // Sample new ray direction based on phase function
                // TODO: stop hardcoding this
                const float g = .877;
                const Vec3f newRayDirection =
                    SampleHenyeyGreenstein(-rayDirection, g, rng.Uniform2D());

                sampleState->WriteRayOrigin(sampleIndex, iterator.GetGlobalRayPosition(newT));
                sampleState->WriteRayDirection(sampleIndex, newRayDirection);
                scatter = true;

                break;
            }
            else
            {
                // u = (u - scatterProb) / (1 - scatterProb);
                // Null scatter, keep stepping within cell
                cellT = newT;
            }
        }

        if (scatter)
        {
            escaped = false;
            break;
        }
    } while (iterator.Next());

    sampleState->WriteRNG(sampleIndex, rng);
    return !escaped;
}

template <typename SampleState>
YBI_GPU float RatioTracking(const KernelParams &params,
                            SampleState *sampleState,
                            Vec3f rayDirection,
                            float lightT,
                            uint32_t sampleIndex)
{
    const DeviceVolume &volume = params.scene.volume;

    const Vec3f rayOrigin = sampleState->ReadRayOrigin(sampleIndex);
    RNG rng = sampleState->ReadRNG(sampleIndex);

    VolumeIterator iterator(volume.grid, volume.nodes, volume.boundsMin, volume.boundsMax);
    if (!iterator.Init(rayOrigin, rayDirection, lightT))
        return 1.f;

    float transmittance = 1.f;

    do
    {
        float majorant = iterator.GetMajorant();
        float minorant = iterator.GetMinorant();

        float residualMajorant = majorant - minorant;
        float endT = iterator.GetEndT();
        const float controlTransmittance = Exp(-minorant * endT);

        transmittance *= controlTransmittance;

        if (transmittance == 0.f || majorant <= 0.f || residualMajorant <= 0.f)
        {
            continue;
        }

        float cellT = 0.f;

        for (;;)
        {
            float u = rng.Uniform();
            cellT += logf(1 - u) / -residualMajorant;

            if (cellT >= endT)
            {
                break;
            }

            float density = iterator.GetDensity(cellT);

            transmittance *= 1.f - (density - minorant) / residualMajorant;

            const float threshold = 0.05f;

            if (transmittance < threshold)
            {
                float u = rng.Uniform();
                float survivalProbability = transmittance / threshold;

                if (u < transmittance / threshold)
                {
                    transmittance = threshold;
                }
                else
                {
                    transmittance = 0.f;
                    break;
                }
            }
        }

        if (transmittance == 0.f)
            break;

    } while (iterator.Next());

    sampleState->WriteRNG(sampleIndex, rng);
    return transmittance;
}

} // namespace ybi
