#pragma once

#include "core/frame.h"
#include "core/math.h"
#include "core/vec3f.h"
#include "device/cuda_compat.h"
#include "kernel/launch/kernel_params.h"
#include "kernel/volume_iterator.h"

namespace ybi
{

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
template <typename SampleState>
YBI_GPU void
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
        return;

    for (int steps = 0; steps < 128; steps++)
    {
        float majorant = iterator.GetMajorant();
        float endT = iterator.GetEndT();

        float u = rng.Uniform();

        float cellT = 0.f;
        for (;;)
        {
            // Sample distance
            float t = logf(1 - u) / -majorant;
            float newT = cellT + t;
            if (newT >= endT)
            {
                break;
            }
            float density = iterator.GetDensity(newT);
            float scatterProb = density / majorant;

            if (u < scatterProb)
            {
                // Scatter
                u /= scatterProb;

                // Sample new ray direction based on phase function
                const float g = .877;
                const Vec3f newRayDirection =
                    SampleHenyeyGreenstein(-rayDirection, g, rng.Uniform2D());

                // TODO: write position
                sampleState->WriteRayDirection(sampleIndex, newRayDirection);

                break;
            }
            else
            {
                u = (u - scatterProb) / (1 - scatterProb);
                // Null scatter, keep stepping within cell
                cellT = newT;
            }
        }

        if (!iterator.Next())
        {
            break;
        }
    }

    sampleState->WriteRNG(sampleIndex, rng);
}

} // namespace ybi
