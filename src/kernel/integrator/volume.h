#pragma once

#include "core/frame.h"
#include "core/math.h"
#include "core/vec3f.h"
#include "device/cuda_compat.h"
#include "kernel/launch/kernel_params.h"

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
    // y = sigma * e^(-sigma t)
    // F(y) = 1 - e^(-sigma t)
    // t = 1 - e^(-sigma y)
    // ln(1 - t) = -sigmay
    // ln(1-t) / -sigma = y

    // TODO: somehow get these
    float majorant;
    float endT;

    RNG rng = sampleState->ReadRNG(sampleIndex);
    float currentT = sampleState->ReadT(sampleIndex);
    Vec3f rayDirection = sampleState->ReadRayDirection(sampleIndex);

    float u = rng.Uniform();

    for (;;)
    {
        // Sample distance
        float t = logf(1 - u) / -majorant;
        float newT = currentT + t;
        if (newT >= endT)
        {
            break;
        }
        float density = 0.f; // somehow query density
        float scatterProb = density / majorant;

        if (u < scatterProb)
        {
            // Scatter
            u /= scatterProb;

            // Sample new ray direction based on phase function
            // const float g = .877;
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
            currentT = newT;
        }
    }

    sampleState->WriteRNG(sampleIndex, rng);
}

} // namespace ybi
