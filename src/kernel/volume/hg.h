#pragma once

#include "core/frame.h"
#include "core/math.h"
#include "core/vec2f.h"
#include "core/vec3f.h"
#include "device/cuda_compat.h"

namespace ybi
{

YBI_GPU float HenyeyGreenstein(float cosTheta, float g)
{
    float denom = 1.f + Sqr(g) + 2.f * g * cosTheta;

    return (1.f - Sqr(g)) / (4.f * YBI_PI * denom * Sqrt(denom));
}

YBI_GPU Vec3f SampleHenyeyGreenstein(const Vec3f &wo, float g, const Vec2f &u, float *pdf)
{
    float cosTheta;
    if (Abs(g) < 1e-3f)
        cosTheta = 1 - 2 * u[0];
    else
        cosTheta = -1 / (2 * g) * (1 + Sqr(g) - Sqr((1 - Sqr(g)) / (1 + g - 2 * g * u[0])));

    cosTheta = Clamp(cosTheta, -1.f, 1.f);
    float sinTheta = Sqrt(1 - Sqr(cosTheta));
    float phi = YBI_TWO_PI * u[1];

    Vec3f tangent, bitangent;
    BuildOrthonormalBasis(wo, tangent, bitangent);
    OrthonormalBasis basis(tangent, bitangent, wo);

    Vec3f wi = basis.LocalToWorld(Vec3f(sinTheta * Cos(phi), sinTheta * Sin(phi), cosTheta));

    if (pdf)
    {
        *pdf = HenyeyGreenstein(cosTheta, g);
    }

    return wi;
}
} // namespace ybi
