#pragma once

#include "core/math.h"
#include "core/vec3f.h"
#include "device/cuda_compat.h"
#include "kernel/bsdf/disney/material.h"
#include "kernel/bsdf/sample.h"
#include "kernel/bsdf/smooth_dielectric.h"
#include "kernel/sampling/mapping.h"

namespace ybi
{

YBI_CPU_GPU float DisneySchlickWeight(float cosine)
{
    const float x = 1.f - Clamp(cosine, 0.f, 1.f);
    return Pow4(x) * x;
}

YBI_CPU_GPU Vec3f EvaluateDisneyDiffuse(
    const Vec3f &baseColor, float roughness, float metallic, float nDotV, float nDotL, float lDotH)
{
    const float fd90 = 0.5f + 2.f * roughness * Sqr(lDotH);
    const float lightScatter = 1.f + (fd90 - 1.f) * DisneySchlickWeight(nDotL);
    const float viewScatter = 1.f + (fd90 - 1.f) * DisneySchlickWeight(nDotV);
    return baseColor * ((1.f - metallic) * YBI_RCP_PI * lightScatter * viewScatter);
}

YBI_CPU_GPU Vec3f EvaluateDisneySheen(
    const Vec3f &baseColor, float sheen, float sheenTint, float metallic, float lDotH)
{
    const float lum = Dot(baseColor, Vec3f(0.3f, 0.6f, 0.1f));
    const Vec3f tint = lum > 0.f ? baseColor / lum : Vec3f(1.f);
    const Vec3f color = Lerp(Vec3f(1.f), tint, sheenTint);
    return color * ((1.f - metallic) * sheen * DisneySchlickWeight(lDotH));
}

YBI_CPU_GPU Vec3f EvaluateDisney(const Vec3f &viewDirection,
                                 const Vec3f &lightDirection,
                                 const DeviceDisneyMaterial &material)
{
    if (viewDirection.z <= 0.f || lightDirection.z <= 0.f || material.metallic >= 1.f)
        return Vec3f(0.f);

    const Vec3f sum = lightDirection + viewDirection;
    const float lDotH = 0.5f * Sqrt(Dot(sum, sum));
    const Vec3f diffuse = EvaluateDisneyDiffuse(material.baseColor,
                                                material.roughness,
                                                material.metallic,
                                                viewDirection.z,
                                                lightDirection.z,
                                                lDotH);
    const Vec3f fuzz = EvaluateDisneySheen(
        material.baseColor, material.sheen, material.sheenTint, material.metallic, lDotH);
    return (diffuse + fuzz) * lightDirection.z;
}

YBI_CPU_GPU float
PDFDisneyDiffuseSheen(const Vec3f &viewDirection, const Vec3f &lightDirection, float metallic)
{
    if (viewDirection.z <= 0.f || lightDirection.z <= 0.f || metallic >= 1.f)
        return 0.f;

    return lightDirection.z * YBI_RCP_PI;
}

YBI_CPU_GPU bool
SampleOcean(const Vec3f &viewDirection, const Vec2f &u, float eta, BsdfSample &sample)
{
    return SampleSmoothDielectricBsdf(
        viewDirection, u.x, 1.f, Vec3f(1.f), eta, BSDF_REFLECTION | BSDF_TRANSMISSION, sample);
}

// NOTE: this is hardcoded for the moana island scene :)
YBI_CPU_GPU bool SampleDisney(const DeviceDisneyMaterial &material,
                              const Vec3f &viewDirection,
                              const Vec2f &u,
                              bool frontFacing,
                              BsdfSample &sample)
{
    sample = BsdfSample{};

    if (material.ocean)
    {
        const float eta = frontFacing ? material.ior : 1.f / material.ior;
        return SampleOcean(viewDirection, u, eta, sample);
    }

    const Vec3f lightDirection = SampleCosineHemisphere(u);
    const float pdf = PDFDisneyDiffuseSheen(viewDirection, lightDirection, material.metallic);
    if (pdf <= 0.f)
        return false;

    const Vec3f fCos = EvaluateDisney(viewDirection, lightDirection, material);
    sample.direction = lightDirection;
    sample.weight = fCos / pdf;
    sample.pdf = pdf;
    sample.eta = 1.f;
    sample.flags = BSDF_REFLECTION | BSDF_DIFFUSE;
    sample.sampledRoughness = 1.f;
    return true;
}

} // namespace ybi
