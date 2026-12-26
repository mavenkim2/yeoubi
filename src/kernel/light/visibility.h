#pragma once

#include "kernel/launch/kernel_params.h"
#include "kernel/light/types.h"
#include "kernel/raytracing/ray_offset.h"
#include "kernel/raytracing/trace.h"
#include "kernel/sampling/rng.h"
#if defined(YBI_ENABLE_OPENVDB) && !defined(__CUDACC__)
#include "kernel/volume/ratio_tracking.h"
#endif

namespace ybi
{

YBI_GPU float ShadowRayTMax(float distance)
{
    return distance == FLOAT_INFINITY ? 1.0e30f : distance * (1.f - 1e-4f);
}

YBI_GPU bool PrepareShadowRay(const LightSample &sample,
                              const Vec3f &position,
                              const Vec3f &geometricNormal,
                              Vec3f &shadowOrigin,
                              Vec3f &shadowDirection,
                              float &shadowTMax)
{
    const Vec3f shadowNormal =
        Dot(sample.direction, geometricNormal) >= 0.f ? geometricNormal : -geometricNormal;

    shadowOrigin = OffsetRayOrigin(position, shadowNormal);
    shadowDirection = sample.direction;
    float shadowDistance = sample.distance;
    if (sample.distance != FLOAT_INFINITY)
    {
        const Vec3f shadowToLight = sample.direction * sample.distance + (position - shadowOrigin);
        shadowDistance = Length(shadowToLight);
        if (shadowDistance == 0.f)
            return false;
        shadowDirection = shadowToLight / shadowDistance;
    }
    shadowTMax = ShadowRayTMax(shadowDistance);
    return true;
}

YBI_GPU bool IsLightSampleVisible(uint64_t bvhHandle,
                                  const LightSample &sample,
                                  const Vec3f &position,
                                  const Vec3f &geometricNormal)
{
    Vec3f shadowOrigin, shadowDirection;
    float shadowTMax;

    if (PrepareShadowRay(
            sample, position, geometricNormal, shadowOrigin, shadowDirection, shadowTMax))
    {
        return TraceVisibility(bvhHandle, shadowOrigin, shadowDirection, shadowTMax);
    }
    return false;
}

YBI_GPU float TraceTransmittance(
    const KernelParams &params, const Vec3f &origin, const Vec3f &direction, float tMax, RNG &rng)
{
    if (!TraceVisibility(params.bvhHandle, origin, direction, tMax))
        return 0.f;

#if defined(YBI_ENABLE_OPENVDB) && !defined(__CUDACC__)
    if (params.scene.volume.grid)
        return RatioTracking(params.scene.volume, origin, direction, tMax, rng);
#endif
    return 1.f;
}

} // namespace ybi
