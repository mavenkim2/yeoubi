#pragma once

#include "core/assert.h"
#include "core/vec3f.h"
#include "device/cuda_compat.h"
#include "kernel/state/types.h"

#if defined(__CUDACC__) && defined(OPTIX_VERSION)
#include "kernel/backend/optix/ray_tracing.h"
#elif defined(__CUDACC__)
#error "Ray tracing requires OptiX; CUDA-only ray tracing is not implemented."
#else
#include "kernel/backend/cpu/ray_tracing.h"
#endif

namespace ybi
{

YBI_GPU IntersectionInfo TraceRay(
    uint64_t bvhHandle, const Vec3f &rayOrigin, const Vec3f &rayDirection, float tMin, float tMax)
{
    if (bvhHandle)
    {
        return DeviceTraceRay(bvhHandle, rayOrigin, rayDirection, tMin, tMax);
    }

    IntersectionInfo info = {};
    info.type = INTERSECTION_TYPE_NONE;
    info.t = tMax;
    return info;
}

YBI_GPU bool
TraceVisibility(uint64_t bvhHandle, const Vec3f &rayOrigin, const Vec3f &rayDirection, float tMax)
{
    YBI_ASSERT(tMax > 0.f);

    if (!bvhHandle)
        return true;

    return DeviceTraceVisibility(bvhHandle, rayOrigin, rayDirection, tMax);
}

} // namespace ybi
