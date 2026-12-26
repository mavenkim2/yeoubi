#pragma once

#include "core/vec3f.h"
#include "kernel/state/types.h"

#ifdef YBI_ENABLE_EMBREE
#include <embree4/rtcore.h>
#include <embree4/rtcore_scene.h>
#endif

namespace ybi
{

YBI_GPU IntersectionInfo DeviceTraceRay(
    uint64_t bvhHandle, const Vec3f &rayOrigin, const Vec3f &rayDirection, float tMin, float tMax)
{
#ifdef YBI_ENABLE_EMBREE
    RTCScene scene = reinterpret_cast<RTCScene>(bvhHandle);
    IntersectionInfo info = {};
    info.type = INTERSECTION_TYPE_NONE;
    info.t = tMax;

    RTCRayHit rayHit = {};
    rayHit.ray.org_x = rayOrigin.x;
    rayHit.ray.org_y = rayOrigin.y;
    rayHit.ray.org_z = rayOrigin.z;
    rayHit.ray.dir_x = rayDirection.x;
    rayHit.ray.dir_y = rayDirection.y;
    rayHit.ray.dir_z = rayDirection.z;
    rayHit.ray.tnear = tMin;
    rayHit.ray.tfar = tMax;
    rayHit.ray.mask = ~0u;
    rayHit.hit.geomID = RTC_INVALID_GEOMETRY_ID;

    rtcIntersect1(scene, &rayHit);

    if (rayHit.hit.geomID != RTC_INVALID_GEOMETRY_ID)
    {
#if 0
        uint32_t instanceIndex = rayhit.hit.instPrimID[0];
        uint32_t triangleIndex = rayhit.hit.primID;
        uint32_t objectIndex = instances[instanceIndex].handle.index;
#endif

        uint32_t objectIndex = 0;
        uint32_t triangleIndex = rayHit.hit.primID;
        float t = rayHit.ray.tfar;
        float u = rayHit.hit.u;
        float v = rayHit.hit.v;

        const Instance *instances = static_cast<const Instance *>(
            rtcGetGeometryUserDataFromScene(scene, rayHit.hit.instID[0]));

        const Instance &instance = instances[rayHit.hit.instPrimID[0]];

        info.objectToWorld = instance.transform;
        info.id = instance.handle.index;
        info.t = t;
        info.bary = Vec2f(u, v);
        info.primIndex = triangleIndex;
        info.clusterId = ~0u;
        info.type = INTERSECTION_TYPE_TRIANGLE;
    }

    return info;
#else
#error CPU currently requires embree support.
#endif
}

YBI_GPU bool DeviceTraceVisibility(uint64_t bvhHandle,
                                   const Vec3f &rayOrigin,
                                   const Vec3f &rayDirection,
                                   float tMax)
{
#ifdef YBI_ENABLE_EMBREE
    RTCScene scene = reinterpret_cast<RTCScene>(bvhHandle);

    RTCRay ray = {};
    ray.org_x = rayOrigin.x;
    ray.org_y = rayOrigin.y;
    ray.org_z = rayOrigin.z;
    ray.dir_x = rayDirection.x;
    ray.dir_y = rayDirection.y;
    ray.dir_z = rayDirection.z;
    ray.tnear = 0.f;
    ray.tfar = tMax;
    ray.mask = ~0u;

    rtcOccluded1(scene, &ray);

    return ray.tfar >= 0.f;

#else
#error CPU currently requires embree support.
    return true;
#endif
}

} // namespace ybi
