#pragma once

#if defined(YBI_ONLY_USE_MATERIALX) || defined(YBI_USE_MATERIALX)
#define YBI_COMPILE_MATERIALX
#endif

#ifdef YBI_COMPILE_MATERIALX
#include "kernel/backend/dispatch.h"
#endif

#include "core/assert.h"
#include "device/cuda_compat.h"
#include "kernel/bsdf/closure_types.h"
#include "kernel/bsdf/sample.h"
#include "kernel/scene.h"

namespace ybi
{

#ifdef YBI_COMPILE_MATERIALX
YBI_GPU bool SampleMaterialX(const KernelParams &params,
                             const ClosureEvaluationInfo &closureInfo,
                             const Vec3f &viewDirection,
                             BsdfSample &sample,
                             const Vec3f &u,
                             const DeviceScene &scene,
                             MaterialHandle handle)
{
    YBI_ASSERT(handle.type == MaterialHandleType::MaterialX);
    const DeviceMaterial3 &material = scene.deviceMaterial3s[handle.index];

    const bool success = DeviceDispatch<bool>(
        material.sampleCallableIndex, &params, &closureInfo, viewDirection, &sample, u);

    return success;
}
#endif

YBI_GPU bool SampleNative(const KernelParams &params,
                          const ClosureEvaluationInfo &closureInfo,
                          const Vec3f &viewDirection,
                          BsdfSample &sample,
                          const Vec3f &u,
                          const DeviceScene &scene,
                          MaterialHandle handle)
{
    YBI_ASSERT(handle.type == MaterialHandleType::Ybi);
    const DeviceNativeMaterial &material = scene.deviceNativeMaterial[handle.index];

    return true;
}

YBI_GPU bool SampleMaterial(const KernelParams &params,
                            const ClosureEvaluationInfo &closureInfo,
                            const Vec3f &viewDirection,
                            BsdfSample &sample,
                            const Vec3f &u,
                            const DeviceScene &scene,
                            MaterialHandle handle)
{
#ifdef YBI_ONLY_USE_MATERIALX
    return SampleMaterialX(params, closureInfo, viewDirection, sample, u, scene, handle);
#elif defined(YBI_ONLY_USE_NATIVE_MATERIAL)
    return SampleNative(params, closureInfo, viewDirection, sample, u, scene, handle);
#else
    switch (handle.type)
    {
#ifdef YBI_USE_MATERIALX
        case MaterialHandleType::MaterialX:
        {
            return SampleMaterialX(params, closureInfo, viewDirection, sample, u, scene, handle);
        }
#endif
#ifdef YBI_USE_NATIVE_MATERIAL
        case MaterialHandleType::Native:
        {
            return SampleNative(params, closureInfo, viewDirection, sample, u, scene, handle);
        }
#endif
    }
    return false;
#endif
}

} // namespace ybi

#undef YBI_COMPILE_MATERIALX
