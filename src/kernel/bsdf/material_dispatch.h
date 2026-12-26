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
#include "kernel/launch/kernel_params.h"
#include "kernel/scene.h"

namespace ybi
{

#ifdef YBI_COMPILE_MATERIALX
YBI_GPU void InitializeMaterialX(const KernelParams &params,
                                 MaterialHandle handle,
                                 ClosureInitializationInfo &closureInfo)
{
    YBI_ASSERT(handle.type == MaterialHandleType::MaterialX);
    const DeviceMaterial3 &material = params.scene.deviceMaterial3s[handle.index];

    DeviceDispatch<void>(material.initializeCallableIndex, &params, &closureInfo);
}

YBI_GPU bool SampleMaterialX(const KernelParams &params,
                             MaterialHandle handle,
                             const ClosureEvaluationInfo &closureInfo,
                             const Vec3f &viewDirection,
                             const Vec3f &u,
                             BsdfSample &sample)
{
    YBI_ASSERT(handle.type == MaterialHandleType::MaterialX);
    const DeviceMaterial3 &material = params.scene.deviceMaterial3s[handle.index];

    const bool success = DeviceDispatch<bool>(
        material.sampleCallableIndex, &params, &closureInfo, viewDirection, &sample, u);

    return success;
}

YBI_GPU Vec3f EvaluateMaterialX(const KernelParams &params,
                                MaterialHandle handle,
                                const ClosureEvaluationInfo &closureInfo,
                                const Vec3f &viewDirection,
                                const Vec3f &lightDirection,
                                float &pdf,
                                BsdfEvaluationProperties *properties = nullptr)
{
    YBI_ASSERT(handle.type == MaterialHandleType::MaterialX);
    const DeviceMaterial3 &material = params.scene.deviceMaterial3s[handle.index];

    const Vec3f sampledLightBsdfWeight = DeviceDispatch<Vec3f>(material.evaluateCallableIndex,
                                                               &params,
                                                               &closureInfo,
                                                               viewDirection,
                                                               lightDirection,
                                                               properties);

    pdf = DeviceDispatch<float>(
        material.pdfCallableIndex, &params, &closureInfo, viewDirection, lightDirection);

    return sampledLightBsdfWeight;
}

#endif

YBI_GPU void InitializeNative(const KernelParams &params,
                              MaterialHandle handle,
                              ClosureInitializationInfo &closureInfo)
{
}

YBI_GPU bool SampleNative(const KernelParams &params,
                          MaterialHandle handle,
                          const ClosureEvaluationInfo &closureInfo,
                          const Vec3f &viewDirection,
                          const Vec3f &u,
                          BsdfSample &sample)
{
    YBI_ASSERT(handle.type == MaterialHandleType::Ybi);
    const DeviceNativeMaterial &material = params.scene.deviceNativeMaterial[handle.index];

    return true;
}

YBI_GPU Vec3f EvaluateNative(const KernelParams &params,
                             MaterialHandle handle,
                             const ClosureEvaluationInfo &closureInfo,
                             const Vec3f &viewDirection,
                             const Vec3f &lightDirection,
                             float &pdf,
                             BsdfEvaluationProperties *properties = nullptr)
{
    YBI_ASSERT(handle.type == MaterialHandleType::Ybi);
    const DeviceNativeMaterial &material = params.scene.deviceNativeMaterial[handle.index];

    return Vec3f(0.f);
}

YBI_GPU bool SampleMaterial(const KernelParams &params,
                            MaterialHandle handle,
                            const ClosureEvaluationInfo &closureInfo,
                            const Vec3f &viewDirection,
                            const Vec3f &u,
                            BsdfSample &sample)
{
#ifdef YBI_ONLY_USE_MATERIALX
    return SampleMaterialX(params, handle, closureInfo, viewDirection, u, sample);
#elif defined(YBI_ONLY_USE_NATIVE_MATERIAL)
    return SampleNative(params, handle, closureInfo, viewDirection, u, sample);
#else
    switch (handle.type)
    {
#ifdef YBI_USE_MATERIALX
        case MaterialHandleType::MaterialX:
        {
            return SampleMaterialX(params, handle, closureInfo, viewDirection, u, sample);
        }
#endif
#ifdef YBI_USE_NATIVE_MATERIAL
        case MaterialHandleType::Ybi:
        {
            return SampleNative(params, handle, closureInfo, viewDirection, u, sample);
        }
#endif
    }
    return false;
#endif
}

YBI_GPU void InitializeMaterial(const KernelParams &params,
                                MaterialHandle handle,
                                ClosureInitializationInfo &closureInfo)
{
#ifdef YBI_ONLY_USE_MATERIALX
    return InitializeMaterialX(params, handle, closureInfo);
#elif defined(YBI_ONLY_USE_NATIVE_MATERIAL)
    return InitializeNative(params, handle, closureInfo);
#else
    switch (handle.type)
    {
#ifdef YBI_USE_MATERIALX
        case MaterialHandleType::MaterialX:
        {
            return InitializeMaterialX(params, handle, closureInfo);
        }
#endif
#ifdef YBI_USE_NATIVE_MATERIAL
        case MaterialHandleType::Ybi:
        {
            return InitializeNative(params, handle, closureInfo);
        }
#endif
    }
#endif
}

YBI_GPU Vec3f EvaluateMaterial(const KernelParams &params,
                               MaterialHandle handle,
                               const ClosureEvaluationInfo &closureInfo,
                               const Vec3f &viewDirection,
                               const Vec3f &lightDirection,
                               float &pdf,
                               BsdfEvaluationProperties *properties = nullptr)
{
#ifdef YBI_ONLY_USE_MATERIALX
    return EvaluateMaterialX(
        params, handle, closureInfo, viewDirection, lightDirection, pdf, properties);
#elif defined(YBI_ONLY_USE_NATIVE_MATERIAL)
    return EvaluateNative(
        params, handle, closureInfo, viewDirection, lightDirection, pdf, properties);
#else
    switch (handle.type)
    {
#ifdef YBI_USE_MATERIALX
        case MaterialHandleType::MaterialX:
        {
            return EvaluateMaterialX(
                params, handle, closureInfo, viewDirection, lightDirection, pdf, properties);
        }
#endif
#ifdef YBI_USE_NATIVE_MATERIAL
        case MaterialHandleType::Ybi:
        {
            return EvaluateNative(
                params, handle, closureInfo, viewDirection, lightDirection, pdf, properties);
        }
#endif
    }
    pdf = 0.f;
    return Vec3f(0.f);
#endif
}

} // namespace ybi

#undef YBI_COMPILE_MATERIALX
