#include "kernel/integrator/generate_camera_ray.h"

namespace ybi
{

// Launch in one dimension. The caller advances workOffset by numWorkItems,
// with a total of outputSize.x * outputSize.y work items per sample pass.
extern "C" __global__ void GenerateCameraRays(const WavefrontParams *kernelParams,
                                              uint32_t numWorkItems)
{
    const WavefrontParams &params = *kernelParams;
    YBI_ASSERT(uint64_t(params.cameraSampleStateOffset) + numWorkItems <=
               params.maxNumSampleState);
    YBI_ASSERT(params.cameraWorkOffset + numWorkItems <=
               uint64_t(params.outputSize.x) * params.outputSize.y);
    const uint32_t launchIndex = blockDim.x * blockIdx.x + threadIdx.x;
    if (launchIndex >= numWorkItems)
        return;

    const KernelParams &kp = static_cast<const KernelParams &>(params);

    const uint32_t sampleIndex = params.cameraSampleStateOffset + launchIndex;
    YBI_ASSERT(sampleIndex < params.maxNumSampleState);
    GenerateCameraRay(kp,
                      params.sampleState,
                      kernelParams->outputSize,
                      sampleIndex,
                      params.cameraWorkOffset + launchIndex);
}

} // namespace ybi
