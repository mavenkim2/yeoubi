#pragma once

#include "kernel/film/color.h"
#include "kernel/launch/kernel_params.h"

namespace ybi
{

template <typename T>
YBI_CPU_GPU T
AccumulateSamples(T *history, uint32_t previousSamples, const T &batchSum, uint32_t batchSamples)
{
    const T batchMean = batchSum / float(batchSamples);
    if (!history)
        return batchMean;
    // Reset frames overwrite history without reading uninitialized or stale pixels.
    if (previousSamples == 0)
        *history = batchMean;
    else
        *history +=
            (batchMean - *history) * (float(batchSamples) / float(previousSamples + batchSamples));
    return *history;
}

YBI_CPU_GPU void WriteDisplayPixel(uint8_t *pixel, const Vec3f &color)
{
    pixel[0] = static_cast<uint8_t>(255.f * LinearToDisplay(color.x) + 0.5f);
    pixel[1] = static_cast<uint8_t>(255.f * LinearToDisplay(color.y) + 0.5f);
    pixel[2] = static_cast<uint8_t>(255.f * LinearToDisplay(color.z) + 0.5f);
    pixel[3] = 255;
}

YBI_GPU void Accumulate(const KernelParams &params, uint32_t pixelIndex)
{
    const Vec3f *kernelOutput = params.kernelOutput;
    Vec3f value = kernelOutput[pixelIndex];

    uint8_t *image = reinterpret_cast<uint8_t *>(params.imageHandle);
    Vec3f *history = params.accumulation ? params.accumulation + pixelIndex : nullptr;

    const Vec3f linearColor =
        AccumulateSamples(history, params.accumulatedSamples, value, params.samplesPerPixel);
    // Offline renders convert the linear film to PNG once, after optional denoising.
    if (image)
        WriteDisplayPixel(image + 4 * pixelIndex, FastACESToneMap(linearColor));
}

} // namespace ybi
