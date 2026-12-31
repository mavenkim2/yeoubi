#pragma once

#include <OpenImageDenoise/oidn.hpp>

namespace ybi
{

class Vec3f;

class Denoiser
{
public:
    Denoiser();

    void Denoise(Vec3f *input,
                 Vec3f *output,
                 Vec3f *albedo,
                 Vec3f *normal,
                 uint32_t width,
                 uint32_t height);
    void Denoise(float *input, float *output, uint32_t width, uint32_t height);

private:
    oidn::DeviceRef device;
    oidn::FilterRef rgbFilter;
    oidn::FilterRef scalarFilter;
};

} // namespace ybi
