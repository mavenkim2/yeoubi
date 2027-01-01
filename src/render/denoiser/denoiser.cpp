#include "render/denoiser/denoiser.h"
#include "core/vec3f.h"
#include <cstdio>

namespace ybi
{

Denoiser::Denoiser()
{
    device = oidn::newDevice(oidn::DeviceType::CPU);
    device.commit();

    rgbFilter = device.newFilter("RT");
    rgbFilter.set("hdr", true);

    scalarFilter = device.newFilter("RT");
    scalarFilter.set("hdr", true);
}

bool Denoiser::Denoise(
    Vec3f *input, Vec3f *output, Vec3f *albedo, Vec3f *normal, uint32_t width, uint32_t height)
{
    rgbFilter.setImage("color", input, oidn::Format::Float3, width, height);
    rgbFilter.setImage("output", output, oidn::Format::Float3, width, height);
    if (albedo && normal)
    {
        rgbFilter.setImage("albedo", albedo, oidn::Format::Float3, width, height);
        rgbFilter.setImage("normal", normal, oidn::Format::Float3, width, height);
    }
    else
    {
        rgbFilter.unsetImage("albedo");
        rgbFilter.unsetImage("normal");
    }

    rgbFilter.commit();
    rgbFilter.execute();

    const char *errorMessage;
    if (device.getError(errorMessage) != oidn::Error::None)
    {
        fprintf(stderr, "OIDN error: %s\n", errorMessage);
        return false;
    }
    return true;
}

void Denoiser::Denoise(float *input, float *output, uint32_t width, uint32_t height)
{
    scalarFilter.setImage("color", input, oidn::Format::Float, width, height);
    scalarFilter.setImage("output", output, oidn::Format::Float, width, height);

    scalarFilter.commit();
    scalarFilter.execute();

    const char *errorMessage;
    if (device.getError(errorMessage) != oidn::Error::None)
        fprintf(stderr, "OIDN error: %s\n", errorMessage);
}

} // namespace ybi
