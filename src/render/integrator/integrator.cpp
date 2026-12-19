#include "render/integrator/integrator.h"
#include "device/device.h"
#include "kernel/launch/kernel_params.h"

namespace ybi
{

Integrator::Integrator(Device *device) : device(device) {}

bool Integrator::RenderSamples(const KernelParams &params)
{
    return RenderSamples(params, Vec2u(params.imageWidth, params.imageHeight));
}

} // namespace ybi
