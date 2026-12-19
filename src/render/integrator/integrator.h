#pragma once

#include "core/vec2u.h"
#include <string>

namespace ybi
{

struct Device;
struct KernelParams;

class Integrator
{
protected:
    Device *device;

public:
    Integrator(Device *device);
    bool RenderSamples(const KernelParams &params);
    virtual bool RenderSamples(const KernelParams &params, Vec2u outputSize) = 0;
    virtual ~Integrator() = default;

    virtual bool ExportGuidingCells(const std::string &path,
                                    std::string *error = nullptr) const = 0;
    virtual void FinishGuidingTraining() = 0;
};

} // namespace ybi
