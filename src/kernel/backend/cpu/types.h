#pragma once

#include "core/vec2u.h"

namespace ybi
{

struct KernelParams;

struct MegakernelParams
{
    KernelParams *params;
    Vec2u outputSize;
    Vec2u pixel;
};

} // namespace ybi
