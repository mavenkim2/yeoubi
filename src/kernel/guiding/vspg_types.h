#pragma once

#include "core/vec2u.h"
#include "core/vec3f.h"

namespace ybi
{

struct VSPGBuffers
{
    Vec3f *surfaceContributionBuffer;
    Vec3f *volumeContributionBuffer;
    Vec2u *sampleCountBuffer;
};

} // namespace ybi
