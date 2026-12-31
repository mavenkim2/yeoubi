#pragma once

#include "core/vec2u.h"
#include "core/vec3f.h"
#include "device/device_texture.h"

namespace ybi
{

struct VSPGBuffers
{
    Vec3f *surfaceContributionBuffer;
    Vec3f *volumeContributionBuffer;
    Vec2u *sampleCountBuffer;
    float *vspBuffer;

    DeviceTexture denoisedSurfaceContributionBuffer;
    DeviceTexture denoisedVolumeContributionBuffer;

    // For denoising
    Vec3f *surfaceAlbedoBuffer;
    Vec3f *surfaceNormalBuffer;

    Vec3f *volumeAlbedoBuffer;
    Vec3f *volumeNormalBuffer;
};

} // namespace ybi
