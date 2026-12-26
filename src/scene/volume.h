#pragma once

#include "core/affine_transform.h"
#include "kernel/volume/volume_node.h"
#include <memory>
#include <vector>

namespace ybi
{

struct Volume
{
    std::shared_ptr<const void> grid;
    std::vector<VolumeNode> nodes;
    AffineTransform volumeFromWorld;
    Vec3f boundsMin;
    Vec3f boundsMax;
    float densityScale = 1.f;
    float g;
};

} // namespace ybi
