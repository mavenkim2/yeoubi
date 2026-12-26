#pragma once

#include "kernel/volume/volume_node.h"
#include <memory>
#include <vector>

namespace ybi
{

struct Volume
{
    std::shared_ptr<const void> grid;
    std::vector<VolumeNode> nodes;
    Vec3f boundsMin;
    Vec3f boundsMax;
    float densityScale = 1.f;
};

} // namespace ybi
