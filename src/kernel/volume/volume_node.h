#pragma once

#include "core/vec3f.h"

namespace ybi
{

// Bounds are in volume space, normalized to the unit cube.
struct VolumeNode
{
    Vec3f boundsMin;
    Vec3f boundsMax;

    float majorant;
    float minorant;
    int childIndex;

    int parentIndex;
    // -X +X -Y +Y -Z +Z
    int ropes[6];

    Vec3f GetCenter() const
    {
        return boundsMin + (boundsMax - boundsMin) * 0.5f;
    }

    Vec3f GetExtent() const
    {
        return boundsMax - boundsMin;
    }

    bool IsLeaf() const
    {
        return (childIndex & (1 << 31)) != 0;
    }

    void SetChild()
    {
        childIndex |= (1 << 31);
    }
};

} // namespace ybi
