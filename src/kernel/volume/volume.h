#pragma once

#include "core/vec3f.h"
#include "core/vec3i.h"
#include "kernel/launch/kernel_params.h"
#include <nanovdb/NanoVDB.h>

namespace ybi
{

// NOTE: bounds are in volume space, where the min of the acceleration structure is at
// 0 and max is at 1 in 3D
struct VolumeNode
{
    Vec3f boundsMin;
    Vec3f boundsMax;

    float majorant;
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

struct VolumeIterator
{
private:
    using Grid = nanovdb::NanoGrid<float>;

    VolumeNode *nodes;
    const Grid *grid;
    Grid::AccessorType accessor;

    Vec3f globalBoundsMin;
    Vec3f globalBoundsMax;

    Vec3f gridRayOrigin;
    Vec3f gridRayDir;

    float cellStartT;
    float cellEndT;
    float rayEndT;

    int currentNodeIndex;

    int nextAxis;
    float endT;

public:
    VolumeIterator(const void *gridData, VolumeNode *nodes, Vec3f minP, Vec3f maxP)
        : nodes(nodes), grid(static_cast<const Grid *>(gridData)), accessor(grid->getAccessor()),
          globalBoundsMin(minP), globalBoundsMax(maxP)
    {
    }

    float GetDensity(float t)
    {
        float sampleT = cellStartT + t;
        const Vec3f queryPos = gridRayOrigin + sampleT * gridRayDir;
        Vec3f position = globalBoundsMin + (globalBoundsMax - globalBoundsMin) * queryPos;

        const auto p = grid->worldToIndex(nanovdb::Vec3f(position.x, position.y, position.z));

        const nanovdb::Coord ijk(static_cast<int>(floorf(p[0])),
                                 static_cast<int>(floorf(p[1])),
                                 static_cast<int>(floorf(p[2])));

        const float density = accessor.getValue(ijk);
        return density;
    }

    int Traverse(int nodeIndex, float t)
    {
        while (!nodes[nodeIndex].IsLeaf())
        {
            const VolumeNode &node = nodes[nodeIndex];
            const Vec3f nodeCenter = node.GetCenter();
            int child = 0;
            for (int axis = 0; axis < 3; axis++)
            {
                int upper;
                if (gridRayDir[axis] == 0.f)
                {
                    upper = gridRayOrigin[axis] >= nodeCenter[axis];
                }
                else
                {
                    const float tCenter =
                        (nodeCenter[axis] - gridRayOrigin[axis]) / gridRayDir[axis];

                    upper = gridRayDir[axis] >= 0.f ? t >= tCenter : t < tCenter;
                }
                child |= int(upper) << axis;
            }

            nodeIndex = node.childIndex + child;
        }
        return nodeIndex;
    }

    bool Init(Vec3f position, Vec3f rayDirection, float tMax)
    {
        int nodeIndex = 0;

        const Vec3f globalBoundsExtent = globalBoundsMax - globalBoundsMin;

        // Intersect ray with AABB to determine starting point
        rayDirection /= globalBoundsExtent;
        gridRayDir = rayDirection;

        position -= globalBoundsMin;
        position /= globalBoundsExtent;

        float tEntry = 0.f;
        float tLeave = tMax;

        for (int axis = 0; axis < 3; ++axis)
        {
            if (gridRayDir[axis] == 0.f)
            {
                if (position[axis] < 0.f || position[axis] > 1.f)
                    return false;

                continue;
            }

            const float a = (0.f - position[axis]) / gridRayDir[axis];
            const float b = (1.f - position[axis]) / gridRayDir[axis];

            tEntry = Max(tEntry, Min(a, b));
            tLeave = Min(tLeave, Max(a, b));
        }

        if (tLeave <= tEntry)
            return false;

        gridRayOrigin = position;
        cellStartT = tEntry;
        rayEndT = tLeave;

        currentNodeIndex = Traverse(0, cellStartT);

        return true;
    }

    float GetEndT()
    {
        const VolumeNode &node = nodes[currentNodeIndex];

        cellEndT = rayEndT;
        nextAxis = -1;

        for (int axis = 0; axis < 3; axis++)
        {
            if (gridRayDir[axis] == 0.f)
                continue;

            float bound = gridRayDir[axis] >= 0.f ? node.boundsMax[axis] : node.boundsMin[axis];
            float t = (bound - gridRayOrigin[axis]) / gridRayDir[axis];
            t = Max(t, cellStartT);

            if (t < cellEndT)
            {
                nextAxis = axis;
                cellEndT = t;
            }
        }

        return cellEndT - cellStartT;
    }

    float GetMajorant() const
    {
        return nodes[currentNodeIndex].majorant;
    }

    bool Next()
    {
        if (cellEndT >= rayEndT || nextAxis == -1)
            return false;

        bool posDir = gridRayDir[nextAxis] > 0.f;
        const int ropeIndex = 2 * nextAxis + (posDir ? 1 : 0);
        int ropeNodeIndex = nodes[currentNodeIndex].ropes[ropeIndex];

        if (ropeNodeIndex == -1)
        {
            return false;
        }

        cellStartT = cellEndT;
        currentNodeIndex = Traverse(ropeNodeIndex, cellStartT);

        return true;
    }
};

} // namespace ybi
