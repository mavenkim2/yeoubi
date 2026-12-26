#pragma once

#include "core/math.h"
#include "kernel/scene.h"
#include "kernel/volume/volume_node.h"
#include <cmath>
#include <nanovdb/NanoVDB.h>

namespace ybi
{

struct VolumeIterator
{
private:
    using Grid = nanovdb::NanoGrid<float>;

    const VolumeNode *nodes;
    const Grid *grid;
    Grid::AccessorType accessor;

    Vec3f globalBoundsMin;
    Vec3f globalBoundsMax;
    float densityScale;

    Vec3f gridRayOrigin;
    Vec3f gridRayDir;

    float cellStartT;
    float cellEndT;
    float rayEndT;

    int currentNodeIndex;

    int nextAxis;
    float endT;

public:
    VolumeIterator(const DeviceVolume &volume)
        : nodes(volume.nodes), grid(static_cast<const Grid *>(volume.grid)),
          accessor(grid->getAccessor()), globalBoundsMin(volume.boundsMin),
          globalBoundsMax(volume.boundsMax), densityScale(volume.densityScale)
    {
    }

    Vec3f GetGlobalRayPosition(float t) const
    {
        float sampleT = cellStartT + t;
        const Vec3f queryPos = gridRayOrigin + sampleT * gridRayDir;
        Vec3f position = globalBoundsMin + (globalBoundsMax - globalBoundsMin) * queryPos;

        return position;
    }

    float GetDensity(float t)
    {
        Vec3f position = GetGlobalRayPosition(t);

        const auto p = grid->worldToIndex(nanovdb::Vec3f(position.x, position.y, position.z));

        const nanovdb::Coord ijk(static_cast<int>(floorf(p[0])),
                                 static_cast<int>(floorf(p[1])),
                                 static_cast<int>(floorf(p[2])));

        const float density = accessor.getValue(ijk);
        return density * densityScale;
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
        return nodes[currentNodeIndex].majorant * densityScale;
    }

    float GetMinorant() const
    {
        return nodes[currentNodeIndex].minorant * densityScale;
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
