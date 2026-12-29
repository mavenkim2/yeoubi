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

    AffineTransform volumeFromWorld;
    Vec3f boundsMin;
    Vec3f boundsExtent;
    float densityScale;

    Vec3f gridRayOrigin;
    Vec3f gridRayDir;

    float cellStartT;
    float cellEndT;
    float rayEndT;
    float volumeDistance;

    int currentNodeIndex;

    int nextAxis;

public:
    VolumeIterator(const DeviceVolume &volume)
        : nodes(volume.nodes), grid(static_cast<const Grid *>(volume.grid)),
          accessor(grid->getAccessor()), volumeFromWorld(volume.volumeFromWorld),
          boundsMin(volume.boundsMin), boundsExtent(volume.boundsMax - volume.boundsMin),
          densityScale(volume.densityScale)
    {
    }

    float GetGlobalT(float t) const
    {
        return cellStartT + t;
    }

    float GetDensity(float t)
    {
        const Vec3f queryPos = gridRayOrigin + GetGlobalT(t) * gridRayDir;
        const Vec3f position = boundsMin + boundsExtent * queryPos;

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

    bool Init(const Vec3f &rayOrigin, const Vec3f &rayDirection, float tMax)
    {
        gridRayOrigin = (volumeFromWorld.TransformPoint(rayOrigin) - boundsMin) / boundsExtent;
        gridRayDir = volumeFromWorld.TransformVector(rayDirection) / boundsExtent;

        float tEntry = 0.f;
        float tLeave = tMax;

        for (int axis = 0; axis < 3; ++axis)
        {
            if (gridRayDir[axis] == 0.f)
            {
                if (gridRayOrigin[axis] < 0.f || gridRayOrigin[axis] > 1.f)
                    return false;

                continue;
            }

            const float a = -gridRayOrigin[axis] / gridRayDir[axis];
            const float b = (1.f - gridRayOrigin[axis]) / gridRayDir[axis];

            tEntry = Max(tEntry, Min(a, b));
            tLeave = Min(tLeave, Max(a, b));
        }

        if (tLeave <= tEntry)
            return false;

        cellStartT = tEntry;
        rayEndT = tLeave;
        volumeDistance = tLeave - tEntry;

        currentNodeIndex = Traverse(0, cellStartT);

        return true;
    }

    // NOTE: distance to volume exit/surface from volume enter or ray origin
    float GetVolumeDistance() const
    {
        return volumeDistance;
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
