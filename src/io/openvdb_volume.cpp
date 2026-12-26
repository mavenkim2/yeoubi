#include "io/openvdb_volume.h"
#include "core/assert.h"
#include "core/vec3i.h"
#include "kernel/volume/volume_node.h"
#include "scene/volume.h"
#include <filesystem>
#include <memory>
#include <nanovdb/GridHandle.h>
#include <nanovdb/io/IO.h>
#include <nanovdb/math/Math.h>
#include <nanovdb/tools/CreateNanoGrid.h>
#include <openvdb/io/File.h>
#include <openvdb/openvdb.h>
#include <stdexcept>
#include <utility>

namespace ybi
{

void ProcessVolume(Volume &volume, const std::string &filename, const std::string &gridName)
{
    static bool isOpenVdbInitialized = false;

    if (!isOpenVdbInitialized)
    {
        openvdb::initialize();
        isOpenVdbInitialized = true;
    }

    std::string nanovdbPath = std::filesystem::path(filename).replace_extension(".nvdb").string();
    nanovdb::GridHandle<nanovdb::HostBuffer> handle;

    if (std::filesystem::exists(nanovdbPath))
    {
        handle = nanovdb::io::readGrid(nanovdbPath, gridName);
    }
    else
    {
        openvdb::io::File file(filename);
        file.open();
        auto vdbGrid = file.readGrid(gridName);

        auto floatGrid = openvdb::gridPtrCast<openvdb::FloatGrid>(vdbGrid);
        YBI_ERROR(floatGrid, "Expected a float VDB grid: %s", gridName.c_str());

        handle = nanovdb::tools::createNanoGrid(*floatGrid);

        nanovdb::io::writeGrid(nanovdbPath, handle); //, nanovdb::io::Codec::BLOSC);
    }

    const auto *grid = handle.grid<float>();
    YBI_ERROR(grid, "Expected a float NanoVDB grid");

    const auto &worldBounds = grid->worldBBox();
    const auto &worldMin = worldBounds.min();
    const auto &worldMax = worldBounds.max();

    const Vec3f worldBoundsMin(worldMin[0], worldMin[1], worldMin[2]);
    const Vec3f worldBoundsMax(worldMax[0], worldMax[1], worldMax[2]);
    const Vec3f worldExtent = worldBoundsMax - worldBoundsMin;

    const auto &bounds = grid->indexBBox();
    const auto &min = bounds.min();
    const auto &max = bounds.max();

    VolumeNode rootNode;
    rootNode.boundsMin = Vec3f(0.f);
    rootNode.boundsMax = Vec3f(1.f);
    rootNode.parentIndex = -1;
    rootNode.childIndex = -1;
    for (int i = 0; i < 6; i++)
    {
        rootNode.ropes[i] = -1;
    }

    std::vector<int> stack;
    stack.reserve(64);
    stack.push_back(0);

    std::vector<VolumeNode> nodes;
    nodes.push_back(rootNode);

    auto accessor = grid->getAccessor();

    static const float threshold = -1.f / std::log(0.5f); // ≈ 1.4427

    while (!stack.empty())
    {
        int index = stack.back();
        stack.pop_back();
        VolumeNode &node = nodes[index];

        const Vec3f parentBoundsMin = node.boundsMin;
        const Vec3f parentBoundsMax = node.boundsMax;

        const Vec3f boundsMin = worldBoundsMin + worldExtent * node.boundsMin;
        const Vec3f boundsMax = worldBoundsMin + worldExtent * node.boundsMax;

        nanovdb::Vec3d indexMin(FLT_MAX);
        nanovdb::Vec3d indexMax(-FLT_MAX);

        // Calculate index bounds
        for (int corner = 0; corner < 8; corner++)
        {
            const nanovdb::Vec3d worldPoint((corner & 1) ? boundsMax.x : boundsMin.x,
                                            (corner & 2) ? boundsMax.y : boundsMin.y,
                                            (corner & 4) ? boundsMax.z : boundsMin.z);

            const auto p = grid->worldToIndex(worldPoint);

            for (int axis = 0; axis < 3; ++axis)
            {
                indexMin[axis] = Min(indexMin[axis], p[axis]);
                indexMax[axis] = Max(indexMax[axis], p[axis]);
            }
        }

        nanovdb::Coord voxelMin, voxelMax;

        for (int axis = 0; axis < 3; ++axis)
        {
            voxelMin[axis] = static_cast<int>(std::floor(indexMin[axis]));
            voxelMax[axis] = static_cast<int>(std::ceil(indexMax[axis])) - 1;

            YBI_ERROR(voxelMax[axis] >= voxelMin[axis], "Voxel bounds are invalid\n");
        }

        nanovdb::CoordBBox region(voxelMin, voxelMax);

        // Calculate the majorant
        float maxDensity = 0.f;
        float minDensity = FLT_MAX;

        for (const auto &ijk : region)
        {
            const float density = accessor.getValue(ijk);

            maxDensity = Max(maxDensity, density);
            minDensity = Min(minDensity, density);
        }

        node.majorant = maxDensity;
        node.minorant = minDensity;

        // Check for split
        const double diagonalLength = Length(boundsMax - boundsMin);
        const Vec3f midpoint = parentBoundsMin + (parentBoundsMax - parentBoundsMin) * 0.5f;

        bool canSplit = true;
        for (int axis = 0; axis < 3; ++axis)
        {
            canSplit &=
                midpoint[axis] > parentBoundsMin[axis] && midpoint[axis] < parentBoundsMax[axis];
        }

        bool split = (maxDensity - minDensity) * diagonalLength > threshold;
        if (!split || !canSplit)
        {
            node.SetChild();
            continue;
        }

        node.childIndex = nodes.size();

        // Add children
        for (int child = 0; child < 8; child++)
        {
            Vec3f childMin = parentBoundsMin;
            Vec3f childMax = parentBoundsMax;
            for (int axis = 0; axis < 3; axis++)
            {
                if (child & (1 << axis))
                {
                    childMin[axis] = midpoint[axis];
                }
                else
                {
                    childMax[axis] = midpoint[axis];
                }
            }

            VolumeNode newNode;
            newNode.boundsMin = childMin;
            newNode.boundsMax = childMax;
            newNode.parentIndex = index;
            newNode.childIndex = -1;

            nodes.push_back(newNode);
            stack.push_back(static_cast<int>(nodes.size() - 1));
        }
    }

    stack.push_back(0);

    // Construct ropes
    while (!stack.empty())
    {
        int index = stack.back();
        stack.pop_back();
        VolumeNode &node = nodes[index];

        if (!node.IsLeaf())
        {
            for (int child = 0; child < 8; child++)
            {
                stack.push_back(node.childIndex + child);
            }
        }

        if (index == 0)
            continue;

        const VolumeNode &parent = nodes[node.parentIndex];
        for (int ropeIndex = 0; ropeIndex < 6; ropeIndex++)
        {
            node.ropes[ropeIndex] = parent.ropes[ropeIndex];
        }

        int child = index - parent.childIndex;

        // TODO: not sure if we have to store all of the ropes, could maybe save memory
        for (int axis = 0; axis < 3; axis++)
        {
            // If we're in +X quadrant, set -X rope octant, and vice versa
            const int side = (child >> axis) & 1;
            const int inwardFace = 2 * axis + (1 - side);
            const int sibling = child ^ (1 << axis);

            node.ropes[inwardFace] = parent.childIndex + sibling;
        }
    }

    auto owner = std::make_shared<decltype(handle)>(std::move(handle));
    volume.grid = {owner, owner->grid<float>()};
    volume.nodes = std::move(nodes);
    volume.boundsMin = worldBoundsMin;
    volume.boundsMax = worldBoundsMax;
}

} // namespace ybi
