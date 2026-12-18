#include "io/openvdb_volume.h"
#include "core/assert.h"
#include "core/vec3i.h"
#include <filesystem>
#include <nanovdb/io/IO.h>
#include <nanovdb/math/Math.h>
#include <nanovdb/tools/CreateNanoGrid.h>
#include <openvdb/io/File.h>
#include <openvdb/openvdb.h>
#include <stdexcept>

namespace ybi
{

struct Node
{
    Vec3i boundsMin;
    Vec3i boundsMax;
    float majorant;
    int childIndex;
};

void ProcessVolume(const std::string &filename, const std::string &gridName)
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
        handle = nanovdb::io::readGrid(nanovdbPath);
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

    const auto &bounds = grid->indexBBox();
    const auto &min = bounds.min();
    const auto &max = bounds.max();

    Vec3i boundsMin(int(min[0]), int(min[1]), int(min[2]));
    Vec3i boundsMax(int(max[0]), int(max[1]), int(max[2]));
    boundsMax += 1;

    Node rootNode;
    rootNode.boundsMin = boundsMin;
    rootNode.boundsMax = boundsMax;
    rootNode.childIndex = -1;

    std::array<int, 64> stack;
    stack[0] = 0;
    uint32_t stackPtr = 1;

    std::vector<Node> nodes;
    nodes.push_back(rootNode);

    auto accessor = grid->getAccessor();

    static const float threshold = -1.f / std::log(0.5f); // ≈ 1.4427

    while (stackPtr)
    {
        int index = stack[--stackPtr];
        Node &node = nodes[index];

        // Calculate the majorant
        nanovdb::CoordBBox region(
            nanovdb::Coord(node.boundsMin[0], node.boundsMin[1], node.boundsMin[2]),
            nanovdb::Coord(node.boundsMax[0] - 1, node.boundsMax[1] - 1, node.boundsMax[2] - 1));

        float maxDensity = 0.f;
        float minDensity = FLT_MAX;

        for (const auto &ijk : region)
        {
            const float density = accessor.getValue(ijk);

            maxDensity = Max(maxDensity, density);
            minDensity = Min(minDensity, density);
        }

        node.majorant = maxDensity;

        // Check for split
        const nanovdb::Vec3d indexMin(node.boundsMin[0], node.boundsMin[1], node.boundsMin[2]);
        const nanovdb::Vec3d indexMax(node.boundsMax[0], node.boundsMax[1], node.boundsMax[2]);
        const auto worldMin = grid->indexToWorld(indexMin);
        const auto worldMax = grid->indexToWorld(indexMax);
        const double diagonalLength = (worldMax - worldMin).length();

        bool split = (maxDensity - minDensity) * diagonalLength > threshold;
        Vec3i extent = node.boundsMax - node.boundsMin;
        bool singleVoxelDim = extent.x <= 1 || extent.y <= 1 || extent.z <= 1;

        if (singleVoxelDim || !split)
        {
            continue;
        }

        node.childIndex = nodes.size();

        // Add children
        for (int child = 0; child < 8; child++)
        {
            Vec3i childMin = node.boundsMin;
            Vec3i childMax = node.boundsMax;
            for (int axis = 0; axis < 3; axis++)
            {
                const int mid =
                    node.boundsMin[axis] + (node.boundsMax[axis] - node.boundsMin[axis]) / 2;
                if (child & (1 << axis))
                {
                    childMin[axis] = mid;
                }
                else
                {
                    childMax[axis] = mid;
                }
            }

            Node newNode;
            newNode.boundsMin = childMin;
            newNode.boundsMax = childMax;
            newNode.childIndex = -1;

            nodes.push_back(newNode);
            stack[stackPtr++] = static_cast<int>(nodes.size() - 1);
        }
    }
}

} // namespace ybi
