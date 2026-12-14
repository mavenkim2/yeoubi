#include "io/openvdb_volume.h"
#include "core/assert.h"
#include <filesystem>
#include <nanovdb/io/IO.h>
#include <nanovdb/tools/CreateNanoGrid.h>
#include <openvdb/io/File.h>
#include <openvdb/openvdb.h>
#include <stdexcept>

namespace ybi
{

void ProcessVolume(const std::string &filename, const std::string &gridName)
{
    static bool isOpenVdbInitialized = false;

    if (!isOpenVdbInitialized)
    {
        openvdb::initialize();
        isOpenVdbInitialized = true;
    }

    nanovdb::GridHandle<nanovdb::HostBuffer> handle;

    std::string nanovdbPath = std::filesystem::path(filename).replace_extension(".nvdb").string();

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

        nanovdb::io::writeGrid(nanovdbPath, handle);
    }
}

} // namespace ybi
