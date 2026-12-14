#include "io/usd_volume.h"
#include "core/assert.h"
#include "io/openvdb_volume.h"
#include <pxr/usd/sdf/assetPath.h>
#include <pxr/usd/usdVol/openVDBAsset.h>
#include <pxr/usd/usdVol/volume.h>

namespace ybi
{

void ProcessVolume(pxr::UsdPrim prim)
{
    pxr::UsdVolVolume volume(prim);

    auto stage = prim.GetStage();

    for (auto &[name, path] : volume.GetFieldPaths())
    {
        pxr::UsdPrim fieldPrim = stage->GetPrimAtPath(path);

        if (fieldPrim.IsA<pxr::UsdVolOpenVDBAsset>())
        {
            pxr::UsdVolOpenVDBAsset field(fieldPrim);
            pxr::SdfAssetPath asset;
            if (field.GetFilePathAttr().Get(&asset))
            {
                const std::string &filename = asset.GetResolvedPath();

                ProcessVolume(filename);
            }
        }
        else
        {
            YBI_ERROR(0, "Only support OpenVDB volumes for now.\n");
        }
    }
}

} // namespace ybi
