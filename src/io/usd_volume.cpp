#include "io/usd_volume.h"
#include "core/assert.h"
#include "io/openvdb_volume.h"
#include "scene/volume.h"
#include <pxr/usd/sdf/assetPath.h>
#include <pxr/usd/usdVol/openVDBAsset.h>
#include <pxr/usd/usdVol/volume.h>

namespace ybi
{

void ProcessVolume(Volume &volume, pxr::UsdPrim prim)
{
    pxr::UsdVolVolume usdVolume(prim);

    if (const auto scale = prim.GetAttribute(pxr::TfToken("yeoubi:densityScale")))
        scale.Get(&volume.densityScale);

    volume.g = 0.f;
    if (const auto attr = prim.GetAttribute(pxr::TfToken("yeoubi:g")))
    {
        float g;
        if (attr.Get(&g) && g > -1.f && g < 1.f)
            volume.g = g;
        else
            fprintf(stderr, "Invalid yeoubi:g on %s, using 0.\n", prim.GetPath().GetText());
    }

    auto stage = prim.GetStage();

    for (auto &[name, path] : usdVolume.GetFieldPaths())
    {
        pxr::UsdPrim fieldPrim = stage->GetPrimAtPath(path);

        if (fieldPrim.IsA<pxr::UsdVolOpenVDBAsset>())
        {
#ifdef YBI_ENABLE_OPENVDB
            pxr::UsdVolOpenVDBAsset field(fieldPrim);
            pxr::SdfAssetPath asset;
            pxr::TfToken gridName;

            if (field.GetFilePathAttr().Get(&asset) && field.GetFieldNameAttr().Get(&gridName) &&
                !gridName.IsEmpty())
            {
                ProcessVolume(volume, asset.GetResolvedPath(), gridName.GetString());
            }
#else
            printf("Application built without OpenVDB. Skipping OpenVDB asset.\n");
#endif
        }
        else
        {
            YBI_ERROR(0, "Only support OpenVDB volumes for now.\n");
        }
    }
}

} // namespace ybi
