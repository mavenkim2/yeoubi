#pragma once

#include "material/openpbr_parameters.h"
#include <pxr/base/tf/token.h>
#include <pxr/pxr.h>
#include <pxr/usd/usdShade/shader.h>

PXR_NAMESPACE_OPEN_SCOPE
class UsdShadeMaterial;
PXR_NAMESPACE_CLOSE_SCOPE

namespace ybi
{

struct DataContainer;
struct MaterialHandle;
struct YbiMaterial;

void ParseUsdShadeMaterial(DataContainer *container,
                           pxr::UsdShadeMaterial &material,
                           MaterialHandle &handle,
                           pxr::UsdTimeCode timeCode);

} // namespace ybi
