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

struct YbiMaterial;
struct DataContainer;

pxr::UsdShadeShader GetMaterialSurfaceShader(const pxr::UsdShadeMaterial &material);
void LoadOpenPbrMaterial(const pxr::UsdShadeShader &shader,
                         pxr::UsdTimeCode timeCode,
                         OpenPbrMaterial *material);
void LoadMaterialXSurface(const pxr::UsdShadeShader &shader,
                          pxr::UsdTimeCode timeCode,
                          MaterialGraph *material);

void LoadYbiSurface(const pxr::UsdShadeShader &shader,
                    pxr::UsdTimeCode timeCode,
                    DataContainer *container,
                    YbiMaterial *material);

} // namespace ybi
