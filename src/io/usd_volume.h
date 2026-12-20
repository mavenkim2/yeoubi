#pragma once

#include <pxr/usd/usd/prim.h>

namespace ybi
{

struct Volume;

void ProcessVolume(Volume &volume, pxr::UsdPrim prim);

} // namespace ybi
