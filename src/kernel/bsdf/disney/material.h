#pragma once

#include "core/vec3f.h"
#include "device/cuda_compat.h"

namespace ybi
{

struct DisneyMaterial
{
    Vec3f baseColor;
    float roughness;
    float ior;
    float metallic;

    float sheen;
    float sheenTint;
    float specularTint;

    float clearcoat;
    float clearcoatGloss;

    uint32_t baseColorTexture = ~0u;
    bool ocean = false;
};

using DeviceDisneyMaterial = DisneyMaterial;

} // namespace ybi
