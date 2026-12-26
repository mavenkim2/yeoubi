#pragma once

#include "core/math.h"
#include "core/vec4f.h"
#include "device/device_texture.h"

namespace ybi
{

struct CPUTexture
{
    void *data;
    DeviceTextureInfo info;
};

YBI_GPU Vec4f
SampleCPUTexture(uint64_t handle, TextureFormat format, float u, float v, uint32_t layer)
{
    const auto *texture = reinterpret_cast<const CPUTexture *>(handle);
    YBI_ASSERT(texture && texture->data);

    const uint32_t width = texture->info.width;
    const uint32_t height = texture->info.height;

    YBI_ASSERT(format == TextureFormat::RGBA32_FLOAT);
    YBI_ASSERT(texture->info.format == format);
    YBI_ASSERT(width && height);
    YBI_ASSERT(layer < Max(1u, texture->info.layers));

    const auto *pixels =
        static_cast<const Vec4f *>(texture->data) + size_t(layer) * width * height;
    const bool wrapU = texture->info.addressMode[0] == TextureAddressMode::Wrap;
    const bool wrapV = texture->info.addressMode[1] == TextureAddressMode::Wrap;
    u = wrapU ? u - Floor(u) : Clamp(u, 0.f, 1.f);
    v = wrapV ? v - Floor(v) : Clamp(v, 0.f, 1.f);

    if (texture->info.filterType == FilterType::Point)
    {
        const uint32_t x = Min(uint32_t(u * width), width - 1);
        const uint32_t y = Min(uint32_t(v * height), height - 1);
        return pixels[size_t(y) * width + x];
    }

    const float x = u * width - 0.5f;
    const float y = v * height - 0.5f;
    const int ix = int(Floor(x));
    const int iy = int(Floor(y));
    auto address = [](int i, uint32_t size, bool wrap) {
        if (i < 0)
            return wrap ? size - 1 : 0u;
        if (uint32_t(i) >= size)
            return wrap ? 0u : size - 1;
        return uint32_t(i);
    };

    const uint32_t x0 = address(ix, width, wrapU);
    const uint32_t x1 = address(ix + 1, width, wrapU);
    const Vec4f *row0 = pixels + size_t(address(iy, height, wrapV)) * width;
    const Vec4f *row1 = pixels + size_t(address(iy + 1, height, wrapV)) * width;
    return Lerp(Lerp(row0[x0], row0[x1], x - ix), Lerp(row1[x0], row1[x1], x - ix), y - iy);
}

} // namespace ybi
