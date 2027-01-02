#pragma once

#include "core/affine_transform.h"
#include "core/matrix4x4.h"
#include "device/device_texture.h"
#include "kernel/guiding/vspg_types.h"
#if defined(YBI_ENABLE_PATH_GUIDING)
#include "kernel/guiding/radiance_recorder.h"
#endif
#include "kernel/guiding/types.h"
#include "kernel/scene.h"
#include "kernel/texture/types.h"

namespace ybi
{

struct KernelParams
{
    // Camera
    Vec3f cameraPosition;
    float fovRadians;
    Matrix4x4 cameraFromRaster;
    AffineTransform renderFromCamera;
    float lensRadius;
    int imageWidth;
    int imageHeight;
    uint32_t pixelOffsetX;
    uint32_t pixelOffsetY;

    // BVH
    uint64_t bvhHandle;

    uint64_t imageHandle;
    Vec3f *kernelOutput;

    // Geometry
    DeviceScene scene;
    int maxDepth;
    uint32_t samplesPerPixel;
    uint32_t sampleOffset;
    Vec3f *accumulation;
    uint32_t accumulatedSamples;
    Vec3f *albedoAccumulation;
    Vec3f *normalAccumulation;

#if defined(YBI_ENABLE_PATH_GUIDING)
    RadianceRecorder radianceRecorder;
    const PathGuidingKdTreeParams *pathGuiding;
#endif

#if 1
    VSPGBuffers vspgBuffers;
#endif

    // Filter tables
    const float *conditional;
    const float *marginal;
    uint32_t filterDim;
    float filterRadius;

    // OpenPBR lookup tables
    uint64_t opaqueDielectricEnergyComplementTexture;
    uint64_t opaqueDielectricAverageEnergyComplementTexture;

    // Virtual textures
    DeviceTextureDescriptor *textureDescriptors;
    PageDescriptor *pageDescriptors;
    uint32_t *pageDescriptorBits;
    FeedbackRequest *feedbackRequests;
};

} // namespace ybi
