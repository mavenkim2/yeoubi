#include "core/arena.h"
#include "device/device_memory.h"
#include "device/device_texture.h"
#include "kernel/scene.h"
#include "material/material.h"
#include "material/material_compilation.h"
#include "render/virtual_texture/manager.h"
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace ybi
{

class VirtualTextureManager;

struct BufferHandle;
struct DataContainer;
struct KernelParams;
struct OpenPbrMaterial;
struct SceneImportContext;
struct DisplayDevice;
struct Device;
struct Scene;

struct GeometryManager
{
    void BuildClusterMeshBVHsAndUpload(Device *device,
                                       DataContainer *container,
                                       DeviceScene *deviceScene,
                                       const Array<BufferHandle> &meshHandles,
                                       Array<Object> &objects,
                                       Array<int> &objectBVHIndices);
    void BuildTriangleMeshBVHsAndUpload(Device *device,
                                        DataContainer *container,
                                        DeviceScene *deviceScene,
                                        const Array<BufferHandle> &meshHandles,
                                        Array<Object> &objects,
                                        Array<int> &objectBVHIndices);
    void
    Update(Device *device, DataContainer *container, Scene *rootScene, DeviceScene *deviceScene);

    void UpdateVolumes(Device *device, DataContainer *container, DeviceScene *deviceScene);
};

struct AttributeManager
{
    AttributeId counter;
    std::unordered_map<std::string, AttributeId> attributeIdMap;

    AttributeId GetOrAdd(const std::string &name);
    void FindPrimvars(DataContainer *container, SceneImportContext *context);
};

struct MaterialManager
{
    Arena arena;

    // Maps material node to MaterialTextureHandle
    std::unordered_map<const MaterialNode *, MaterialTextureHandle> textureNodeToHandle;
    VirtualTextureManager *virtualTextureManager = nullptr;
    AttributeManager attributeManager;
    MaterialCompiler materialCompiler;

    ~MaterialManager();
    void AddTextures(MaterialGraph &graph, MaterialNodeId nodeId);
    DeviceMaterialExpression ProcessMaterialGraph(OpenPbrMaterial &material,
                                                  MaterialNodeId member,
                                                  std::vector<uint32_t> &nodes);
    std::string ProcessMaterialXMaterial(MaterialGraph &material);
    void Update(Device *device,
                DisplayDevice *displayDevice,
                DataContainer *container,
                DeviceScene *deviceScene,
                SceneImportContext *importContext);
};

class FilterManager
{
private:
    Device *device;

    DeviceBuffer<float> conditionalCDF;
    DeviceBuffer<float> marginalCDF;

    float radius = 1.5f;
    uint32_t dim = 48;

public:
    FilterManager(Device *device);
    ~FilterManager();

    void PopulateKernelParams(KernelParams &params) const;
};

struct RenderSystem
{
    struct EnvmapLightResources
    {
        DeviceTexture texture{};
        DeviceBuffer<AliasEntry> conditionalAlias;
        DeviceBuffer<AliasEntry> marginalAlias;
    };

    Scene *rootScene;
    DataContainer *dataContainer;

    DeviceScene deviceScene{};

    Device *device;
    DisplayDevice *displayDevice;

    // Data managers
    GeometryManager geometryManager;
    MaterialManager materialManager;
    std::vector<EnvmapLightResources> envmapLightResources;
    FilterManager filterManager;

    RenderSystem(Device *device,
                 DisplayDevice *displayDevice,
                 DataContainer *container,
                 Scene *rootScene,
                 VirtualTextureManager *virtualTextureManager = nullptr);
    ~RenderSystem();
    void Update(SceneImportContext *context);
    void UpdateEnvmapLights();
    void ReleaseEnvmapLights();
};

} // namespace ybi
