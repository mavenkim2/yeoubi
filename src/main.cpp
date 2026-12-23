#include "application.h"
#include "core/arena.h"
#include "core/assert.h"
#include "core/math.h"
#include "core/platform.h"
#include "core/string_helpers.h"
#include "device/device.h"
#include "display_device/display_device.h"
#include "input/camera_controller.h"
#include "io/usd.h"
#include "kernel/launch/kernel_params.h"
#include "material/lut.h"
#include "render/progressive_state.h"
#include "render/render_system.h"
#include "render/virtual_texture/manager.h"
#include "scene/scene.h"
#include <cerrno>
#include <charconv>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <GLFW/glfw3.h>
#ifdef YBI_ENABLE_VULKAN
#include <imgui.h>
#endif

using namespace ybi;

int main(int argc, char **argv)
{
    bool pathTrace = false;
    bool interactive = false;
    uint32_t samplesPerPixel = 0;
    int maxDepth = 10;
    std::string filename;
    std::string outputPath = "render.png";
    std::string cameraPath;
    std::string guidingExportPath;
    std::optional<Vec2u> pixel;
    bool positionalOnly = false;
    DeviceKind deviceKind = DeviceKind::CPU;
    const auto printUsage = []() {
        std::printf(
            "Usage: yeoubi [scene] [--path-trace | --interactive] [--spp 1..4096] "
            "[--maxdepth N] [--device cpu|gpu] "
            "[--output file.png] [--camera file.json] [--pixel X Y]\n"
            "A scene path selects offline rendering; --interactive opens the window instead.\n"
            "With no scene, open a USD file from File > Open USD.\n"
            "--spp sets offline samples (default 16).\n"
            "--maxdepth sets the maximum path depth in either mode (positive integer, default "
            "10).\n"
            "--device cpu|gpu (default cpu). GPU requires CUDA.\n"
            "--output sets its PNG name (default render.png).\n"
            "Interactive mode ignores --output.\n"
            "--camera overrides USD cameras in either mode. Export one from the interactive File "
            "menu.\n"
            "--pixel renders one offline pixel and writes a 1x1 PNG.\n"
            "--export-guiding file.json exports the trained guiding cells after offline "
            "rendering.\n"
            "Esc: toggle camera controls; WASD/QE: move; mouse: look; R: reset accumulation.\n");
    };
    const auto parsePixelCoordinate = [](const char *text, uint32_t *coordinate) {
        if (!text[0] || text[0] == '-' || text[0] == '+')
            return false;
        char *end = nullptr;
        errno = 0;
        const unsigned long long value = std::strtoull(text, &end, 10);
        if (errno || end == text || *end || value > std::numeric_limits<uint32_t>::max())
            return false;
        *coordinate = static_cast<uint32_t>(value);
        return true;
    };
    for (int i = 1; i < argc; ++i)
    {
        if (!positionalOnly && std::strcmp(argv[i], "--help") == 0)
        {
            printUsage();
            return 0;
        }
        else if (!positionalOnly && std::strcmp(argv[i], "--") == 0)
            positionalOnly = true;
        else if (!positionalOnly && std::strcmp(argv[i], "--path-trace") == 0)
            pathTrace = true;
        else if (!positionalOnly && std::strcmp(argv[i], "--interactive") == 0)
        {
            interactive = true;
            pathTrace = true;
        }
        else if (!positionalOnly && std::strcmp(argv[i], "--spp") == 0 && i + 1 < argc)
        {
            char *end = nullptr;
            errno = 0;
            const long value = std::strtol(argv[++i], &end, 10);
            if (errno || end == argv[i] || *end || value < 1 || value > 4096)
            {
                std::fprintf(stderr, "--spp must be an integer from 1 to 4096.\n");
                return 1;
            }
            samplesPerPixel = static_cast<uint32_t>(value);
        }
        else if (!positionalOnly && (std::strcmp(argv[i], "--maxdepth") == 0 ||
                                     std::strcmp(argv[i], "--max-depth") == 0))
        {
            const char *text = i + 1 < argc ? argv[++i] : "";
            const char *end = text + std::strlen(text);
            const auto result = std::from_chars(text, end, maxDepth);
            if (result.ec != std::errc{} || result.ptr != end || maxDepth < 1)
            {
                std::fprintf(stderr, "--maxdepth requires a positive integer.\n");
                return 1;
            }
        }
        else if (!positionalOnly && std::strcmp(argv[i], "--device") == 0)
        {
            if (i + 1 >= argc || argv[i + 1][0] == '-')
            {
                std::fprintf(stderr, "--device requires cpu|gpu.\n");
                return 1;
            }

            std::string type = argv[++i];
            ToLower(type);

            if (type == "cpu")
            {
                deviceKind = DeviceKind::CPU;
            }
            else if (type == "gpu")
            {
                deviceKind = DeviceKind::GPU;
            }
            else
            {
                std::fprintf(stderr, "--device requires cpu|gpu.\n");
                return 1;
            }
        }
        else if (!positionalOnly && std::strcmp(argv[i], "--output") == 0)
        {
            if (i + 1 >= argc || argv[i + 1][0] == '-')
            {
                std::fprintf(stderr, "--output requires a PNG filename.\n");
                return 1;
            }
            outputPath = argv[++i];
        }
        else if (!positionalOnly && std::strcmp(argv[i], "--export-guiding") == 0)
        {
            if (i + 1 >= argc || !argv[i + 1][0] || argv[i + 1][0] == '-')
            {
                std::fprintf(stderr, "--export-guiding requires a JSON filename.\n");
                return 1;
            }
            guidingExportPath = argv[++i];
        }
        else if (!positionalOnly && std::strcmp(argv[i], "--camera") == 0)
        {
            if (i + 1 >= argc || argv[i + 1][0] == '-')
            {
                std::fprintf(stderr, "--camera requires a JSON filename.\n");
                return 1;
            }
            cameraPath = argv[++i];
        }
        else if (!positionalOnly && std::strcmp(argv[i], "--pixel") == 0)
        {
            uint32_t x = 0;
            uint32_t y = 0;
            if (i + 2 >= argc || !parsePixelCoordinate(argv[i + 1], &x) ||
                !parsePixelCoordinate(argv[i + 2], &y))
            {
                std::fprintf(stderr, "--pixel requires non-negative X and Y coordinates.\n");
                return 1;
            }
            pixel = Vec2u(x, y);
            i += 2;
        }
        else if (!positionalOnly && argv[i][0] == '-')
        {
            std::fprintf(stderr, "Unknown or incomplete option: %s\n", argv[i]);
            return 1;
        }
        else if (filename.empty())
            filename = argv[i];
        else
        {
            std::fprintf(stderr, "Expected one scene filename; extra argument: %s\n", argv[i]);
            return 1;
        }
    }
    if (samplesPerPixel == 0)
        samplesPerPixel = interactive ? 1u : 16u;
    if (pixel && (interactive || filename.empty()))
    {
        std::fprintf(stderr, "--pixel is available only for offline rendering with a scene.\n");
        return 1;
    }

    std::optional<CameraJson> cameraOverride;
    if (!guidingExportPath.empty())
    {
        if (interactive || filename.empty())
        {
            std::fprintf(stderr, "--export-guiding requires offline rendering with a scene.\n");
            return 1;
        }
#if !defined(YBI_ENABLE_PATH_GUIDING)
        std::fprintf(stderr, "--export-guiding requires YBI_ENABLE_PATH_GUIDING=ON.\n");
        return 1;
#endif
    }
    if (!cameraPath.empty())
    {
        CameraJson camera;
        std::string error;
        if (!LoadCameraJson(cameraPath, &camera, &error))
        {
            std::fprintf(stderr, "%s\n", error.c_str());
            return 1;
        }
        cameraOverride = camera;
    }

    if (interactive || filename.empty())
    {
        glfwInit();
        glfwWindowHint(GLFW_CLIENT_API, GLFW_NO_API);
        {
            InteractiveApplication app(deviceKind, maxDepth, filename, cameraOverride);
            app.Run();
        }
        glfwTerminate();
    }
    else
    {
        OfflineApplication app(deviceKind,
                               filename,
                               samplesPerPixel,
                               maxDepth,
                               outputPath,
                               cameraOverride,
                               pixel,
                               guidingExportPath);
        app.Run();
    }
    return 0;
}
