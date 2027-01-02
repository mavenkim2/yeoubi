#pragma once

#include "core/assert.h"
#include "device/cuda_compat.h"

#if defined(__CUDACC_RTC__)
#include <cuda/std/limits>
#else
#include <limits>
#endif

#if defined(SIMD_4)
#include <xmmintrin.h>
#endif

#define YBI_PI 3.14159265358979323846f
#define YBI_TWO_PI 6.28318530717958647692f
#define YBI_RCP_PI 0.318309886f
#define YBI_PI_OVER_2 1.57079632679489661923f
#define YBI_PI_OVER_4 0.78539816339744830962f
#define FLOAT_BEFORE_ONE 0x1.fffffep-1f

namespace ybi
{

// The Windows INFINITY macro converts an overflowing double literal to float.
#if defined(__CUDACC_RTC__)
inline constexpr float FLOAT_INFINITY = cuda::std::numeric_limits<float>::infinity();
#else
inline constexpr float FLOAT_INFINITY = std::numeric_limits<float>::infinity();
#endif

template <typename T, typename U>
YBI_CPU_GPU auto CeilDiv(T value, U divisor)
{
    return (value + divisor - 1) / divisor;
}

template <typename T>
YBI_CPU_GPU constexpr T Clamp(T value, T minValue, T maxValue)
{
    return value < minValue ? minValue : (value > maxValue ? maxValue : value);
}

template <typename T>
YBI_CPU_GPU constexpr T Min(T a, T b)
{
    return a < b ? a : b;
}

template <typename T>
YBI_CPU_GPU constexpr T Max(T a, T b)
{
    return a > b ? a : b;
}

YBI_CPU_GPU float Floor(float a)
{
    return floorf(a);
}

YBI_CPU_GPU float Abs(float a)
{
    return fabsf(a);
}

YBI_CPU_GPU bool IsFinite(float value)
{
#if defined(__CUDACC_RTC__)
    return cuda::std::isfinite(value);
#elif defined(__CUDA_ARCH__)
    return isfinite(value);
#else
    return std::isfinite(value);
#endif
}

YBI_CPU_GPU float Cos(float a)
{
    return cosf(a);
}

YBI_CPU_GPU double Cos(double a)
{
    return cos(a);
}

YBI_CPU_GPU float Sin(float a)
{
    return sinf(a);
}

YBI_CPU_GPU double Sin(double a)
{
    return sin(a);
}

YBI_CPU_GPU float Exp(float e)
{
    return expf(e);
}

YBI_CPU_GPU float Log(float value)
{
    return logf(value);
}

YBI_CPU_GPU constexpr float SafeDivide(float value, float divisor, float alternative = 0.f)
{
    return divisor == 0.f ? alternative : value / divisor;
}

// Returns an approximate reciprocal square root when the target provides a
// hardware implementation. Other targets use the precise scalar expression.
YBI_CPU_GPU float RcpSqrt(float a)
{
#if defined(__CUDA_ARCH__)
    return rsqrtf(a);
#elif defined(SIMD_4)
    return _mm_cvtss_f32(_mm_rsqrt_ss(_mm_set_ss(a)));
#else
    return 1.0f / sqrtf(a);
#endif
}

YBI_CPU_GPU constexpr float DegreesToRadians(float degrees)
{
    return degrees * (YBI_PI / 180.f);
}

template <typename T>
YBI_CPU_GPU void Swap(T &a, T &b)
{
    T temp = a;
    a = b;
    b = temp;
}

template <typename T>
YBI_CPU_GPU T Sqr(const T &v)
{
    return v * v;
}

YBI_CPU_GPU float Pow(float x, float y)
{
    return powf(x, y);
}

template <typename T>
YBI_CPU_GPU T Pow4(const T &v)
{
    return Sqr(v) * Sqr(v);
}

YBI_CPU_GPU float Sqrt(const float v)
{
    return sqrtf(v);
}

template <typename T>
YBI_CPU_GPU T Root4(const T &v)
{
    return Sqrt(Sqrt(v));
}

YBI_CPU_GPU float Lerp(float a, float b, float t)
{
    return a + (b - a) * t;
}

YBI_GPU float ClampRandomNumber(float u)
{
    YBI_ASSERT(u >= 0.f);
    u = Min(u, FLOAT_BEFORE_ONE);
    return u;
}

YBI_CPU_GPU float Gaussian(float x, float mu = 0, float sigma = 1)
{
    return 1 / Sqrt(2 * YBI_PI * sigma * sigma) * Exp(-Sqr(x - mu) / (2 * sigma * sigma));
}

YBI_CPU_GPU float GaussianEvaluate(float x, float y, float sigma, float expX, float expY)
{
    return (Max(0.f, Gaussian(x, 0, sigma) - expX) * Max(0.f, Gaussian(y, 0, sigma) - expY));
}

} // namespace ybi
