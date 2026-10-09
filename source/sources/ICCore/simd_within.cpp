// Distance kernels of PointGrid. This file is compiled with -ffp-contract=off:
// every version computes d² with separate multiplications and additions, in
// the order of the nanoflann L2 metric, so that all give the same bits.

#include "headers/ICCore/point_grid.h"

#include <cstdlib>

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define ICHEM_X86 1
#endif

namespace ICCore::simd
{

std::size_t withinScalar(double qx, double qy, double qz, double radiusSquared,
                         const double* xs, const double* ys, const double* zs, std::size_t n,
                         std::uint32_t* found, double* squared)
{
    std::size_t count = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
        const double dx = qx - xs[i];
        double d2 = dx * dx;
        const double dy = qy - ys[i];
        d2 += dy * dy;
        const double dz = qz - zs[i];
        d2 += dz * dz;
        if (d2 < radiusSquared)
        {
            found[count]   = static_cast<std::uint32_t>(i);
            squared[count] = d2;
            ++count;
        }
    }
    return count;
}

#ifdef ICHEM_X86

namespace
{

__attribute__((target("avx2")))
std::size_t withinAvx2Impl(double qx, double qy, double qz, double radiusSquared,
                           const double* xs, const double* ys, const double* zs, std::size_t n,
                           std::uint32_t* found, double* squared)
{
    const __m256d vx = _mm256_set1_pd(qx);
    const __m256d vy = _mm256_set1_pd(qy);
    const __m256d vz = _mm256_set1_pd(qz);
    const __m256d vr = _mm256_set1_pd(radiusSquared);

    std::size_t count = 0;
    std::size_t i = 0;
    for (; i + 4 <= n; i += 4)
    {
        const __m256d dx = _mm256_sub_pd(vx, _mm256_loadu_pd(xs + i));
        __m256d d2 = _mm256_mul_pd(dx, dx);
        const __m256d dy = _mm256_sub_pd(vy, _mm256_loadu_pd(ys + i));
        d2 = _mm256_add_pd(d2, _mm256_mul_pd(dy, dy));
        const __m256d dz = _mm256_sub_pd(vz, _mm256_loadu_pd(zs + i));
        d2 = _mm256_add_pd(d2, _mm256_mul_pd(dz, dz));

        int mask = _mm256_movemask_pd(_mm256_cmp_pd(d2, vr, _CMP_LT_OQ));
        if (mask == 0) continue;
        alignas(32) double lanes[4];
        _mm256_store_pd(lanes, d2);
        while (mask != 0)
        {
            const int lane = __builtin_ctz(static_cast<unsigned>(mask));
            found[count]   = static_cast<std::uint32_t>(i + static_cast<std::size_t>(lane));
            squared[count] = lanes[lane];
            ++count;
            mask &= mask - 1;
        }
    }

    // Last points, one by one
    for (; i < n; ++i)
    {
        const double dx = qx - xs[i];
        double d2 = dx * dx;
        const double dy = qy - ys[i];
        d2 += dy * dy;
        const double dz = qz - zs[i];
        d2 += dz * dz;
        if (d2 < radiusSquared)
        {
            found[count]   = static_cast<std::uint32_t>(i);
            squared[count] = d2;
            ++count;
        }
    }
    return count;
}

}

WithinFunction withinAvx2()
{
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") ? &withinAvx2Impl : nullptr;
}

#else

WithinFunction withinAvx2()
{
    return nullptr;
}

#endif

namespace
{

WithinFunction choose()
{
    const char* forced = std::getenv("ICHEM_SIMD");
    if (forced != nullptr && std::string_view(forced) == "scalar") return &withinScalar;
    const WithinFunction avx2 = withinAvx2();
    return avx2 != nullptr ? avx2 : &withinScalar;
}

}

WithinFunction within()
{
    static const WithinFunction chosen = choose();
    return chosen;
}

std::string_view withinName()
{
    return within() == &withinScalar ? "scalar" : "avx2";
}

}
