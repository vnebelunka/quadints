#include <gtest/gtest.h>
#include <immintrin.h>

#include <array>
#include <cmath>
#include <cstddef>

#include "quadints/quadratures/quads_triangle.hpp"
#include "sleef.h"
#include "test_utility.hpp"

using namespace quadints::testing;

struct cos10 {
    double w = 10;
    double operator()(const point2d& point) const { return cos(w * (point.coords[0] + point.coords[1])); }
    double operator()(const point2d& pointx, const point2d& pointy) const {
        return cos(w * (pointx.coords[0] + pointy.coords[1]));
    }

    template <std::size_t N>
    quadints::common::vectorized_array<double, N> operator()(const std::array<point2d, N>& pts) const {
        quadints::common::vectorized_array<double, N> result;
        std::size_t i = 0;
        for (; i < N; ++i) {
            result[i] = operator()(pts[i]);
        }
        return result;
    }
    template <std::size_t N>
    quadints::common::vectorized_array<double, N * N> operator()(const std::array<point2d, N>& ptsX,
                                                                 const std::array<point2d, N>& ptsY) const {
        quadints::common::vectorized_array<double, N * N> result;
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = 0; j < N; ++j) {
                result[i * N + j] = operator()(ptsX[i], ptsY[j]);
            }
        }
        return result;
    }
};

namespace {

template <std::size_t N>
void VerifyCos10Batch() {
    cos10 func;
    std::array<point2d, N> ptsX{};
    std::array<point2d, N> ptsY{};

    // Заполняем тестовыми точками с разными знаками и масштабами
    for (std::size_t i = 0; i < N; ++i) {
        const double t = static_cast<double>(i);
        ptsX[i] = point2d{0.13 * t - 0.7, -0.21 * t + 0.4};
        ptsY[i] = point2d{-0.17 * t + 0.9, 0.29 * t - 0.5};
    }

    // 1. Проверка 1D batch-версии: operator()(ptsX)
    const auto batch_1d = func(ptsX);
    for (std::size_t i = 0; i < N; ++i) {
        const double expected = func(ptsX[i]);
        EXPECT_NEAR(batch_1d[i], expected, 1e-14) << "1D mismatch at N=" << N << ", i=" << i;
    }

    // 2. Проверка 2D batch-версии: operator()(ptsX, ptsY)
    const auto batch_2d = func(ptsX, ptsY);
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = 0; j < N; ++j) {
            const double expected = func(ptsX[i], ptsY[j]);
            EXPECT_NEAR(batch_2d[i * N + j], expected, 1e-14) << "2D mismatch at N=" << N << ", i=" << i << ", j=" << j;
        }
    }
}

}  // namespace

TEST(Cos10Test, BatchMatchesScalarAcrossSizes) {
    VerifyCos10Batch<1>();   // граничный случай: 1 элемент
    VerifyCos10Batch<5>();   // N < 8: только скалярная ветка
    VerifyCos10Batch<8>();   // N == 8: ровно 1 регистр AVX-512, ветка (N % 8 == 0)
    VerifyCos10Batch<13>();  // N > 8, N % 8 != 0: AVX-512 + _mm512_storeu_pd + скалярный хвост
    VerifyCos10Batch<16>();  // N == 16: 2 регистра AVX-512 без остатка
}
