#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstddef>

#include "quadints/common/aligned_array.hpp"
#include "quadints/common/common.hpp"
#include "test_utility.hpp"

using namespace quadints::common;
using namespace quadints::testing;

namespace {

struct cos10_aligned {
    double w = 10.0;

    double operator()(const point2d& pointx, const point2d& pointy) const {
        return std::cos(w * (pointx.coords[0] + pointy.coords[1]));
    }

    template <std::size_t N, std::size_t M>
    aligned_array<double, N * M, vectorization_alignment<double>> operator()(
        const std::array<point2d, N>& points_x, const std::array<point2d, M>& points_y) const {
        aligned_array<double, N * M, vectorization_alignment<double>> result{};

        for (std::size_t j = 0; j < M; ++j) {
            for (std::size_t i = 0; i < N; ++i) result[j * N + i] = (*this)(points_x[i], points_y[j]);
        }

        return result;
    }
};

struct cos10_scalar {
    double operator()(const point2d& pointx, const point2d& pointy) const {
        return std::cos(10.0 * (pointx.coords[0] + pointy.coords[1]));
    }
};

struct cos10_unaligned {
    double operator()(const point2d& pointx, const point2d& pointy) const {
        return std::cos(10.0 * (pointx.coords[0] + pointy.coords[1]));
    }

    template <std::size_t N, std::size_t M>
    std::array<double, N * M> operator()(const std::array<point2d, N>& points_x,
                                         const std::array<point2d, M>& points_y) const {
        std::array<double, N * M> result{};

        for (std::size_t j = 0; j < M; ++j) {
            for (std::size_t i = 0; i < N; ++i) result[j * N + i] = (*this)(points_x[i], points_y[j]);
        }

        return result;
    }
};

}  // namespace

using namespace quadints;

using point_type = point2d;

constexpr auto alignment = vectorization_alignment<double>;

TEST(BatchAlign2dTest, DetectsAlignedBatchFunction) {
    EXPECT_TRUE((has_aligned_batch_func_2d<cos10_aligned, point_type, point_type, 4, 4, alignment>));
    EXPECT_TRUE((has_aligned_batch_func_2d<cos10_aligned, point_type, point_type, 8, 8, alignment>));
    EXPECT_TRUE((has_aligned_batch_func_2d<cos10_aligned, point_type, point_type, 16, 16, alignment>));
    EXPECT_TRUE((has_aligned_batch_func_2d<cos10_aligned, point_type, point_type, 4, 8, alignment>));
    EXPECT_TRUE((has_aligned_batch_func_2d<cos10_aligned, point_type, point_type, 8, 4, alignment>));
}

TEST(BatchAlign2dTest, DetectsBatchFunction) {
    EXPECT_TRUE((has_batch_func2<cos10_unaligned, point_type, point_type, 4, 4>));
    EXPECT_TRUE((has_batch_func2<cos10_unaligned, point_type, point_type, 8, 8>));
    EXPECT_TRUE((has_batch_func2<cos10_unaligned, point_type, point_type, 16, 16>));
    EXPECT_TRUE((has_batch_func2<cos10_unaligned, point_type, point_type, 4, 8>));
    EXPECT_TRUE((has_batch_func2<cos10_unaligned, point_type, point_type, 8, 4>));
}

TEST(BatchAlign2dTest, RejectsUnalignedWhenNeeded) {
    EXPECT_FALSE((has_batch_func2<cos10_scalar, point_type, point_type, 4, 4>));
    // For now aligned and unaligned versions dont intersect, cause batch_func requires std::array as return.
    // It may change when we'll introduce our common containers to lib and their return types;
    EXPECT_FALSE((quadints::has_batch_func2<cos10_aligned, point_type, point_type, 4, 4>));
}

TEST(BatchAlign2dTest, RejectsAlignedWhenNeeded) {
    EXPECT_FALSE((has_aligned_batch_func_2d<cos10_scalar, point_type, point_type, 4, 4, alignment>));
    EXPECT_FALSE((has_aligned_batch_func_2d<cos10_unaligned, point_type, point_type, 4, 4, alignment>));
}

template <std::size_t N, std::size_t M>
void VerifyCos10Batch() {
    cos10_aligned func;
    std::array<point2d, N> pts_x{};
    std::array<point2d, M> pts_y{};

    // Заполняем тестовыми точками с разными знаками и масштабами.
    for (std::size_t i = 0; i < N; ++i) {
        const double t = static_cast<double>(i);
        pts_x[i] = point2d{0.13 * t - 0.7, -0.21 * t + 0.4};
    }
    for (std::size_t j = 0; j < M; ++j) {
        const double t = static_cast<double>(j);
        pts_y[j] = point2d{-0.17 * t + 0.9, 0.29 * t - 0.5};
    }

    const auto batch_2d = func(pts_x, pts_y);
    for (std::size_t j = 0; j < M; ++j) {
        for (std::size_t i = 0; i < N; ++i) {
            EXPECT_NEAR(batch_2d[j * N + i], func(pts_x[i], pts_y[j]), 1e-14)
                << "2D mismatch at N=" << N << ", M=" << M << ", i=" << i << ", j=" << j;
        }
    }
}

TEST(BatchAlign2dTest, BatchMatchesScalar) {
    VerifyCos10Batch<1, 1>();
    VerifyCos10Batch<4, 4>();
    VerifyCos10Batch<5, 5>();
    VerifyCos10Batch<8, 8>();
    VerifyCos10Batch<13, 13>();
    VerifyCos10Batch<16, 16>();
    VerifyCos10Batch<17, 17>();
    VerifyCos10Batch<128, 128>();
    VerifyCos10Batch<4, 8>();
    VerifyCos10Batch<8, 4>();
}
