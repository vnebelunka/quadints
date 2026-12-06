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

    double operator()(const point2d& point) const { return std::cos(w * (point.coords[0] + point.coords[1])); }

    template <std::size_t N>
    aligned_array<double, N, vectorization_alignment<double>> operator()(const std::array<point2d, N>& points) const {
        aligned_array<double, N, vectorization_alignment<double>> result{};

        for (std::size_t i = 0; i < N; ++i) result[i] = (*this)(points[i]);

        return result;
    }
};

struct cos10_scalar {
    double operator()(const point2d& point) const { return std::cos(10.0 * (point.coords[0] + point.coords[1])); }
};

struct cos10_unaligned {
    double operator()(const point2d& point) const { return std::cos(10.0 * (point.coords[0] + point.coords[1])); }

    template <std::size_t N>
    std::array<double, N> operator()(const std::array<point2d, N>& points) const {
        std::array<double, N> result{};

        for (std::size_t i = 0; i < N; ++i) result[i] = (*this)(points[i]);

        return result;
    }
};

}  // namespace

using namespace quadints;

using point_type = point2d;

constexpr auto alignment = vectorization_alignment<double>;

TEST(BatchAlignTest, DetectsAlignedBatchFunction) {
    EXPECT_TRUE((has_aligned_batch_func<cos10_aligned, point_type, 4, alignment>));
    EXPECT_TRUE((has_aligned_batch_func<cos10_aligned, point_type, 8, alignment>));
    EXPECT_TRUE((has_aligned_batch_func<cos10_aligned, point_type, 16, alignment>));
}

TEST(BatchAlignTest, DetectsBatchFunction) {
    EXPECT_TRUE((has_batch_func<cos10_unaligned, point_type, 4>));
    EXPECT_TRUE((has_batch_func<cos10_unaligned, point_type, 8>));
    EXPECT_TRUE((has_batch_func<cos10_unaligned, point_type, 16>));
}

TEST(BatchAlignTest, RejectsUnalignedWhenNeeded) {
    EXPECT_FALSE((has_batch_func<cos10_scalar, point_type, 4>));
    // For now aligned and unaligned versions dont intersect, cause batch_func requires std::array as return.
    // It may change when we'll introduce our common containers to lib and their return types;
    EXPECT_FALSE((quadints::has_batch_func<cos10_aligned, point_type, 4>));
}

TEST(BatchAlignTest, RejectsAlignedWhenNeeded) {
    EXPECT_FALSE((has_aligned_batch_func<cos10_scalar, point_type, 4, alignment>));
    EXPECT_FALSE((has_aligned_batch_func<cos10_unaligned, point_type, 4, alignment>));
}

template <std::size_t N>
void check_batch_results() {
    cos10_aligned f{10.0};
    std::array<point_type, N> points{};

    for (std::size_t i = 0; i < N; ++i) {
        points[i].coords[0] = 0.1 * i;
        points[i].coords[1] = 0.2 * i;
    }

    const auto batch_result = f(points);

    for (std::size_t i = 0; i < N; ++i) {
        const double expected = f(points[i]);

        EXPECT_NEAR(batch_result[i], expected, 1e-12) << "Mismatch at index " << i;
    }
}

TEST(BatchAlignTest, BatchResultsMatchScalarResults) {
    check_batch_results<1>();
    check_batch_results<4>();
    check_batch_results<5>();
    check_batch_results<8>();
    check_batch_results<17>();
    check_batch_results<128>();
}
