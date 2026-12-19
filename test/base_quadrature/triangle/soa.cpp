#include <gtest/gtest.h>

#include <array>
#include <cstddef>

#include "quadints/common/aligned_array.hpp"
#include "quadints/common/soa_points.hpp"
#include "quadints/interface.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "test_utility.hpp"
#include "triangle_cases.hpp"

using namespace quadints::testing;

namespace {

// f(x,y) = x-y. This function is more effective with SoA arguments. Also has counters for scalar/soa_calls
struct linear_soa {
    mutable std::size_t scalar_calls = 0;
    mutable std::size_t soa_calls = 0;

    double operator()(const point2d& point) const {
        ++scalar_calls;
        return point.coords[0] - point.coords[1];
    }

    template <std::size_t N>
    std::array<double, N> operator()(const quadints::SoApoints<point2d, N>& points) const {
        ++soa_calls;
        std::array<double, N> result{};
        for (std::size_t i = 0; i < N; ++i) {
            result[i] = points.coord(0)[i] - points.coord(1)[i];
        }
        return result;
    }
};

// f(x,y) = x - y, as previous function, but returns aligned array.
struct linear_soa_aligned {
    mutable std::size_t scalar_calls = 0;
    mutable std::size_t soa_calls = 0;

    double operator()(const point2d& point) const {
        ++scalar_calls;
        return point.coords[0] - point.coords[1];
    }

    template <std::size_t N>
    quadints::common::vectorized_array<double, N> operator()(const quadints::SoApoints<point2d, N>& points) const {
        ++soa_calls;
        quadints::common::vectorized_array<double, N> result{};
        for (std::size_t i = 0; i < N; ++i) {
            result[i] = points.coord(0)[i] - points.coord(1)[i];
        }
        return result;
    }
};

static_assert(quadints::has_soa_batch_func<linear_soa, point2d, 3>);
static_assert(!quadints::has_soa_batch_func<linear_soa_aligned, point2d, 3>);
#if defined(__AVX512F__) || defined(HAS_AVX512)
static_assert(quadints::has_aligned_soa_batch_func<linear_soa_aligned, point2d, 3, quadints::common::simd_alignment>);
#endif

// int_T p.x - p.y dp
auto expected_linear(const Triangle& triangle) -> double {
    const auto& [v0, v1, v2] = triangle.vertices();
    const double mean_x = (v0.coords[0] + v1.coords[0] + v2.coords[0]) / 3.0;
    const double mean_y = (v0.coords[1] + v1.coords[1] + v2.coords[1]) / 3.0;
    return triangle.mes() * (mean_x - mean_y);
}

template <typename QuadRule>
void check_soa_linear() {
    for (const auto& test_case : TriangleCases()) {
        SCOPED_TRACE(test_case.name);
        linear_soa func;
        const double result = quadints::integrate<QuadRule>(func, test_case.tri);
        const double expected = expected_linear(test_case.tri);
        EXPECT_NEAR(result, expected, 1e-12);
        EXPECT_EQ(func.soa_calls, 1u);
        EXPECT_EQ(func.scalar_calls, 0u);
    }
}

#if defined(__AVX512F__) || defined(HAS_AVX512)
template <typename QuadRule>
void check_aligned_soa_linear() {
    for (const auto& test_case : TriangleCases()) {
        SCOPED_TRACE(test_case.name);

        linear_soa_aligned func;
        const double result = quadints::integrate<QuadRule>(func, test_case.tri);
        const double expected = expected_linear(test_case.tri);

        EXPECT_NEAR(result, expected, 1e-12);
        EXPECT_EQ(func.soa_calls, 1u);
        EXPECT_EQ(func.scalar_calls, 0u);
    }
}
#endif

TEST(SoaLinearIntegrateTest, TriangleQuadrature1) { check_soa_linear<quadints::TriangleQuadrature<double, 1>>(); }

TEST(SoaLinearIntegrateTest, TriangleQuadrature3) { check_soa_linear<quadints::TriangleQuadrature<double, 3>>(); }

TEST(SoaLinearIntegrateTest, TriangleQuadrature7) { check_soa_linear<quadints::TriangleQuadrature<double, 7>>(); }

#if defined(__AVX512F__) || defined(HAS_AVX512)
TEST(SoaAlignedLinearIntegrateTest, TriangleQuadrature1) {
    check_aligned_soa_linear<quadints::TriangleQuadrature<double, 1>>();
}

TEST(SoaAlignedLinearIntegrateTest, TriangleQuadrature3) {
    check_aligned_soa_linear<quadints::TriangleQuadrature<double, 3>>();
}

TEST(SoaAlignedLinearIntegrateTest, TriangleQuadrature7) {
    check_aligned_soa_linear<quadints::TriangleQuadrature<double, 7>>();
}
#endif

}  // namespace
