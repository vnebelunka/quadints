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

// f(p1, p2) = ||p1 - p2||^2
struct distance2_soa {
    mutable std::size_t scalar_calls = 0;
    mutable std::size_t soa_calls = 0;

    double operator()(const point2d& p1, const point2d& p2) const {
        ++scalar_calls;
        const double dx = p1.coords[0] - p2.coords[0];
        const double dy = p1.coords[1] - p2.coords[1];
        return (dx * dx) + (dy * dy);
    }

    template <std::size_t N, std::size_t M>
    std::array<double, N * M> operator()(const quadints::SoApoints<point2d, N>& pts1,
                                         const quadints::SoApoints<point2d, M>& pts2) const {
        ++soa_calls;
        std::array<double, N * M> result{};
        for (std::size_t j = 0; j < M; ++j) {
            for (std::size_t i = 0; i < N; ++i) {
                const double dx = pts1.coord(0)[i] - pts2.coord(0)[j];
                const double dy = pts1.coord(1)[i] - pts2.coord(1)[j];
                result[j * N + i] = (dx * dx) + (dy * dy);
            }
        }
        return result;
    }
};

// f(p1, p2) = ||p1 - p2||^2, but returns aligned array.
struct distance2_soa_aligned {
    mutable std::size_t scalar_calls = 0;
    mutable std::size_t soa_calls = 0;

    double operator()(const point2d& p1, const point2d& p2) const {
        ++scalar_calls;
        const double dx = p1.coords[0] - p2.coords[0];
        const double dy = p1.coords[1] - p2.coords[1];
        return (dx * dx) + (dy * dy);
    }

    template <std::size_t N, std::size_t M>
    quadints::common::vectorized_array<double, N * M> operator()(const quadints::SoApoints<point2d, N>& pts1,
                                                                 const quadints::SoApoints<point2d, M>& pts2) const {
        ++soa_calls;
        quadints::common::vectorized_array<double, N * M> result{};
        for (std::size_t j = 0; j < M; ++j) {
            for (std::size_t i = 0; i < N; ++i) {
                const double dx = pts1.coord(0)[i] - pts2.coord(0)[j];
                const double dy = pts1.coord(1)[i] - pts2.coord(1)[j];
                result[j * N + i] = (dx * dx) + (dy * dy);
            }
        }
        return result;
    }
};

static_assert(quadints::has_soa_batch_func2<distance2_soa, point2d, point2d, 3, 3>);
static_assert(!quadints::has_soa_batch_func2<distance2_soa_aligned, point2d, point2d, 3, 3>);
#if defined(__AVX512F__) || defined(HAS_AVX512)
static_assert(quadints::has_aligned_soa_batch_func_2d<distance2_soa_aligned, point2d, point2d, 3, 3,
                                                      quadints::common::simd_alignment>);
#endif

auto expected_norm2_integral(const Triangle& triangle) -> double {
    const auto& [v0, v1, v2] = triangle.vertices();
    const auto norm2 = [](const point2d& p) { return (p.coords[0] * p.coords[0]) + (p.coords[1] * p.coords[1]); };
    const auto dot = [](const point2d& a, const point2d& b) {
        return (a.coords[0] * b.coords[0]) + (a.coords[1] * b.coords[1]);
    };
    const double sum = norm2(v0) + norm2(v1) + norm2(v2) + dot(v0, v1) + dot(v1, v2) + dot(v2, v0);
    return triangle.mes() * sum / 6.0;
}

auto centroid_integral(const Triangle& triangle) -> std::array<double, 2> {
    const auto& [v0, v1, v2] = triangle.vertices();
    return {
        triangle.mes() * (v0.coords[0] + v1.coords[0] + v2.coords[0]) / 3.0,
        triangle.mes() * (v0.coords[1] + v1.coords[1] + v2.coords[1]) / 3.0,
    };
}

auto centroid(const Triangle& triangle) -> std::array<double, 2> {
    const auto& [v0, v1, v2] = triangle.vertices();
    return {
        (v0.coords[0] + v1.coords[0] + v2.coords[0]) / 3.0,
        (v0.coords[1] + v1.coords[1] + v2.coords[1]) / 3.0,
    };
}

// int_{T1 x T2} ||p1 - p2||^2 dp1 dp2
auto expected_distance2(const Triangle& tri1, const Triangle& tri2) -> double {
    const auto int_norm2_1 = expected_norm2_integral(tri1);
    const auto int_norm2_2 = expected_norm2_integral(tri2);
    const auto c1 = centroid_integral(tri1);
    const auto c2 = centroid_integral(tri2);
    const double dot = (c1[0] * c2[0]) + (c1[1] * c2[1]);
    return (tri2.mes() * int_norm2_1) + (tri1.mes() * int_norm2_2) - (2.0 * dot);
}

// Value produced by the 1-point (midpoint) triangle rule.
auto expected_midpoint_distance2(const Triangle& tri1, const Triangle& tri2) -> double {
    const auto c1 = centroid(tri1);
    const auto c2 = centroid(tri2);
    const double dx = c1[0] - c2[0];
    const double dy = c1[1] - c2[1];
    return tri1.mes() * tri2.mes() * ((dx * dx) + (dy * dy));
}

template <typename QuadRule, typename ExpectedFn>
void check_soa_distance2(ExpectedFn expected_fn) {
    const auto cases = TriangleCases();
    for (const auto& case1 : cases) {
        for (const auto& case2 : cases) {
            SCOPED_TRACE(case1.name + " x " + case2.name);
            distance2_soa func;
            const double result = quadints::integrate2<QuadRule, QuadRule>(func, case1.tri, case2.tri);
            const double expected = expected_fn(case1.tri, case2.tri);
            EXPECT_NEAR(result, expected, 1e-12);
            EXPECT_EQ(func.soa_calls, 1u);
            EXPECT_EQ(func.scalar_calls, 0u);
        }
    }
}

#if defined(__AVX512F__) || defined(HAS_AVX512)
template <typename QuadRule, typename ExpectedFn>
void check_aligned_soa_distance2(ExpectedFn expected_fn) {
    const auto cases = TriangleCases();
    for (const auto& case1 : cases) {
        for (const auto& case2 : cases) {
            SCOPED_TRACE(case1.name + " x " + case2.name);
            distance2_soa_aligned func;
            const double result = quadints::integrate2<QuadRule, QuadRule>(func, case1.tri, case2.tri);
            const double expected = expected_fn(case1.tri, case2.tri);
            EXPECT_NEAR(result, expected, 1e-12);
            EXPECT_EQ(func.soa_calls, 1u);
            EXPECT_EQ(func.scalar_calls, 0u);
        }
    }
}
#endif

TEST(SoaDistance2IntegrateTest, TriangleQuadrature1) {
    check_soa_distance2<quadints::TriangleQuadrature<double, 1>>(expected_midpoint_distance2);
}

TEST(SoaDistance2IntegrateTest, TriangleQuadrature3) {
    check_soa_distance2<quadints::TriangleQuadrature<double, 3>>(expected_distance2);
}

TEST(SoaDistance2IntegrateTest, TriangleQuadrature7) {
    check_soa_distance2<quadints::TriangleQuadrature<double, 7>>(expected_distance2);
}

#if defined(__AVX512F__) || defined(HAS_AVX512)
TEST(SoaAlignedDistance2IntegrateTest, TriangleQuadrature1) {
    check_aligned_soa_distance2<quadints::TriangleQuadrature<double, 1>>(expected_midpoint_distance2);
}

TEST(SoaAlignedDistance2IntegrateTest, TriangleQuadrature3) {
    check_aligned_soa_distance2<quadints::TriangleQuadrature<double, 3>>(expected_distance2);
}

TEST(SoaAlignedDistance2IntegrateTest, TriangleQuadrature7) {
    check_aligned_soa_distance2<quadints::TriangleQuadrature<double, 7>>(expected_distance2);
}
#endif

}  // namespace
