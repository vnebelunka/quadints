#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <vector>

#include "quadints/interface.hpp"
#include "quadints/quadratures/collected_quadrature.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "test_utility.hpp"

using namespace quadints;
using namespace quadints::testing;

TEST(split_triangle, depth0_midpoint_quadrature) {
    using quad = CollectedQuadratureStatic<TriangleQuadrature<double, 1>, 0, double>;
    ASSERT_EQ(quad::n_points, 1);
    constexpr auto w = quad::weights[0];
    ASSERT_NEAR(w, 1., 1e-15);
    constexpr auto point = quad::points[0];
    ASSERT_NEAR(point.x(), 1. / 3, 1e-15);
    ASSERT_NEAR(point.y(), 1. / 3, 1e-15);
    ASSERT_NEAR(point.z(), 1. / 3, 1e-15);
}

TEST(split_triangle, depth1_midpoint_quadrature) {
    using quad = CollectedQuadratureStatic<TriangleQuadrature<double, 1>, 1, double>;
    ASSERT_EQ(quad::n_points, 4);
    constexpr auto weights = quad::weights;
    constexpr auto check_if_constexpr_points = quad::points;
    static_assert(check_if_constexpr_points.size() == 4);
    auto points = quad::points;
    std::ranges::sort(points, [](const barycentric_triangle<double>& a, const barycentric_triangle<double>& b) -> bool {
        return a.x() < b.x() || (a.x() == b.x() && a.y() < b.y());
    });
    std::array<double, 4> expected_weights = {1. / 4, 1. / 4, 1. / 4, 1. / 4};
    for (size_t i = 0; i < quad::n_points; ++i) {
        ASSERT_NEAR(weights[i], expected_weights[i], 1e-15);
    }
    auto expected = std::vector<std::array<double, 3>>{
        {1. / 6, 1. / 6, 2. / 3},
        {1. / 6, 2. / 3, 1. / 6},
        {1. / 3, 1. / 3, 1. / 3},
        {2. / 3, 1. / 6, 1. / 6},
    };
    for (size_t i = 0; i < quad::n_points; ++i) {
        ASSERT_NEAR(points[i].x(), expected[i][0], 1e-15);
        ASSERT_NEAR(points[i].y(), expected[i][1], 1e-15);
        ASSERT_NEAR(points[i].z(), expected[i][2], 1e-15);
    }
}

TEST(split_triangle, depth1_midpoint_quadrature_integration) {
    using quad = CollectedQuadratureStatic<TriangleQuadrature<double, 1>, 1, double>;
    auto constant = [](point2d) -> double { return 5.0; };
    auto tri_unit = Triangle{point2d{0.0, 0.0}, point2d{1.0, 0.0}, point2d{0.0, 1.0}};
    auto result = integrate<quad>(constant, tri_unit);
    double const exact = 5.0 * tri_unit.mes();
    EXPECT_NEAR(result, exact, 1e-12);
}
