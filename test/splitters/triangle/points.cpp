#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <vector>

#include "quadints/adaptive/splitter_triangle.hpp"
#include "quadints/quadratures/quads_triangle.hpp"

using namespace quadints;

TEST(split_triangle, depth0_midpoint) {
    using TriangleMidpointRule = TriangleQuadrature<double, 1>;
    auto quad_points = TriangleRangeStatic<double, 0>().collect_quadrature_points<TriangleMidpointRule>();
    ASSERT_EQ(quad_points.size(), 1);
    for (auto qp : quad_points) {
        ASSERT_NEAR(qp.x(), 1. / 3, 1e-15);
        ASSERT_NEAR(qp.y(), 1. / 3, 1e-15);
        ASSERT_NEAR(qp.z(), 1. / 3, 1e-15);
    }
}

TEST(split_triangle, depth1_midpoint) {
    using TriangleMidpointRule = TriangleQuadrature<double, 1>;
    auto quad_points = TriangleRangeStatic<double, 1>().collect_quadrature_points<TriangleMidpointRule>();
    ASSERT_EQ(quad_points.size(), 4);
    std::ranges::sort(quad_points, [](const auto& a, const auto& b) -> auto {
        return a.x() < b.x() || (a.x() == b.x() && a.y() < b.y());
    });
    auto expected = std::vector<std::array<double, 3>>{
        {1. / 6, 1. / 6, 2. / 3},
        {1. / 6, 2. / 3, 1. / 6},
        {1. / 3, 1. / 3, 1. / 3},
        {2. / 3, 1. / 6, 1. / 6},
    };
    for (size_t i = 0; i < quad_points.size(); ++i) {
        ASSERT_NEAR(quad_points[i].x(), expected[i][0], 1e-15);
        ASSERT_NEAR(quad_points[i].y(), expected[i][1], 1e-15);
        ASSERT_NEAR(quad_points[i].z(), expected[i][2], 1e-15);
    }
}
