#include <gtest/gtest.h>

#include "adaptive.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "test_utility.hpp"

using namespace quadints;
using namespace quadints::testing;

namespace {

using TriangleMidpointRule = TriangleQuadrature<double, 1>;

const Triangle kUnitTriangle1{point2d{0.0, 0.0}, point2d{1.0, 0.0}, point2d{0.0, 1.0}};
const Triangle kUnitTriangle2{point2d{1.0, 0.0}, point2d{0.0, 1.0}, point2d{1.0, 1.0}};

TEST(AdaptiveIntegrationTriangle2Test, MidPoint0degree) {
    auto constant = [](point2d /*px*/, point2d /*py*/) -> double { return 1.0; };

    const auto [value, depth, converged] = IntegrateWithDepth2D<TriangleMidpointRule, TriangleMidpointRule>(
        constant, kUnitTriangle1, kUnitTriangle2, 1e-3);

    EXPECT_TRUE(converged);
    EXPECT_EQ(depth, 1U);
    EXPECT_NEAR(value, kUnitTriangle1.mes() * kUnitTriangle2.mes(), 1e-12);
}

TEST(AdaptiveIntegrationTriangle2Test, MidPoint1degree) {
    auto linear = [](point2d px, point2d py) { return (px.coords[0] * py.coords[0]) + (px.coords[1] * py.coords[1]); };

    const auto [value, depth, converged] =
        IntegrateWithDepth2D<TriangleMidpointRule, TriangleMidpointRule>(linear, kUnitTriangle1, kUnitTriangle2, 1e-3);

    EXPECT_TRUE(converged);
    EXPECT_EQ(depth, 1U);
    EXPECT_NEAR(value, 1.0 / 9.0, 1e-12);
}

}  // namespace
