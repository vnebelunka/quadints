#include <gtest/gtest.h>

#include <cmath>
#include <complex>

#include "adaptive.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "test_utility.hpp"

using namespace quadints;
using namespace quadints::testing;

namespace {

using TriangleMidpointRule = TriangleQuadrature<double, 1>;
using TriangleQuadrature3 = TriangleQuadrature<double, 3>;
using TriangleQuadrature7 = TriangleQuadrature<double, 7>;

const Triangle kUnitTriangle1{point2d{0.0, 0.0}, point2d{1.0, 0.0}, point2d{0.0, 1.0}};
const Triangle kUnitTriangle2{point2d{1.0, 0.0}, point2d{0.0, 1.0}, point2d{1.0, 1.0}};

auto Distance(point2d px, point2d py) -> double {
    const double dx = px.coords[0] - py.coords[0];
    const double dy = px.coords[1] - py.coords[1];
    return std::sqrt((dx * dx) + (dy * dy));
}

TEST(AdaptiveIntegrationTriangle2Test, MidPointDist) {
    const auto [value, depth, converged] = IntegrateWithDepth2D<TriangleMidpointRule, TriangleMidpointRule>(
        Distance, kUnitTriangle1, kUnitTriangle2, 5e-3);

    EXPECT_TRUE(converged);
    constexpr double expected = 0.157129;
    EXPECT_NEAR(value, expected, 3e-3 * std::abs(expected));
}

TEST(AdaptiveIntegrationTriangle2Test, MidPointDist1triangle) {
    const auto [value, depth, converged] = IntegrateWithDepth2D<TriangleMidpointRule, TriangleMidpointRule>(
        Distance, kUnitTriangle1, kUnitTriangle1, 1e-2);

    EXPECT_TRUE(converged);
    constexpr double expected = 0.103576;
    EXPECT_NEAR(value, expected, 3e-3 * std::abs(expected));
}

TEST(AdaptiveIntegrationTriangle2Test, MidPointDist2triangles1e3) {
    const auto [value, depth, converged] = IntegrateWithDepth2D<TriangleMidpointRule, TriangleMidpointRule>(
        Distance, kUnitTriangle1, kUnitTriangle2, 1e-3);

    EXPECT_TRUE(converged);
    constexpr double expected = 0.157129;
    EXPECT_NEAR(value, expected, 3e-3 * std::abs(expected));
}

TEST(AdaptiveIntegrationTriangle2Test, SecondDegreeDist) {
    const auto [value, depth, converged] =
        IntegrateWithDepth2D<TriangleQuadrature3, TriangleQuadrature3>(Distance, kUnitTriangle1, kUnitTriangle2, 1e-4);

    EXPECT_TRUE(converged);
    constexpr double expected = 0.157129;
    EXPECT_NEAR(value, expected, 3e-4 * std::abs(expected));
}

TEST(AdaptiveIntegrationTriangle2Test, complex_square) {
    using std::complex;
    auto func = [](const point2d& px, const point2d& py) {
        complex<double> z(px.coords[0], px.coords[1]);
        complex<double> w(py.coords[0], py.coords[1]);
        return (z - w) * (z - w);
    };
    const auto expected = complex<double>(0, -1. / 36);
    {
        const auto [value, depth, converged] =
            IntegrateWithDepth2D<TriangleQuadrature3, TriangleQuadrature3>(func, kUnitTriangle1, kUnitTriangle1, 1e-4);
        EXPECT_TRUE(converged);
        EXPECT_NEAR(value.real(), expected.real(), 2e-4);
        EXPECT_NEAR(value.imag(), expected.imag(), 2e-4);
    }
    {
        const auto [value, depth, converged] = IntegrateWithDepth2D<TriangleMidpointRule, TriangleMidpointRule>(
            func, kUnitTriangle1, kUnitTriangle1, 1e-2);
        EXPECT_TRUE(converged);
        EXPECT_NEAR(value.real(), expected.real(), 2e-4);
        EXPECT_NEAR(value.imag(), expected.imag(), 2e-4);
    }
    {
        const auto [value, depth, converged] =
            IntegrateWithDepth2D<TriangleQuadrature7, TriangleQuadrature7>(func, kUnitTriangle1, kUnitTriangle1, 1e-4);
        EXPECT_TRUE(converged);
        EXPECT_NEAR(value.real(), expected.real(), 2e-4);
        EXPECT_NEAR(value.imag(), expected.imag(), 2e-4);
    }
}

TEST(AdaptiveIntegrationTriangle2Test, complex_exp) {
    using std::complex;
    using namespace std::literals::complex_literals;
    auto func = [](const point2d& px, const point2d& py) {
        complex<double> z(px.coords[0], px.coords[1]);
        complex<double> w(py.coords[0], py.coords[1]);
        return std::exp(z + w);
    };
    const auto expected = std::pow((1.0 + 1.0i) / 2. * std::exp(1.0) - 1.0i - (1.0 - 1.0i) / 2. * std::exp(1.0i), 2);
    {
        const auto [value, depth, converged] =
            IntegrateWithDepth2D<TriangleQuadrature3, TriangleQuadrature3>(func, kUnitTriangle1, kUnitTriangle1, 1e-4);
        EXPECT_TRUE(converged);
        EXPECT_NEAR(value.real(), expected.real(), 2e-4);
        EXPECT_NEAR(value.imag(), expected.imag(), 2e-4);
    }
    {
        const auto [value, depth, converged] = IntegrateWithDepth2D<TriangleMidpointRule, TriangleMidpointRule>(
            func, kUnitTriangle1, kUnitTriangle1, 1e-4);
        EXPECT_TRUE(converged);
        EXPECT_NEAR(value.real(), expected.real(), 1e-3);
        EXPECT_NEAR(value.imag(), expected.imag(), 1e-3);
    }
    {
        const auto [value, depth, converged] =
            IntegrateWithDepth2D<TriangleQuadrature7, TriangleQuadrature7>(func, kUnitTriangle1, kUnitTriangle1, 1e-4);
        EXPECT_TRUE(converged);
        EXPECT_NEAR(value.real(), expected.real(), 2e-4);
        EXPECT_NEAR(value.imag(), expected.imag(), 2e-4);
    }
}

}  // namespace
