#include <gtest/gtest.h>

#include <cmath>
#include <complex>

#include "adaptive.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "test_utility.hpp"

using namespace quadints;
using namespace quadints::testing;

namespace {

const Triangle kUnitTriangle{point2d{0.0, 0.0}, point2d{1.0, 0.0}, point2d{0.0, 1.0}};

template <typename QuadratureX, typename QuadratureY>
void RunComplexExpMixedCheck() {
    using std::complex;
    using namespace std::literals::complex_literals;
    auto func = [](const point2d& px, const point2d& py) {
        complex<double> z(px.coords[0], px.coords[1]);
        complex<double> w(py.coords[0], py.coords[1]);
        return std::exp(z + w);
    };
    const auto expected = std::pow((1.0 + 1.0i) / 2. * std::exp(1.0) - 1.0i - (1.0 - 1.0i) / 2. * std::exp(1.0i), 2);

    const auto [value, depth, converged] =
        IntegrateWithDepth2D<QuadratureX, QuadratureY>(func, kUnitTriangle, kUnitTriangle, 1e-3);

    EXPECT_TRUE(converged);
    EXPECT_NEAR(value.real(), expected.real(), 1e-2);
    EXPECT_NEAR(value.imag(), expected.imag(), 1e-2);
}

TEST(AdaptiveIntegrationTriangle2Test, complex_exp_mixed_quad_3x7) {
    RunComplexExpMixedCheck<TriangleQuadrature<double, 3>, TriangleQuadrature<double, 7>>();
}

TEST(AdaptiveIntegrationTriangle2Test, complex_exp_mixed_quad_7x3) {
    RunComplexExpMixedCheck<TriangleQuadrature<double, 7>, TriangleQuadrature<double, 3>>();
}

}  // namespace
