#include <gtest/gtest.h>

#include <cmath>
#include <complex>

#include "quadints/adaptive/StopCriterion.hpp"
#include "quadints/adaptive/adaptive.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "test_utility.hpp"

using namespace quadints;
using namespace quadints::testing;

namespace {

struct cos10 {
    double w = 10;
    double operator()(const point2d& point) const { return std::cos(w * (point.coords[0] + point.coords[1])); }
    double operator()(const point2d& pointx, const point2d& pointy) const {
        return std::cos(w * (pointx.coords[0] + pointy.coords[1]));
    }
};

}  // namespace

TEST(Cos10Test, AdaptiveIntegralConvergesToAnalytical) {
    cos10 func;
    const double w = func.w;

    const double a = (1.0 - std::cos(w)) / (w * w);
    const double b = (w - std::sin(w)) / (w * w);
    const std::complex<double> expected{a * a - b * b, 0.0};

    using quad = TriangleQuadrature<double, 3>;
    auto integrator =
        make_adaptive_integrator2d<quad, quad, Triangle, Triangle>(DefaultCriterion(Atol(0.), Rtol(1e-4)), 10, 0);
    auto tri_unit = Triangle{point2d{0.0, 0.0}, point2d{1.0, 0.0}, point2d{0.0, 1.0}};
    auto result = integrator.integrate(func, tri_unit, tri_unit);

    EXPECT_NEAR(std::real(result), expected.real(), 2e-4);
    EXPECT_NEAR(std::imag(result), expected.imag(), 2e-4);
}
