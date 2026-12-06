#include <gtest/gtest.h>

#include "quadints/adaptive/StopCriterion.hpp"
#include "quadints/adaptive/adaptive.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "test_utility.hpp"

using namespace quadints;
using namespace quadints::testing;

TEST(TestDynamicIntegration, AdaptiveIntegration) {
    auto tri_unit = Triangle{point2d{0.0, 0.0}, point2d{1.0, 0.0}, point2d{0.0, 1.0}};
    auto integrator = make_adaptive_integrator<TriangleQuadrature<double, 1>, Triangle>(NonAdaptiveCriterion{}, 8, 8);
    auto constant = [](const point2d&) -> double { return 1.0; };
    auto result = integrator.integrate(constant, tri_unit);
    ASSERT_NEAR(result, 0.5, 1e-12);
}

TEST(TestDynamicIntegration, AdaptiveIntegration_xy) {
    auto tri_unit = Triangle{point2d{0.0, 0.0}, point2d{1.0, 0.0}, point2d{0.0, 1.0}};
    using TriangleMidpointRule = TriangleQuadrature<double, 1>;
    auto integrator = make_adaptive_integrator2d<TriangleMidpointRule, TriangleMidpointRule, Triangle, Triangle>(
        DefaultCriterion(Atol(0.), Rtol(1e-5)), 10, 0);
    auto constant = [](const point2d&, const point2d&) -> double { return 1.0; };
    auto result = integrator.integrate(constant, tri_unit, tri_unit);
    ASSERT_NEAR(result, 0.25, 1e-12);
}
