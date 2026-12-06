#include <gtest/gtest.h>

#include <cstddef>
#include <vector>

#include "case_names.hpp"
#include "integrand_cases.hpp"
#include "quadints/integrate/integrate_collect.hpp"
#include "quadints/quadratures/collected_quadrature.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "test_utility.hpp"
#include "triangle_cases.hpp"

using namespace quadints;
using namespace quadints::testing;

namespace {

using bar_type = barycentric_triangle<double>;

struct MidPointDynamic {
    static constexpr size_t n_points() { return 1; }
    using point_type = bar_type;
    constexpr std::vector<point_type> points() const { return {point_type(1. / 3., 1. / 3.)}; }
    constexpr std::vector<double> weights() const { return {1.0}; }
};

class DynamicCollect1DTest : public ::testing::TestWithParam<TriangleIntegrandParam> {};
class DynamicCollect2DTest : public ::testing::TestWithParam<TriangleCase> {};

TEST_P(DynamicCollect1DTest, MidPointRule) {
    const auto& [tri_case, integrand] = GetParam();
    MidPointDynamic const integrator;
    auto result = detail::integrate_collect(integrand.func, tri_case.tri, integrator);
    ASSERT_NEAR(result, integrand.exact(tri_case.tri), 1e-12) << tri_case.name << " / " << integrand.name;
}

TEST_P(DynamicCollect1DTest, CollectedQuadrature) {
    const auto& [tri_case, integrand] = GetParam();
    using quad = CollectedQuadratureDynamic<TriangleQuadrature<double, 1>>;
    auto integrator = quad(1);
    auto result = detail::integrate_collect(integrand.func, tri_case.tri, integrator);
    ASSERT_NEAR(result, integrand.exact(tri_case.tri), 1e-12) << tri_case.name << " / " << integrand.name;
}

TEST_P(DynamicCollect2DTest, MidPointRule_constant_xy) {
    const auto& tri_case = GetParam();
    MidPointDynamic const integrator;
    auto constant = [](const point2d&, const point2d&) -> double { return 1.0; };
    auto result = detail::integrate2_collect(constant, tri_case.tri, tri_case.tri, integrator.points(),
                                             integrator.weights(), integrator.points(), integrator.weights());
    ASSERT_NEAR(result, tri_case.tri.mes() * tri_case.tri.mes(), 1e-12) << tri_case.name;
}

TEST_P(DynamicCollect2DTest, CollectedQuadrature_constant_xy) {
    const auto& tri_case = GetParam();
    auto integrator = CollectedQuadratureDynamic<TriangleQuadrature<double, 1>>(1);
    auto constant = [](const point2d&, const point2d&) -> double { return 1.0; };
    auto result = detail::integrate2_collect(constant, tri_case.tri, tri_case.tri, integrator.points(),
                                             integrator.weights(), integrator.points(), integrator.weights());
    ASSERT_NEAR(result, tri_case.tri.mes() * tri_case.tri.mes(), 1e-12) << tri_case.name;
}

}  // namespace

INSTANTIATE_TEST_SUITE_P(Triangles, DynamicCollect1DTest,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesUpToDegree(1))),
                         CaseName);

INSTANTIATE_TEST_SUITE_P(Triangles, DynamicCollect2DTest, ::testing::ValuesIn(TriangleCases()), TriangleName);
