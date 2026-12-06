#include <gtest/gtest.h>

#include <array>
#include <stdexcept>
#include <vector>

#include "case_names.hpp"
#include "integrand_cases.hpp"
#include "quadints/integrate/integrate_collect.hpp"
#include "quadints/quadratures/collected_quadrature.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "triangle_cases.hpp"

using namespace quadints;
using namespace quadints::testing;

using bar_type = barycentric_triangle<double>;

namespace {

class WithBufferTest : public ::testing::TestWithParam<TriangleIntegrandParam> {};

TEST_P(WithBufferTest, size_1_depth_1) {
    const auto& [tri_case, integrand] = GetParam();
    auto integrator = CollectedQuadratureDynamic<TriangleQuadrature<double, 1>>(1);
    auto quad_size = integrator.points().size();
    std::vector<double> buff(quad_size);
    auto result = detail::integrate_collect(integrand.func, tri_case.tri, integrator, buff);
    ASSERT_NEAR(result, integrand.exact(tri_case.tri), 1e-12) << tri_case.name << " / " << integrand.name;
}

TEST_P(WithBufferTest, size_7_depth_1) {
    const auto& [tri_case, integrand] = GetParam();
    auto integrator = CollectedQuadratureDynamic<TriangleQuadrature<double, 7>>(1);
    auto quad_size = integrator.points().size();
    std::vector<double> buff(quad_size);
    auto result = detail::integrate_collect(integrand.func, tri_case.tri, integrator, buff);
    ASSERT_NEAR(result, integrand.exact(tri_case.tri), 1e-12) << tri_case.name << " / " << integrand.name;
}

TEST_P(WithBufferTest, size_7_depth_2) {
    const auto& [tri_case, integrand] = GetParam();
    auto integrator = CollectedQuadratureDynamic<TriangleQuadrature<double, 7>>(2);
    auto quad_size = integrator.points().size();
    std::vector<double> buff(quad_size);
    auto result = detail::integrate_collect(integrand.func, tri_case.tri, integrator, buff);
    ASSERT_NEAR(result, integrand.exact(tri_case.tri), 1e-12) << tri_case.name << " / " << integrand.name;
}

TEST_P(WithBufferTest, size_7_depth_3) {
    const auto& [tri_case, integrand] = GetParam();
    auto integrator = CollectedQuadratureDynamic<TriangleQuadrature<double, 7>>(3);
    auto quad_size = integrator.points().size();
    std::vector<double> buff(quad_size);
    auto result = detail::integrate_collect(integrand.func, tri_case.tri, integrator, buff);
    ASSERT_NEAR(result, integrand.exact(tri_case.tri), 1e-12) << tri_case.name << " / " << integrand.name;
}

TEST_P(WithBufferTest, size_7_depth_0_array) {
    const auto& [tri_case, integrand] = GetParam();
    auto integrator = CollectedQuadratureDynamic<TriangleQuadrature<double, 7>>(0);
    auto quad_size = integrator.points().size();
    ASSERT_EQ(quad_size, 7);
    std::array<double, 7> buff{};
    auto result = detail::integrate_collect(integrand.func, tri_case.tri, integrator, buff);
    ASSERT_NEAR(result, integrand.exact(tri_case.tri), 1e-12) << tri_case.name << " / " << integrand.name;
}

TEST_P(WithBufferTest, too_small_buff) {
    const auto& [tri_case, integrand] = GetParam();
    auto integrator = CollectedQuadratureDynamic<TriangleQuadrature<double, 7>>(0);
    std::array<double, 4> buff{};
#ifdef NDEBUG
    ASSERT_NO_THROW({ detail::integrate_collect(integrand.func, tri_case.tri, integrator, buff); });
#else
    ASSERT_THROW({ detail::integrate_collect(integrand.func, tri_case.tri, integrator, buff); }, std::invalid_argument);
#endif
}

}  // namespace

INSTANTIATE_TEST_SUITE_P(Triangles, WithBufferTest,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesUpToDegree(1))),
                         CaseName);
