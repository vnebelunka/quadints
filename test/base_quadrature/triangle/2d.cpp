#include <gtest/gtest.h>

#include "case_names.hpp"
#include "integrand_cases.hpp"
#include "quadints/interface.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "triangle_cases.hpp"

using namespace quadints::testing;

namespace {

template <typename QuadratureT>
struct TriangleQuadratureTest : ::testing::TestWithParam<TriangleIntegrandParam> {
    void RunCheck() {
        const auto& [tri_case, integrand] = GetParam();
        double const result = quadints::integrate<QuadratureT>(integrand.func, tri_case.tri);
        EXPECT_NEAR(result, integrand.exact(tri_case.tri), 1e-12);
    }
};

using TriQuad1Test = TriangleQuadratureTest<quadints::TriangleQuadrature<double, 1>>;
using TriQuad3Test = TriangleQuadratureTest<quadints::TriangleQuadrature<double, 3>>;
using TriQuad7Test = TriangleQuadratureTest<quadints::TriangleQuadrature<double, 7>>;

TEST_P(TriQuad1Test, IntegratesExact) { RunCheck(); }
TEST_P(TriQuad3Test, IntegratesExact) { RunCheck(); }
TEST_P(TriQuad7Test, IntegratesExact) { RunCheck(); }

}  // namespace

INSTANTIATE_TEST_SUITE_P(Triangles, TriQuad1Test,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesUpToDegree(1))),
                         CaseName);
INSTANTIATE_TEST_SUITE_P(Triangles, TriQuad3Test,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesUpToDegree(2))),
                         CaseName);
INSTANTIATE_TEST_SUITE_P(Triangles, TriQuad7Test,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesUpToDegree(3))),
                         CaseName);
