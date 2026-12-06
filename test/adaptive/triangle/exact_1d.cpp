#include <gtest/gtest.h>

#include "adaptive.hpp"
#include "case_names.hpp"
#include "integrand_cases.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "triangle_cases.hpp"

using namespace quadints;
using namespace quadints::testing;

namespace {

template <typename QuadratureT>
struct AdaptiveMonomialTest : ::testing::TestWithParam<TriangleIntegrandParam> {
    void RunCheck() {
        const auto& [tri_case, integrand] = GetParam();

        const auto [value, depth, converged] = IntegrateWithDepth<QuadratureT>(integrand.func, tri_case.tri, 1e-3);

        EXPECT_TRUE(converged);
        EXPECT_EQ(depth, 1U);
        EXPECT_NEAR(value, integrand.exact(tri_case.tri), 1e-12);
    }
};

using AdaptiveMonomial1Test = AdaptiveMonomialTest<TriangleQuadrature<double, 1>>;
using AdaptiveMonomial3Test = AdaptiveMonomialTest<TriangleQuadrature<double, 3>>;
using AdaptiveMonomial7Test = AdaptiveMonomialTest<TriangleQuadrature<double, 7>>;

TEST_P(AdaptiveMonomial1Test, ExactAtDepthOne) { RunCheck(); }
TEST_P(AdaptiveMonomial3Test, ExactAtDepthOne) { RunCheck(); }
TEST_P(AdaptiveMonomial7Test, ExactAtDepthOne) { RunCheck(); }

}  // namespace

INSTANTIATE_TEST_SUITE_P(Triangles, AdaptiveMonomial1Test,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesUpToDegree(1))),
                         CaseName);

INSTANTIATE_TEST_SUITE_P(Triangles, AdaptiveMonomial3Test,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesUpToDegree(2))),
                         CaseName);

INSTANTIATE_TEST_SUITE_P(Triangles, AdaptiveMonomial7Test,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesUpToDegree(5))),
                         CaseName);
