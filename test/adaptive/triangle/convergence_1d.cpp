#include <gtest/gtest.h>

#include <cmath>
#include <complex>

#include "adaptive.hpp"
#include "case_names.hpp"
#include "integrand_cases.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "triangle_cases.hpp"

using namespace quadints;
using namespace quadints::testing;

namespace {

constexpr double kToleranceFactor = 10.0;

// Testing on polynomials on which quadrature is not exact.
template <typename QuadratureT>
struct AdaptiveConvergenceTest : ::testing::TestWithParam<TriangleIntegrandParam> {
    void RunCheck() {
        const auto& [tri_case, integrand] = GetParam();
        const double exact = integrand.exact(tri_case.tri);

        for (double rtol : {1e-3, 1e-4, 1e-5}) {
            SCOPED_TRACE(::testing::Message() << "rtol=" << rtol);

            [[maybe_unused]] const auto [value, depth, converged] =
                IntegrateWithDepth<QuadratureT>(integrand.func, tri_case.tri, rtol);

            EXPECT_TRUE(converged);
            EXPECT_LE(std::abs(value - exact), kToleranceFactor * rtol * std::abs(exact));
        }
    }
};

using AdaptiveConvergence1Test = AdaptiveConvergenceTest<TriangleQuadrature<double, 1>>;
using AdaptiveConvergence3Test = AdaptiveConvergenceTest<TriangleQuadrature<double, 3>>;
using AdaptiveConvergence7Test = AdaptiveConvergenceTest<TriangleQuadrature<double, 7>>;

TEST_P(AdaptiveConvergence1Test, Converges) { RunCheck(); }
TEST_P(AdaptiveConvergence3Test, Converges) { RunCheck(); }
TEST_P(AdaptiveConvergence7Test, Converges) { RunCheck(); }

// exp(i x + i y) as an example of a non-polynomial function.
auto ComplexExp(point2d p) -> std::complex<double> {
    return std::exp(std::complex<double>(0.0, 1.0) * (p.coords[0] + p.coords[1]));
}

template <typename Rule>
void RunComplexExpCheck(double rtol) {
    const Triangle kUnitTriangle{point2d{0.0, 0.0}, point2d{1.0, 0.0}, point2d{0.0, 1.0}};
    [[maybe_unused]] const auto [value, depth, converged] = IntegrateWithDepth<Rule>(ComplexExp, kUnitTriangle, rtol);
    const std::complex<double> kComplexExpExpected{std::cos(1.0) + std::sin(1.0) - 1.0, std::sin(1.0) - std::cos(1.0)};
    EXPECT_TRUE(converged);
    EXPECT_LE(std::abs(value - kComplexExpExpected), kToleranceFactor * rtol * std::abs(kComplexExpExpected));
}

TEST(AdaptiveConvergenceComplexExpTest, Quadrature1) { RunComplexExpCheck<TriangleQuadrature<double, 1>>(1e-3); }

TEST(AdaptiveConvergenceComplexExpTest, Quadrature3) { RunComplexExpCheck<TriangleQuadrature<double, 3>>(1e-5); }

TEST(AdaptiveConvergenceComplexExpTest, Quadrature7) { RunComplexExpCheck<TriangleQuadrature<double, 7>>(1e-7); }

}  // namespace

INSTANTIATE_TEST_SUITE_P(Triangles, AdaptiveConvergence1Test,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesOfDegree(2))),
                         CaseName);

INSTANTIATE_TEST_SUITE_P(Triangles, AdaptiveConvergence3Test,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesOfDegree(3))),
                         CaseName);

INSTANTIATE_TEST_SUITE_P(Triangles, AdaptiveConvergence7Test,
                         ::testing::Combine(::testing::ValuesIn(TriangleCases()),
                                            ::testing::ValuesIn(CasesOfDegree(6))),
                         CaseName);
