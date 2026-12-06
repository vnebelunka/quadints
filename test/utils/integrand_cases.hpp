#ifndef QUADINTS_TEST_INTEGRAND_CASES_HPP
#define QUADINTS_TEST_INTEGRAND_CASES_HPP

#include <algorithm>
#include <array>
#include <functional>
#include <limits>
#include <optional>
#include <ranges>
#include <span>
#include <string>

#include "test_utility.hpp"

namespace quadints::testing {

struct IntegrandCase {
    std::string name;
    std::optional<int> degree;  // std::nullopt = non-polynomial
    double (*func)(const point2d&);
    double (*exact)(const Triangle&);
};

inline auto IntPow(double value, int exponent) -> double {
    double result = 1.0;
    for (int i = 0; i < exponent; ++i) {
        result *= value;
    }
    return result;
}

// Integral of x^N over an arbitrary triangle.
// Using barycentric moments: integral = 2*area/((N+1)(N+2)) * h_N(x0, x1, x2),
// where h_N is the complete homogeneous symmetric polynomial of degree N.
template <int N>
auto ExactPowerX(const Triangle& tri) -> double {
    const auto& [v0, v1, v2] = tri.vertices();
    const std::array<double, 3> xs{std::get<0>(v0.coords), std::get<0>(v1.coords), std::get<0>(v2.coords)};

    double homogeneous = 0.0;
    for (int a = 0; a <= N; ++a) {
        for (int b = 0; a + b <= N; ++b) {
            const int c = N - a - b;
            homogeneous += IntPow(xs[0], a) * IntPow(xs[1], b) * IntPow(xs[2], c);
        }
    }
    return tri.mes() * 2.0 * homogeneous / ((N + 1.0) * (N + 2.0));
}

constexpr std::array<IntegrandCase, 10> TestingFuncs{{
    {
        .name = "ConstantOne",
        .degree = 0,
        .func = [](const point2d&) { return 1.0; },
        .exact = [](const Triangle& tri) { return tri.mes(); },
    },
    {
        .name = "LinearX",
        .degree = 1,
        .func = [](const point2d& p) { return std::get<0>(p.coords); },
        .exact =
            [](const Triangle& tri) {
                const auto& [v0, v1, v2] = tri.vertices();
                double x0 = std::get<0>(v0.coords);
                double x1 = std::get<0>(v1.coords);
                double x2 = std::get<0>(v2.coords);
                return tri.mes() * (x0 + x1 + x2) / 3.0;
            },
    },
    {
        .name = "LinearY",
        .degree = 1,
        .func = [](const point2d& p) { return std::get<1>(p.coords); },
        .exact =
            [](const Triangle& tri) {
                const auto& [v0, v1, v2] = tri.vertices();
                double y0 = std::get<1>(v0.coords);
                double y1 = std::get<1>(v1.coords);
                double y2 = std::get<1>(v2.coords);
                return tri.mes() * (y0 + y1 + y2) / 3.0;
            },
    },
    {
        .name = "QuadX2",
        .degree = 2,
        .func =
            [](const point2d& p) {
                double x = std::get<0>(p.coords);
                return x * x;
            },
        .exact =
            [](const Triangle& tri) {
                const auto& [v0, v1, v2] = tri.vertices();
                double x0 = std::get<0>(v0.coords);
                double x1 = std::get<0>(v1.coords);
                double x2 = std::get<0>(v2.coords);
                double sum = x0 + x1 + x2;
                double sum_sq = (x0 * x0) + (x1 * x1) + (x2 * x2);
                return tri.mes() * ((sum * sum) + sum_sq) / 12.0;
            },
    },
    {
        .name = "QuadXY",
        .degree = 2,
        .func = [](const point2d& p) { return std::get<0>(p.coords) * std::get<1>(p.coords); },
        .exact =
            [](const Triangle& tri) {
                const auto& [v0, v1, v2] = tri.vertices();
                double x0 = std::get<0>(v0.coords);
                double y0 = std::get<1>(v0.coords);
                double x1 = std::get<0>(v1.coords);
                double y1 = std::get<1>(v1.coords);
                double x2 = std::get<0>(v2.coords);
                double y2 = std::get<1>(v2.coords);
                double sum_x = x0 + x1 + x2;
                double sum_y = y0 + y1 + y2;
                double sum_xy = (x0 * y0) + (x1 * y1) + (x2 * y2);
                return tri.mes() * ((sum_x * sum_y) + sum_xy) / 12.0;
            },
    },
    {
        .name = "QuadY2",
        .degree = 2,
        .func =
            [](const point2d& p) {
                double y = std::get<1>(p.coords);
                return y * y;
            },
        .exact =
            [](const Triangle& tri) {
                const auto& [v0, v1, v2] = tri.vertices();
                double y0 = std::get<1>(v0.coords);
                double y1 = std::get<1>(v1.coords);
                double y2 = std::get<1>(v2.coords);
                double sum = y0 + y1 + y2;
                double sum_sq = (y0 * y0) + (y1 * y1) + (y2 * y2);
                return tri.mes() * ((sum * sum) + sum_sq) / 12.0;
            },
    },
    {
        .name = "X3",
        .degree = 3,
        .func =
            [](const point2d& p) {
                double x = std::get<0>(p.coords);
                return x * x * x;
            },
        .exact =
            [](const Triangle& tri) {
                const auto& [v0, v1, v2] = tri.vertices();
                double x0 = std::get<0>(v0.coords);
                double x1 = std::get<0>(v1.coords);
                double x2 = std::get<0>(v2.coords);
                double sum = x0 + x1 + x2;
                double sum_sq = (x0 * x0) + (x1 * x1) + (x2 * x2);
                return tri.mes() * ((sum * sum_sq) + (x0 * x1 * x2)) / 10.0;
            },
    },
    {
        .name = "X4",
        .degree = 4,
        .func =
            [](const point2d& p) {
                double x = std::get<0>(p.coords);
                return x * x * x * x;
            },
        .exact = &ExactPowerX<4>,
    },
    {
        .name = "X5",
        .degree = 5,
        .func =
            [](const point2d& p) {
                double x = std::get<0>(p.coords);
                return x * x * x * x * x;
            },
        .exact = &ExactPowerX<5>,
    },
    {
        .name = "X6",
        .degree = 6,
        .func =
            [](const point2d& p) {
                double x = std::get<0>(p.coords);
                return x * x * x * x * x * x;
            },
        .exact = &ExactPowerX<6>,
    },
}};

constexpr auto DegreeOrderKey(std::optional<int> deg) -> int { return deg.value_or(std::numeric_limits<int>::max()); }

static_assert(std::ranges::is_sorted(TestingFuncs, {}, [](const auto& c) { return DegreeOrderKey(c.degree); }),
              "TestingFuncs must be sorted by degree");

constexpr auto CasesUpToDegree(int max_degree) -> std::span<const IntegrandCase> {
    auto end =
        std::ranges::upper_bound(TestingFuncs, max_degree, {}, [](const auto& c) { return DegreeOrderKey(c.degree); });
    return {TestingFuncs.begin(), end};
}

constexpr auto CasesOfDegree(int degree) -> std::span<const IntegrandCase> {
    auto begin =
        std::ranges::lower_bound(TestingFuncs, degree, {}, [](const auto& c) { return DegreeOrderKey(c.degree); });
    auto end =
        std::ranges::upper_bound(TestingFuncs, degree, {}, [](const auto& c) { return DegreeOrderKey(c.degree); });
    return {begin, end};
}

constexpr auto NonPolynomialCases() -> std::span<const IntegrandCase> {
    auto begin = std::ranges::lower_bound(TestingFuncs, std::numeric_limits<int>::max(), {},
                                          [](const auto& c) { return DegreeOrderKey(c.degree); });
    return {begin, TestingFuncs.end()};
}

constexpr auto AllCases() -> std::span<const IntegrandCase> { return std::span{TestingFuncs}; }

}  // namespace quadints::testing
#endif  // QUADINTS_TEST_INTEGRAND_CASES_HPP
