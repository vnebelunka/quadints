#ifndef QUADINTS_TEST_ADAPTIVE_HPP
#define QUADINTS_TEST_ADAPTIVE_HPP

#include <cstddef>
#include <tuple>
#include <type_traits>

#include "quadints/adaptive/StopCriterion.hpp"
#include "quadints/adaptive/adaptive.hpp"
#include "test_utility.hpp"

namespace quadints::testing {

template <typename Rule, typename Func>
auto IntegrateWithDepth(Func func, const Triangle& tri, double rtol) {
    auto integrator = make_adaptive_integrator<Rule, Triangle>(DefaultCriterion{Atol(0.0), Rtol(rtol)}, -1, 0);

    using Result = std::invoke_result_t<Func, point2d>;
    Result value{};
    std::size_t depth = 0;
    bool converged = false;

    value = integrator.integrate(
        func, tri,
        [&](CurrentIntegral<Result>, PreviousIntegral<Result>, std::size_t current_depth, bool is_converged) {
            depth = current_depth;
            converged = is_converged;
        });

    return std::tuple{value, depth, converged};
}

template <typename RuleX, typename RuleY, typename Func>
auto IntegrateWithDepth2D(Func func, const Triangle& tri_x, const Triangle& tri_y, double rtol) {
    auto integrator =
        make_adaptive_integrator2d<RuleX, RuleY, Triangle, Triangle>(DefaultCriterion{Atol(0.0), Rtol(rtol)}, -1, 0);

    using Result = std::invoke_result_t<Func, point2d, point2d>;
    Result value{};
    std::size_t depth = 0;
    bool converged = false;

    value = integrator.integrate(func, tri_x, tri_y,
                                 [&](CurrentIntegral<Result>, PreviousIntegral<Result>, std::size_t level, bool ok) {
                                     depth = level;
                                     converged = ok;
                                 });

    return std::tuple{value, depth, converged};
}

}  // namespace quadints::testing

#endif  // QUADINTS_TEST_ADAPTIVE_HPP
