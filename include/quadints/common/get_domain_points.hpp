#ifndef QUADINTS_GET_DOMAIN_POINTS_HPP
#define QUADINTS_GET_DOMAIN_POINTS_HPP

#include <array>
#include <concepts>
#include <cstdlib>
#include <vector>

#include "quadints/common/soa_points.hpp"

namespace quadints {
template <std::size_t N, typename Domain, typename RefPoint>
auto to_domain(const Domain& cell, const std::array<RefPoint, N>& ref_pts)
    -> std::enable_if_t<false, std::array<typename Domain::point_type, N>>;

template <std::size_t N, typename Domain, typename RefPoint>
auto to_domain_soa(const Domain& cell, const std::array<RefPoint, N>& ref_pts)
    -> std::enable_if_t<false, SoApoints<typename Domain::point_type, N>>;

namespace detail {
template <typename Domain, typename RefPoint>
constexpr auto to_domain_point(const Domain& cell, const RefPoint& ref_point) -> Domain::point_type {
    if constexpr (requires { ref_point.to_domain(cell); }) {
        return ref_point.to_domain(cell);
    } else {
        return to_domain<1>(cell, std::array<RefPoint, 1>{ref_point})[0];
    }
}
}  // namespace detail

// concept for cheking soa version of to_domain interface. Works with N-element arrays and return N SoApoints
template <typename Domain, typename RefPoint, typename DomainPoint, std::size_t N>
concept has_batch_to_domain_soa =
    has_soa_traits<DomainPoint> && requires(const Domain& cell, const std::array<RefPoint, N>& ref_pts) {
        { to_domain_soa<N>(cell, ref_pts) } -> std::convertible_to<SoApoints<DomainPoint, N>>;
    };

// concept for checking to_domain static version which works with N-elements arrays
template <typename Domain, typename RefPoint, typename DomainPoint, std::size_t N>
concept has_batch_to_domain = requires(const Domain& cell, const std::array<RefPoint, N>& ref_pts) {
    { to_domain<N>(cell, ref_pts) } -> std::convertible_to<std::array<DomainPoint, N>>;
};

// concept for checking to_domain dynamic version which works with std::vector
template <typename Domain, typename RefPoint, typename DomainPoint>
concept has_batch_to_domain_dynamic = requires(const Domain& cell, const std::vector<RefPoint>& ref_pts) {
    { to_domain(cell, ref_pts) } -> std::convertible_to<std::vector<DomainPoint>>;
};

// Static version of get_domain points which works with QuadRule::n_points arrays.
// If `has_batch_to_domain` then call it, else uses pointwise fallback.
template <typename QuadRule, typename Domain>
auto get_domain_points(const Domain& cell) -> std::array<typename Domain::point_type, QuadRule::n_points> {
    std::array<typename Domain::point_type, QuadRule::n_points> res{};
    if constexpr (has_batch_to_domain<Domain, typename QuadRule::point_type, typename Domain::point_type,
                                      QuadRule::n_points>) {
        res = to_domain<QuadRule::n_points>(cell, QuadRule::points);
    } else {
        for (std::size_t i = 0; i < QuadRule::n_points; ++i) {
            res[i] = detail::to_domain_point(cell, QuadRule::points[i]);
        }
    }
    return res;
}

// Dynamic version of get_domain points which works with std::vector.
// If `has_batch_to_domain_dynamic` then call it, else uses pointwise fallback.
template <typename BarPointType, typename Domain>
auto get_domain_points(const Domain& cell, const std::vector<BarPointType>& points) {
    if constexpr (has_batch_to_domain_dynamic<Domain, BarPointType, typename Domain::point_type>) {
        return to_domain(cell, points);
    } else {
        std::vector<typename Domain::point_type> res(points.size());
        for (std::size_t i = 0; i < points.size(); ++i) {
            res[i] = detail::to_domain_point(cell, points[i]);
        }
        return res;
    }
}
}  // namespace quadints

#endif  // QUADINTS_GET_DOMAIN_POINTS_HPP
