#ifndef QUADINTS_SIMPLEX_HPP
#define QUADINTS_SIMPLEX_HPP

#include <concepts>
#include <cstddef>
#include <ranges>
#include <tuple>
#include <type_traits>
#include <utility>

#include "quadints/concepts.hpp"

namespace quadints {

namespace detail {

template <typename T>
using simplex_vertices_type = std::remove_cvref_t<decltype(std::declval<const T&>().vertices())>;
template <typename T, std::size_t Dim>
concept has_simplex_vertices = requires { typename std::tuple_size<simplex_vertices_type<T>>::type; } &&
                               (std::tuple_size_v<simplex_vertices_type<T>> == Dim + 1);

}  // namespace detail

/**
 * A simplex domain of dimension `Dim`.
 *
 * A simplex of dimension `Dim` has `Dim + 1` vertices exposed by `vertices()`.
 *
 * @tparam T Domain type.
 * @tparam Scalar Scalar type of the domain point coordinates.
 * @tparam Dim Dimension of the simplex.
 */
template <typename T, typename Scalar, std::size_t Dim>
concept is_simplex = requires(const T& t) {
    typename T::point_type;
    requires banach_vec<Scalar, typename T::point_type>;
    { t.vertices() } -> std::ranges::random_access_range;
    requires std::same_as<std::ranges::range_value_t<decltype(t.vertices())>, typename T::point_type>;
    requires detail::has_simplex_vertices<T, Dim>;
};

template <typename T, typename Scalar>
concept is_segment = is_simplex<T, Scalar, 1>;

template <typename T, typename Scalar>
concept is_triangle = is_simplex<T, Scalar, 2>;

}  // namespace quadints

#endif  // QUADINTS_SIMPLEX_HPP
