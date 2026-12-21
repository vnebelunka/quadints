#ifndef QUADINTS_SIMPLEX_HPP
#define QUADINTS_SIMPLEX_HPP

#include <array>
#include <concepts>
#include <cstddef>
#include <iterator>
#include <ranges>
#include <type_traits>
#include <vector>

#include "quadints/common/soa_points.hpp"
#include "quadints/concepts.hpp"
#include "quadints/simplex/barycentric_coords.hpp"

namespace quadints {

namespace detail {

template <typename T>
using simplex_vertices_type = std::remove_cvref_t<decltype(std::declval<const T&>().vertices())>;
template <typename T, std::size_t Dim>
concept has_simplex_vertices = requires { typename std::tuple_size<simplex_vertices_type<T>>::type; } &&
                               (std::tuple_size_v<simplex_vertices_type<T>> == Dim + 1);

template <typename T>
inline constexpr bool is_barycentric_coords_v = false;
template <typename Scalar, std::size_t Dim>
inline constexpr bool is_barycentric_coords_v<barycentric_coords<Scalar, Dim>> = true;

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
concept simplex = requires(const T& t) {
    typename T::point_type;
    requires banach_vec<Scalar, typename T::point_type>;
    { t.vertices() } -> std::ranges::random_access_range;
    requires std::same_as<std::ranges::range_value_t<decltype(t.vertices())>, typename T::point_type>;
    requires detail::has_simplex_vertices<T, Dim>;
};

template <typename T, typename Scalar>
concept segment = simplex<T, Scalar, 1>;

template <typename T, typename Scalar>
concept triangle = simplex<T, Scalar, 2>;

template <typename R>
concept barycentric_range =
    std::ranges::contiguous_range<R> && detail::is_barycentric_coords_v<std::ranges::range_value_t<R>>;
template <typename Simplex, typename Coord>
concept compatible_simplex =
    detail::is_barycentric_coords_v<Coord> && simplex<Simplex, typename Coord::scalar_type, Coord::dim>;

/**
 * Maps barycentric coordinates to points of a simplex domain.
 *
 * @param simplex Simplex domain.
 * @param coords Contiguous range of barycentric coordinates to map.
 * @param out Output iterator for mapped domain points.
 * @return Output iterator past the last written point.
 */
template <typename Simplex, typename Coords, typename Out>
    requires barycentric_range<const Coords> && compatible_simplex<Simplex, std::ranges::range_value_t<const Coords>> &&
             std::output_iterator<Out, typename Simplex::point_type>
constexpr auto to_domain(const Simplex& simplex, const Coords& coords, Out out) -> Out {
    using Coord = std::ranges::range_value_t<const Coords>;
    using Scalar = Coord::scalar_type;
    using Point = Simplex::point_type;
    constexpr std::size_t Dim = Coord::dim;

    const auto& vertices = simplex.vertices();
    const auto& last = vertices[Dim];
    // delta_k = x_k - x_last
    std::array<Point, Dim> deltas{};
    for (std::size_t k = 0; k < Dim; ++k) {
        deltas[k] = vertices[k] + (last * static_cast<Scalar>(-1));
    }

    for (const auto& coord : coords) {
        auto point = last;
        for (std::size_t k = 0; k < Dim; ++k) {
            point = point + (deltas[k] * coord.coords[k]);
        }
        *out = point;
        ++out;
    }
    return out;
}

/**
 * Maps barycentric coordinates to points of a simplex domain.
 *
 * @param simplex Simplex domain.
 * @param first iterator range of barycentric coordinates to map.
 * @param last End of the barycentric coordinate range.
 * @param out Output iterator for mapped domain points.
 * @return Output iterator past the last written point.
 */
template <typename Simplex, std::contiguous_iterator It, std::sentinel_for<It> Last, typename Out>
    requires compatible_simplex<Simplex, std::iter_value_t<It>> &&
             std::output_iterator<Out, typename Simplex::point_type>
constexpr auto to_domain(const Simplex& simplex, It first, Last last, Out out) -> Out {
    return to_domain(simplex, std::ranges::subrange(first, last), out);
}

/**
 * Maps barycentric coordinates to points of a simplex domain.
 *
 * @param simplex Simplex domain.
 * @param coords Barycentric coordinates to map.
 * @return Domain points corresponding to `coords`.
 */
template <std::size_t N_POINTS, typename Simplex, typename Scalar, std::size_t Dim>
    requires simplex<Simplex, Scalar, Dim>
constexpr auto to_domain(const Simplex& simplex, const std::array<barycentric_coords<Scalar, Dim>, N_POINTS>& coords)
    -> std::array<typename Simplex::point_type, N_POINTS> {
    std::array<typename Simplex::point_type, N_POINTS> result{};
    to_domain(simplex, coords, result.begin());
    return result;
}

/**
 * Maps barycentric coordinates to points of a simplex domain.
 *
 * @param simplex Simplex domain.
 * @param coords Barycentric coordinates to map.
 * @return Domain points corresponding to `coords`.
 */
template <typename Simplex, typename Scalar, std::size_t Dim>
    requires simplex<Simplex, Scalar, Dim>
constexpr auto to_domain(const Simplex& simplex, const std::vector<barycentric_coords<Scalar, Dim>>& coords)
    -> std::vector<typename Simplex::point_type> {
    std::vector<typename Simplex::point_type> result(coords.size());
    to_domain(simplex, coords, result.begin());
    return result;
}

/**
 * Maps barycentric coordinates to structure-of-arrays points of a simplex
 * domain.
 *
 * @param simplex Simplex domain.
 * @param coords Barycentric coordinates to map.
 * @return Structure-of-arrays domain points corresponding to `coords`.
 */
template <std::size_t N_POINTS, typename Simplex, typename Scalar, std::size_t Dim>
    requires simplex<Simplex, Scalar, Dim> && has_soa_traits<typename Simplex::point_type>
constexpr auto to_domain_soa(const Simplex& simplex,
                             const std::array<barycentric_coords<Scalar, Dim>, N_POINTS>& coords)
    -> SoApoints<typename Simplex::point_type, N_POINTS> {
    using Point = Simplex::point_type;
    using SoA = SoApoints<Point, N_POINTS>;
    using SoAScalar = SoA::scalar_type;

    const auto& vertices = simplex.vertices();
    const auto& last = vertices[Dim];
    std::array<Point, Dim> deltas{};
    for (std::size_t k = 0; k < Dim; ++k) {
        deltas[k] = vertices[k] + (last * static_cast<Scalar>(-1));
    }

    SoA result{};
    for (std::size_t component = 0; component < SoA::dim; ++component) {
        const auto last_c = soa_traits<Point>::get(last, component);
        std::array<SoAScalar, Dim> delta_c{};
        for (std::size_t k = 0; k < Dim; ++k) {
            delta_c[k] = soa_traits<Point>::get(deltas[k], component);
        }
        for (std::size_t i = 0; i < N_POINTS; ++i) {
            auto value = last_c;
            for (std::size_t k = 0; k < Dim; ++k) {
                value = value + (delta_c[k] * coords[i].coords[k]);
            }
            result.coord(component)[i] = value;
        }
    }
    return result;
}

}  // namespace quadints

#endif  // QUADINTS_SIMPLEX_HPP
