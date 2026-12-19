#ifndef QUADINTS_SOA_POINTS_HPP
#define QUADINTS_SOA_POINTS_HPP

#include <array>
#include <concepts>
#include <cstddef>
#include <ranges>
#include <type_traits>
#include <utility>

#include "quadints/common/aligned_array.hpp"

namespace quadints {

namespace detail {

template <typename Point>
concept has_coords_member = requires(const Point& point) {
    typename std::remove_cvref_t<decltype(point.coords)>;
    requires std::ranges::contiguous_range<decltype(point.coords)>;
    requires std::ranges::sized_range<decltype(point.coords)>;
    requires std::default_initializable<std::remove_cvref_t<decltype(point.coords)>>;
};

}  // namespace detail

/**
 * Customization point describing how a point is decomposed into scalar
 * coordinates for SoA storage.
 *
 * Specialize this trait for user-defined point types which do not expose a
 * `coords` member and are not `std::array`-like.
 */
template <typename Point>
struct soa_traits;

// Checking that class `Point` implimented SoA trait.
template <typename Point>
concept has_soa_traits = requires(const Point& point, std::size_t component) {
    // scalar type getter
    typename soa_traits<Point>::scalar_type;

    // constexpr dimension of point
    { soa_traits<Point>::dim } -> std::convertible_to<std::size_t>;
    requires(soa_traits<Point>::dim > 0);

    // getter function to point's coordinate;
    { soa_traits<Point>::get(point, component) } -> std::convertible_to<typename soa_traits<Point>::scalar_type>;
};

// Implimentation for scalars
template <typename Point>
    requires std::is_floating_point_v<Point>
struct soa_traits<Point> {
    using scalar_type = Point;
    static constexpr std::size_t dim = 1;
    static constexpr auto get(const Point& point, std::size_t /*component*/) noexcept -> scalar_type { return point; }
};

// Implimentation for std::arrays
template <typename Scalar, std::size_t Dim>
struct soa_traits<std::array<Scalar, Dim>> {
    using scalar_type = Scalar;
    static constexpr std::size_t dim = Dim;
    static constexpr auto get(const std::array<Scalar, Dim>& point, std::size_t component) noexcept -> scalar_type {
        return point[component];
    }
};

// Implimentation for classes with .coords
template <typename Point>
    requires detail::has_coords_member<Point>
struct soa_traits<Point> {
    using coords_type = std::remove_cvref_t<decltype(std::declval<const Point&>().coords)>;
    using scalar_type = std::ranges::range_value_t<coords_type>;
    static constexpr std::size_t dim = std::ranges::size(coords_type{});

    static constexpr auto get(const Point& point, std::size_t component) noexcept -> scalar_type {
        return point.coords[component];
    }
};

/**
 * Structure-of-arrays storage for a batch of N points.
 *
 * Each coordinate component is stored in its own aligned array, which makes
 * every component contiguous and suitable for SIMD processing.
 *
 * @tparam Point Point type whose coordinates are described by `soa_traits`.
 * @tparam N Number of points in the batch.
 */
template <typename Point, std::size_t N>
    requires has_soa_traits<Point>
class SoApoints {
   public:
    using point_type = Point;
    using traits = soa_traits<Point>;
    using scalar_type = traits::scalar_type;
    using coordinate_array = common::vectorized_array<scalar_type, N>;

    static constexpr std::size_t n_points = N;
    static constexpr std::size_t dim = traits::dim;
    static constexpr std::size_t alignment = coordinate_array::alignment;

    constexpr SoApoints() = default;

    [[nodiscard]] constexpr auto coords() noexcept -> std::array<coordinate_array, dim>& { return coords_; }

    [[nodiscard]] constexpr auto coords() const noexcept -> const std::array<coordinate_array, dim>& { return coords_; }

    [[nodiscard]] constexpr auto coord(std::size_t component) noexcept -> coordinate_array& {
        return coords_[component];
    }

    [[nodiscard]] constexpr auto coord(std::size_t component) const noexcept -> const coordinate_array& {
        return coords_[component];
    }

    [[nodiscard]] constexpr auto operator[](std::size_t component) noexcept -> coordinate_array& {
        return coords_[component];
    }

    [[nodiscard]] constexpr auto operator[](std::size_t component) const noexcept -> const coordinate_array& {
        return coords_[component];
    }

    [[nodiscard]] static constexpr auto size() noexcept -> std::size_t { return N; }

   private:
    std::array<coordinate_array, dim> coords_{};
};

/**
 * Converts an array of points (array-of-structures) into structure-of-arrays
 * storage.
 */
template <std::size_t N, typename Point>
[[nodiscard]] constexpr auto to_soa(const std::array<Point, N>& points) -> SoApoints<Point, N> {
    SoApoints<Point, N> result{};
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t component = 0; component < SoApoints<Point, N>::dim; ++component) {
            result.coord(component)[i] = soa_traits<Point>::get(points[i], component);
        }
    }
    return result;
}

}  // namespace quadints

#endif  // QUADINTS_SOA_POINTS_HPP
