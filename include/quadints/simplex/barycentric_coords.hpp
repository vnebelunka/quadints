#ifndef QUADINTS_BARYCENTRIC_COORDS_HPP
#define QUADINTS_BARYCENTRIC_COORDS_HPP

#include <array>
#include <cassert>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>

// required for arithemtic operations over bar_coords
#include "quadints/simplex/barycentric_direction.hpp"

namespace quadints {

/**
 * Barycentric coordinates of a point in a reference simplex.
 *
 * The simplex dimension is given by `Dim`: `Dim == 1` is a segment,
 * `Dim == 2` is a triangle, `Dim == 3` is a tetrahedron, and so on.
 *
 * Only the first `Dim` coordinates are stored. The last barycentric
 * coordinate is available through `last()`; it is
 * evaluated from the formula @f$ \sum_{k=0}^{Dim} x_k = 1 @f$.
 *
 * @tparam Scalar Scalar component type.
 * @tparam Dim Dimension of the reference simplex.
 */
template <typename Scalar, std::size_t Dim>
    requires(Dim >= 1)
struct barycentric_coords {
    /// Stored barycentric components; the last coordinate is not stored.
    std::array<Scalar, Dim> coords{};

    static constexpr std::size_t dim = Dim;
    using scalar_type = Scalar;

    /// Constructs coordinates at the last simplex vertex.
    constexpr barycentric_coords() noexcept = default;

    /**
     * Constructs barycentric coordinates from stored components.
     *
     * The last coordinate is evaluated from the formula
     * @f$ \sum_{k=0}^{Dim} x_k = 1 @f$.
     *
     * @param components First `Dim` barycentric coordinates.
     */
    constexpr barycentric_coords(const std::array<Scalar, Dim>& components) noexcept : coords(components) {}

    /**
     * Constructs barycentric coordinates from scalar components.
     *
     * When `Dim + 1` coordinates are provided, their sum is checked to be
     * one. When `Dim` coordinates are provided, the last coordinate is
     * evaluated from the formula @f$ \sum_{k=0}^{Dim} x_k = 1 @f$.
     *
     * @param components Stored or full barycentric coordinates.
     */
    template <typename... Components>
        requires(sizeof...(Components) == Dim || sizeof...(Components) == Dim + 1) &&
                (std::convertible_to<Components, Scalar> && ...)
    constexpr barycentric_coords(Components... components) : coords{} {
        const std::array<Scalar, sizeof...(Components)> values{static_cast<Scalar>(components)...};
        for (std::size_t i = 0; i < Dim; ++i) {
            coords[i] = values[i];
        }
        // if all Dim+1 componenta were provided then check if they sum up into 1.
        if constexpr (sizeof...(Components) == Dim + 1) {
            Scalar sum{};
            for (const auto& value : values) {
                sum += value;
            }
            assert(std::abs(sum - static_cast<Scalar>(1)) < std::numeric_limits<Scalar>::epsilon());
        }
    }

    /**
     * Returns the last barycentric coordinate.
     *
     * A simplex of dimension `Dim` has `Dim + 1` barycentric coordinates.
     * This method returns coordinate number `Dim`, which is not stored in
     * `coords` and is evaluated from the formula
     * @f$ \sum_{k=0}^{Dim} x_k = 1 @f$.
     *
     * @return The evaluated last barycentric coordinate.
     */
    [[nodiscard]] constexpr auto last() const noexcept -> Scalar {
        Scalar sum{};
        for (const auto& component : coords) {
            sum += component;
        }
        return static_cast<Scalar>(1) - sum;
    }

    /// Returns barycentric coordinate 0.
    [[nodiscard]] constexpr auto x() const noexcept -> Scalar { return coords[0]; }

    /// Returns barycentric coordinate 1. Evaluated when `Dim == 1`.
    [[nodiscard]] constexpr auto y() const noexcept -> Scalar {
        if constexpr (Dim >= 2) {
            return coords[1];
        } else {
            return last();
        }
    }

    /// Returns barycentric coordinate 2. Evaluated when `Dim == 2`.
    [[nodiscard]] constexpr auto z() const noexcept -> Scalar
        requires(Dim >= 2)
    {
        if constexpr (Dim >= 3) {
            return coords[2];
        } else {
            return last();
        }
    }
};

/**
 * Adds a barycentric direction to barycentric coordinates.
 *
 * @param point Barycentric coordinates of the point.
 * @param direction Direction to add.
 * @return Shifted barycentric coordinates.
 */
template <typename Scalar, std::size_t Dim>
[[nodiscard]] constexpr auto operator+(const barycentric_coords<Scalar, Dim>& point,
                                       const barycentric_direction<Scalar, Dim>& direction)
    -> barycentric_coords<Scalar, Dim> {
    barycentric_coords<Scalar, Dim> result{};
    for (std::size_t i = 0; i < Dim; ++i) {
        result.coords[i] = point.coords[i] + direction.dirs[i];
    }
    return result;
}

/**
 * Adds a barycentric direction to barycentric coordinates.
 *
 * @param direction Direction to add.
 * @param point Barycentric coordinates of the point.
 * @return Shifted barycentric coordinates.
 */
template <typename Scalar, std::size_t Dim>
[[nodiscard]] constexpr auto operator+(const barycentric_direction<Scalar, Dim>& direction,
                                       const barycentric_coords<Scalar, Dim>& point)
    -> barycentric_coords<Scalar, Dim> {
    return point + direction;
}

/**
 * Adds a barycentric direction to barycentric coordinates in place.
 *
 * @param point Barycentric coordinates of the point.
 * @param direction Direction to add.
 * @return Reference to the shifted coordinates.
 */
template <typename Scalar, std::size_t Dim>
constexpr auto operator+=(barycentric_coords<Scalar, Dim>& point, const barycentric_direction<Scalar, Dim>& direction)
    -> barycentric_coords<Scalar, Dim>& {
    for (std::size_t i = 0; i < Dim; ++i) {
        point.coords[i] += direction.dirs[i];
    }
    return point;
}

/**
 * Subtracts barycentric coordinates, producing a barycentric direction.
 *
 * @param lhs Left-hand coordinates.
 * @param rhs Right-hand coordinates.
 * @return Direction from `rhs` to `lhs`.
 */
template <typename Scalar, std::size_t Dim>
[[nodiscard]] constexpr auto operator-(const barycentric_coords<Scalar, Dim>& lhs,
                                       const barycentric_coords<Scalar, Dim>& rhs)
    -> barycentric_direction<Scalar, Dim> {
    barycentric_direction<Scalar, Dim> result{};
    for (std::size_t i = 0; i < Dim; ++i) {
        result.dirs[i] = lhs.coords[i] - rhs.coords[i];
    }
    return result;
}

template <typename Scalar>
using barycentric_segment = barycentric_coords<Scalar, 1>;

template <typename Scalar>
using barycentric_triangle = barycentric_coords<Scalar, 2>;

template <typename Scalar>
using barycentric_tetrahedron = barycentric_coords<Scalar, 3>;

}  // namespace quadints

#endif  // QUADINTS_BARYCENTRIC_COORDS_HPP
