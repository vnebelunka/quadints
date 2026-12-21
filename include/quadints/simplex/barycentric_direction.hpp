#ifndef QUADINTS_BARYCENTRIC_DIRECTION_HPP
#define QUADINTS_BARYCENTRIC_DIRECTION_HPP

#include <array>
#include <cassert>
#include <cmath>
#include <concepts>
#include <cstddef>

namespace quadints {

/**
 * Barycentric direction in a reference simplex.
 *
 * The simplex dimension is given by `Dim`:
 * `Dim == 1` is a segment, `Dim == 2` is a triangle,
 * `Dim == 3` is a tetrahedron, and so on.
 *
 * Only the first `Dim` components are stored. The last direction component
 * is not stored and is available through `last()`; it is evaluated from the
 * formula @f$ \sum_{k=0}^{Dim} d_k = 0 @f$.
 *
 * @tparam Scalar Scalar component type.
 * @tparam Dim Dimension of the reference simplex. Defaults to 2, which
 *             corresponds to a triangle.
 */
template <typename Scalar, std::size_t Dim = 2>
    requires(Dim >= 1)
struct barycentric_direction {
    /// Stored direction components; the last component is not stored.
    std::array<Scalar, Dim> dirs{};

    /// Constructs a zero barycentric direction.
    constexpr barycentric_direction() noexcept = default;

    /**
     * Constructs a barycentric direction from stored components.
     *
     * The last component is evaluated from the formula
     * @f$ \sum_{k=0}^{Dim} d_k = 0 @f$.
     *
     * @param components First `Dim` direction components.
     */
    constexpr barycentric_direction(const std::array<Scalar, Dim>& components) noexcept : dirs(components) {}

    /**
     * Constructs a barycentric direction from scalar components.
     *
     * When `Dim + 1` components are provided, their sum is checked to be
     * zero. When `Dim` components are provided, the last component is
     * evaluated from the formula @f$ \sum_{k=0}^{Dim} d_k = 0 @f$.
     *
     * @param components Stored or full direction components.
     */
    template <typename... Components>
        requires(sizeof...(Components) == Dim || sizeof...(Components) == Dim + 1) &&
                (std::convertible_to<Components, Scalar> && ...)
    constexpr barycentric_direction(Components... components) : dirs{} {
        const std::array<Scalar, sizeof...(Components)> values{static_cast<Scalar>(components)...};
        for (std::size_t i = 0; i < Dim; ++i) {
            dirs[i] = values[i];
        }
        if constexpr (sizeof...(Components) == Dim + 1) {
            Scalar sum{};
            for (const auto& value : values) {
                sum += value;
            }
            assert(std::abs(sum) < static_cast<Scalar>(1e-10));
        }
    }

    /**
     * Returns the last direction component.
     *
     * A direction in a simplex of dimension `Dim` has `Dim + 1` components
     * summing to zero. This method returns component number `Dim`, which is
     * not stored in `dirs` and is evaluated from the formula
     * @f$ \sum_{k=0}^{Dim} d_k = 0 @f$.
     *
     * @return The evaluated last direction component.
     */
    [[nodiscard]] constexpr auto last() const noexcept -> Scalar {
        Scalar sum{};
        for (const auto& component : dirs) {
            sum += component;
        }
        return -sum;
    }
};

/**
 * Adds two barycentric directions.
 *
 * @param lhs Left-hand direction.
 * @param rhs Right-hand direction.
 * @return Component-wise sum of the directions.
 */
template <typename Scalar, std::size_t Dim>
[[nodiscard]] constexpr auto operator+(const barycentric_direction<Scalar, Dim>& lhs,
                                       const barycentric_direction<Scalar, Dim>& rhs)
    -> barycentric_direction<Scalar, Dim> {
    barycentric_direction<Scalar, Dim> result{};
    for (std::size_t i = 0; i < Dim; ++i) {
        result.dirs[i] = lhs.dirs[i] + rhs.dirs[i];
    }
    return result;
}

/**
 * Subtracts two barycentric directions.
 *
 * @param lhs Left-hand direction.
 * @param rhs Right-hand direction.
 * @return Component-wise difference of the directions.
 */
template <typename Scalar, std::size_t Dim>
[[nodiscard]] constexpr auto operator-(const barycentric_direction<Scalar, Dim>& lhs,
                                       const barycentric_direction<Scalar, Dim>& rhs)
    -> barycentric_direction<Scalar, Dim> {
    barycentric_direction<Scalar, Dim> result{};
    for (std::size_t i = 0; i < Dim; ++i) {
        result.dirs[i] = lhs.dirs[i] - rhs.dirs[i];
    }
    return result;
}

/**
 * Negates a barycentric direction.
 *
 * @param direction Direction to negate.
 * @return Negated direction.
 */
template <typename Scalar, std::size_t Dim>
[[nodiscard]] constexpr auto operator-(const barycentric_direction<Scalar, Dim>& direction)
    -> barycentric_direction<Scalar, Dim> {
    barycentric_direction<Scalar, Dim> result{};
    for (std::size_t i = 0; i < Dim; ++i) {
        result.dirs[i] = -direction.dirs[i];
    }
    return result;
}

/**
 * Scales a barycentric direction.
 *
 * @param direction Direction to scale.
 * @param factor Scalar factor.
 * @return Scaled direction.
 */
template <typename Scalar, std::size_t Dim, typename Factor>
    requires std::convertible_to<Factor, Scalar>
[[nodiscard]] constexpr auto operator*(const barycentric_direction<Scalar, Dim>& direction, Factor factor)
    -> barycentric_direction<Scalar, Dim> {
    const auto scale = static_cast<Scalar>(factor);
    barycentric_direction<Scalar, Dim> result{};
    for (std::size_t i = 0; i < Dim; ++i) {
        result.dirs[i] = direction.dirs[i] * scale;
    }
    return result;
}

/**
 * Scales a barycentric direction.
 *
 * @param factor Scalar factor.
 * @param direction Direction to scale.
 * @return Scaled direction.
 */
template <typename Scalar, std::size_t Dim, typename Factor>
    requires std::convertible_to<Factor, Scalar>
[[nodiscard]] constexpr auto operator*(Factor factor, const barycentric_direction<Scalar, Dim>& direction)
    -> barycentric_direction<Scalar, Dim> {
    return direction * factor;
}

template <typename Scalar>
using barycentric_segment_direction = barycentric_direction<Scalar, 1>;

template <typename Scalar>
using barycentric_triangle_direction = barycentric_direction<Scalar, 2>;

template <typename Scalar>
using barycentric_tetrahedron_direction = barycentric_direction<Scalar, 3>;

}  // namespace quadints

#endif  // QUADINTS_BARYCENTRIC_DIRECTION_HPP
