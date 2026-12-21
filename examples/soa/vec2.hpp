#ifndef QUADINTS_EXAMPLES_SOA_VEC2_HPP
#define QUADINTS_EXAMPLES_SOA_VEC2_HPP

#include <array>
#include <cmath>
#include <cstddef>

#include "quadints/common/soa_points.hpp"
#include "quadints/simplex/simplex.hpp"

namespace example {

struct Vec2 {
    double x = 0.0;
    double y = 0.0;
};

inline auto operator+(const Vec2& a, const Vec2& b) -> Vec2 { return {a.x + b.x, a.y + b.y}; }

inline auto operator*(const Vec2& v, double scalar) -> Vec2 { return {v.x * scalar, v.y * scalar}; }

inline auto operator*(double scalar, const Vec2& v) -> Vec2 { return v * scalar; }

inline auto operator+=(Vec2& v, const Vec2& other) -> Vec2& {
    v.x += other.x;
    v.y += other.y;
    return v;
}

inline auto operator*=(Vec2& v, double scalar) -> Vec2& {
    v.x *= scalar;
    v.y *= scalar;
    return v;
}

inline auto norm(const Vec2& v) -> double { return std::sqrt((v.x * v.x) + (v.y * v.y)); }

struct Triangle {
    using point_type = Vec2;
    std::array<Vec2, 3> vertices_data{};

    [[nodiscard]] constexpr auto vertices() const -> const std::array<Vec2, 3>& { return vertices_data; }

    [[nodiscard]] constexpr auto mes() const -> double {
        const auto& a = vertices_data[0];
        const auto& b = vertices_data[1];
        const auto& c = vertices_data[2];
        const double cross = (a.x * (b.y - c.y)) + (b.x * (c.y - a.y)) + (c.x * (a.y - b.y));
        return 0.5 * (cross < 0.0 ? -cross : cross);
    }
};

// We need simplex for proper working of quadints::barycentric classes.
static_assert(quadints::is_simplex<Triangle, double, 2>, "Triangle dont satisfy simplex concept");
// alias for same concept
static_assert(quadints::is_triangle<Triangle, double>, "Triangle dont satisfy simplex concept");

}  // namespace example

namespace quadints {

// Tell quadints how to unpack custom point type `Vec2` into scalar components.
template <>
struct soa_traits<example::Vec2> {
    using scalar_type = double;
    static constexpr std::size_t dim = 2;

    static constexpr auto get(const example::Vec2& point, std::size_t component) noexcept -> double {
        return component == 0 ? point.x : point.y;
    }
};

}  // namespace quadints

#endif  // QUADINTS_EXAMPLES_SOA_VEC2_HPP
