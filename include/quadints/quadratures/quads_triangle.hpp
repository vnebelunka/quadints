#ifndef TRIANGLE_QUADS_HPP
#define TRIANGLE_QUADS_HPP

#include <array>
#include <cassert>
#include <cmath>

#include "quadints/interface.hpp"

namespace quadints {
template <typename T, typename Scalar>
concept triangle = requires(T t) {
    typename T::point_type;
    requires banach_vec<Scalar, typename T::point_type>;
    t.vertices();
    { t.vertices()[0], t.vertices()[1], t.vertices()[2] };
};

template <typename Scalar>
struct barycentric_triangle {
    std::array<Scalar, 2> coords;
    constexpr barycentric_triangle(Scalar x, Scalar y) : coords{x, y} {}
    constexpr barycentric_triangle(Scalar x, Scalar y, Scalar z) : coords{x, y} {
        assert(std::abs(x + y + z - 1) < 1e-10);
    }
    constexpr barycentric_triangle() : coords{0, 0} {}

    [[nodiscard]] constexpr auto x() const -> Scalar { return std::get<0>(coords); }
    [[nodiscard]] constexpr auto y() const -> Scalar { return std::get<1>(coords); }
    [[nodiscard]] constexpr auto z() const -> Scalar { return 1 - std::get<0>(coords) - std::get<1>(coords); }

    template <typename triangle_t>
        requires triangle<triangle_t, Scalar>
    [[nodiscard]] constexpr auto to_domain(const triangle_t& t) const {
        const auto& vertices = t.vertices();
        const auto& A = vertices[0];
        const auto& B = vertices[1];
        const auto& C = vertices[2];
        typename triangle_t::point_type D = (A * std::get<0>(coords)) + (B * std::get<1>(coords)) +
                                            (C * (1 - std::get<0>(coords) - std::get<1>(coords)));
        return D;
    }
};

template <size_t N_POINTS, typename triangle_t, typename Scalar = typename triangle_t::point_type>
constexpr auto to_domain(const triangle_t& t, const std::array<barycentric_triangle<Scalar>, N_POINTS>& coords) {
    const auto& vertices = t.vertices();
    const auto& A = vertices[0];
    const auto& B = vertices[1];
    const auto& C = vertices[2];
    const auto CA = A + (C * static_cast<Scalar>(-1));
    const auto CB = B + (C * static_cast<Scalar>(-1));
    std::array<typename triangle_t::point_type, N_POINTS> result{};
    for (size_t i = 0; i < N_POINTS; ++i) {
        result[i] = C + (CA * coords[i].x()) + (CB * coords[i].y());
    }
    return result;
}

template <std::size_t N_POINTS, typename triangle_t, typename Scalar = typename triangle_t::point_type>
    requires triangle<triangle_t, Scalar> && has_soa_traits<typename triangle_t::point_type>
constexpr auto to_domain_soa(const triangle_t& t, const std::array<barycentric_triangle<Scalar>, N_POINTS>& coords)
    -> SoApoints<typename triangle_t::point_type, N_POINTS> {
    using Point = typename triangle_t::point_type;
    using SoA = SoApoints<Point, N_POINTS>;

    const auto& vertices = t.vertices();
    const auto& A = vertices[0];
    const auto& B = vertices[1];
    const auto& C = vertices[2];
    const auto CA = A + (C * static_cast<Scalar>(-1));
    const auto CB = B + (C * static_cast<Scalar>(-1));

    SoA result{};
    for (std::size_t component = 0; component < SoA::dim; ++component) {
        const auto c = soa_traits<Point>::get(C, component);
        const auto ca = soa_traits<Point>::get(CA, component);
        const auto cb = soa_traits<Point>::get(CB, component);
        for (std::size_t i = 0; i < N_POINTS; ++i) {
            result.coord(component)[i] = c + (ca * coords[i].x()) + (cb * coords[i].y());
        }
    }
    return result;
}

template <typename triangle_t, typename Scalar>
constexpr auto to_domain(const triangle_t& t, const std::vector<barycentric_triangle<Scalar>>& coords) {
    const auto& vertices = t.vertices();
    const auto& A = vertices[0];
    const auto& B = vertices[1];
    const auto& C = vertices[2];
    const auto CA = A + (C * static_cast<Scalar>(-1));
    const auto CB = B + (C * static_cast<Scalar>(-1));
    std::vector<typename triangle_t::point_type> result(coords.size());
    for (size_t i = 0; i < coords.size(); ++i) {
        result[i] = C + (CA * coords[i].x()) + (CB * coords[i].y());
    }
    return result;
}

template <typename Scalar>
struct barycentric_direction {
    std::array<Scalar, 2> dirs;
    constexpr barycentric_direction(Scalar dx, Scalar dy) : dirs{dx, dy} {}
    constexpr barycentric_direction(Scalar dx, Scalar dy, Scalar dz) : dirs{dx, dy} {
        assert(std::abs(dx + dy + dz) < 1e-10);
    }
};

template <typename Scalar>
constexpr auto operator+(const barycentric_triangle<Scalar>& c, const barycentric_direction<Scalar>& d)
    -> barycentric_triangle<Scalar> {
    return {std::get<0>(c.coords) + std::get<0>(d.dirs), std::get<1>(c.coords) + std::get<1>(d.dirs)};
}

template <typename Scalar>
constexpr auto operator+(const barycentric_direction<Scalar>& d, const barycentric_triangle<Scalar>& c)
    -> barycentric_triangle<Scalar> {
    return c + d;
}

template <typename Scalar>
constexpr auto operator+=(barycentric_triangle<Scalar>& c, const barycentric_direction<Scalar>& d)
    -> barycentric_triangle<Scalar>& {
    std::get<0>(c.coords) += std::get<0>(d.dirs);
    std::get<1>(c.coords) += std::get<1>(d.dirs);
    return c;
}

template <typename Scalar>
constexpr auto operator-(const barycentric_triangle<Scalar>& c, const barycentric_triangle<Scalar>& d)
    -> barycentric_direction<Scalar> {
    return {std::get<0>(c.coords) - std::get<0>(d.coords), std::get<1>(c.coords) - std::get<1>(d.coords)};
}

template <typename Scalar>
constexpr auto operator*(const barycentric_direction<Scalar>& c, Scalar s) -> barycentric_direction<Scalar> {
    return {std::get<0>(c.dirs) * s, std::get<1>(c.dirs) * s};
}

template <typename Scalar, unsigned int n_points>
struct TriangleQuadrature {
    static_assert(true);
};

template <typename Scalar>
struct TriangleQuadrature<Scalar, 1> {
    static constexpr size_t n_points = 1;
    using point_type = barycentric_triangle<Scalar>;
    static constexpr std::array<point_type, 1> points{{{1. / 3, 1. / 3}}};
    static constexpr std::array<Scalar, 1> weights{1.};
};

template <typename Scalar>
struct TriangleQuadrature<Scalar, 3> {
    static constexpr size_t n_points = 3;
    using point_type = barycentric_triangle<Scalar>;
    static constexpr std::array<point_type, 3> points{point_type{0.5, 0.}, point_type{0.5, 0.5}, point_type{0., 0.5}};
    static constexpr std::array<Scalar, 3> weights{1. / 3, 1. / 3, 1. / 3};
};

template <typename Scalar>
struct TriangleQuadrature<Scalar, 7> {
    static constexpr size_t n_points = 7;
    using point_type = barycentric_triangle<Scalar>;

    // Precompute constants using std::sqrt (requires C++26 or a constexpr sqrt
    // implementation)
    static constexpr Scalar sqrt15 =
        static_cast<Scalar>(3.872983346207416885179265399782399610832921705291590826587573766113483091936996);
    static constexpr Scalar l1 = (6 + sqrt15) / 21;
    static constexpr Scalar l2 = (6 - sqrt15) / 21;
    static constexpr Scalar w1 = (155 + sqrt15) / 1200;
    static constexpr Scalar w2 = (155 - sqrt15) / 1200;

    static constexpr std::array<point_type, 7> points{point_type{Scalar(1.0 / 3.0), Scalar(1.0 / 3.0)},  // centroid
                                                      point_type{l1, l1},
                                                      point_type{l1, 1 - 2 * l1},
                                                      point_type{1 - 2 * l1, l1},
                                                      point_type{l2, l2},
                                                      point_type{l2, 1 - 2 * l2},
                                                      point_type{1 - 2 * l2, l2}};

    static constexpr std::array<Scalar, 7> weights{Scalar(0.225),  // = 9/40
                                                   w1,
                                                   w1,
                                                   w1,
                                                   w2,
                                                   w2,
                                                   w2};
};
}  // namespace quadints
#endif  // TRIANGLE_QUADS_HPP
