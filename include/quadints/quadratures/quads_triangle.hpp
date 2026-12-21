#ifndef TRIANGLE_QUADS_HPP
#define TRIANGLE_QUADS_HPP

#include <array>
#include <cstddef>

#include "quadints/interface.hpp"
#include "quadints/simplex/to_domain.hpp"

namespace quadints {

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
