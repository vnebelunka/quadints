#ifndef SEGMENT_QUADS_HPP
#define SEGMENT_QUADS_HPP
#include <array>
#include <cstddef>
#include <numbers>

#include "quadints/interface.hpp"
#include "quadints/simplex/to_domain.hpp"

namespace quadints {

template <typename Scalar, unsigned int n_points>
struct SegmentQuadrature {
    static_assert(true);
};

template <typename Scalar>
struct SegmentQuadrature<Scalar, 1> {
    using point_type = barycentric_segment<Scalar>;
    static constexpr std::array<point_type, 1> points{{0.5}};
    static constexpr std::array<Scalar, 1> weights{1.};
    static constexpr size_t n_points = 1;
};

template <typename Scalar>
struct SegmentQuadrature<Scalar, 2> {
   private:
    static constexpr Scalar sqrt_3 = static_cast<Scalar>(std::numbers::sqrt3);

   public:
    using point_type = barycentric_segment<Scalar>;
    static constexpr std::size_t n_points = 2;
    static constexpr std::array<point_type, 2> points{point_type{{1. / 2 * (1 - (1. / sqrt_3))}},
                                                      point_type{{1. / 2 * (1 + (1. / sqrt_3))}}};
    static constexpr std::array<Scalar, 2> weights{1. / 2, 1. / 2};
};

template <typename Scalar>
struct SegmentQuadrature<Scalar, 3> {
   private:
    static constexpr Scalar sqrt_3_over_5 =
        static_cast<Scalar>(0.7745966692414833770358530799564799221665843410583181653175147532226966183873991);

   public:
    using point_type = barycentric_segment<Scalar>;
    static constexpr std::size_t n_points = 3;
    static constexpr std::array<point_type, n_points> points{point_type{{(1. / 2) - ((1. / 2) * sqrt_3_over_5)}},
                                                             point_type{{(1. / 2) + ((1. / 2) * sqrt_3_over_5)}},
                                                             point_type{{1. / 2}}};
    static constexpr std::array<Scalar, n_points> weights{5. / 18, 5. / 18, 4. / 9};
};

}  // namespace quadints
#endif  // SEGMENT_QUADS_HPP
