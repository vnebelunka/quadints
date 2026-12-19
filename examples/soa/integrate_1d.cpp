#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <iomanip>
#include <iostream>

#include "quadints/common/aligned_array.hpp"
#include "quadints/interface.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "vec2.hpp"

namespace {

// f(p) = p.x - p.y. The scalar overload is required by the integration
// interface; the SoA overload computes the same function directly over the
// coordinate arrays.
struct linear_soa {
    double operator()(const example::Vec2& point) const { return point.x - point.y; }

    template <std::size_t N>
    std::array<double, N> operator()(const quadints::SoApoints<example::Vec2, N>& points) const {
        std::array<double, N> result{};
        for (std::size_t i = 0; i < N; ++i) {
            result[i] = points.coord(0)[i] - points.coord(1)[i];
        }
        return result;
    }
};

#if defined(__AVX512F__) || defined(HAS_AVX512)
// Same integrand with an aligned batch result, which enables the aligned SoA
// path when AVX-512 is available.
struct linear_soa_aligned {
    double operator()(const example::Vec2& point) const { return point.x - point.y; }

    template <std::size_t N>
    quadints::common::vectorized_array<double, N> operator()(
        const quadints::SoApoints<example::Vec2, N>& points) const {
        quadints::common::vectorized_array<double, N> result{};
        for (std::size_t i = 0; i < N; ++i) {
            result[i] = points.coord(0)[i] - points.coord(1)[i];
        }
        return result;
    }
};
#endif

auto expected_linear(const example::Triangle& triangle) -> double {
    const auto& [v0, v1, v2] = triangle.vertices();
    const double mean_x = (v0.x + v1.x + v2.x) / 3.0;
    const double mean_y = (v0.y + v1.y + v2.y) / 3.0;
    return triangle.mes() * (mean_x - mean_y);
}

}  // namespace

int main() {
    using QuadRule = quadints::TriangleQuadrature<double, 3>;

    static_assert(quadints::has_soa_traits<example::Vec2>);
    static_assert(quadints::has_batch_to_domain_soa<example::Triangle, typename QuadRule::point_type, example::Vec2,
                                                    QuadRule::n_points>);
    static_assert(quadints::has_soa_batch_func<linear_soa, example::Vec2, QuadRule::n_points>);
#if defined(__AVX512F__) || defined(HAS_AVX512)
    static_assert(quadints::has_aligned_soa_batch_func<linear_soa_aligned, example::Vec2, QuadRule::n_points,
                                                       quadints::common::simd_alignment>);
#endif
    const example::Triangle triangle{{example::Vec2{1.0, 2.0}, example::Vec2{4.0, 3.0}, example::Vec2{2.0, 6.0}}};
    const double expected = expected_linear(triangle);

    std::cout << std::fixed << std::setprecision(12);
    std::cout << "1D triangle integration of f(p) = p.x - p.y\n";

    linear_soa regular;
    const double result = quadints::integrate<QuadRule>(regular, triangle);
    std::cout << "  regular SoA: result = " << result << ", expected = " << expected << '\n';

#if defined(__AVX512F__) || defined(HAS_AVX512)
    linear_soa_aligned aligned;
    const double aligned_result = quadints::integrate<QuadRule>(aligned, triangle);
    std::cout << "  aligned SoA: result = " << aligned_result << ", expected = " << expected << '\n';
#endif
    return 0;
}
