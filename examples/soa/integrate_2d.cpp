#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>

#include "quadints/interface.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "vec2.hpp"

namespace {

// f(p1, p2) = ||p1 - p2||^2. The scalar overload is required by the
// integration interface. Both domains must support `to_domain_soa` for the 2D
// integrator to take the SoA path.
struct distance2_soa {
    double operator()(const example::Vec2& p1, const example::Vec2& p2) const {
        const double dx = p1.x - p2.x;
        const double dy = p1.y - p2.y;
        return (dx * dx) + (dy * dy);
    }

    template <std::size_t N, std::size_t M>
    std::array<double, N * M> operator()(const quadints::SoApoints<example::Vec2, N>& pts1,
                                         const quadints::SoApoints<example::Vec2, M>& pts2) const {
        std::array<double, N * M> result{};
        for (std::size_t j = 0; j < M; ++j) {
            for (std::size_t i = 0; i < N; ++i) {
                const double dx = pts1.coord(0)[i] - pts2.coord(0)[j];
                const double dy = pts1.coord(1)[i] - pts2.coord(1)[j];
                // Result layout matches the 2D quadrature ordering: j * N + i.
                result[j * N + i] = (dx * dx) + (dy * dy);
            }
        }
        return result;
    }
};

auto expected_norm2_integral(const example::Triangle& triangle) -> double {
    const auto& [v0, v1, v2] = triangle.vertices();
    const auto dot = [](const example::Vec2& a, const example::Vec2& b) { return (a.x * b.x) + (a.y * b.y); };
    const double sum = (dot(v0, v0) + dot(v1, v1) + dot(v2, v2)) + (dot(v0, v1) + dot(v1, v2) + dot(v2, v0));
    return triangle.mes() * sum / 6.0;
}

auto centroid_integral(const example::Triangle& triangle) -> std::array<double, 2> {
    const auto& [v0, v1, v2] = triangle.vertices();
    return {
        triangle.mes() * (v0.x + v1.x + v2.x) / 3.0,
        triangle.mes() * (v0.y + v1.y + v2.y) / 3.0,
    };
}

auto expected_distance2(const example::Triangle& tri1, const example::Triangle& tri2) -> double {
    const double int_norm2_1 = expected_norm2_integral(tri1);
    const double int_norm2_2 = expected_norm2_integral(tri2);
    const auto c1 = centroid_integral(tri1);
    const auto c2 = centroid_integral(tri2);
    const double dot = (c1[0] * c2[0]) + (c1[1] * c2[1]);
    return (tri2.mes() * int_norm2_1) + (tri1.mes() * int_norm2_2) - (2.0 * dot);
}

}  // namespace

int main() {
    using QuadRule = quadints::TriangleQuadrature<double, 3>;
    static_assert(quadints::has_soa_traits<example::Vec2>);
    static_assert(quadints::has_batch_to_domain_soa<example::Triangle, typename QuadRule::point_type, example::Vec2,
                                                    QuadRule::n_points>);
    static_assert(quadints::has_soa_batch_func2<distance2_soa, example::Vec2, example::Vec2, QuadRule::n_points,
                                                QuadRule::n_points>);
    const example::Triangle tri1{{example::Vec2{0.0, 0.0}, example::Vec2{1.0, 0.0}, example::Vec2{0.0, 1.0}}};
    const example::Triangle tri2{{example::Vec2{1.0, 0.0}, example::Vec2{2.0, 1.0}, example::Vec2{1.0, 2.0}}};
    const double expected = expected_distance2(tri1, tri2);

    distance2_soa func;
    const double result = quadints::integrate2<QuadRule, QuadRule>(func, tri1, tri2);

    std::cout << std::fixed << std::setprecision(12);
    std::cout << "2D integration of f(p1, p2) = ||p1 - p2||^2\n";
    std::cout << "  SoA: result = " << result << ", expected = " << expected << '\n';
    return 0;
}
