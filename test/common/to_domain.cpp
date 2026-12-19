#include "quadints/common/to_domain.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <type_traits>

#include "quadints/quadratures/quads_segment.hpp"
#include "quadints/quadratures/quads_triangle.hpp"
#include "test_utility.hpp"

namespace {

using quadints::has_batch_to_domain_soa;
using quadints::SoApoints;
using quadints::to_domain;
using quadints::to_domain_soa;
using quadints::testing::point2d;
using quadints::testing::Triangle;

struct NoTraitsPoint {
    double x;
    double y;
};

struct NoTraitsDomain {
    using point_type = NoTraitsPoint;
    [[nodiscard]] double mes() const { return 1.0; }
};

struct DummyDomain {
    using point_type = point2d;
    [[nodiscard]] double mes() const { return 1.0; }
};

struct TestSegment {
    using point_type = double;
    double _start;
    double _end;

    [[nodiscard]] constexpr auto mes() const -> double { return _end - _start; }
    [[nodiscard]] constexpr auto start() const -> double { return _start; }
    [[nodiscard]] constexpr auto end() const -> double { return _end; }
};

template <typename QuadRule>
void CheckTriangleToDomainSoa() {
    using Points = SoApoints<point2d, QuadRule::n_points>;
    constexpr std::size_t dim = Points::dim;

    const Triangle tri{std::array<point2d, 3>{
        point2d{{0.5, -1.0}},
        point2d{{2.0, 0.25}},
        point2d{{-0.75, 1.5}},
    }};

    const auto soa = to_domain_soa<QuadRule::n_points>(tri, QuadRule::points);
    const auto aos = to_domain<QuadRule::n_points>(tri, QuadRule::points);

    static_assert(std::is_same_v<std::remove_cvref_t<decltype(soa)>, Points>);
    static_assert(Points::dim == 2);
    static_assert(Points::n_points == QuadRule::n_points);

    const auto& vertices = tri.vertices();
    for (std::size_t i = 0; i < QuadRule::n_points; ++i) {
        for (std::size_t component = 0; component < dim; ++component) {
            const double a = vertices[0].coords[component];
            const double b = vertices[1].coords[component];
            const double c = vertices[2].coords[component];
            const double expected = c + ((a - c) * QuadRule::points[i].x()) + ((b - c) * QuadRule::points[i].y());

            EXPECT_NEAR(soa.coord(component)[i], expected, 1e-12);
            EXPECT_NEAR(soa.coord(component)[i], aos[i].coords[component], 1e-12);
        }
    }
}

template <typename QuadRule>
void CheckSegmentToDomainSoa() {
    using Points = SoApoints<double, QuadRule::n_points>;

    const TestSegment segment{2.0, 5.0};
    const auto soa = to_domain_soa<QuadRule::n_points>(segment, QuadRule::points);
    const auto aos = to_domain<QuadRule::n_points>(segment, QuadRule::points);

    static_assert(std::is_same_v<std::remove_cvref_t<decltype(soa)>, Points>);
    static_assert(Points::dim == 1);
    static_assert(Points::n_points == QuadRule::n_points);

    const double len = segment.end() - segment.start();
    for (std::size_t i = 0; i < QuadRule::n_points; ++i) {
        const double expected = segment.start() + (len * QuadRule::points[i].coords[0]);

        EXPECT_NEAR(soa.coord(0)[i], expected, 1e-12);
        EXPECT_NEAR(soa.coord(0)[i], aos[i], 1e-12);
    }
}

// -------------------------------------------------------------------
// has_batch_to_domain_soa
// -------------------------------------------------------------------

TEST(BatchToDomainSoaConceptTest, AcceptsTriangle) {
    using Quad = quadints::TriangleQuadrature<double, 3>;
    static_assert(has_batch_to_domain_soa<Triangle, Quad::point_type, Triangle::point_type, Quad::n_points>);
}

TEST(BatchToDomainSoaConceptTest, AcceptsSegment) {
    using Quad = quadints::SegmentQuadrature<double, 3>;
    static_assert(has_batch_to_domain_soa<TestSegment, Quad::point_type, TestSegment::point_type, Quad::n_points>);
}

TEST(BatchToDomainSoaConceptTest, RejectsDomainPointWithoutSoaTraits) {
    using Quad = quadints::TriangleQuadrature<double, 3>;
    static_assert(
        !has_batch_to_domain_soa<NoTraitsDomain, Quad::point_type, NoTraitsDomain::point_type, Quad::n_points>);
}

TEST(BatchToDomainSoaConceptTest, RejectsDomainWithoutToDomainSoaOverload) {
    using Quad = quadints::TriangleQuadrature<double, 3>;
    static_assert(!has_batch_to_domain_soa<DummyDomain, Quad::point_type, DummyDomain::point_type, Quad::n_points>);
}

// -------------------------------------------------------------------
// to_domain_soa
// -------------------------------------------------------------------

TEST(ToDomainSoaTest, Triangle1PointRule) { CheckTriangleToDomainSoa<quadints::TriangleQuadrature<double, 1>>(); }

TEST(ToDomainSoaTest, Triangle3PointRule) { CheckTriangleToDomainSoa<quadints::TriangleQuadrature<double, 3>>(); }

TEST(ToDomainSoaTest, Triangle7PointRule) { CheckTriangleToDomainSoa<quadints::TriangleQuadrature<double, 7>>(); }

TEST(ToDomainSoaTest, Segment2PointRule) { CheckSegmentToDomainSoa<quadints::SegmentQuadrature<double, 2>>(); }

TEST(ToDomainSoaTest, Segment3PointRule) { CheckSegmentToDomainSoa<quadints::SegmentQuadrature<double, 3>>(); }

}  // namespace
