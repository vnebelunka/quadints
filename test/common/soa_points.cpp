// NOLINTBEGIN(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)
#include "quadints/common/soa_points.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <type_traits>

#include "test_utility.hpp"

namespace {

struct NoTraitsPoint {
    double x;
    double y;
};

struct CustomPoint {
    double a;
    double b;
};

}  // namespace

namespace quadints {

template <>
struct soa_traits<CustomPoint> {
    using scalar_type = double;
    static constexpr std::size_t dim = 2;

    static constexpr auto get(const CustomPoint& point, std::size_t component) noexcept -> scalar_type {
        if (component == 0) {
            return point.a;
        }
        return point.b;
    }
};

}  // namespace quadints

namespace {

using quadints::has_soa_traits;
using quadints::soa_traits;
using quadints::SoApoints;
using quadints::to_soa;
using quadints::testing::point2d;

template <typename Point, std::size_t N>
concept can_make_soa = requires { typename SoApoints<Point, N>; };

template <typename Point, std::size_t N>
concept can_to_soa = requires(const std::array<Point, N>& points) {
    { to_soa(points) };
};

// -------------------------------------------------------------------
// has_soa_traits
// -------------------------------------------------------------------

TEST(SoaTraitsConceptTest, AcceptsScalars) {
    static_assert(has_soa_traits<double>);
    static_assert(has_soa_traits<float>);
}

TEST(SoaTraitsConceptTest, RejectsIntegralTypes) { static_assert(!has_soa_traits<int>); }

TEST(SoaTraitsConceptTest, AcceptsStdArray) {
    static_assert(has_soa_traits<std::array<double, 1>>);
    static_assert(has_soa_traits<std::array<double, 2>>);
    static_assert(has_soa_traits<std::array<float, 3>>);
}

TEST(SoaTraitsConceptTest, AcceptsPointWithCoordsMember) { static_assert(has_soa_traits<point2d>); }

TEST(SoaTraitsConceptTest, AcceptsUserSpecialization) { static_assert(has_soa_traits<CustomPoint>); }

TEST(SoaTraitsConceptTest, RejectsTypeWithoutTraits) { static_assert(!has_soa_traits<NoTraitsPoint>); }

// -------------------------------------------------------------------
// soa_traits
// -------------------------------------------------------------------

TEST(SoaTraitsTest, ScalarTrait) {
    static_assert(std::is_same_v<soa_traits<double>::scalar_type, double>);
    static_assert(soa_traits<double>::dim == 1);
    EXPECT_DOUBLE_EQ(soa_traits<double>::get(3.25, 0), 3.25);
}

TEST(SoaTraitsTest, StdArrayTrait) {
    using Arr = std::array<double, 3>;
    static_assert(std::is_same_v<soa_traits<Arr>::scalar_type, double>);
    static_assert(soa_traits<Arr>::dim == 3);

    const Arr point{1.0, -2.5, 4.0};
    EXPECT_DOUBLE_EQ(soa_traits<Arr>::get(point, 0), 1.0);
    EXPECT_DOUBLE_EQ(soa_traits<Arr>::get(point, 1), -2.5);
    EXPECT_DOUBLE_EQ(soa_traits<Arr>::get(point, 2), 4.0);
}

TEST(SoaTraitsTest, CoordsMemberTrait) {
    static_assert(std::is_same_v<soa_traits<point2d>::scalar_type, double>);
    static_assert(soa_traits<point2d>::dim == 2);

    const point2d point{{1.5, -3.5}};
    EXPECT_DOUBLE_EQ(soa_traits<point2d>::get(point, 0), 1.5);
    EXPECT_DOUBLE_EQ(soa_traits<point2d>::get(point, 1), -3.5);
}

TEST(SoaTraitsTest, UserSpecializationTrait) {
    static_assert(std::is_same_v<soa_traits<CustomPoint>::scalar_type, double>);
    static_assert(soa_traits<CustomPoint>::dim == 2);

    const CustomPoint point{.a = 7.0, .b = 8.0};
    EXPECT_DOUBLE_EQ(soa_traits<CustomPoint>::get(point, 0), 7.0);
    EXPECT_DOUBLE_EQ(soa_traits<CustomPoint>::get(point, 1), 8.0);
}

// -------------------------------------------------------------------
// SoApoints
// -------------------------------------------------------------------

TEST(SoApointsTest, TypeAliasesAndConstants) {
    using Points = SoApoints<point2d, 4>;

    static_assert(std::is_same_v<Points::point_type, point2d>);
    static_assert(std::is_same_v<Points::scalar_type, double>);
    static_assert(std::is_same_v<Points::coordinate_array, quadints::common::vectorized_array<double, 4>>);
    static_assert(Points::n_points == 4);
    static_assert(Points::dim == 2);
    static_assert(Points::alignment == Points::coordinate_array::alignment);
    static_assert(Points::size() == 4);
}

TEST(SoApointsTest, IsConstrainedByHasSoaTraits) {
    static_assert(can_make_soa<double, 4>);
    static_assert(can_make_soa<std::array<double, 2>, 4>);
    static_assert(can_make_soa<point2d, 4>);
    static_assert(can_make_soa<CustomPoint, 4>);
    static_assert(!can_make_soa<NoTraitsPoint, 4>);
}

TEST(SoApointsTest, DefaultInitializationIsZero) {
    const SoApoints<point2d, 4> points{};

    for (std::size_t component = 0; component < decltype(points)::dim; ++component) {
        for (std::size_t i = 0; i < decltype(points)::n_points; ++i) {
            EXPECT_DOUBLE_EQ(points.coord(component)[i], 0.0);
        }
    }
}

TEST(SoApointsTest, AccessorsShareStorage) {
    SoApoints<point2d, 3> points{};

    //  1.0 0.0 3.0
    //  0.0 2.0 4.0
    points.coord(0)[0] = 1.0;
    points.coord(1)[1] = 2.0;
    points[0][2] = 3.0;
    points.coords()[1][2] = 4.0;

    const auto& const_points = points;
    EXPECT_DOUBLE_EQ(const_points.coord(0)[0], 1.0);
    EXPECT_DOUBLE_EQ(const_points.coord(1)[1], 2.0);
    EXPECT_DOUBLE_EQ(const_points[0][2], 3.0);
    EXPECT_DOUBLE_EQ(const_points.coords()[1][2], 4.0);
}

TEST(SoApointsTest, CoordinateArraysAreAligned) {
    using Points = SoApoints<point2d, 7>;
    const Points points{};

    for (std::size_t component = 0; component < Points::dim; ++component) {
        // reinerpert needed for alignment check
        // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
        const auto address = reinterpret_cast<std::uintptr_t>(points.coord(component).data());
        EXPECT_EQ(address % Points::alignment, 0U) << "component " << component << " is not aligned";
    }
}

// -------------------------------------------------------------------
// to_soa
// -------------------------------------------------------------------

TEST(ToSoaTest, ScalarPoints) {
    const std::array<double, 3> points{1.0, -2.5, 4.0};
    const auto soa = to_soa(points);

    static_assert(std::is_same_v<decltype(soa), const SoApoints<double, 3>>);
    static_assert(decltype(soa)::dim == 1);

    for (std::size_t i = 0; i < points.size(); ++i) {
        EXPECT_DOUBLE_EQ(soa.coord(0)[i], points[i]);
    }
}

TEST(ToSoaTest, StdArrayPoints) {
    const std::array<std::array<double, 2>, 3> points{
        std::array<double, 2>{1.0, 2.0},
        std::array<double, 2>{3.0, 4.0},
        std::array<double, 2>{5.0, 6.0},
    };
    const auto soa = to_soa(points);

    static_assert(decltype(soa)::dim == 2);

    for (std::size_t i = 0; i < points.size(); ++i) {
        EXPECT_DOUBLE_EQ(soa.coord(0)[i], points[i][0]);
        EXPECT_DOUBLE_EQ(soa.coord(1)[i], points[i][1]);
    }
}

TEST(ToSoaTest, CoordsMemberPoints) {
    const std::array<point2d, 4> points{
        point2d{{1.0, 2.0}},
        point2d{{3.0, 4.0}},
        point2d{{5.0, 6.0}},
        point2d{{7.0, 8.0}},
    };
    const auto soa = to_soa(points);

    static_assert(std::is_same_v<decltype(soa), const SoApoints<point2d, 4>>);
    static_assert(decltype(soa)::dim == 2);

    for (std::size_t i = 0; i < points.size(); ++i) {
        EXPECT_DOUBLE_EQ(soa.coord(0)[i], points[i].coords[0]);
        EXPECT_DOUBLE_EQ(soa.coord(1)[i], points[i].coords[1]);
    }
}

TEST(ToSoaTest, UserSpecializationPoints) {
    const std::array<CustomPoint, 2> points{
        CustomPoint{.a = 1.5, .b = -2.5},
        CustomPoint{.a = 3.5, .b = -4.5},
    };
    const auto soa = to_soa(points);

    static_assert(std::is_same_v<decltype(soa), const SoApoints<CustomPoint, 2>>);
    static_assert(decltype(soa)::dim == 2);

    EXPECT_DOUBLE_EQ(soa.coord(0)[0], 1.5);
    EXPECT_DOUBLE_EQ(soa.coord(1)[0], -2.5);
    EXPECT_DOUBLE_EQ(soa.coord(0)[1], 3.5);
    EXPECT_DOUBLE_EQ(soa.coord(1)[1], -4.5);
}

TEST(ToSoaTest, WorksInConstexprContext) {
    constexpr std::array<std::array<double, 2>, 2> points{
        std::array<double, 2>{1.0, 2.0},
        std::array<double, 2>{3.0, 4.0},
    };
    constexpr auto soa = to_soa(points);

    static_assert(soa.coord(0)[0] == 1.0);
    static_assert(soa.coord(0)[1] == 3.0);
    static_assert(soa.coord(1)[0] == 2.0);
    static_assert(soa.coord(1)[1] == 4.0);
}

TEST(ToSoaTest, RejectsPointWithoutTraits) {
    static_assert(can_to_soa<double, 2>);
    static_assert(can_to_soa<point2d, 2>);
    static_assert(can_to_soa<CustomPoint, 2>);
    static_assert(!can_to_soa<NoTraitsPoint, 2>);
}

}  // namespace

// NOLINTEND(cppcoreguidelines-pro-bounds-avoid-unchecked-container-access,cppcoreguidelines-pro-bounds-constant-array-index)
