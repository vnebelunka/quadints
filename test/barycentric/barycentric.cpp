#include "quadints/barycentric/barycentric.hpp"

#include <gtest/gtest.h>

#include <cstddef>
#include <type_traits>

namespace {

using quadints::barycentric_coords;
using quadints::barycentric_direction;

TEST(BarycentricMixedArithmeticTest, ShiftForSupportedDimensions) {
    const auto expect_unit_sum = [](const auto& coords) {
        double total = coords.last();
        for (const auto& component : coords.coords) {
            total += component;
        }
        EXPECT_DOUBLE_EQ(total, 1.0);
    };

    const auto check_shift = [&]<std::size_t Dim>(const barycentric_coords<double, Dim>& point,
                                                  const barycentric_direction<double, Dim>& direction) {
        using Coords = barycentric_coords<double, Dim>;
        const auto shifted = point + direction;
        const auto reversed = direction + point;
        static_assert(std::is_same_v<decltype(point + direction), Coords>);
        static_assert(std::is_same_v<decltype(direction + point), Coords>);
        for (std::size_t i = 0; i < Dim; ++i) {
            EXPECT_DOUBLE_EQ(shifted.coords[i], point.coords[i] + direction.dirs[i]);
            EXPECT_DOUBLE_EQ(reversed.coords[i], shifted.coords[i]);
        }
        EXPECT_DOUBLE_EQ(shifted.last(), point.last() + direction.last());
        EXPECT_DOUBLE_EQ(reversed.last(), shifted.last());
        expect_unit_sum(shifted);

        auto in_place = point;
        auto& reference = (in_place += direction);
        EXPECT_EQ(&reference, &in_place);
        for (std::size_t i = 0; i < Dim; ++i) {
            EXPECT_DOUBLE_EQ(in_place.coords[i], shifted.coords[i]);
        }
        EXPECT_DOUBLE_EQ(in_place.last(), shifted.last());
    };
    check_shift(barycentric_coords<double, 1>{0.25}, barycentric_direction<double, 1>{0.125});
    check_shift(barycentric_coords<double, 2>{0.125, 0.25}, barycentric_direction<double, 2>{0.125, 0.25});
    check_shift(barycentric_coords<double, 3>{0.125, 0.25, 0.375},
                barycentric_direction<double, 3>{0.125, 0.25, -0.125});
}

TEST(BarycentricMixedArithmeticTest, DifferenceForSupportedDimensions) {
    const auto expect_zero_total = [](const auto& direction) {
        double total = direction.last();
        for (const auto& component : direction.dirs) {
            total += component;
        }
        EXPECT_DOUBLE_EQ(total, 0.0);
    };

    const auto check_difference = [&]<std::size_t Dim>(const barycentric_coords<double, Dim>& lhs,
                                                       const barycentric_coords<double, Dim>& rhs) {
        using Direction = barycentric_direction<double, Dim>;

        const auto difference = lhs - rhs;
        static_assert(std::is_same_v<decltype(lhs - rhs), Direction>);

        for (std::size_t i = 0; i < Dim; ++i) {
            EXPECT_DOUBLE_EQ(difference.dirs[i], lhs.coords[i] - rhs.coords[i]);
        }
        EXPECT_DOUBLE_EQ(difference.last(), lhs.last() - rhs.last());
        expect_zero_total(difference);
    };

    check_difference(barycentric_coords<double, 1>{0.5}, barycentric_coords<double, 1>{0.25});
    check_difference(barycentric_coords<double, 2>{0.5, 0.25}, barycentric_coords<double, 2>{0.125, 0.25});
    check_difference(barycentric_coords<double, 3>{0.5, 0.25, 0.125},
                     barycentric_coords<double, 3>{0.125, 0.25, 0.375});
}

TEST(BarycentricMixedArithmeticTest, ConstexprMixedArithmetic) {
    constexpr barycentric_coords<double, 2> point{0.125, 0.25};
    constexpr barycentric_direction<double, 2> direction{0.125, 0.25};

    constexpr auto shifted = point + direction;
    static_assert(shifted.x() == 0.25);
    static_assert(shifted.y() == 0.5);
    static_assert(shifted.z() == 0.25);

    constexpr auto reversed = direction + point;
    static_assert(reversed.x() == shifted.x());
    static_assert(reversed.y() == shifted.y());
    static_assert(reversed.z() == shifted.z());

    constexpr auto difference = point - shifted;
    static_assert(difference.dirs[0] == -0.125);
    static_assert(difference.dirs[1] == -0.25);
    static_assert(difference.last() == 0.375);
}

}  // namespace
