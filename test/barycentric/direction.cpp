#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <limits>
#include <type_traits>

#include "quadints/barycentric/barycentric_direction.hpp"

namespace {

using quadints::barycentric_direction;
using quadints::barycentric_segment_direction;
using quadints::barycentric_tetrahedron_direction;
using quadints::barycentric_triangle_direction;

const auto expect_zero_total = [](const auto& direction) {
    double total = direction.last();
    for (const auto& component : direction.dirs) {
        total += component;
    }
    EXPECT_NEAR(total, 0.0, std::numeric_limits<double>::epsilon());
};

TEST(BarycentricDirectionConstructorTest, DefaultInitializesToZero) {
    constexpr barycentric_direction<double, 2> direction{};
    static_assert(direction.last() == 0.0);
    EXPECT_DOUBLE_EQ(direction.dirs[0], 0.0);
    EXPECT_DOUBLE_EQ(direction.dirs[1], 0.0);
}

TEST(BarycentricDirectionConstructorTest, ConstructsFromStoredComponentsDim1) {
    constexpr barycentric_direction<double, 1> direction{0.25};
    static_assert(direction.last() == -0.25);
    EXPECT_DOUBLE_EQ(direction.dirs[0], 0.25);
}

TEST(BarycentricDirectionConstructorTest, ConstructsFromStoredComponentsDim2) {
    constexpr barycentric_direction<double, 2> direction{0.125, 0.25};
    static_assert(direction.last() == -0.375);
    EXPECT_DOUBLE_EQ(direction.dirs[0], 0.125);
    EXPECT_DOUBLE_EQ(direction.dirs[1], 0.25);
}

TEST(BarycentricDirectionConstructorTest, ConstructsFromStoredComponentsDim3) {
    constexpr barycentric_direction<double, 3> direction{0.125, 0.25, -0.125};
    static_assert(direction.last() == -0.25);
    EXPECT_DOUBLE_EQ(direction.dirs[0], 0.125);
    EXPECT_DOUBLE_EQ(direction.dirs[1], 0.25);
    EXPECT_DOUBLE_EQ(direction.dirs[2], -0.125);
}

TEST(BarycentricDirectionConstructorTest, ConstructsFromFullComponentsDim1) {
    constexpr barycentric_direction<double, 1> direction{0.25, -0.25};
    static_assert(direction.last() == -0.25);
    EXPECT_DOUBLE_EQ(direction.dirs[0], 0.25);
}

TEST(BarycentricDirectionConstructorTest, ConstructsFromFullComponentsDim2) {
    constexpr barycentric_direction<double, 2> direction{0.125, 0.25, -0.375};
    static_assert(direction.last() == -0.375);
    EXPECT_DOUBLE_EQ(direction.dirs[0], 0.125);
    EXPECT_DOUBLE_EQ(direction.dirs[1], 0.25);
}

TEST(BarycentricDirectionConstructorTest, ConstructsFromFullComponentsDim3) {
    constexpr barycentric_direction<double, 3> direction{0.125, -0.25, 0.375, -0.25};
    static_assert(direction.last() == -0.25);
    EXPECT_DOUBLE_EQ(direction.dirs[0], 0.125);
    EXPECT_DOUBLE_EQ(direction.dirs[1], -0.25);
    EXPECT_DOUBLE_EQ(direction.dirs[2], 0.375);
}

TEST(BarycentricDirectionConstructorTest, ConstructsFromArray) {
    constexpr std::array<double, 2> components{0.125, -0.25};
    constexpr barycentric_direction<double, 2> direction{components};
    static_assert(direction.last() == 0.125);
    EXPECT_DOUBLE_EQ(direction.dirs[0], 0.125);
    EXPECT_DOUBLE_EQ(direction.dirs[1], -0.25);
}

TEST(BarycentricDirectionAliasTest, AliasesAndDefaultDimension) {
    static_assert(std::is_same_v<barycentric_direction<double>, barycentric_direction<double, 2>>);
    static_assert(std::is_same_v<barycentric_segment_direction<double>, barycentric_direction<double, 1>>);
    static_assert(std::is_same_v<barycentric_triangle_direction<double>, barycentric_direction<double, 2>>);
    static_assert(std::is_same_v<barycentric_tetrahedron_direction<double>, barycentric_direction<double, 3>>);
}

TEST(BarycentricDirectionArithmeticTest, AdditionForSupportedDimensions) {
    const auto check_addition = []<std::size_t Dim>(const barycentric_direction<double, Dim>& lhs,
                                                    const barycentric_direction<double, Dim>& rhs) {
        using Direction = barycentric_direction<double, Dim>;
        const auto result = lhs + rhs;
        static_assert(std::is_same_v<decltype(lhs + rhs), Direction>);
        for (std::size_t i = 0; i < Dim; ++i) {
            EXPECT_DOUBLE_EQ(result.dirs[i], lhs.dirs[i] + rhs.dirs[i]);
        }
        EXPECT_NEAR(result.last(), lhs.last() + rhs.last(), std::numeric_limits<double>::epsilon());
        expect_zero_total(result);
    };

    check_addition(barycentric_direction<double, 1>{0.125}, barycentric_direction<double, 1>{-0.25});
    check_addition(barycentric_direction<double, 2>{0.125, 0.25}, barycentric_direction<double, 2>{-0.25, 0.375});
    check_addition(barycentric_direction<double, 3>{0.125, 0.25, -0.125},
                   barycentric_direction<double, 3>{-0.25, 0.125, 0.25});
}

TEST(BarycentricDirectionArithmeticTest, SubtractionForSupportedDimensions) {
    const auto check_subtraction = []<std::size_t Dim>(const barycentric_direction<double, Dim>& lhs,
                                                       const barycentric_direction<double, Dim>& rhs) {
        using Direction = barycentric_direction<double, Dim>;
        const auto result = lhs - rhs;
        static_assert(std::is_same_v<decltype(lhs - rhs), Direction>);
        for (std::size_t i = 0; i < Dim; ++i) {
            EXPECT_DOUBLE_EQ(result.dirs[i], lhs.dirs[i] - rhs.dirs[i]);
        }
        EXPECT_NEAR(result.last(), lhs.last() - rhs.last(), std::numeric_limits<double>::epsilon());
        expect_zero_total(result);
    };

    check_subtraction(barycentric_direction<double, 1>{0.125}, barycentric_direction<double, 1>{-0.25});
    check_subtraction(barycentric_direction<double, 2>{0.125, 0.25}, barycentric_direction<double, 2>{-0.25, 0.375});
    check_subtraction(barycentric_direction<double, 3>{0.125, 0.25, -0.125},
                      barycentric_direction<double, 3>{-0.25, 0.125, 0.25});
}

TEST(BarycentricDirectionArithmeticTest, UnaryNegationForSupportedDimensions) {
    const auto check_negation = []<std::size_t Dim>(const barycentric_direction<double, Dim>& direction) {
        using Direction = barycentric_direction<double, Dim>;
        const auto result = -direction;
        static_assert(std::is_same_v<decltype(-direction), Direction>);
        for (std::size_t i = 0; i < Dim; ++i) {
            EXPECT_DOUBLE_EQ(result.dirs[i], -direction.dirs[i]);
        }
        EXPECT_DOUBLE_EQ(result.last(), -direction.last());
        expect_zero_total(result);
    };

    check_negation(barycentric_direction<double, 1>{0.125});
    check_negation(barycentric_direction<double, 2>{0.125, 0.25});
    check_negation(barycentric_direction<double, 3>{0.125, 0.25, -0.125});
}

TEST(BarycentricDirectionArithmeticTest, ScalarMultiplicationForSupportedDimensions) {
    const auto check_scalar_multiplication = []<std::size_t Dim>(const barycentric_direction<double, Dim>& direction,
                                                                 double factor) {
        using Direction = barycentric_direction<double, Dim>;
        const auto right = direction * factor;
        const auto left = factor * direction;
        static_assert(std::is_same_v<decltype(direction * factor), Direction>);
        static_assert(std::is_same_v<decltype(factor * direction), Direction>);
        for (std::size_t i = 0; i < Dim; ++i) {
            EXPECT_DOUBLE_EQ(right.dirs[i], direction.dirs[i] * factor);
            EXPECT_DOUBLE_EQ(left.dirs[i], right.dirs[i]);
        }
        EXPECT_DOUBLE_EQ(right.last(), direction.last() * factor);
        EXPECT_DOUBLE_EQ(left.last(), right.last());
        expect_zero_total(right);
    };

    check_scalar_multiplication(barycentric_direction<double, 1>{0.125}, 2.0);
    check_scalar_multiplication(barycentric_direction<double, 2>{0.125, 0.25}, -0.5);
    check_scalar_multiplication(barycentric_direction<double, 3>{0.125, 0.25, -0.125}, 4.0);
}

TEST(BarycentricDirectionArithmeticTest, ScalarMultiplicationAcceptsConvertibleScalar) {
    constexpr barycentric_direction<double, 2> direction{0.125, 0.25};
    constexpr auto result = direction * 2;
    static_assert(std::is_same_v<std::remove_cvref_t<decltype(result)>, barycentric_direction<double, 2>>);
    static_assert(result.dirs[0] == 0.25);
    static_assert(result.dirs[1] == 0.5);
    static_assert(result.last() == -0.75);
}

}  // namespace
