#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <type_traits>

#include "quadints/barycentric/barycentric_coords.hpp"

namespace {

using quadints::barycentric_coords;
using quadints::barycentric_segment;
using quadints::barycentric_tetrahedron;
using quadints::barycentric_triangle;

template <typename T>
concept has_z_getter = requires(const T& value) { value.z(); };

static_assert(has_z_getter<barycentric_coords<double, 2>>);
static_assert(has_z_getter<barycentric_coords<double, 3>>);
static_assert(!has_z_getter<barycentric_coords<double, 1>>);

TEST(BarycentricCoordsConstructorTest, DefaultInitializesToLastVertex) {
    constexpr barycentric_coords<double, 2> point{};
    static_assert(point.x() == 0.0);
    static_assert(point.y() == 0.0);
    static_assert(point.z() == 1.0);
    static_assert(point.last() == 1.0);
    EXPECT_DOUBLE_EQ(point.coords[0], 0.0);
    EXPECT_DOUBLE_EQ(point.coords[1], 0.0);
}

TEST(BarycentricCoordsConstructorTest, ConstructsFromStoredComponentsDim1) {
    constexpr barycentric_coords<double, 1> point{0.25};
    static_assert(point.x() == 0.25);
    static_assert(point.y() == 0.75);
    static_assert(point.last() == 0.75);
    EXPECT_DOUBLE_EQ(point.coords[0], 0.25);
}

TEST(BarycentricCoordsConstructorTest, ConstructsFromStoredComponentsDim2) {
    constexpr barycentric_coords<double, 2> point{0.125, 0.25};
    static_assert(point.x() == 0.125);
    static_assert(point.y() == 0.25);
    static_assert(point.z() == 0.625);
    static_assert(point.last() == 0.625);
    EXPECT_DOUBLE_EQ(point.coords[0], 0.125);
    EXPECT_DOUBLE_EQ(point.coords[1], 0.25);
}

TEST(BarycentricCoordsConstructorTest, ConstructsFromStoredComponentsDim3) {
    constexpr barycentric_coords<double, 3> point{0.125, 0.25, 0.375};
    static_assert(point.x() == 0.125);
    static_assert(point.y() == 0.25);
    static_assert(point.z() == 0.375);
    static_assert(point.last() == 0.25);
    EXPECT_DOUBLE_EQ(point.coords[0], 0.125);
    EXPECT_DOUBLE_EQ(point.coords[1], 0.25);
    EXPECT_DOUBLE_EQ(point.coords[2], 0.375);
}

TEST(BarycentricCoordsConstructorTest, ConstructsFromStoredComponentsDim4) {
    constexpr barycentric_coords<double, 4> point{0.0625, 0.125, 0.1875, 0.25};
    static_assert(point.x() == 0.0625);
    static_assert(point.y() == 0.125);
    static_assert(point.z() == 0.1875);
    static_assert(point.last() == 0.375);
    EXPECT_DOUBLE_EQ(point.coords[3], 0.25);
}

TEST(BarycentricCoordsConstructorTest, ConstructsFromFullCoordinatesDim1) {
    constexpr barycentric_coords<double, 1> point{0.25, 0.75};
    static_assert(point.x() == 0.25);
    static_assert(point.y() == 0.75);
    EXPECT_DOUBLE_EQ(point.last(), 0.75);
}

TEST(BarycentricCoordsConstructorTest, ConstructsFromFullCoordinatesDim2) {
    constexpr barycentric_coords<double, 2> point{0.125, 0.25, 0.625};
    static_assert(point.x() == 0.125);
    static_assert(point.y() == 0.25);
    static_assert(point.z() == 0.625);
    EXPECT_DOUBLE_EQ(point.last(), 0.625);
}

TEST(BarycentricCoordsConstructorTest, ConstructsFromFullCoordinatesDim3) {
    constexpr barycentric_coords<double, 3> point{0.125, 0.25, 0.375, 0.25};
    static_assert(point.x() == 0.125);
    static_assert(point.y() == 0.25);
    static_assert(point.z() == 0.375);
    EXPECT_DOUBLE_EQ(point.last(), 0.25);
}

TEST(BarycentricCoordsConstructorTest, ConstructsFromArray) {
    constexpr std::array<double, 2> components{0.125, 0.25};
    constexpr barycentric_coords<double, 2> point{components};
    static_assert(point.x() == 0.125);
    static_assert(point.y() == 0.25);
    static_assert(point.z() == 0.625);
    EXPECT_DOUBLE_EQ(point.coords[0], 0.125);
    EXPECT_DOUBLE_EQ(point.coords[1], 0.25);
}

TEST(BarycentricCoordsAliasTest, AliasesMatchGenericType) {
    static_assert(std::is_same_v<barycentric_segment<double>, barycentric_coords<double, 1>>);
    static_assert(std::is_same_v<barycentric_triangle<double>, barycentric_coords<double, 2>>);
    static_assert(std::is_same_v<barycentric_tetrahedron<double>, barycentric_coords<double, 3>>);
}

}  // namespace
