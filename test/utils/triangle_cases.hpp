#ifndef QUADINTS_TEST_TRIANGLE_CASES_HPP
#define QUADINTS_TEST_TRIANGLE_CASES_HPP

#include <string>
#include <vector>

#include "test_utility.hpp"

namespace quadints::testing {

struct TriangleCase {
    std::string name;
    Triangle tri;
};

inline auto TriangleCases() -> std::vector<TriangleCase> {
    return {
        {.name = "UnitTriangle", .tri = Triangle{point2d{0.0, 0.0}, point2d{1.0, 0.0}, point2d{0.0, 1.0}}},
        {.name = "ArbitraryTriangle", .tri = Triangle{point2d{1.0, 2.0}, point2d{4.0, 3.0}, point2d{2.0, 6.0}}},
        {.name = "NegativeCoords", .tri = Triangle{point2d{-2.0, -1.0}, point2d{1.0, -3.0}, point2d{-1.0, 2.0}}},
    };
}

}  // namespace quadints::testing

#endif  // QUADINTS_TEST_TRIANGLE_CASES_HPP
