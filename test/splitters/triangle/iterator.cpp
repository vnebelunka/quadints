#include <gtest/gtest.h>

#include <iostream>

#include "quadints/adaptive/splitter_triangle.hpp"
#include "test_utility.hpp"

using namespace quadints;
using namespace quadints::testing;

TEST(split_triangle, depth0) {
    constexpr point2d a{0.0, 0.0};
    constexpr point2d b{1.0, 0.0};
    constexpr point2d c{0.0, 1.0};
    constexpr Triangle tri{a, b, c};
    constexpr auto r = TriangleRangeStatic<double, 0>();
    auto qp = r.to_vector();
    ASSERT_EQ(qp.size(), 1);
    for (auto tqp : qp) {
        std::cerr << "tqp:\n";
        std::cerr << tqp[0].x() << " " << tqp[0].y() << '\n';
        std::cerr << tqp[1].x() << " " << tqp[1].y() << '\n';
        std::cerr << tqp[2].x() << " " << tqp[2].y() << '\n';
        const auto domain_points = to_domain(tri, tqp);
        std::cerr << "domain:\n";
        std::cerr << domain_points[0].coords[0] << " " << domain_points[0].coords[1] << '\n';
        std::cerr << domain_points[1].coords[0] << " " << domain_points[1].coords[1] << '\n';
        std::cerr << domain_points[2].coords[0] << " " << domain_points[2].coords[1] << '\n';
        ASSERT_TRUE(domain_points[0] == c);
        ASSERT_TRUE(domain_points[1] == a);
        ASSERT_TRUE(domain_points[2] == b);
    }
}
