#ifndef QUADINTS_TEST_CASE_NAMES_HPP
#define QUADINTS_TEST_CASE_NAMES_HPP

#include <gtest/gtest.h>

#include <string>
#include <tuple>

#include "integrand_cases.hpp"
#include "triangle_cases.hpp"

namespace quadints::testing {

using TriangleIntegrandParam = std::tuple<TriangleCase, IntegrandCase>;

inline auto CaseName(const ::testing::TestParamInfo<TriangleIntegrandParam>& info) -> std::string {
    const auto& [tri_case, integrand] = info.param;
    return tri_case.name + "_" + integrand.name;
}

inline auto TriangleName(const ::testing::TestParamInfo<TriangleCase>& info) -> std::string { return info.param.name; }

}  // namespace quadints::testing

#endif  // QUADINTS_TEST_CASE_NAMES_HPP
