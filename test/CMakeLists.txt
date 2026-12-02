include(FetchContent)
FetchContent_Declare(
        googletest
        URL https://github.com/google/googletest/archive/refs/tags/v1.14.0.tar.gz
    )
FetchContent_MakeAvailable(googletest)
include(GoogleTest)


add_executable(integration_tests
        segment_1d.cpp
        triangle_2d.cpp
        product.cpp
        split_triangle.cpp
        triangle_adaptive.cpp
        triangle_adaptive_callback.cpp
        dynamic_integration.cpp
        collect_with_buffer.cpp
    )
gtest_discover_tests(integration_tests)


target_link_libraries(integration_tests
        PRIVATE
            quadints
            GTest::gtest_main

    )

find_package(sleef CONFIG QUIET)

if(sleef_FOUND)
  message(STATUS "SLEEF found: enabling sleef_tests")
  add_executable(sleef_tests
      cos10_batch.cpp
    )
  target_link_libraries(sleef_tests
      PRIVATE
        quadints
        sleef::sleef
        GTest::gtest_main
    )
  gtest_discover_tests(sleef_tests)
endif()
