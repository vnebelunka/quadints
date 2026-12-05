include(FetchContent)
FetchContent_Declare(
  googletest
  URL https://github.com/google/googletest/archive/refs/tags/v1.14.0.tar.gz
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE # CMP0135 Warning
  FIND_PACKAGE_ARGS NAMES GTest
)
# Windows stuff
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

include(GoogleTest)

function(quadints_add_test)
  cmake_parse_arguments(ARG "" "NAME" "SOURCES;LIBS" ${ARGN})
  add_executable(${ARG_NAME} ${ARG_SOURCES})
  target_link_libraries(${ARG_NAME}
    PRIVATE
      Quadints::quadints
      GTest::gtest_main
      ${ARG_LIBS}
  )
  if(MSVC)
    target_compile_options(${ARG_NAME} PRIVATE /W4)
  else()
    target_compile_options(${ARG_NAME} PRIVATE -Wall -Wextra -Wpedantic)
  endif()
  gtest_discover_tests(${ARG_NAME})
endfunction()

set(INTEGRATION_TEST_SOURCES
  segment_1d.cpp
  triangle_2d.cpp
  product.cpp
  split_triangle.cpp
  triangle_adaptive.cpp
  triangle_adaptive_callback.cpp
  dynamic_integration.cpp
  collect_with_buffer.cpp
  collect_alligned.cpp
)

foreach(TEST_SRC ${INTEGRATION_TEST_SOURCES})
  get_filename_component(TEST_NAME ${TEST_SRC} NAME_WE)
  quadints_add_test(
    NAME ${TEST_NAME}
    SOURCES ${TEST_SRC}
  )
endforeach()

find_package(sleef CONFIG QUIET)
if(sleef_FOUND)
  message(STATUS "SLEEF found: enabling sleef_tests")
  quadints_add_test(
    NAME cos10_batch
    SOURCES cos10_batch.cpp
    LIBS sleef::sleef
  )
else()
  message(STATUS "SLEEF not found: skipping sleef_tests")
endif()
