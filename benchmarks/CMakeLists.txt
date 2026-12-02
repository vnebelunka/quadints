find_package(benchmark REQUIRED)
find_package(sleef CONFIG QUIET)

if(CMAKE_BUILD_TYPE STREQUAL "Debug")
  message(WARNING "Building benchmarks in Debug mode — results will not reflect release performance.")
endif()

function(quadints_add_benchmark)
  cmake_parse_arguments(ARG "" "NAME" "SOURCES;LIBS" ${ARGN})

  add_executable(${ARG_NAME} ${ARG_SOURCES})

  target_link_libraries(${ARG_NAME}
    PRIVATE
      Quadints::quadints
      benchmark::benchmark
      ${ARG_LIBS}
  )

  if(MSVC)
    target_compile_options(${ARG_NAME} PRIVATE /W4)
  else()
    target_compile_options(${ARG_NAME} PRIVATE -Wall -Wextra -Wpedantic)
  endif()
endfunction()

quadints_add_benchmark(
  NAME adaptive_integration_1triangle
  SOURCES adaptive_integration_1triangle.cpp
)

quadints_add_benchmark(
  NAME adaptive_integration_2triangles_bench
  SOURCES adaptive_integration_2triangles.cpp
)

quadints_add_benchmark(
  NAME dynamic_vs_static_quadrature
  SOURCES dynamic_vs_static_quadrature.cpp
)

quadints_add_benchmark(
  NAME dynamic_vs_static_quadrature_xy
  SOURCES dynamic_vs_static_quadrature_xy.cpp
)

if(sleef_FOUND)
  message(STATUS "SLEEF found: enabling triangle_integration_bench")
  quadints_add_benchmark(
    NAME triangle_integration_bench
    SOURCES triangle_integration.cpp
    LIBS sleef::sleef
  )
else()
  message(STATUS "SLEEF not found: skipping triangle_integration_bench")
endif()
