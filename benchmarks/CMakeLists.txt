find_package(benchmark REQUIRED)
find_package(sleef CONFIG REQUIRED)

add_executable(triangle_integration_bench triangle_integration.cpp)

target_link_libraries(triangle_integration_bench PRIVATE quadints benchmark::benchmark sleef::sleef)
target_compile_options(triangle_integration_bench PRIVATE -mavx512f)

add_executable(adaptive_integration_1triangle adaptive_integration_1triangle.cpp)

target_link_libraries(adaptive_integration_1triangle PRIVATE quadints benchmark::benchmark)

add_executable(adaptive_integration_2triangles_bench adaptive_integration_2triangles.cpp)

target_link_libraries(
                            adaptive_integration_2triangles_bench PRIVATE quadints benchmark::benchmark)

add_executable(dynamic_vs_static_quadrature dynamic_vs_static_quadrature.cpp)

target_link_libraries(
                                    dynamic_vs_static_quadrature PRIVATE quadints benchmark::benchmark)

add_executable(dynamic_vs_static_quadrature_xy dynamic_vs_static_quadrature_xy.cpp)
target_link_libraries(dynamic_vs_static_quadrature_xy PRIVATE quadints
                                                                  benchmark::benchmark)
