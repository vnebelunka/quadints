cmake_minimum_required(VERSION 3.28)
project(Quadints LANGUAGES CXX)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

#
# interface
#

add_library(quadints INTERFACE)
add_library(Quadints::quadints ALIAS quadints)

option(QUADINTS_ENABLE_LTO "Enable LTO in Release builds" ON)
option(QUADINTS_BUILD_TESTS "Build unit tests" ${PROJECT_IS_TOP_LEVEL})
option(QUADINTS_BUILD_BENCHMARKS "Build benchmarks" OFF)
option(QUADINTS_ENABLE_AVX512 "Enable AVX-512 if supported" ON)

#
# build
#

# build lib
target_include_directories(quadints INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:include>
)
target_compile_features(quadints INTERFACE cxx_std_20)

# lto
if(QUADINTS_ENABLE_LTO)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT lto_supported OUTPUT lto_error)
  if (lto_supprted)
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE)
  endif()
  else()
    message(WARNING "Quadints LTO enabled, but not supported. Reason: ${lto_error}.")
endif()

# avx512
if(QUADINTS_ENABLE_AVX512)
  include(DetectAVX512)
  quadints_enable_avx512(quadints)
endif()

# tests
if(QUADINTS_BUILD_TESTS)
  enable_testing()
  add_subdirectory(test)
endif()

# benches
if(QUADINTS_BUILD_BENCHMARKS)
  add_subdirectory(benchmarks)
endif()
