cmake_minimum_required(VERSION 3.28)
project(Quadints
  VERSION 0.1.0
  DESCRIPTION "Header-only numerical integration library"
  LANGUAGES CXX
)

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
option(QUADINTS_INSTALL "Generate install target" ${PROJECT_IS_TOP_LEVEL})

# Adjust defaults when invoked via Meson
if(CMAKE_TOOLCHAIN_FILE MATCHES "CMakeMesonToolchainFile")
  set(QUADINTS_BUILD_TESTS OFF CACHE BOOL "Build unit tests" FORCE)
  set(QUADINTS_INSTALL OFF CACHE BOOL "Generate install target" FORCE)
endif()

#
# build
#

# build lib
target_include_directories(quadints INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/generated>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_compile_features(quadints INTERFACE cxx_std_20)

# versioning

target_compile_definitions(quadints INTERFACE
  QUADINTS_VERSION_MAJOR=${PROJECT_VERSION_MAJOR}
  QUADINTS_VERSION_MINOR=${PROJECT_VERSION_MINOR}
  QUADINTS_VERSION_PATCH=${PROJECT_VERSION_PATCH}
)

configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/version.hpp.in"
  "${CMAKE_CURRENT_BINARY_DIR}/generated/quadints/version.hpp"
  @ONLY
)

target_include_directories(quadints INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/generated>
  $<INSTALL_INTERFACE:include>
)

# install

if(QUADINTS_INSTALL)
  include(GNUInstallDirs)
  include(CMakePackageConfigHelpers)
  set(QUADINTS_INSTALL_CMAKEDIR "${CMAKE_INSTALL_DATADIR}/cmake/Quadints")
  # export quadints
  install(
    TARGETS quadints
    EXPORT QuadintsTargets
  )
  install(
    EXPORT QuadintsTargets
    FILE QuadintsTargets.cmake
    NAMESPACE Quadints::
    DESTINATION "${QUADINTS_INSTALL_CMAKEDIR}"
  )
  #install headers
  install(
      DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/quadints"
      DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
      FILES_MATCHING PATTERN "*.hpp"
    )

  install(
    DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated/"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
   )

  write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/QuadintsConfigVersion.cmake"
    VERSION 0.1.0${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
    ARCH_INDEPENDENT
  )

  configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/QuadintsConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/QuadintsConfig.cmake"
    INSTALL_DESTINATION "${QUADINTS_INSTALL_CMAKEDIR}"
  )

  install(
    FILES
      "${CMAKE_CURRENT_BINARY_DIR}/QuadintsConfig.cmake"
      "${CMAKE_CURRENT_BINARY_DIR}/QuadintsConfigVersion.cmake"
    DESTINATION "${QUADINTS_INSTALL_CMAKEDIR}"
  )
endif()

# lto
if(QUADINTS_ENABLE_LTO)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT lto_supported OUTPUT lto_error)
  if (lto_supported)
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
