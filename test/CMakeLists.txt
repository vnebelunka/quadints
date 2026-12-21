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

set(QUADINTS_TEST_UTILS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/utils")

function(quadints_add_test)
  cmake_parse_arguments(ARG "" "NAME;LABELS;TIMEOUT" "SOURCES;LIBS" ${ARGN})
  if(NOT ARG_NAME)
    message(FATAL_ERROR "quadints_add_test: NAME is required")
  endif()
  if(NOT ARG_SOURCES)
    message(FATAL_ERROR "quadints_add_test(${ARG_NAME}): SOURCES is required")
  endif()
  add_executable(${ARG_NAME} ${ARG_SOURCES})
  target_link_libraries(${ARG_NAME}
    PRIVATE
      Quadints::quadints
      GTest::gtest_main
      ${ARG_LIBS}
  )
  target_include_directories(${ARG_NAME}
    PRIVATE
      ${QUADINTS_TEST_UTILS_DIR}
  )
  if(MSVC)
    target_compile_options(${ARG_NAME} PRIVATE /W4)
  else()
    target_compile_options(${ARG_NAME} PRIVATE -Wall -Wextra -Wpedantic)
  endif()
  if(NOT ARG_LABELS)
    set(ARG_LABELS "unit")
  endif()
  if(NOT ARG_TIMEOUT)
    set(ARG_TIMEOUT 60)
  endif()

  gtest_discover_tests(${ARG_NAME}
    PROPERTIES LABELS "${ARG_LABELS}" TIMEOUT ${ARG_TIMEOUT}
  )
endfunction()

function(quadints_add_test_list TEST_PREFIX TEST_LABEL)
  foreach(TEST_SRC ${ARGN})
    string(REGEX REPLACE "\\.[^.]*$" "" TEST_NAME "${TEST_SRC}")
    string(REPLACE "/" "_" TEST_NAME "${TEST_NAME}")
    set(TEST_NAME "${TEST_PREFIX}_${TEST_NAME}")
    quadints_add_test(
      NAME ${TEST_NAME}
      SOURCES ${TEST_SRC}
      LABELS ${TEST_LABEL}
    )
  endforeach()
endfunction()

add_subdirectory(base_quadrature)
add_subdirectory(collected_quadrature)
add_subdirectory(adaptive)
add_subdirectory(splitters)
add_subdirectory(other)
add_subdirectory(common)
add_subdirectory(barycentric)
