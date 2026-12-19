function(quadints_add_example)
  cmake_parse_arguments(ARG "" "NAME" "SOURCES" ${ARGN})

  if(NOT ARG_NAME)
    message(FATAL_ERROR "quadints_add_example: NAME is required")
  endif()
  if(NOT ARG_SOURCES)
    message(FATAL_ERROR "quadints_add_example(${ARG_NAME}): SOURCES is required")
  endif()

  add_executable(${ARG_NAME} ${ARG_SOURCES})
  target_link_libraries(${ARG_NAME} PRIVATE Quadints::quadints)

  if(MSVC)
    target_compile_options(${ARG_NAME} PRIVATE /W4)
  else()
    target_compile_options(${ARG_NAME} PRIVATE -Wall -Wextra -Wpedantic)
  endif()
endfunction()

add_subdirectory(soa)
