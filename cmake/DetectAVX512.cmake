include_guard(GLOBAL)

include(CheckCXXCompilerFlag)
include(CheckCXXSourceRuns)
include(CMakePushCheckState)

function(quadints_enable_avx512 target_name)
    if(MSVC)
        set(avx512_flag "/arch:AVX512")
    else()
        set(avx512_flag "-mavx512f")
    endif()

    check_cxx_compiler_flag("${avx512_flag}" COMPILER_SUPPORTS_AVX512)
    if(NOT COMPILER_SUPPORTS_AVX512)
        message(WARNING "Compiler does not support AVX-512 (${avx512_flag}).")
        return()
    endif()

    if(CMAKE_CROSSCOMPILING)
        set(HOST_SUPPORTS_AVX512 TRUE)
    else()
        cmake_push_check_state(RESET)
        set(CMAKE_REQUIRED_FLAGS "${avx512_flag}")
        check_cxx_source_runs("
            #include <immintrin.h>
            int main() {
                #if defined(__GNUC__) || defined(__clang__)
                    if (!__builtin_cpu_supports(\"avx512f\")) return 1;
                #endif
                __m512 v = _mm512_setzero_ps();
                (void)v;
                return 0;
            }
        " HOST_SUPPORTS_AVX512)
        cmake_pop_check_state()
    endif()

    if(HOST_SUPPORTS_AVX512)
        message(STATUS "AVX-512 available: enabling for ${target_name}")
        target_compile_options(${target_name} INTERFACE ${avx512_flag})
        target_compile_definitions(${target_name} INTERFACE HAS_AVX512)
    else()
        message(WARNING "AVX-512 is not supported by the host CPU.")
    endif()
endfunction()
