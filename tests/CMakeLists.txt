# Unit tests. Enable with -DBUILD_TESTS=ON, then run "ctest". See tests/README.md.

file(GLOB TEST_SRCS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")

add_executable(nibrary_tests ${TEST_SRCS})
target_link_libraries(nibrary_tests PRIVATE ${libNibrary})

# Tests must be compiled with the same architecture flags as the library, since the memory alignment of Eigen types depends on them
get_target_property(NIBRARY_COMPILE_OPTIONS OBJS COMPILE_OPTIONS)
if(NIBRARY_COMPILE_OPTIONS)
    target_compile_options(nibrary_tests PRIVATE ${NIBRARY_COMPILE_OPTIONS})
endif()

if(WIN32)
    set_target_properties(nibrary_tests PROPERTIES MSVC_RUNTIME_LIBRARY "${NIBRARY_MSVC_RUNTIME_LIBRARY}")
endif()

# CUDA needs memory that AddressSanitizer reserves, and its driver leaks a little when it starts
set(TEST_TIMEOUT 120)
if(ENABLE_CUDA)
    set(TEST_TIMEOUT 480) # CPU and GPU versions are compared for all pathway rules
    set(ASAN_CUDA ":protect_shadow_gap=0")
    set(LSAN_CUDA ":suppressions=${CMAKE_CURRENT_SOURCE_DIR}/cuda_leaks.supp")
endif()

# Each test suite runs in its own process, so a crash or a memory leak is reported for the suite that causes it
foreach(TEST_SRC ${TEST_SRCS})

    file(STRINGS ${TEST_SRC} SUITE_LINE REGEX "^TEST_SUITE_BEGIN")
    if(NOT SUITE_LINE)
        continue()
    endif()
    string(REGEX REPLACE "^TEST_SUITE_BEGIN\\(\"(.*)\"\\).*" "\\1" SUITE "${SUITE_LINE}")

    add_test(NAME ${SUITE} COMMAND nibrary_tests --test-suite=${SUITE})
    set_tests_properties(${SUITE} PROPERTIES TIMEOUT ${TEST_TIMEOUT})

    # ASAN_OPTIONS and LSAN_OPTIONS are used only by the Debug builds, which have AddressSanitizer.
    # MALLOC_PERTURB_ fills new memory with a value other than zero, so results change when something is not initialized.
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        set_tests_properties(${SUITE} PROPERTIES ENVIRONMENT "ASAN_OPTIONS=detect_leaks=1${ASAN_CUDA};LSAN_OPTIONS=print_suppressions=0${LSAN_CUDA};MALLOC_PERTURB_=85")
    endif()

endforeach()
