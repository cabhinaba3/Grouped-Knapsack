cmake_minimum_required(VERSION 3.12)
project(GroupedKnapsack C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-Wall -Wextra -pedantic)
endif()

# Fused multiply-adds within an expression change the last bits of results.
# Keep Clang's default explicit so instances and solutions stay reproducible.
if(CMAKE_C_COMPILER_ID MATCHES "Clang")
    add_compile_options(-ffp-contract=on)
endif()

set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)
find_library(MATH_LIBRARY m)

# Everything both binaries share: instance generation, the two algorithms,
# the experiment harness, the CLI parser and the parallel-for.
add_library(gka_core STATIC
    src/cli.c
    src/dantzig.c
    src/data_generate.c
    src/distribution_flags.c
    src/grouped.c
    src/harness.c
    src/parallel.c
    src/rng.c
)
target_include_directories(gka_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)
# Strict C11 hides POSIX (threads, clocks, popen) unless asked for.
target_compile_definitions(gka_core PUBLIC _POSIX_C_SOURCE=200809L _DARWIN_C_SOURCE)
target_link_libraries(gka_core PUBLIC Threads::Threads)
if(MATH_LIBRARY)
    target_link_libraries(gka_core PUBLIC ${MATH_LIBRARY})
endif()

add_executable(gka_dantzig src/main.c)
target_link_libraries(gka_dantzig PRIVATE gka_core)

add_executable(gka_experiments src/experiments.c src/plot.c)
target_link_libraries(gka_experiments PRIVATE gka_core)
