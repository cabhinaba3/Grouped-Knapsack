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

find_library(MATH_LIBRARY m)

# The modules ported to C so far; the harness and both programs follow.
add_library(gka_core STATIC
    src/dantzig.c
    src/data_generate.c
    src/grouped.c
    src/rng.c
)
target_include_directories(gka_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)
if(MATH_LIBRARY)
    target_link_libraries(gka_core PUBLIC ${MATH_LIBRARY})
endif()
