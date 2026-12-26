cmake_minimum_required(VERSION 3.16)

project(
    Numerus
    VERSION 1.0
    LANGUAGES CXX)

option(NUMERUS_ENABLE_COVERAGE "Enable code coverage instrumentation (gcov/gcovr)" OFF)

# Find and link zlib (for gzip support)
find_package(ZLIB REQUIRED)

# Find and link OpenMP
find_package(OpenMP REQUIRED)

# Default to Release (-O3) if not specified
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type" FORCE)
endif()

enable_testing()

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
set(CMAKE_MODULE_PATH ${CMAKE_SOURCE_DIR}/cmake/)

if(NUMERUS_ENABLE_COVERAGE)
    include(${CMAKE_MODULE_PATH}/CodeCoverage.cmake)
    if(CMAKE_COMPILER_IS_GNUCXX OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} --coverage")
        set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} --coverage")
        set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} --coverage")
    endif()
    find_program(GCOVR gcovr)
    if(NOT GCOVR)
        message(FATAL_ERROR "gcovr not found! Please install it.")
    endif()
endif()

add_subdirectory(src)
add_subdirectory(include)
add_subdirectory(tests)
add_subdirectory(docs)

add_test(NAME BigIntUnitTest COMMAND BigIntUnitTest)
set_target_properties(BigIntUnitTest PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/testbin")

    

