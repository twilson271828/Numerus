find_package(GTest REQUIRED)

add_executable(BigIntUnitTest BigIntUnitTest.cpp)

target_link_libraries(BigIntUnitTest
 PRIVATE
  GTest::GTest
  BigInt)

add_test(NAME BigIntUnitTest COMMAND BigIntUnitTest)

if(NUMERUS_ENABLE_COVERAGE)
    target_compile_options(BigIntUnitTest PRIVATE --coverage)
    target_link_libraries(BigIntUnitTest PRIVATE --coverage)
endif()

set_target_properties(BigIntUnitTest PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/testbin")

add_executable(BigIntBenchmark BigIntBenchmark.cpp)

target_link_libraries(BigIntBenchmark
 PRIVATE
  BigInt)

target_compile_options(BigIntBenchmark PRIVATE -Wall -Wextra)

set_target_properties(BigIntBenchmark PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/testbin")

add_custom_target(benchmark
    COMMAND $<TARGET_FILE:BigIntBenchmark>
    DEPENDS BigIntBenchmark
    COMMENT "Running BigInt speed benchmarks"
)

find_path(GMPXX_INCLUDE_DIR gmpxx.h)
find_library(GMP_LIBRARY gmp)
find_library(GMPXX_LIBRARY gmpxx)

if(GMPXX_INCLUDE_DIR AND GMP_LIBRARY AND GMPXX_LIBRARY)
    add_executable(BigIntGmpBenchmark BigIntGmpBenchmark.cpp)

    target_include_directories(BigIntGmpBenchmark PRIVATE ${GMPXX_INCLUDE_DIR})
    target_link_libraries(BigIntGmpBenchmark
     PRIVATE
      BigInt
      ${GMPXX_LIBRARY}
      ${GMP_LIBRARY})

    target_compile_options(BigIntGmpBenchmark PRIVATE -Wall -Wextra)

    set_target_properties(BigIntGmpBenchmark PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/testbin")

    add_custom_target(benchmark-gmp
        COMMAND $<TARGET_FILE:BigIntGmpBenchmark>
        DEPENDS BigIntGmpBenchmark
        COMMENT "Running Numerus vs GMP speed benchmarks"
    )
endif()

add_custom_command(TARGET BigIntUnitTest POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory
        ${CMAKE_CURRENT_SOURCE_DIR}/testdata
        ${CMAKE_BINARY_DIR}/testbin/testdata
    COMMENT "Copying testdata to output directory"
)

if(NUMERUS_ENABLE_COVERAGE)
    add_custom_target(coverage
        COMMAND ${CMAKE_COMMAND} -E env GCOV_PREFIX=${CMAKE_BINARY_DIR} GCOV_PREFIX_STRIP=3 gcovr -r ${CMAKE_SOURCE_DIR} --html --html-details -o coverage.html
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
        DEPENDS BigIntUnitTest
    )
endif()

  

