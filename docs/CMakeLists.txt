find_package(Doxygen QUIET)

if(DOXYGEN_FOUND)
    set(DOXYGEN_PROJECT_NAME "Numerus")
    set(DOXYGEN_PROJECT_BRIEF "Arbitrary-precision base-2^64 BigInt library")
    set(DOXYGEN_EXTRACT_ALL YES)
    set(DOXYGEN_BUILTIN_STL_SUPPORT YES)
    set(DOXYGEN_GENERATE_HTML YES)
    set(DOXYGEN_GENERATE_LATEX NO)
    set(DOXYGEN_USE_MATHJAX YES)
    set(DOXYGEN_WARN_IF_UNDOCUMENTED YES)
    set(DOXYGEN_WARN_IF_DOC_ERROR YES)
    set(DOXYGEN_WARN_NO_PARAMDOC YES)
    set(DOXYGEN_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/docs")

    doxygen_add_docs(docs
        "${Numerus_SOURCE_DIR}/include/BigInt.hpp"
        "${Numerus_SOURCE_DIR}/include/maths.h"
        "${Numerus_SOURCE_DIR}/README.md"
        COMMENT "Generating API documentation with Doxygen"
    )
endif()

