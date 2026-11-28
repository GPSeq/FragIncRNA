include(GoogleTest)

set(LNCRNA_MERS_GTEST_VERSION "1.15.2")
message(STATUS "Fetching GoogleTest ${LNCRNA_MERS_GTEST_VERSION}")

FetchContent_Declare(
    googletest
    URL      "https://github.com/google/googletest/releases/download/v${LNCRNA_MERS_GTEST_VERSION}/googletest-${LNCRNA_MERS_GTEST_VERSION}.tar.gz"
    URL_HASH SHA256=7b42b4d6ed48810c5362c265a17faebe90dc2373c885e5216439d37927f02926
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(googletest)

add_executable(lncrna_mers_unit_tests
    test_bloom_sizing.cpp
    test_config.cpp
    test_fragmenter.cpp
    test_kmer_windows.cpp
    test_logger.cpp
    test_query_processor.cpp
    test_reference_index.cpp
    test_sha256.cpp
)

# TrustedArchive relies on Linux-specific stat fields and /proc/self/fd.
if (CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_sources(lncrna_mers_unit_tests PRIVATE test_trusted_archive.cpp)
endif()

target_link_libraries(lncrna_mers_unit_tests
    PRIVATE
        lncrna_mers_lib
        GTest::gtest_main
)

if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    target_compile_options(lncrna_mers_unit_tests PRIVATE -Wall -Wextra -Wpedantic)
endif()

gtest_discover_tests(lncrna_mers_unit_tests
    TEST_PREFIX "unit."
    PROPERTIES LABELS "unit"
    DISCOVERY_MODE PRE_TEST
)
