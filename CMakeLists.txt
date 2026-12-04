cmake_minimum_required(VERSION 3.20)

project(lncrna_mers LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

include(FetchContent)
enable_testing()

set(seqan3_git_tag "3.4.1")
message(STATUS "Fetching SeqAn3 ${seqan3_git_tag}")

FetchContent_Declare(
    seqan3_fetch_content
    GIT_REPOSITORY "https://github.com/seqan/seqan3.git"
    GIT_TAG        "${seqan3_git_tag}"
)

FetchContent_MakeAvailable(seqan3_fetch_content)

option(LNCRNA_MERS_ENABLE_HIBF "Build optional HIBF support." ON)
set(HIBF_LOCAL_SOURCE_DIR "" CACHE PATH "Optional local checkout of https://github.com/lutfia95/hibf.git")

set(LNCRNA_MERS_HAS_HIBF OFF)
if (LNCRNA_MERS_ENABLE_HIBF)
    if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 12)
        message(WARNING "HIBF support disabled: GCC ${CMAKE_CXX_COMPILER_VERSION} is too old. HIBF requires GCC >= 12.")
    else()
        if (HIBF_LOCAL_SOURCE_DIR)
            message(STATUS "Using local HIBF checkout: ${HIBF_LOCAL_SOURCE_DIR}")
            FetchContent_Declare(
                hibf_fetch_content
                SOURCE_DIR "${HIBF_LOCAL_SOURCE_DIR}"
            )
        else()
            message(STATUS "Fetching HIBF from lutfia95/hibf")
            FetchContent_Declare(
                hibf_fetch_content
                GIT_REPOSITORY "https://github.com/lutfia95/hibf.git"
                GIT_TAG        "main"
            )
        endif()

        FetchContent_MakeAvailable(hibf_fetch_content)
        set(LNCRNA_MERS_HAS_HIBF ON)
    endif()
endif()

add_library(lncrna_mers_lib
    src/config.cpp
    src/logger.cpp
    src/fragmenter.cpp
    src/reference_index.cpp
    src/query_processor.cpp
)

target_include_directories(lncrna_mers_lib PUBLIC src)

target_link_libraries(lncrna_mers_lib
    PUBLIC
        seqan3::seqan3
)

if (LNCRNA_MERS_HAS_HIBF)
    target_link_libraries(lncrna_mers_lib PUBLIC seqan::hibf)
    target_compile_definitions(lncrna_mers_lib PUBLIC LNCRNA_MERS_HAS_HIBF=1)
endif()

add_executable(lncrna_mers
    src/main.cpp
)

find_package(ZLIB REQUIRED)
add_executable(lncrna_mers_v2 src/kmer_v2.cpp)
target_link_libraries(lncrna_mers_v2 PRIVATE seqan3::seqan3 ZLIB::ZLIB)
option(LNCRNA_MERS_ENABLE_OPENMP "Enable v2 query/interval OpenMP parallelism" ON)
if (LNCRNA_MERS_ENABLE_OPENMP)
    find_package(OpenMP COMPONENTS CXX)
    if (OpenMP_CXX_FOUND)
        target_link_libraries(lncrna_mers_v2 PRIVATE OpenMP::OpenMP_CXX)
    else()
        message(WARNING "OpenMP unavailable: v2 will report and use serial fallback")
    endif()
endif()
execute_process(COMMAND git rev-parse HEAD WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
                OUTPUT_VARIABLE FRAGLNCRNA_GIT_SHA OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
target_compile_definitions(lncrna_mers_v2 PRIVATE FRAGLNCRNA_GIT_SHA="${FRAGLNCRNA_GIT_SHA}")
if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    target_compile_options(lncrna_mers_v2 PRIVATE -Wall -Wextra -Wpedantic)
endif()

target_link_libraries(lncrna_mers
    PRIVATE
        lncrna_mers_lib
)

if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR
    CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    target_compile_options(lncrna_mers_lib PRIVATE -Wall -Wextra -Wpedantic)
endif()

# API documentation: cmake --build build --target docs  ->  build/docs/html/index.html
option(LNCRNA_MERS_BUILD_DOCS "Add the 'docs' target (requires Doxygen)" ON)
if (LNCRNA_MERS_BUILD_DOCS)
    find_package(Doxygen OPTIONAL_COMPONENTS dot)
    if (DOXYGEN_FOUND)
        set(DOXYGEN_OUTPUT_DIR "${CMAKE_BINARY_DIR}/docs")
        if (DOXYGEN_DOT_FOUND)
            set(DOXYGEN_HAVE_DOT YES)
        else()
            set(DOXYGEN_HAVE_DOT NO)
        endif()
        configure_file("${CMAKE_SOURCE_DIR}/docs/Doxyfile.in" "${CMAKE_BINARY_DIR}/Doxyfile" @ONLY)
        add_custom_target(docs
            COMMAND Doxygen::doxygen "${CMAKE_BINARY_DIR}/Doxyfile"
            WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
            COMMENT "Generating API documentation in ${DOXYGEN_OUTPUT_DIR}/html"
            VERBATIM)
    else()
        message(STATUS "Doxygen not found: 'docs' target disabled")
    endif()
endif()

if (CMAKE_BUILD_TYPE STREQUAL "Release")
    target_compile_options(lncrna_mers_lib PRIVATE -O3)
endif()

option(LNCRNA_MERS_ENABLE_COVERAGE "Instrument the library and unit tests for gcov coverage." OFF)
if (LNCRNA_MERS_ENABLE_COVERAGE)
    if (NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        message(FATAL_ERROR "LNCRNA_MERS_ENABLE_COVERAGE requires GCC (gcov).")
    endif()
    target_compile_options(lncrna_mers_lib PUBLIC --coverage -O0 -fno-inline)
    target_link_options(lncrna_mers_lib PUBLIC --coverage)
endif()

if (BUILD_TESTING)
    find_package(Python3 COMPONENTS Interpreter REQUIRED)
    add_subdirectory(tests/unit)

    if (LNCRNA_MERS_ENABLE_COVERAGE)
        find_program(GCOVR_EXECUTABLE gcovr)
        # gcov must match the compiler version, e.g. g++-16 -> gcov-16.
        get_filename_component(LNCRNA_MERS_CXX_NAME "${CMAKE_CXX_COMPILER}" NAME)
        if (LNCRNA_MERS_CXX_NAME MATCHES "^g\\+\\+(-[0-9]+)$")
            set(LNCRNA_MERS_GCOV_NAME "gcov${CMAKE_MATCH_1}")
        else()
            set(LNCRNA_MERS_GCOV_NAME "gcov")
        endif()
        find_program(LNCRNA_MERS_GCOV NAMES ${LNCRNA_MERS_GCOV_NAME} gcov
                     DOC "gcov executable matching the C++ compiler")
        set(LNCRNA_MERS_COVERAGE_MIN "95" CACHE STRING "Minimum line coverage (percent) enforced by the coverage target")
        if (GCOVR_EXECUTABLE)
            add_custom_target(coverage
                COMMAND ${CMAKE_CTEST_COMMAND} -L unit --output-on-failure
                COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_BINARY_DIR}/coverage
                COMMAND ${GCOVR_EXECUTABLE}
                        --root ${CMAKE_SOURCE_DIR}
                        --object-directory ${CMAKE_BINARY_DIR}
                        --gcov-executable ${LNCRNA_MERS_GCOV}
                        --filter "${CMAKE_SOURCE_DIR}/src/(config|logger|fragmenter|reference_index|query_processor)\\.(c|h)pp"
                        --filter "${CMAKE_SOURCE_DIR}/src/(kmer_windows|bloom_sizing|sha256|trusted_archive)\\.hpp"
                        --merge-lines
                        --exclude-unreachable-branches
                        --exclude-throw-branches
                        --print-summary
                        --txt ${CMAKE_BINARY_DIR}/coverage.txt
                        --html-details ${CMAKE_BINARY_DIR}/coverage/index.html
                        --fail-under-line ${LNCRNA_MERS_COVERAGE_MIN}
                WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
                COMMENT "Running unit tests and collecting coverage"
                VERBATIM
            )
            add_dependencies(coverage lncrna_mers_unit_tests)
        else()
            message(WARNING "gcovr not found: the 'coverage' target is unavailable.")
        endif()
    endif()

    add_test(NAME kmer_v2_integration
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_kmer_v2.py
                     $<TARGET_FILE:lncrna_mers_v2>)
    add_test(NAME kmer_v2_toml
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_kmer_v2_toml.py
                     $<TARGET_FILE:lncrna_mers_v2>)
    option(LNCRNA_MERS_REAL_DATA_TESTS "Run optional bounded real-data shard comparisons" OFF)
    set(LNCRNA_MERS_REAL_REFERENCE "${CMAKE_SOURCE_DIR}/rerun_test/genomes/T2TMMU8v20_GCF_049350105.2_T2T-MMU8v2.0_genomic.fna.gz" CACHE FILEPATH "One real FASTA reference")
    set(LNCRNA_MERS_REAL_QUERIES "${CMAKE_SOURCE_DIR}/rerun_test/gencode.v49.lncRNA_transcripts.fa" CACHE FILEPATH "GENCODE query FASTA")
    if (LNCRNA_MERS_REAL_DATA_TESTS)
        add_test(NAME sharded_ibf_real_data
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_sharded_real_data.py
                    --program $<TARGET_FILE:lncrna_mers_v2>
                    --reference ${LNCRNA_MERS_REAL_REFERENCE} --queries ${LNCRNA_MERS_REAL_QUERIES}
                    --work-dir ${CMAKE_BINARY_DIR}/real-data-shards)
        set_tests_properties(sharded_ibf_real_data PROPERTIES LABELS "real_data;optional" SKIP_RETURN_CODE 77)
    endif()
    add_test(NAME production_extensions
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_production_extensions.py
                     $<TARGET_FILE:lncrna_mers_v2>)
    add_test(NAME sharded_ibf
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_sharded_ibf.py
                     $<TARGET_FILE:lncrna_mers_v2>)
    add_test(NAME per_bin_ibf
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_per_bin_ibf.py
                     $<TARGET_FILE:lncrna_mers_v2>)
    add_test(NAME per_bin_production
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_per_bin_production.py
                     $<TARGET_FILE:lncrna_mers_v2>)
    add_test(NAME legacy_score_regression
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_legacy_score.py
                     $<TARGET_FILE:lncrna_mers>)
    add_test(NAME fasta_sampling
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_sample_fasta.py
                     ${CMAKE_SOURCE_DIR}/scripts/sample_fasta.py)
    add_test(NAME threshold_fitting
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_fit_kmer_thresholds.py)
    add_test(NAME multi_reference_merge
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_merge_kmer_v2.py
                     $<TARGET_FILE:lncrna_mers_v2>)
    add_test(NAME production_reference_merge
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_merge_production.py
                     $<TARGET_FILE:lncrna_mers_v2>)
    add_test(NAME production_benchmark_runner
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_production_runner.py)
    add_test(NAME command_resource_measurement
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_measure_command.py)
    add_test(NAME output_documentation_contract
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_output_documentation.py
                     $<TARGET_FILE:lncrna_mers_v2>)
    add_test(NAME kmer_v2_provenance_loci
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_kmer_v2_provenance_loci.py
                     $<TARGET_FILE:lncrna_mers_v2>)
    add_test(NAME shared_legacy_windows
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_shared_legacy_windows.py
                     $<TARGET_FILE:lncrna_mers>)
endif()
