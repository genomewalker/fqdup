cmake_minimum_required(VERSION 3.10)
project(fqdup)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include_directories(include)

# Required dependencies
find_package(ZLIB REQUIRED)
find_package(Threads REQUIRED)

# zstd — required for .fqcl v2 per-block compression
find_path(ZSTD_INCLUDE_DIR zstd.h)
find_library(ZSTD_LIB NAMES zstd)
if(NOT ZSTD_INCLUDE_DIR OR NOT ZSTD_LIB)
    message(FATAL_ERROR "zstd not found. Install libzstd-dev or conda package 'zstd'")
endif()
message(STATUS "Found zstd: include=${ZSTD_INCLUDE_DIR} lib=${ZSTD_LIB}")

# xxHash (XXH3) - required
find_path(XXHASH_INCLUDE_DIR xxhash.h)
find_library(XXHASH_LIB NAMES xxhash)
if(NOT XXHASH_INCLUDE_DIR OR NOT XXHASH_LIB)
    message(FATAL_ERROR "xxhash not found. Install libxxhash-dev, xxhash-devel, or conda package 'xxhash'")
endif()
message(STATUS "Found xxhash: include=${XXHASH_INCLUDE_DIR} lib=${XXHASH_LIB}")

# ISA-L (optional - hardware-accelerated decompression)
find_path(ISAL_INCLUDE_DIR isa-l.h PATH_SUFFIXES include)
find_library(ISAL_LIB NAMES isal)
if(ISAL_INCLUDE_DIR AND ISAL_LIB)
    message(STATUS "Found ISA-L: ${ISAL_LIB} (hardware-accelerated decompression enabled)")
    add_definitions(-DHAVE_ISAL)
else()
    message(STATUS "ISA-L not found - using zlib (slower decompression)")
endif()

# htslib (optional - bgzf multi-threaded compressed output)
find_library(HTS_LIB NAMES hts)
find_path(HTS_INCLUDE_DIR htslib/bgzf.h)
if(HTS_LIB AND HTS_INCLUDE_DIR)
    message(STATUS "Found htslib: ${HTS_LIB} (bgzf multi-threaded output enabled)")
else()
    message(STATUS "htslib not found - using single-threaded zlib output")
endif()

# jemalloc (optional - better memory release to OS)
find_library(JEMALLOC_LIB NAMES jemalloc)
if(JEMALLOC_LIB)
    message(STATUS "Found jemalloc: ${JEMALLOC_LIB}")
else()
    message(STATUS "jemalloc not found - using system allocator")
endif()

# ska::flat_hash_map (header-only, fetched automatically)
include(FetchContent)
FetchContent_Declare(
    flat_hash_map
    GIT_REPOSITORY https://github.com/skarupke/flat_hash_map.git
    GIT_TAG 2c4687431f978f02a3780e24b8b701d22aa32d9c
)
FetchContent_MakeAvailable(flat_hash_map)

# rapidgzip removed 2026-07-16: its parallel-decode path raced on large gz over NFS (silent
# read loss, invisible to gzip -t) AND measured 9.7x slower than ISA-L on the KapK profile.
# fqdup decodes gz with ISA-L (igzip) via FastqReaderIgzip; this drops the librapidarchive
# FetchContent dependency and the ODR constraint it imposed on fastq_io_backend.cpp entirely.

# libtaph — reference-free aDNA damage estimation library (deamination,
# 8-oxoG, PCR, length/GC mixture model). Provides taph::FrameSelector::{update,
# finalize}_sample_profile and taph::SampleDamageProfile with d_max_combined,
# all channels, GC bins. Library target: `taph`.
# To pin against a local checkout during development, set FETCHCONTENT_SOURCE_DIR_LIBTAPH.
set(FQDUP_MARCH "x86-64-v3" CACHE STRING "Value passed to -march= (override for CI/portability)")
# Build-provenance guard: a blank FETCHCONTENT_SOURCE_DIR_LIBTAPH silently pulls GitHub main,
# which once linked a stale libtaph and produced wrong damage numbers with no visible signal.
# Require an explicit local pin. CI that genuinely wants the remote fetch sets
# -DFQDUP_ALLOW_REMOTE_LIBTAPH=ON to opt back in.
option(FQDUP_ALLOW_REMOTE_LIBTAPH "Allow FetchContent to clone libtaph from GitHub instead of a local pin" OFF)
if(NOT FQDUP_ALLOW_REMOTE_LIBTAPH AND NOT FETCHCONTENT_SOURCE_DIR_LIBTAPH)
    message(FATAL_ERROR
        "FETCHCONTENT_SOURCE_DIR_LIBTAPH is unset/empty. Refusing to fetch libtaph from GitHub "
        "(that path once linked a stale clone silently). Pin a local checkout with "
        "-DFETCHCONTENT_SOURCE_DIR_LIBTAPH=/path/to/libtaph, or set -DFQDUP_ALLOW_REMOTE_LIBTAPH=ON "
        "to intentionally fetch the remote (CI only).")
endif()
# The libtaph revision is part of every damage number fqdup writes, including the TDM1 sidecar
# DART reads, so it is pinned to the same SHA as DART. 2026-10-16: libtaph main was force-pushed;
# 7540cc8 has the same tree (fb1d5e3c) as be1f750, which every fqdup gate of Tasks 25-34 ran on.
# 2026-10-25: re-pinned c3b3a5d -> 933877c after libtaph history was rewritten again; identical
# tree (e7a41562), numbers unchanged.
# 2026-10-26: re-pinned 933877c -> 1e83aff (v2.1.2) after libtaph history was rewritten again; the
# code differs only in comments, numbers unchanged.
# 2026-10-27: re-pinned 1e83aff -> b9e7cd2 (v2.1.3) after libtaph history was rewritten again; identical
# source tree, numbers unchanged. Same revision as DART v2.0.3.
# A local checkout must be exactly this revision and clean; a remote fetch checks out exactly it.
# The pin lives in LIBTAPH_PIN (one line, 40-hex SHA) so libtaph/scripts/check-stack.sh and
# bump-libtaph.sh can read and rewrite it for fqdup and DART alike.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/LIBTAPH_PIN" LIBTAPH_PINNED_SHA LIMIT_COUNT 1)
string(STRIP "${LIBTAPH_PINNED_SHA}" LIBTAPH_PINNED_SHA)
string(LENGTH "${LIBTAPH_PINNED_SHA}" LIBTAPH_PIN_LENGTH)
if(NOT LIBTAPH_PIN_LENGTH EQUAL 40 OR NOT LIBTAPH_PINNED_SHA MATCHES "^[0-9a-f]+$")
    message(FATAL_ERROR "LIBTAPH_PIN must hold one full 40-hex libtaph SHA, got '${LIBTAPH_PINNED_SHA}'")
endif()
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/LIBTAPH_PIN")
if(FETCHCONTENT_SOURCE_DIR_LIBTAPH)
    execute_process(COMMAND git -C "${FETCHCONTENT_SOURCE_DIR_LIBTAPH}" rev-parse HEAD
        OUTPUT_VARIABLE LIBTAPH_HEAD_SHA OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    execute_process(COMMAND git -C "${FETCHCONTENT_SOURCE_DIR_LIBTAPH}" status --porcelain
        OUTPUT_VARIABLE LIBTAPH_DIRTY OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(NOT LIBTAPH_HEAD_SHA STREQUAL LIBTAPH_PINNED_SHA)
        message(FATAL_ERROR
            "libtaph at ${FETCHCONTENT_SOURCE_DIR_LIBTAPH} is not the pinned revision.\n"
            "  pinned: ${LIBTAPH_PINNED_SHA}\n"
            "  HEAD:   ${LIBTAPH_HEAD_SHA}\n"
            "Damage numbers depend on this. Check out the pin, or change LIBTAPH_PINNED_SHA deliberately "
            "together with DART.")
    endif()
    if(LIBTAPH_DIRTY)
        message(FATAL_ERROR
            "libtaph at ${FETCHCONTENT_SOURCE_DIR_LIBTAPH} is at the pinned revision but the tree is dirty:\n"
            "${LIBTAPH_DIRTY}")
    endif()
    message(STATUS "Using local libtaph, pinned and clean: ${LIBTAPH_PINNED_SHA}")
endif()
FetchContent_Declare(
    libtaph
    GIT_REPOSITORY https://github.com/genomewalker/libtaph.git
    GIT_TAG        ${LIBTAPH_PINNED_SHA}
    GIT_SHALLOW    FALSE
)
set(TAPH_MARCH "${FQDUP_MARCH}" CACHE STRING "" FORCE)
FetchContent_MakeAvailable(libtaph)

# BBHash (header-only MPHF — O(1) pass2 lookup for extend, ~3.7 bits/key)
FetchContent_Declare(
    bbhash
    GIT_REPOSITORY https://github.com/rizkg/BBHash.git
    GIT_TAG        be4220c8f8580299b212a0c6c6c867528a0f07ac
    GIT_SHALLOW    FALSE
    UPDATE_DISCONNECTED TRUE
)
FetchContent_MakeAvailable(bbhash)

option(FQDUP_BALANCED_ENDS "Ship the pinned Linux Balanced Ends merger" ON)
# Build fqdup
add_executable(fqdup
    src/main.cpp
    src/sort.cpp
    src/extend.cpp
    src/extension_groups.cpp
    src/derep.cpp
    src/pair_links.cpp
    src/split.cpp
    src/ds_rank.cpp
    # Keep the ds-rank CLI separate from the read-damage backend.
    src/ds_rank_cli.cpp
    src/trim.cpp
    src/trim_single.cpp
    src/profile.cpp
    src/cli_help.cpp
    src/ds_event.cpp
    src/damage_profile_estimate.cpp
    src/damage_profile_lsd.cpp
    src/damage_profile_lengthstrat.cpp
    src/gen.cpp
    src/fastq_io_backend.cpp
    src/logger.cpp
    src/cluster_format.cpp
    src/view.cpp
)

if(NOT FQDUP_BALANCED_ENDS)
  target_sources(fqdup PRIVATE
    src/merge.cpp
    src/merge_r8qkeep/cli.cpp
    src/merge_r8qkeep/pipeline.cpp
    src/merge_r8qkeep/family.cpp
    src/merge_r8qkeep/native_xc.cpp
    src/merge_r8qkeep/census.cpp
    src/merge_r8qkeep/fdlibm.cpp
    src/merge_r8qkeep/shortest_double.cpp
    src/merge_r8qkeep/mixture_fit.cpp
    src/merge_r8qkeep/repair.cpp
  )
endif()

target_include_directories(fqdup PRIVATE
    ${XXHASH_INCLUDE_DIR}
    ${ZSTD_INCLUDE_DIR}
    ${flat_hash_map_SOURCE_DIR}
    ${bbhash_SOURCE_DIR}
)

target_link_libraries(fqdup PRIVATE
    ZLIB::ZLIB
    Threads::Threads
    ${XXHASH_LIB}
    ${ZSTD_LIB}
    taph
)
target_compile_definitions(fqdup PRIVATE HAVE_BBHASH)
# Gate-only build constants. Shipping defaults remain unset; no runtime override.
set(FQDUP_TEST_AUTO_EPSILON "" CACHE STRING "Task 47 test-only epsilon; empty ships unset")
option(FQDUP_TEST_CALIBRATION_BAD "Task 47 test-only bad-calibration fallback" OFF)
if(NOT "${FQDUP_TEST_AUTO_EPSILON}" STREQUAL "")
    if(NOT "${FQDUP_TEST_AUTO_EPSILON}" MATCHES "^(0|1|0\\.[0-9]+)$")
        message(FATAL_ERROR "Invalid test epsilon")
    endif()
    set_property(SOURCE src/merge_r8qkeep/cli.cpp APPEND PROPERTY COMPILE_DEFINITIONS FQDUP_TEST_AUTO_EPSILON=${FQDUP_TEST_AUTO_EPSILON})
endif()
if(FQDUP_TEST_CALIBRATION_BAD)
    set_property(SOURCE src/merge_r8qkeep/cli.cpp APPEND PROPERTY COMPILE_DEFINITIONS FQDUP_TEST_CALIBRATION_BAD=1)
endif()
# Build provenance for `fqdup --version`. The libtaph revision is always the enforced pin above.
# The fqdup commit comes from -DFQDUP_GIT_COMMIT=<sha> when given (builds from a git archive have no
# .git), else from the source tree's git HEAD at configure time, else "unknown".
# ceiling: an incremental build does not reconfigure on a new commit, so the stamped commit can lag;
# upgrade: generate it with a custom command that runs on every build.
set(FQDUP_GIT_COMMIT "" CACHE STRING "fqdup commit stamped into --version (empty: ask git)")
if(NOT FQDUP_GIT_COMMIT)
    execute_process(COMMAND git -C "${CMAKE_CURRENT_SOURCE_DIR}" rev-parse HEAD
        OUTPUT_VARIABLE FQDUP_GIT_COMMIT_DETECTED OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    set(FQDUP_GIT_COMMIT "${FQDUP_GIT_COMMIT_DETECTED}")
endif()
if(NOT FQDUP_GIT_COMMIT)
    set(FQDUP_GIT_COMMIT "unknown")
endif()
set_source_files_properties(src/main.cpp PROPERTIES COMPILE_DEFINITIONS
    "FQDUP_GIT_COMMIT=\"${FQDUP_GIT_COMMIT}\";FQDUP_LIBTAPH_SHA=\"${LIBTAPH_PINNED_SHA}\"")
target_compile_options(fqdup PRIVATE -O2 -march=${FQDUP_MARCH})

# The native snapshot's headers must not change other subcommands' include paths.
set_source_files_properties(src/merge_r8qkeep/native_xc.cpp PROPERTIES
    INCLUDE_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/src/merge_r8qkeep/native_headers")
set_source_files_properties(src/merge_r8qkeep/census.cpp PROPERTIES
    INCLUDE_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/src/merge_r8qkeep/census_headers")
set_source_files_properties(
    src/merge_r8qkeep/fdlibm.cpp src/merge_r8qkeep/mixture_fit.cpp
    src/merge_r8qkeep/census.cpp src/merge_r8qkeep/repair.cpp
    src/merge_r8qkeep/pipeline.cpp PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")

if(ISAL_INCLUDE_DIR AND ISAL_LIB)
    target_include_directories(fqdup PRIVATE ${ISAL_INCLUDE_DIR})
    target_link_libraries(fqdup PRIVATE ${ISAL_LIB})
endif()

if(HTS_LIB AND HTS_INCLUDE_DIR)
    target_include_directories(fqdup PRIVATE ${HTS_INCLUDE_DIR})
    target_link_libraries(fqdup PRIVATE ${HTS_LIB})
    target_compile_definitions(fqdup PRIVATE HAVE_BGZF)
endif()

if(JEMALLOC_LIB)
    target_link_libraries(fqdup PRIVATE ${JEMALLOC_LIB})
endif()

# Tests
enable_testing()
include(cmake/BalancedEnds.cmake)
add_executable(test_recurrence_score tests/recurrence_score.cpp)
target_include_directories(test_recurrence_score PRIVATE include)
add_test(NAME recurrence_score COMMAND test_recurrence_score)

add_executable(test_empirical_mask tests/empirical_mask.cpp)
target_link_libraries(test_empirical_mask PRIVATE taph)
add_test(NAME empirical_mask COMMAND test_empirical_mask)

foreach(check IN ITEMS trim_decisions extend_decisions derep_decisions pair_links profile_decisions report_decisions)
    add_test(NAME ${check} COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/${check}.sh" $<TARGET_FILE:fqdup>)
endforeach()

add_test(NAME derep_extensions COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/derep_extensions.sh $<TARGET_FILE:fqdup>)
foreach(check integrity prior correction families evidence oriented guarded)
  add_test(NAME derep_${check} COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/derep_${check}.sh $<TARGET_FILE:fqdup>)
endforeach()
add_test(NAME named_cli COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/named_cli.sh $<TARGET_FILE:fqdup>)
add_test(NAME sort_runs COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/sort_runs.sh $<TARGET_FILE:fqdup>)
add_executable(test_joint_integrity tests/joint/integrity.cpp)
target_include_directories(test_joint_integrity PRIVATE src)
target_link_libraries(test_joint_integrity PRIVATE taph)
add_test(NAME joint_integrity COMMAND test_joint_integrity)

add_executable(test_trim_single_properties
    tests/trim_single_properties.cpp tests/raw_se_new_counter.cpp
    src/trim_single.cpp src/fastq_io_backend.cpp)
target_include_directories(test_trim_single_properties PRIVATE ${XXHASH_INCLUDE_DIR})
target_link_libraries(test_trim_single_properties PRIVATE ZLIB::ZLIB Threads::Threads ${XXHASH_LIB})
target_compile_options(test_trim_single_properties PRIVATE -O2 -march=${FQDUP_MARCH})
if(ISAL_INCLUDE_DIR AND ISAL_LIB)
    target_include_directories(test_trim_single_properties PRIVATE ${ISAL_INCLUDE_DIR})
    target_link_libraries(test_trim_single_properties PRIVATE ${ISAL_LIB})
endif()
set(FQDUP_RAW_SE_MUTANT "0" CACHE STRING "Raw SE native property mutant (0 ships unchanged)")
if(NOT FQDUP_RAW_SE_MUTANT MATCHES "^([0-9]|1[0-9]|2[0-6])$")
    message(FATAL_ERROR "FQDUP_RAW_SE_MUTANT must be an integer in 0..26")
endif()
target_compile_definitions(test_trim_single_properties PRIVATE RAW_SE_MUTANT=${FQDUP_RAW_SE_MUTANT})
add_test(NAME trim_single_properties COMMAND test_trim_single_properties "${CMAKE_CURRENT_BINARY_DIR}/raw-se-truth.tsv")

add_executable(gen_synthetic tests/gen_synthetic.cpp)
target_compile_options(gen_synthetic PRIVATE -O2)

add_executable(gen_genome_frags tests/gen_genome_frags.cpp)
target_compile_options(gen_genome_frags PRIVATE -O2)

add_executable(test_cluster_format tests/test_cluster_format.cpp src/cluster_format.cpp)
target_include_directories(test_cluster_format PRIVATE include ${ZSTD_INCLUDE_DIR})
target_link_libraries(test_cluster_format PRIVATE ${ZSTD_LIB})
target_compile_options(test_cluster_format PRIVATE -O2)
add_test(NAME cluster_format COMMAND test_cluster_format)

add_executable(test_syncmer_index tests/test_syncmer_index.cpp)
target_include_directories(test_syncmer_index PRIVATE include src ${flat_hash_map_SOURCE_DIR} ${XXHASH_INCLUDE_DIR} ${ZSTD_INCLUDE_DIR})
target_link_libraries(test_syncmer_index PRIVATE ${XXHASH_LIB} ${ZSTD_LIB})
target_compile_options(test_syncmer_index PRIVATE -O2)
add_test(NAME syncmer_index COMMAND test_syncmer_index)

add_test(NAME smoke
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/smoke.sh $<TARGET_FILE:fqdup>)

add_executable(tdm1_dump tests/tdm1_dump.cpp)
target_link_libraries(tdm1_dump PRIVATE taph)
target_compile_options(tdm1_dump PRIVATE -O2)
add_test(NAME tdm1_roundtrip
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_tdm1_roundtrip.sh
                 $<TARGET_FILE:fqdup> $<TARGET_FILE:gen_synthetic> $<TARGET_FILE:tdm1_dump>)

add_test(NAME damage_auto
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_damage_auto.sh
                 $<TARGET_FILE:fqdup> $<TARGET_FILE:gen_synthetic>)

# Keep regression tests for the historical engine outside the installed CLI.
add_executable(merge_reference tests/merge_reference_main.cpp src/merge.cpp
    src/fastq_io_backend.cpp src/logger.cpp)
target_include_directories(merge_reference PRIVATE $<TARGET_PROPERTY:fqdup,INCLUDE_DIRECTORIES>)
target_compile_definitions(merge_reference PRIVATE $<TARGET_PROPERTY:fqdup,COMPILE_DEFINITIONS>)
target_link_libraries(merge_reference PRIVATE $<TARGET_PROPERTY:fqdup,LINK_LIBRARIES>)
foreach(case polyg complexity)
    add_test(NAME merge_${case} COMMAND bash "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_merge_${case}.sh"
             $<TARGET_FILE:merge_reference>)
endforeach()

add_test(NAME io_failures
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_io_failures.sh
                 $<TARGET_FILE:fqdup> $<TARGET_FILE:gen_synthetic>)

add_test(NAME math_invariants
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_math_invariants.sh
                 $<TARGET_FILE:fqdup> $<TARGET_FILE:gen_synthetic>)

add_test(NAME backends
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_backends.sh
                 $<TARGET_FILE:fqdup> $<TARGET_FILE:gen_synthetic>)

add_test(NAME extend_dmgcor
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_extend_dmgcor.sh
                 $<TARGET_FILE:fqdup> $<TARGET_FILE:gen_genome_frags>)

add_test(NAME damage
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_damage.sh
                 $<TARGET_FILE:fqdup>)

add_test(NAME errcor
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_errcor.sh
                 $<TARGET_FILE:fqdup>)

add_test(NAME hexamer_confound
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_hexamer_confound.sh
                 $<TARGET_FILE:fqdup> $<TARGET_FILE:gen_synthetic>)

add_test(NAME pipeline
         COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_pipeline.sh
                 $<TARGET_FILE:fqdup> $<TARGET_FILE:gen_synthetic>)

add_executable(test_task23_repair_skip tests/task23_repair_skip.cpp)
target_compile_options(test_task23_repair_skip PRIVATE -ffp-contract=off)
target_link_libraries(test_task23_repair_skip PRIVATE Threads::Threads)
add_test(NAME task23_repair_skip COMMAND test_task23_repair_skip)

add_executable(test_task23_family_parallel tests/task23_family_parallel.cpp)
target_compile_options(test_task23_family_parallel PRIVATE -ffp-contract=off)
target_link_libraries(test_task23_family_parallel PRIVATE Threads::Threads)
add_test(NAME task23_family_parallel COMMAND test_task23_family_parallel)

add_executable(test_task24_lookup_tables tests/task24_lookup_tables.cpp)
target_compile_options(test_task24_lookup_tables PRIVATE -ffp-contract=off)
target_link_libraries(test_task24_lookup_tables PRIVATE Threads::Threads)
add_test(NAME task24_lookup_tables COMMAND test_task24_lookup_tables)

add_executable(test_task24_alignment_cache tests/task24_alignment_cache.cpp)
target_compile_options(test_task24_alignment_cache PRIVATE -O2 -march=${FQDUP_MARCH} -ffp-contract=off)
target_link_libraries(test_task24_alignment_cache PRIVATE Threads::Threads)
add_test(NAME task24_alignment_cache COMMAND test_task24_alignment_cache)

add_executable(test_task24_guard_scratch tests/task24_guard_scratch.cpp)
target_compile_options(test_task24_guard_scratch PRIVATE -ffp-contract=off)
target_link_libraries(test_task24_guard_scratch PRIVATE Threads::Threads)
add_test(NAME task24_guard_scratch COMMAND test_task24_guard_scratch)

add_executable(test_task25_family_index tests/task25_family_index.cpp)
target_compile_options(test_task25_family_index PRIVATE -O2 -march=${FQDUP_MARCH})
add_test(NAME task25_family_index COMMAND test_task25_family_index)
add_executable(test_task25_counts tests/task25_counts.cpp src/merge_r8qkeep/mixture_fit.cpp src/merge_r8qkeep/fdlibm.cpp src/merge_r8qkeep/shortest_double.cpp)
# This target also times worker schedules; match the production fitter flags.
target_compile_options(test_task25_counts PRIVATE -O2 -march=${FQDUP_MARCH} -ffp-contract=off)
target_link_libraries(test_task25_counts PRIVATE Threads::Threads)
add_test(NAME task25_counts COMMAND test_task25_counts)
add_executable(test_task25_census tests/task25_census.cpp src/merge_r8qkeep/census.cpp src/merge_r8qkeep/mixture_fit.cpp src/merge_r8qkeep/fdlibm.cpp src/merge_r8qkeep/shortest_double.cpp)
target_compile_options(test_task25_census PRIVATE -O2 -march=${FQDUP_MARCH} -ffp-contract=off)
target_link_libraries(test_task25_census PRIVATE Threads::Threads)
add_test(NAME task25_census COMMAND test_task25_census)
add_executable(test_task25_clean tests/task25_clean.cpp src/merge_r8qkeep/fdlibm.cpp)
target_compile_options(test_task25_clean PRIVATE -ffp-contract=off)
target_link_libraries(test_task25_clean PRIVATE Threads::Threads)
add_test(NAME task25_clean COMMAND test_task25_clean)
add_executable(test_task25_ordered_writer tests/task25_ordered_writer.cpp)
target_link_libraries(test_task25_ordered_writer PRIVATE Threads::Threads)
add_test(NAME task25_ordered_writer COMMAND test_task25_ordered_writer)
set_tests_properties(task25_ordered_writer PROPERTIES TIMEOUT 30)
add_executable(test_task25_canonical_pairs tests/task25_canonical_pairs.cpp)
target_link_libraries(test_task25_canonical_pairs PRIVATE Threads::Threads)
add_test(NAME task25_canonical_pairs COMMAND test_task25_canonical_pairs)
add_executable(task25_family_driver src/merge_r8qkeep/family.cpp tests/task20_family_driver.cpp)
target_compile_options(task25_family_driver PRIVATE -ffp-contract=off)
target_link_libraries(task25_family_driver PRIVATE Threads::Threads)

add_executable(test_task25_prior_sample tests/task22_prior_sample.cpp)
target_include_directories(test_task25_prior_sample PRIVATE src ${XXHASH_INCLUDE_DIR})
target_link_libraries(test_task25_prior_sample PRIVATE ${XXHASH_LIB})
target_compile_options(test_task25_prior_sample PRIVATE -UNDEBUG)
add_test(NAME task25_prior_sample COMMAND test_task25_prior_sample)

add_executable(test_task26_compact_store tests/task26_compact_store.cpp)
target_link_libraries(test_task26_compact_store PRIVATE Threads::Threads)
add_test(NAME task26_compact_store COMMAND test_task26_compact_store)
add_executable(test_task26_compact_family tests/task26_compact_family.cpp src/merge_r8qkeep/family.cpp)
target_compile_options(test_task26_compact_family PRIVATE -ffp-contract=off)
target_link_libraries(test_task26_compact_family PRIVATE Threads::Threads)
add_test(NAME task26_compact_family COMMAND test_task26_compact_family)
add_executable(test_task26_packed_kernels tests/task26_packed_kernels.cpp)
add_test(NAME task26_packed_kernels COMMAND test_task26_packed_kernels)

add_executable(test_task26_content_memo tests/task26_content_memo.cpp)
add_test(NAME task26_content_memo COMMAND test_task26_content_memo)

foreach(task26_test worker_placement absolute_edits parallel_output streaming_output compact_canonical compact_join parallel_quality parallel_input quality_blocks atomic_family_union buffered_plain_input)
  add_executable(test_task26_${task26_test} tests/task26_${task26_test}.cpp)
  target_include_directories(test_task26_${task26_test} PRIVATE include)
  target_link_libraries(test_task26_${task26_test} PRIVATE Threads::Threads)
  add_test(NAME task26_${task26_test} COMMAND test_task26_${task26_test})
endforeach()
set_tests_properties(task26_parallel_input task26_parallel_quality PROPERTIES TIMEOUT 30)

target_link_libraries(test_task26_buffered_plain_input PRIVATE ZLIB::ZLIB)

foreach(backend vector scalar)
  add_executable(test_task26_quality_encoding_${backend} tests/task26_quality_encoding.cpp)
  target_compile_options(test_task26_quality_encoding_${backend} PRIVATE -O2 -march=${FQDUP_MARCH})
  if(backend STREQUAL "scalar")
    target_compile_options(test_task26_quality_encoding_${backend} PRIVATE -mno-avx2)
  endif()
  add_test(NAME task26_quality_encoding_${backend} COMMAND test_task26_quality_encoding_${backend})
endforeach()

foreach(backend vector scalar)
  add_executable(test_task26_reverse_complement_${backend} tests/task26_reverse_complement.cpp)
  target_compile_options(test_task26_reverse_complement_${backend} PRIVATE -O2 -march=${FQDUP_MARCH})
  if(backend STREQUAL "scalar")
    target_compile_options(test_task26_reverse_complement_${backend} PRIVATE -mno-avx2)
  endif()
  add_test(NAME task26_reverse_complement_${backend} COMMAND test_task26_reverse_complement_${backend})
endforeach()

foreach(backend vector scalar)
  add_executable(test_task26_trace_chain_${backend} tests/task26_trace_chain.cpp)
  target_compile_options(test_task26_trace_chain_${backend} PRIVATE -O2 -march=${FQDUP_MARCH} -ffp-contract=off)
  target_link_libraries(test_task26_trace_chain_${backend} PRIVATE Threads::Threads)
  if(backend STREQUAL "scalar")
    target_compile_options(test_task26_trace_chain_${backend} PRIVATE -mno-avx2)
  endif()
  add_test(NAME task26_trace_chain_${backend} COMMAND test_task26_trace_chain_${backend})
endforeach()

add_executable(test_task27_canonical tests/task27_canonical.cpp)
target_link_libraries(test_task27_canonical PRIVATE Threads::Threads)
add_test(NAME task27_canonical COMMAND test_task27_canonical)

add_executable(test_task26_indexed_native_records tests/task26_indexed_native_records.cpp)
add_test(NAME task26_indexed_native_records COMMAND test_task26_indexed_native_records)

foreach(backend vector scalar)
  add_executable(test_task26_structural_skip_${backend} tests/task26_structural_skip.cpp)
  target_compile_options(test_task26_structural_skip_${backend} PRIVATE -O2 -march=${FQDUP_MARCH} -ffp-contract=off)
  target_link_libraries(test_task26_structural_skip_${backend} PRIVATE Threads::Threads)
  if(backend STREQUAL "scalar")
    target_compile_options(test_task26_structural_skip_${backend} PRIVATE -mno-avx2)
  endif()
  add_test(NAME task26_structural_skip_${backend} COMMAND test_task26_structural_skip_${backend})
endforeach()

add_executable(test_task30_family_radius tests/task30_family_radius.cpp)
target_compile_options(test_task30_family_radius PRIVATE -O2 -march=${FQDUP_MARCH})
add_test(NAME task30_family_radius COMMAND test_task30_family_radius)
add_executable(test_task30_family_suppression tests/task30_family_suppression.cpp)
target_compile_options(test_task30_family_suppression PRIVATE -ffp-contract=off)
target_link_libraries(test_task30_family_suppression PRIVATE Threads::Threads)
add_test(NAME task30_family_suppression COMMAND test_task30_family_suppression)

add_executable(test_task30_fusion tests/task30_fusion.cpp)
target_compile_options(test_task30_fusion PRIVATE -O2 -march=${FQDUP_MARCH} -ffp-contract=off)
target_link_libraries(test_task30_fusion PRIVATE Threads::Threads)
add_test(NAME task30_fusion COMMAND test_task30_fusion)
# These frozen family tests compare the old radius-2 enumeration and outputs.
set_tests_properties(task25_family_index task23_family_parallel task26_compact_family
  PROPERTIES ENVIRONMENT "FQDUP_FAMILY_RADIUS=2")

add_executable(test_task32_self_kernel tests/task32_self_kernel.cpp)
target_compile_options(test_task32_self_kernel PRIVATE -O2 -march=${FQDUP_MARCH} -ffp-contract=off)
target_link_libraries(test_task32_self_kernel PRIVATE Threads::Threads)
add_test(NAME task32_self_kernel COMMAND test_task32_self_kernel)

add_executable(test_task34_outcomes tests/task34_outcomes.cpp)
target_include_directories(test_task34_outcomes PRIVATE ${XXHASH_INCLUDE_DIR})
target_compile_options(test_task34_outcomes PRIVATE -O2 -ffp-contract=off -ffunction-sections -fdata-sections)
target_link_options(test_task34_outcomes PRIVATE -Wl,--gc-sections)
target_link_libraries(test_task34_outcomes PRIVATE Threads::Threads)
add_test(NAME task34_outcomes COMMAND test_task34_outcomes)

# Standalone truth-scoring helper; does not link into fqdup.
add_executable(task35_mate_score tests/task35_mate_score.cpp)
target_compile_features(task35_mate_score PRIVATE cxx_std_17)
# Exact storage integration property target; no scientific threshold changes.
add_executable(test_task52_storage_store tests/task52_storage_store.cpp)
target_link_libraries(test_task52_storage_store PRIVATE Threads::Threads)
target_include_directories(test_task52_storage_store PRIVATE ${flat_hash_map_SOURCE_DIR})
target_compile_options(test_task52_storage_store PRIVATE -march=${FQDUP_MARCH})
add_test(NAME task52_storage_store COMMAND test_task52_storage_store)
