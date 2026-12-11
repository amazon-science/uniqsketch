cmake_minimum_required(VERSION 3.14)
project(UniqSketch VERSION 2.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

# Release by default
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3")

# Dependencies. Threads: the query engine parses reads on std::threads
# (QuerySketchUtil.hpp), which every target that includes it needs to link.
find_package(ZLIB REQUIRED)
find_package(OpenMP)
find_package(Threads REQUIRED)

# Common include directories
include_directories(${CMAKE_SOURCE_DIR}/vendor ${CMAKE_SOURCE_DIR}/include)

# --- Main binaries ---

add_executable(uniqsketch src/uniqsketch.cpp)
target_link_libraries(uniqsketch PRIVATE ZLIB::ZLIB Threads::Threads)

add_executable(querysketch src/querysketch.cpp)
target_link_libraries(querysketch PRIVATE ZLIB::ZLIB Threads::Threads)

add_executable(comparesketch src/comparesketch.cpp)
target_link_libraries(comparesketch PRIVATE ZLIB::ZLIB)
# comparesketch alone is compiled with GCC's --param inline-unit-growth=25 where
# the compiler's own value is lower and none is given with CMAKE_CXX_FLAGS, as
# the Makefile does it and says why: 20 with g++ 7.3.1, which otherwise leaves
# the step ntHashIterator takes once a k-mer out of the loops over a reference's
# k-mers; 40 with GCC 10.5, which gets nothing.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND NOT CMAKE_CXX_FLAGS MATCHES "inline-unit-growth")
    execute_process(COMMAND ${CMAKE_CXX_COMPILER} -Q --help=params
                    OUTPUT_VARIABLE GCC_PARAMS ERROR_QUIET)
    if(GCC_PARAMS MATCHES "inline-unit-growth[^0-9\n]*([0-9]+)")
        if(CMAKE_MATCH_1 LESS 25)
            target_compile_options(comparesketch PRIVATE --param=inline-unit-growth=25)
        endif()
    endif()
endif()

if(OpenMP_CXX_FOUND)
    target_link_libraries(uniqsketch PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(querysketch PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(comparesketch PRIVATE OpenMP::OpenMP_CXX)
else()
    # Not an error: the tools build without OpenMP and give the same results. But
    # their parallel loops are OpenMP's, so -t is accepted and nearly all of the
    # work stays on one thread, which nothing else tells the user.
    message(WARNING "OpenMP not found: the tools are built without it. They accept -t, but "
                    "uniqsketch and comparesketch run on one thread and querysketch "
                    "searches the reads on one.")
endif()

# `cmake --install <build directory>` (or the install target) copies the three
# tools to bin/ under the install prefix.
include(GNUInstallDirs)
install(TARGETS uniqsketch querysketch comparesketch RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# --- Tests ---

enable_testing()

# Runs the partitioned group scan against the serial one, so it needs OpenMP to
# exercise the threads.
add_executable(uniqsketchtest test/uniqsketchtest.cpp)
target_link_libraries(uniqsketchtest PRIVATE ZLIB::ZLIB Threads::Threads)
if(OpenMP_CXX_FOUND)
    target_link_libraries(uniqsketchtest PRIVATE OpenMP::OpenMP_CXX)
endif()

# Sorts index keys with parallelSort, whose bucketed path is taken on two or more
# OpenMP threads only, so it needs OpenMP to reach it. The suite does not compile
# without OpenMP unless it is told that OpenMP is left out on purpose, which is
# the case here when none was found (the warning above): a target that lost the
# link would pass on std::sort alone, as this one did without it.
add_executable(querysketchtest test/querysketchtest.cpp)
target_link_libraries(querysketchtest PRIVATE ZLIB::ZLIB Threads::Threads)
if(OpenMP_CXX_FOUND)
    target_link_libraries(querysketchtest PRIVATE OpenMP::OpenMP_CXX)
else()
    target_compile_definitions(querysketchtest PRIVATE UNIQSKETCH_TEST_WITHOUT_OPENMP)
endif()

add_executable(bloomfiltertest test/bloomfiltertest.cpp)
# The concurrency test for insert_make_change uses std::thread
target_link_libraries(bloomfiltertest PRIVATE Threads::Threads)

# Checks the row order of identifyDifference on several threads, so it needs
# OpenMP to exercise them.
add_executable(comparesketchtest test/comparesketchtest.cpp)
target_link_libraries(comparesketchtest PRIVATE ZLIB::ZLIB)
if(OpenMP_CXX_FOUND)
    target_link_libraries(comparesketchtest PRIVATE OpenMP::OpenMP_CXX)
endif()

# Builds a within-group sketch in-process (parallel job lists), so it needs OpenMP.
add_executable(treesketchtest test/treesketchtest.cpp)
target_link_libraries(treesketchtest PRIVATE ZLIB::ZLIB Threads::Threads)
if(OpenMP_CXX_FOUND)
    target_link_libraries(treesketchtest PRIVATE OpenMP::OpenMP_CXX)
endif()

# Compiles every *Util header into one translation unit; guards against
# reintroducing file-scope definitions that would stop the headers composing.
add_executable(headerstest test/headerstest.cpp)
target_link_libraries(headerstest PRIVATE ZLIB::ZLIB Threads::Threads)

# End-to-end: builds an index from the synthetic genomes in test/e2e/ and queries
# them in-process. Runs the pipeline functions, which carry OpenMP pragmas.
add_executable(e2etest test/e2etest.cpp)
target_link_libraries(e2etest PRIVATE ZLIB::ZLIB Threads::Threads)
if(OpenMP_CXX_FOUND)
    target_link_libraries(e2etest PRIVATE OpenMP::OpenMP_CXX)
endif()

set_target_properties(uniqsketchtest querysketchtest bloomfiltertest comparesketchtest treesketchtest headerstest e2etest
    PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/test)

# Tests run from the test/ source directory so they can find test data files
add_test(NAME uniqsketchtest COMMAND uniqsketchtest WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/test)
add_test(NAME querysketchtest COMMAND querysketchtest WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/test)
add_test(NAME bloomfiltertest COMMAND bloomfiltertest WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/test)
add_test(NAME comparesketchtest COMMAND comparesketchtest WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/test)
add_test(NAME treesketchtest COMMAND treesketchtest WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/test)
add_test(NAME headerstest COMMAND headerstest WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/test)
add_test(NAME e2etest COMMAND e2etest WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/test)

# Rule-stack test of the tree query, through the built binaries: runTreeQuery
# lives in src/querysketch.cpp, where no in-process suite can call it (see
# test/tree_rules/run_tree_rules.py). Nothing is compiled; it needs Python 3. It
# runs all three tools, which share the directory given to it.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(NAME treerulestest
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/test/tree_rules/run_tree_rules.py
                $<TARGET_FILE_DIR:querysketch> ${CMAKE_BINARY_DIR}/tree_rules_work)
else()
    message(WARNING "Python 3 not found: the tree rule-stack test (treerulestest) is not registered")
endif()
