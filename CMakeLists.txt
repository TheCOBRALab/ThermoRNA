cmake_minimum_required(VERSION 3.15)

project(ThermoRNA
    VERSION 0.2.4
    LANGUAGES CXX
    DESCRIPTION "ThermoRNA: A C++ library for processing thermodynamic data of RNA structures and their energy calculations."
)

# ------------------------- C++ Standard -------------------------

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ------------------------- Components -------------------------

# option(THERMORNA_KNOTERGY "Build the Knotergy components" ON)
option(THERMORNA_VIENNARNA "Build the ViennaRNA components" ON)
option(THERMORNA_RNASTRUCTURE "Build the RNAstructure parameter loader and energy functions (efn2)" ON)

if(NOT THERMORNA_VIENNARNA)
    message(FATAL_ERROR "THERMORNA_VIENNARNA must be enabled.")
endif()

message(STATUS "ThermoRNA components:")
# message(STATUS "  Knotergy:  ${THERMORNA_KNOTERGY}")
message(STATUS "  ViennaRNA: ${THERMORNA_VIENNARNA}")
message(STATUS "  RNAstructure: ${THERMORNA_RNASTRUCTURE}")

# ------------------------- Configuration -------------------------

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Enable ThermoRNA warnings when built directly.
# Disable them by default when ThermoRNA is consumed through FetchContent/add_subdirectory.
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(THERMORNA_WARNINGS_DEFAULT ON)
else()
    set(THERMORNA_WARNINGS_DEFAULT OFF)
endif()

option(THERMORNA_WARNINGS "Enable ThermoRNA compiler warnings" ${THERMORNA_WARNINGS_DEFAULT})

message(STATUS "  Warnings:   ${THERMORNA_WARNINGS}")

# The option that stops the compiler from fusing a multiplication and an addition into one
# operation, which rounds differently. Microsoft's compiler does not fuse under /fp:precise
# (since Visual Studio 2022); clang-cl takes Clang's own option through /clang:.
if(NOT MSVC)
    set(THERMORNA_NO_FMA -ffp-contract=off)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    set(THERMORNA_NO_FMA /clang:-ffp-contract=off)
else()
    set(THERMORNA_NO_FMA /fp:precise)
endif()

# The address and undefined-behaviour sanitizers of the Debug and Strict builds. Not on Windows:
# MinGW has no runtime for them, and Microsoft's compiler only has the first.
set(THERMORNA_SANITIZE "")
if(NOT WIN32 AND (CMAKE_BUILD_TYPE STREQUAL "Debug" OR CMAKE_BUILD_TYPE STREQUAL "Strict"))
    set(THERMORNA_SANITIZE -fsanitize=address,undefined -fno-sanitize-recover=all)
endif()

# ------------------------- External Dependencies -------------------------

include(FetchContent)

# nlohmann/json is only needed by the Knotergy subset.
# if(THERMORNA_KNOTERGY)
#     message(STATUS "Fetching external dependencies... this may take a while on the first run")

#     set(JSON_Install OFF CACHE BOOL "" FORCE)

#     FetchContent_Declare(nlohmann_json
#         GIT_REPOSITORY https://github.com/nlohmann/json.git
#         GIT_TAG v3.12.0
#     )
#     FetchContent_MakeAvailable(nlohmann_json)
# endif()

# uni-algo (header-only) is needed by the RNAstructure loader to read multi-byte symbols such as
# "Ψ". A parent project that already provides the target (Knotergy does) is reused as is.
if(THERMORNA_RNASTRUCTURE AND NOT TARGET uni-algo::uni-algo)
    set(UNI_ALGO_HEADER_ONLY ON CACHE BOOL "" FORCE)

    FetchContent_Declare(uni_algo
        GIT_REPOSITORY https://github.com/uni-algo/uni-algo.git
        GIT_TAG        v1.2.0
    )
    FetchContent_MakeAvailable(uni_algo)
endif()

# ------------------------- Source Files -------------------------

set(ThermoRNASources)

# if(THERMORNA_KNOTERGY)
#     file(GLOB_RECURSE ThermoRNAKnotergySources CONFIGURE_DEPENDS
#         "${CMAKE_CURRENT_SOURCE_DIR}/src/Knotergy/*.cpp"
#     )
#     list(APPEND ThermoRNASources ${ThermoRNAKnotergySources})
# endif()

if(THERMORNA_VIENNARNA)
    file(GLOB_RECURSE ThermoRNAViennaRNASources CONFIGURE_DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/src/ViennaRNA/*.cpp"
    )
    list(APPEND ThermoRNASources ${ThermoRNAViennaRNASources})
endif()

if(THERMORNA_RNASTRUCTURE)
    file(GLOB_RECURSE ThermoRNARNAstructureSources CONFIGURE_DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/src/RNAstructure/*.cpp"
    )
    # No fused multiply-add, so that rounding of parameter values, temperature rescaling and
    # energies is the same on every platform (RNAstructure on x86-64 does not fuse them either).
    set_source_files_properties(${ThermoRNARNAstructureSources} PROPERTIES
        COMPILE_OPTIONS "${THERMORNA_NO_FMA}")
    list(APPEND ThermoRNASources ${ThermoRNARNAstructureSources})
endif()

# ------------------------- ThermoRNA Library -------------------------

add_library(ThermoRNALib ${ThermoRNASources})
add_library(ThermoRNA::ThermoRNA ALIAS ThermoRNALib)

target_include_directories(ThermoRNALib PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")

target_compile_definitions(ThermoRNALib PRIVATE
    THERMORNA_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
)

# if(THERMORNA_KNOTERGY)
#     target_compile_definitions(ThermoRNALib PUBLIC THERMORNA_KNOTERGY=1)
#     target_link_libraries(ThermoRNALib PUBLIC nlohmann_json::nlohmann_json)
# endif()

if(THERMORNA_VIENNARNA)
    target_compile_definitions(ThermoRNALib PUBLIC THERMORNA_VIENNARNA=1)
endif()

if(THERMORNA_RNASTRUCTURE)
    target_compile_definitions(ThermoRNALib PUBLIC THERMORNA_RNASTRUCTURE=1)
    # Only src/RNAstructure/utils/graphemes.cpp includes uni-algo.
    target_link_libraries(ThermoRNALib PRIVATE uni-algo::uni-algo)
endif()

# ------------------------- Compiler Flags -------------------------

if(MSVC)
    # Microsoft's compiler, and clang-cl, which takes its options. Optimisation and debug
    # information are the ones CMake gives the build type or, with Visual Studio's generators,
    # the configuration chosen when building (cmake --build build --config Release).
    message(STATUS "Building ThermoRNA with the options of Microsoft's compiler")

    # The sources are UTF-8. The definitions turn off Microsoft's deprecation of standard C
    # functions such as fopen() and of POSIX names such as strdup().
    target_compile_options(ThermoRNALib PRIVATE /utf-8)
    target_compile_definitions(ThermoRNALib PRIVATE
        _CRT_SECURE_NO_WARNINGS
        _CRT_NONSTDC_NO_WARNINGS
    )

    if(THERMORNA_WARNINGS)
        target_compile_options(ThermoRNALib PRIVATE /W4)

        if(CMAKE_BUILD_TYPE STREQUAL "Strict")
            target_compile_options(ThermoRNALib PRIVATE /WX)
        endif()
    endif()
elseif(CMAKE_BUILD_TYPE STREQUAL "Debug" OR CMAKE_BUILD_TYPE STREQUAL "Strict")
    message(STATUS "Building ThermoRNA in Debug mode")

    target_compile_options(ThermoRNALib PRIVATE
        -g
        -O0
        ${THERMORNA_SANITIZE}
        -fno-omit-frame-pointer
    )

    if(THERMORNA_WARNINGS)
        target_compile_options(ThermoRNALib PRIVATE
            -Wall
            -Wextra
            -Wpedantic
            -Wshadow
            -Wsign-compare
            -Wconversion
            -Wsign-conversion
        )

        if(CMAKE_BUILD_TYPE STREQUAL "Strict")
            target_compile_options(ThermoRNALib PRIVATE -Werror)
        endif()
    endif()

    target_link_options(ThermoRNALib PRIVATE ${THERMORNA_SANITIZE})
else()
    message(STATUS "Building ThermoRNA in Release/Normal mode")

    target_compile_options(ThermoRNALib PRIVATE -O3)

    if(THERMORNA_WARNINGS)
        target_compile_options(ThermoRNALib PRIVATE
            -Wall
            -Wextra
            -Wpedantic
        )
    endif()
endif()

# ------------------------- Tests -------------------------

# Built by default only when ThermoRNA is the top-level project. They use the parameter sets
# shipped in params/RNAstructure, so they need no setup.
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    set(THERMORNA_BUILD_TESTS_DEFAULT ON)
else()
    set(THERMORNA_BUILD_TESTS_DEFAULT OFF)
endif()
option(THERMORNA_BUILD_TESTS "Build ThermoRNA's unit tests" ${THERMORNA_BUILD_TESTS_DEFAULT})

if(THERMORNA_BUILD_TESTS AND THERMORNA_RNASTRUCTURE)
    if(NOT TARGET GTest::gtest_main)
        set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
        # With Microsoft's compiler googletest otherwise links the static C runtime, which
        # cannot be mixed with the DLL runtime that ThermoRNA is built for.
        set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
        FetchContent_Declare(googletest
            GIT_REPOSITORY https://github.com/google/googletest.git
            GIT_TAG        v1.15.2
        )
        FetchContent_MakeAvailable(googletest)
    endif()

    enable_testing()
    add_executable(ThermoRNATests test/test_rnastructure.cpp test/test_rnastructure_eval.cpp
                                  test/test_viennarna_eval.cpp test/test_viennarna_params.cpp)
    target_link_libraries(ThermoRNATests PRIVATE ThermoRNALib GTest::gtest_main)
    # The tests redo some of RNAstructure's arithmetic to compare with, so they follow the same
    # rule as the library: no fused multiply-add (Clang fuses by default on Apple Silicon).
    target_compile_options(ThermoRNATests PRIVATE ${THERMORNA_NO_FMA})
    target_compile_definitions(ThermoRNATests PRIVATE
        THERMORNA_TEST_PARAMS="${CMAKE_CURRENT_SOURCE_DIR}/params/RNAstructure")

    if(MSVC)
        # The sources are UTF-8 ("Ψ" is a folder name in the tests).
        target_compile_options(ThermoRNATests PRIVATE /utf-8)
    endif()

    if(THERMORNA_SANITIZE)
        target_compile_options(ThermoRNATests PRIVATE ${THERMORNA_SANITIZE} -fno-omit-frame-pointer)
        target_link_options(ThermoRNATests PRIVATE ${THERMORNA_SANITIZE})
    endif()

    include(GoogleTest)
    gtest_discover_tests(ThermoRNATests DISCOVERY_MODE PRE_TEST)

    # cmake --build build --target check: builds what the tests need and runs them all.
    add_custom_target(check
        COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure -C $<CONFIG>
        DEPENDS ThermoRNATests thermorna_dump
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        USES_TERMINAL)

    # Bit-for-bit comparison against RNAstructure's own loader (datatable::opendat and
    # ScaleToTemperature). Point THERMORNA_RNASTRUCTURE_SOURCE at an RNAstructure source tree.
    add_executable(thermorna_dump tools/rnastructure_parity/thermorna_dump.cpp)
    target_link_libraries(thermorna_dump PRIVATE ThermoRNALib)
    target_link_options(thermorna_dump PRIVATE ${THERMORNA_SANITIZE})

    set(THERMORNA_RNASTRUCTURE_SOURCE "" CACHE PATH "RNAstructure source tree for parity tests")
    if(THERMORNA_RNASTRUCTURE_SOURCE)
        add_executable(rnastructure_dump
            tools/rnastructure_parity/rnastructure_dump.cpp
            "${THERMORNA_RNASTRUCTURE_SOURCE}/src/rna_library.cpp"
            "${THERMORNA_RNASTRUCTURE_SOURCE}/src/common_utils.cpp")
        target_include_directories(rnastructure_dump PRIVATE "${THERMORNA_RNASTRUCTURE_SOURCE}/src")
        target_compile_options(rnastructure_dump PRIVATE -w -O2)
        add_test(NAME RNAstructureParity
            COMMAND ${CMAKE_COMMAND}
                -DRS_DUMP=$<TARGET_FILE:rnastructure_dump>
                -DTR_DUMP=$<TARGET_FILE:thermorna_dump>
                -DDATA=${THERMORNA_RNASTRUCTURE_SOURCE}/data_tables
                -DOUT=${CMAKE_CURRENT_BINARY_DIR}/parity
                -P ${CMAKE_CURRENT_SOURCE_DIR}/tools/rnastructure_parity/compare.cmake)
    endif()
endif()

# ------------------------- Install -------------------------

# install(TARGETS ThermoRNALib
#     ARCHIVE DESTINATION lib
#     LIBRARY DESTINATION lib
# )
#
# install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/src/"
#     DESTINATION include/ThermoRNA
#     FILES_MATCHING
#         PATTERN "*.hpp"
# )

# ------------------------- clang-format -------------------------

# Only create development/formatting targets when ThermoRNA is the top-level project.
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    find_program(CLANG_FORMAT_EXE NAMES clang-format)

    file(GLOB_RECURSE THERMORNA_FORMAT_FILES CONFIGURE_DEPENDS
        "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/*.hpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/test/*.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/test/*.hpp"
    )
    list(FILTER THERMORNA_FORMAT_FILES EXCLUDE REGEX "/params/intl[^/]*\\.hpp$")

    if(CLANG_FORMAT_EXE)
        add_custom_target(format
            COMMAND ${CLANG_FORMAT_EXE} -i ${THERMORNA_FORMAT_FILES}
            COMMENT "Formatting C++ source files with clang-format"
            VERBATIM
        )

        add_custom_target(format-check
            COMMAND ${CLANG_FORMAT_EXE} --dry-run --Werror ${THERMORNA_FORMAT_FILES}
            COMMENT "Checking C++ source formatting with clang-format"
            VERBATIM
        )
    else()
        add_custom_target(format
            COMMAND ${CMAKE_COMMAND} -E echo "clang-format not found"
            COMMAND ${CMAKE_COMMAND} -E false
            VERBATIM
        )

        add_custom_target(format-check
            COMMAND ${CMAKE_COMMAND} -E echo "clang-format not found"
            COMMAND ${CMAKE_COMMAND} -E false
            VERBATIM
        )
    endif()
endif()