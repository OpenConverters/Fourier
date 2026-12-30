cmake_minimum_required(VERSION 3.15)
project(Fourier VERSION 0.1.0 LANGUAGES CXX)

# Header-only: link `fourier`, or put include/ on the path.
add_library(fourier INTERFACE)
target_include_directories(fourier INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_compile_features(fourier INTERFACE cxx_std_17)

if (CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
    option(FOURIER_BUILD_TESTS "Build the tests (needs quicktype)" ON)
endif()
if (NOT FOURIER_BUILD_TESTS)
    return()
endif()

if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(FetchContent)
FetchContent_Declare(json URL https://github.com/nlohmann/json/releases/download/v3.11.3/json.tar.xz)
FetchContent_Declare(Catch2 GIT_REPOSITORY https://github.com/catchorg/Catch2.git GIT_TAG v3.8.1)
FetchContent_MakeAvailable(json Catch2)

# The tests' types come straight from the PEAS schemas.
set(PEAS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/deps/PEAS" CACHE PATH "Path to the PEAS checkout")
if (NOT EXISTS "${PEAS_DIR}/schemas/inputs/operatingPointExcitation.json")
    message(FATAL_ERROR "PEAS not found in ${PEAS_DIR}: run 'git submodule update --init', or pass -DPEAS_DIR=<path>.")
endif()
if (WIN32)
    find_program(QUICKTYPE NAMES quicktype.cmd quicktype)  # npm's extensionless "quicktype" is a shell script
else()
    find_program(QUICKTYPE quicktype)
endif()
if (NOT QUICKTYPE)
    message(FATAL_ERROR "quicktype not found: npm install -g quicktype@23.2.6")
endif()
set(GENERATED "${CMAKE_BINARY_DIR}/generated")
file(MAKE_DIRECTORY "${GENERATED}")
add_custom_command(OUTPUT "${GENERATED}/PEAS.hpp"
    COMMAND "${QUICKTYPE}" -l c++ -s schema "${PEAS_DIR}/schemas/inputs/operatingPointExcitation.json"
            -S "${PEAS_DIR}/schemas/utils.json" -t OperatingPointExcitation -o "${GENERATED}/PEAS.hpp" --namespace PEAS
            --source-style single-source --type-style pascal-case --member-style underscore-case
            --enumerator-style upper-underscore-case --no-boost
    DEPENDS "${PEAS_DIR}/schemas/inputs/operatingPointExcitation.json" "${PEAS_DIR}/schemas/utils.json"
    VERBATIM)

# Catch2: run ./fourier_tests directly.
add_executable(fourier_tests tests/Instantiate.cpp tests/TestSignals.cpp tests/TestWaveforms.cpp "${GENERATED}/PEAS.hpp")
target_include_directories(fourier_tests SYSTEM PRIVATE "${GENERATED}" "${json_SOURCE_DIR}/include" "${json_SOURCE_DIR}/include/nlohmann")
target_compile_definitions(fourier_tests PRIVATE _USE_MATH_DEFINES)  # M_PI on MSVC
if (MSVC)
    target_compile_options(fourier_tests PRIVATE /utf-8 /bigobj)
endif()
target_link_libraries(fourier_tests PRIVATE fourier Catch2::Catch2WithMain)
