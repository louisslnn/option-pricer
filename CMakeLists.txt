cmake_minimum_required(VERSION 3.16)
project(option_pricer CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Build the C++ tests by default, but not when pip builds the Python package
# (scikit-build-core sets SKBUILD; the tests are not needed in a wheel).
if(SKBUILD)
    option(OPTPRICER_BUILD_TESTS "Build the C++ unit tests" OFF)
else()
    option(OPTPRICER_BUILD_TESTS "Build the C++ unit tests" ON)
endif()

# ---- Library ----
add_library(optpricer STATIC
    src/version.cpp
    src/normal.cpp
    src/black_scholes.cpp
    src/monte_carlo.cpp
    src/finite_difference.cpp
)
target_include_directories(optpricer PUBLIC include)
# The Python module is a shared library, so the static library linked into it
# must be compiled as position-independent code.
set_target_properties(optpricer PROPERTIES POSITION_INDEPENDENT_CODE ON)

set(OPTPRICER_WARNING_TARGETS optpricer)

# ---- Demo app ----
if(NOT SKBUILD)
    add_executable(option_pricer apps/main.cpp)
    target_link_libraries(option_pricer PRIVATE optpricer)
    list(APPEND OPTPRICER_WARNING_TARGETS option_pricer)
endif()

# ---- Tests ----
if(OPTPRICER_BUILD_TESTS)
    include(FetchContent)
    FetchContent_Declare(
        Catch2
        GIT_REPOSITORY https://github.com/catchorg/Catch2.git
        GIT_TAG        v3.16.1
    )
    FetchContent_MakeAvailable(Catch2)

    add_executable(optpricer_tests
        tests/test_normal.cpp
        tests/test_black_scholes.cpp
        tests/test_greeks.cpp
    tests/test_monte_carlo.cpp
    tests/test_finite_difference.cpp
    )
    target_link_libraries(optpricer_tests PRIVATE optpricer Catch2::Catch2WithMain)

    include(CTest)
    include(Catch)
    catch_discover_tests(optpricer_tests)
    list(APPEND OPTPRICER_WARNING_TARGETS optpricer_tests)
endif()

# ---- Python bindings (only when built by pip / scikit-build-core) ----
if(SKBUILD)
    find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
    find_package(pybind11 CONFIG REQUIRED)

    pybind11_add_module(_core MODULE python/bindings.cpp)
    target_link_libraries(_core PRIVATE optpricer)
    install(TARGETS _core DESTINATION optpricer)
    list(APPEND OPTPRICER_WARNING_TARGETS _core)
endif()

# ---- Warnings (our own targets only) ----
foreach(tgt IN LISTS OPTPRICER_WARNING_TARGETS)
    if(MSVC)
        target_compile_options(${tgt} PRIVATE /W4)
    else()
        target_compile_options(${tgt} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
endforeach()