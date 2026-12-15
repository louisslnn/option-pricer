cmake_minimum_required(VERSION 3.16)
project(option_pricer CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# ---- Library ----
add_library(optpricer STATIC
    src/version.cpp
    src/normal.cpp
    src/black_scholes.cpp
)
target_include_directories(optpricer PUBLIC include)

# ---- Demo app ----
add_executable(option_pricer apps/main.cpp)
target_link_libraries(option_pricer PRIVATE optpricer)

# ---- Tests ----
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
)
target_link_libraries(optpricer_tests PRIVATE optpricer Catch2::Catch2WithMain)

include(CTest)
include(Catch)
catch_discover_tests(optpricer_tests)

# ---- Warnings (our own targets only) ----
foreach(tgt optpricer option_pricer optpricer_tests)
    if(MSVC)
        target_compile_options(${tgt} PRIVATE /W4)
    else()
        target_compile_options(${tgt} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
endforeach()