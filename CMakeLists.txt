cmake_minimum_required(VERSION 3.16)
project(option_pricer CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_executable(option_pricer apps/main.cpp)

add_library(optpricer STATIC src/version.cpp)
target_include_directories(optpricer PUBLIC include)
target_link_libraries(option_pricer PRIVATE optpricer)