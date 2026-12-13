cmake_minimum_required(VERSION 3.16)
project(option_pricer CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_executable(option_pricer apps/main.cpp)

add_library(optpricer STATIC 
    src/version.cpp
    src/normal.cpp
)

target_include_directories(optpricer PUBLIC include)
target_link_libraries(option_pricer PRIVATE optpricer)

if(MSVC)
    target_compile_options(optpricer     PRIVATE /W4)
    target_compile_options(option_pricer PRIVATE /W4)
else()
    target_compile_options(optpricer     PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(option_pricer PRIVATE -Wall -Wextra -Wpedantic)
endif()