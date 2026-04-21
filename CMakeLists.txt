cmake_minimum_required(VERSION 3.16)
project(sph_full_snowball CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

add_executable(sph_full_snowball
    src/main.cpp
    src/NeighborSearch.cpp
    src/Initializer.cpp
    src/Simulator.cpp
    src/VTUWriter.cpp
)

target_include_directories(sph_full_snowball PRIVATE include)
