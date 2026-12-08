cmake_minimum_required(VERSION 3.16)
project(sequence_alignment LANGUAGES CXX)

find_package(Threads REQUIRED)
find_package(OpenMP 4.5 REQUIRED COMPONENTS CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_executable(sw_mapper
    src/main.cpp
    src/io.cpp
    src/scalar.cpp
    src/batch.cpp
    src/wavefront.cpp
    src/simd_batch.cpp
    src/simd_wavefront.cpp
)
target_link_libraries(sw_mapper PRIVATE Threads::Threads OpenMP::OpenMP_CXX)
target_compile_options(sw_mapper PRIVATE
    "$<$<CXX_COMPILER_ID:GNU,Clang>:-Wall;-Wextra;-Wpedantic>"
    "$<$<CXX_COMPILER_ID:MSVC>:/W4>"
)
