cmake_minimum_required(VERSION 3.16)

project(heat3d_stencil LANGUAGES CXX)

option(HEAT3D_NATIVE_ARCH "Compile for the current CPU architecture" ON)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_SOURCE_DIR}/bin))
add_executable(heat3d_stencil heat3d_stencil.cpp)
target_compile_features(heat3d_stencil PRIVATE cxx_std_17)

if(MSVC)
  target_compile_options(heat3d_stencil PRIVATE /W4)
else()
  target_compile_options(heat3d_stencil PRIVATE -Wall -Wextra -Wpedantic)
  if(HEAT3D_NATIVE_ARCH)
    target_compile_options(heat3d_stencil PRIVATE -march=native)
  endif()
endif()
