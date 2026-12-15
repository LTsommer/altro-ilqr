cmake_minimum_required(VERSION 3.24)
project(altro_ilqr LANGUAGES C CXX ASM)

if(NOT CMAKE_CONFIGURATION_TYPES AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
include(CTest)

# Eigen 使用随仓库提交的 third_party/eigen（3.4.0，纯头文件），不需要系统安装。
# 想换成别的版本时传 -DEIGEN3_INCLUDE_DIR=/path/to/eigen（该目录下要有 Eigen/Dense）。
set(EIGEN3_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/third_party/eigen" CACHE PATH
        "Directory that contains Eigen/Dense")
if(NOT EXISTS "${EIGEN3_INCLUDE_DIR}/Eigen/Dense")
    message(FATAL_ERROR "Eigen/Dense not found under ${EIGEN3_INCLUDE_DIR}")
endif()
message(STATUS "Using Eigen at ${EIGEN3_INCLUDE_DIR}")
add_library(Eigen3::Eigen INTERFACE IMPORTED)
# SYSTEM：不对 Eigen 头文件报编译警告
target_include_directories(Eigen3::Eigen SYSTEM INTERFACE "${EIGEN3_INCLUDE_DIR}")

add_subdirectory(third_party/qdldl EXCLUDE_FROM_ALL)
include(optimizer/qp/cmake/hpipm_dependencies.cmake)

set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")
add_compile_options($<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall>
                    $<$<CXX_COMPILER_ID:MSVC>:/W3>)

add_subdirectory(common)
add_subdirectory(optimizer)
add_subdirectory(motion_planning)
add_subdirectory(examples)
if(BUILD_TESTING)
    add_subdirectory(tests)
endif()
