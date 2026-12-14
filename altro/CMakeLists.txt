cmake_minimum_required(VERSION 3.24)
project(alilqr)

set(CMAKE_CXX_STANDARD 17)

# Eigen 使用随仓库提交的 third_party/eigen（3.4.0，纯头文件），不需要系统安装。
# 想换成别的版本时传 -DEIGEN3_INCLUDE_DIR=/path/to/eigen（该目录下要有 Eigen/Dense）。
set(EIGEN3_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../third_party/eigen" CACHE PATH
        "Directory that contains Eigen/Dense")
if(NOT EXISTS "${EIGEN3_INCLUDE_DIR}/Eigen/Dense")
    message(FATAL_ERROR "Eigen/Dense not found under ${EIGEN3_INCLUDE_DIR}")
endif()
message(STATUS "Using Eigen at ${EIGEN3_INCLUDE_DIR}")
add_library(Eigen3::Eigen INTERFACE IMPORTED)
# SYSTEM：不对 Eigen 头文件报编译警告
target_include_directories(Eigen3::Eigen SYSTEM INTERFACE "${EIGEN3_INCLUDE_DIR}")

add_subdirectory(../third_party/qdldl "${CMAKE_CURRENT_BINARY_DIR}/qdldl" EXCLUDE_FROM_ALL)

add_library(projection_solver STATIC augmented_ilqr/polished_altro/projection_solver.cc)
target_include_directories(projection_solver PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(projection_solver PUBLIC Eigen3::Eigen PRIVATE qdldlstatic)

add_library(altro_solver_assembly STATIC augmented_ilqr/solver_config.cpp)
target_link_libraries(altro_solver_assembly PUBLIC projection_solver)

add_library(altro_solver STATIC
        augmented_ilqr/alilqr_solver.cpp
        augmented_ilqr/cost_calc.cpp
        augmented_ilqr/ilqr_process.cpp
        augmented_ilqr/polished_altro/altro_solver.cpp
        basic_constraint/basic_constraint.cpp
        constraint_definition/constraint.cpp
        constraint_definition/constraint_formulation.cpp
        constraint_definition/constraint_values.cpp
        cost_function/cost_terms.cpp
        frenet_coordinate/cartesian_coordinate_system.cc
        frenet_coordinate/frenet_coordinate_system.cc
        math/aabox2d.cc
        math/box2d.cc
        math/line_segment2d.cc
        math/polygon2d.cc
        math/spline.cc
        math/vec2d.cc
        model/smooth_kappa_model.cc
        motion_planning/constraints/constraints.cpp
        motion_planning/cost_functions/cost_terms.cpp
        motion_planning/adaptive_weight.cpp
        motion_planning/mix_model.cc)
target_link_libraries(altro_solver PUBLIC altro_solver_assembly)

add_executable(alilqr main.cpp)
add_executable(mp motion_planning.cpp)

add_library(path_validation STATIC common/path_validation.cpp)
target_link_libraries(path_validation PUBLIC altro_solver)

foreach(solver_app IN ITEMS alilqr mp)
    set(default_config "${CMAKE_CURRENT_BINARY_DIR}/${solver_app}.conf")
    configure_file("config/${solver_app}.conf" "${default_config}" COPYONLY)
    target_sources(${solver_app} PRIVATE common/solver_cli.cpp)
    target_compile_definitions(${solver_app} PRIVATE
            ALTRO_DEFAULT_CONFIG="${default_config}")
    target_link_libraries(${solver_app} PRIVATE path_validation)
endforeach()

add_executable(test_constraint test_constraint.cpp)
# Keep the existing executable name. CTest reserves the build target 'test'.
set_target_properties(test_constraint PROPERTIES OUTPUT_NAME test)
target_link_libraries(test_constraint PRIVATE altro_solver)

add_executable(test_projection test_projection.cpp)
target_link_libraries(test_projection PRIVATE projection_solver)

add_executable(test_derivatives test_derivatives.cpp)
target_link_libraries(test_derivatives PRIVATE altro_solver)

foreach(target IN ITEMS projection_solver altro_solver_assembly altro_solver path_validation alilqr mp
        test_constraint test_projection test_derivatives)
    target_compile_options(${target} PRIVATE
            $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall>
            $<$<CXX_COMPILER_ID:MSVC>:/W3>)
endforeach()

include(CTest)
if(BUILD_TESTING)
    add_executable(test_box_polygon_conversion test_box_polygon_conversion.cpp)
    target_link_libraries(test_box_polygon_conversion PRIVATE altro_solver)
    add_test(NAME box-polygon-conversion COMMAND test_box_polygon_conversion)
    add_executable(test_polygon_geometry test_polygon_geometry.cpp)
    target_link_libraries(test_polygon_geometry PRIVATE altro_solver)
    add_test(NAME polygon-geometry COMMAND test_polygon_geometry)
    add_executable(test_path_validation test_path_validation.cpp)
    target_link_libraries(test_path_validation PRIVATE path_validation)
    add_test(NAME path-validation COMMAND test_path_validation)
    add_test(NAME constraints COMMAND test_constraint)
    add_test(NAME projection COMMAND test_projection)
    add_test(NAME projection-status COMMAND test_constraint projection-status)
    add_test(NAME derivatives COMMAND test_derivatives)
    add_test(NAME adaptive-weights COMMAND test_derivatives adaptive-weights)
    foreach(case IN ITEMS default open left right alternating launch threshold slow tail)
        set(case_dir "${CMAKE_CURRENT_BINARY_DIR}/scenarios/${case}")
        file(MAKE_DIRECTORY "${case_dir}")
        add_test(NAME mp-adaptive-${case}
                COMMAND mp "${case_dir}" --scenario ${case} --weights adaptive --summary)
        set_tests_properties(mp-adaptive-${case} PROPERTIES
                FAIL_REGULAR_EXPRESSION "ALTRO projection skipped")
    endforeach()
    add_test(NAME mp-default-contract
            COMMAND "${CMAKE_COMMAND}" "-DMP=$<TARGET_FILE:mp>"
                "-DMP_CONFIG=${CMAKE_CURRENT_SOURCE_DIR}/config/mp.conf"
                -P "${CMAKE_CURRENT_SOURCE_DIR}/scenarios/test_mp_default.cmake")
    add_test(NAME mp-heading-contract
            COMMAND "${CMAKE_COMMAND}" "-DMP=$<TARGET_FILE:mp>"
                "-DMP_CONFIG=${CMAKE_CURRENT_BINARY_DIR}/mp.conf"
                "-DMP_XY_CONFIG=${CMAKE_CURRENT_SOURCE_DIR}/config/mp_xy.conf"
                -P "${CMAKE_CURRENT_SOURCE_DIR}/scenarios/test_heading.cmake")
    add_test(NAME derivatives-yaw-rate COMMAND test_derivatives yaw-rate)
    add_test(NAME derivatives-curved-speed-limit COMMAND test_derivatives curved-speed-limit)
    if(UNIX)
        foreach(case IN ITEMS missing-terminal-boundary missing-terminal-boundary-update
                missing-boundary-endpoints missing-cost-union invalid-step-size
                invalid-initial-heading missing-comfort-acceleration nonfinite-initial-rollout)
            add_test(NAME ${case} COMMAND "${CMAKE_COMMAND}"
                    -DTEST_PROGRAM=$<TARGET_FILE:test_constraint> -DTEST_CASE=${case}
                    -P "${CMAKE_CURRENT_SOURCE_DIR}/test_expect_abort.cmake")
        endforeach()
    endif()
endif()
