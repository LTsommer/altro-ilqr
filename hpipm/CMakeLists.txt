cmake_minimum_required(VERSION 3.24)
project(sqp_mp LANGUAGES C CXX ASM)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
include(cmake/hpipm_dependencies.cmake)
add_subdirectory(../altro altro)

add_library(qp_backends
        ocp_qp/ocp_qp.cpp
        hpipm_solver/hpipm_solver.cpp
        hpipm_solver/hpipm_constraint.cpp
        primal_dual_ipm/primal_dual_ipm_solver.cpp
        primal_dual_ipm/riccati_solver.cpp)
target_include_directories(qp_backends PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_include_directories(qp_backends SYSTEM PUBLIC "${EIGEN3_INCLUDE_DIR}")
target_link_libraries(qp_backends PRIVATE hpipm)

add_library(motion_sqp
        sqp/sqp_solver.cpp
        sqp/trajectory_evaluation.cpp
        sqp/ocp_qp_builder.cpp)
target_link_libraries(motion_sqp PUBLIC qp_backends altro_solver)

add_executable(sqp_mp motion_planning.cpp common/solver_comparison.cpp)
target_link_libraries(sqp_mp PRIVATE motion_sqp path_validation)
configure_file(../altro/config/mp.conf mp.conf COPYONLY)
target_compile_definitions(sqp_mp PRIVATE MP_CONFIG="${CMAKE_CURRENT_BINARY_DIR}/mp.conf")

enable_testing()
add_executable(test_solvers tests/test_ocp_qp_solver.cpp)
target_link_libraries(test_solvers PRIVATE qp_backends)
add_test(NAME qp_backends COMMAND test_solvers)
add_executable(test_motion tests/test_sqp_solver.cpp)
target_link_libraries(test_motion PRIVATE motion_sqp path_validation)
target_compile_definitions(test_motion PRIVATE MP_CONFIG="${CMAKE_CURRENT_BINARY_DIR}/mp.conf")
add_test(NAME sqp_motion COMMAND test_motion)
foreach(backend IN ITEMS official native)
    add_test(NAME sqp_${backend} COMMAND sqp_mp ${backend} default adaptive
             "${CMAKE_CURRENT_BINARY_DIR}/results/${backend}")
    set_tests_properties(sqp_${backend} PROPERTIES PASS_REGULAR_EXPRESSION "ok cost=.*geometry=1")
endforeach()
add_test(NAME sqp_cli_errors
        COMMAND "${CMAKE_COMMAND}" "-DSQP_MP=$<TARGET_FILE:sqp_mp>"
                -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_solver_cli.cmake")
