set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")

add_executable(test_constraint altro/test_constraint.cpp)
# Keep the existing executable name. CTest reserves the build target 'test'.
set_target_properties(test_constraint PROPERTIES OUTPUT_NAME test)
target_link_libraries(test_constraint PRIVATE altro_solver motion_planning)

add_executable(test_projection altro/test_projection.cpp)
target_link_libraries(test_projection PRIVATE projection_solver)

add_executable(test_derivatives motion_planning/test_derivatives.cpp)
target_link_libraries(test_derivatives PRIVATE motion_planning)

add_executable(test_box_polygon_conversion motion_planning/test_box_polygon_conversion.cpp)
target_link_libraries(test_box_polygon_conversion PRIVATE planning_common)
add_test(NAME box-polygon-conversion COMMAND test_box_polygon_conversion)
add_executable(test_polygon_geometry motion_planning/test_polygon_geometry.cpp)
target_link_libraries(test_polygon_geometry PRIVATE planning_common)
add_test(NAME polygon-geometry COMMAND test_polygon_geometry)
add_executable(test_path_validation motion_planning/test_path_validation.cpp)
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
            "-DMP_CONFIG=${PROJECT_SOURCE_DIR}/config/mp.conf"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/motion_planning/test_mp_default.cmake")
add_test(NAME mp-heading-contract
        COMMAND "${CMAKE_COMMAND}" "-DMP=$<TARGET_FILE:mp>"
            "-DMP_CONFIG=${CMAKE_BINARY_DIR}/bin/mp.conf"
            "-DMP_XY_CONFIG=${PROJECT_SOURCE_DIR}/config/mp_xy.conf"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/motion_planning/test_heading.cmake")
add_test(NAME derivatives-yaw-rate COMMAND test_derivatives yaw-rate)
add_test(NAME derivatives-curved-speed-limit COMMAND test_derivatives curved-speed-limit)
if(UNIX)
    foreach(case IN ITEMS missing-terminal-boundary missing-terminal-boundary-update
            missing-boundary-endpoints missing-cost-union invalid-step-size
            invalid-initial-heading missing-comfort-acceleration nonfinite-initial-rollout)
        add_test(NAME ${case} COMMAND "${CMAKE_COMMAND}"
                -DTEST_PROGRAM=$<TARGET_FILE:test_constraint> -DTEST_CASE=${case}
                -P "${CMAKE_CURRENT_SOURCE_DIR}/altro/test_expect_abort.cmake")
    endforeach()
endif()

add_executable(test_solvers qp/test_ocp_qp_solver.cpp)
target_link_libraries(test_solvers PRIVATE qp_backends)
add_test(NAME qp_backends COMMAND test_solvers)
add_executable(test_motion sqp/test_sqp_solver.cpp)
target_link_libraries(test_motion PRIVATE motion_sqp path_validation)
target_compile_definitions(test_motion PRIVATE MP_CONFIG="${CMAKE_BINARY_DIR}/bin/mp.conf")
add_test(NAME sqp_motion COMMAND test_motion)
foreach(backend IN ITEMS official native)
    add_test(NAME sqp_${backend} COMMAND sqp_mp ${backend} default adaptive
             "${CMAKE_CURRENT_BINARY_DIR}/results/${backend}")
    set_tests_properties(sqp_${backend} PROPERTIES PASS_REGULAR_EXPRESSION "ok cost=.*geometry=1")
endforeach()
add_test(NAME sqp_cli_errors
        COMMAND "${CMAKE_COMMAND}" "-DSQP_MP=$<TARGET_FILE:sqp_mp>"
                -P "${CMAKE_CURRENT_SOURCE_DIR}/sqp/test_solver_cli.cmake")
