add_library(motion_sqp
        sqp_solver.cpp
        trajectory_evaluation.cpp
        ocp_qp_builder.cpp)
target_link_libraries(motion_sqp PUBLIC qp_backends motion_planning)
