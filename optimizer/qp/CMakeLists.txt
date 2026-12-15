add_library(qp_backends
        ocp_qp/ocp_qp.cpp
        hpipm_solver/hpipm_solver.cpp
        hpipm_solver/hpipm_constraint.cpp
        primal_dual_ipm/primal_dual_ipm_solver.cpp
        primal_dual_ipm/riccati_solver.cpp)
target_include_directories(qp_backends PUBLIC ${PROJECT_SOURCE_DIR})
target_link_libraries(qp_backends PUBLIC Eigen3::Eigen PRIVATE hpipm)
