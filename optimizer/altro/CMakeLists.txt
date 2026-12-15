add_library(projection_solver STATIC polished_altro/projection_solver.cc)
target_include_directories(projection_solver PUBLIC "${PROJECT_SOURCE_DIR}")
target_link_libraries(projection_solver PUBLIC Eigen3::Eigen PRIVATE qdldlstatic)

add_library(altro_solver STATIC
        alilqr_solver.cpp
        ilqr_process.cpp
        polished_altro/altro_solver.cpp)
target_link_libraries(altro_solver PUBLIC optimizer_common projection_solver)
