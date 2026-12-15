add_library(planning_common STATIC
        frenet_coordinate/cartesian_coordinate_system.cc
        frenet_coordinate/frenet_coordinate_system.cc
        math/aabox2d.cc
        math/box2d.cc
        math/line_segment2d.cc
        math/polygon2d.cc
        math/spline.cc
        math/vec2d.cc)
target_include_directories(planning_common PUBLIC "${PROJECT_SOURCE_DIR}")
target_link_libraries(planning_common PUBLIC Eigen3::Eigen)
