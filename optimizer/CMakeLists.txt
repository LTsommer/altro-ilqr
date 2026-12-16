add_library(optimizer_common STATIC
        common/cost_calc.cpp
        common/solver_config.cpp
        common/constraint_definition/constraint.cpp
        common/constraint_definition/constraint_formulation.cpp
        common/constraint_definition/constraint_values.cpp
        common/cost_function/cost_terms.cpp)
target_link_libraries(optimizer_common PUBLIC planning_common)

add_subdirectory(altro)
add_subdirectory(qp)
add_subdirectory(sqp)
