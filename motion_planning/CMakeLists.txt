add_library(motion_planning STATIC
        basic_constraint/basic_constraint.cpp
        model/smooth_kappa_model.cc
        constraints/constraints.cpp
        cost_functions/cost_terms.cpp
        adaptive_weight.cpp
        model/mix_model.cc)
target_link_libraries(motion_planning PUBLIC optimizer_common)
