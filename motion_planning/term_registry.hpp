#pragma once

#include "optimizer/common/solver_term_registry.hpp"
#include "motion_planning/basic_constraint/basic_constraint.hpp"
#include "optimizer/common/cost_function/cost_terms.h"
#include "motion_planning/constraints/constraints.hpp"
#include "motion_planning/cost_functions/cost_terms.hpp"

namespace altro {

inline SolverTermRegistry<5, 1> CurvatureTermRegistry() {
    using Problem = SolverTermRegistry<5, 1>::Problem;
    return {
            {
                    {"offset",
                     detail::AddRegisteredCost<OffsetCostFunc<double, 5, 1>,
                                               Problem>},
                    {"curvature",
                     detail::AddRegisteredCost<CurvatureCostFunc<double, 5, 1>,
                                               Problem>},
                    {"lateral_comfort",
                     detail::AddRegisteredCost<
                             LateralComfortCostFunc<double, 5, 1>,
                             Problem>},
                    {"comfort_dist",
                     detail::AddRegisteredCost<
                             ComfortDistanceCostFunc<double, 5, 1>,
                             Problem>},
            },
            {
                    {"safe",
                     detail::MakeConstraint<SafeConstraint<double, 5, 1>>},
                    {"control",
                     detail::MakeConstraint<ControlConstraint<double, 5, 1>>},
                    {"heading",
                     detail::MakeConstraint<HeadingConstraint<double, 5, 1>>},
                    {"kappa",
                     detail::MakeConstraint<KappaConstraint<double, 5, 1>>},
            },
    };
}

// Scene data must outlive factory use. SpeedLimitBySConstraint copies the
// limit samples and borrows the Frenet reference through Solve().
inline SolverTermRegistry<6, 2> MotionPlanningTermRegistry(
        const FrenetCoordinateSystem &fcs,
        const std::vector<double> &speed_limit_s,
        const std::vector<double> &speed_limit_v) {
    using Problem = SolverTermRegistry<6, 2>::Problem;
    return {
            {
                    {"lat_acc",
                     detail::AddRegisteredCost<CentripetalAccCostFunc,
                                               Problem>},
                    {"lat_jerk",
                     detail::AddRegisteredCost<CentripetalJerkCostFunc,
                                               Problem>},
                    {"dot_kappa",
                     detail::AddRegisteredCost<DotCurveCostFunc, Problem>},
                    {"jerk",
                     detail::AddRegisteredCost<LinearJerkCostFunc, Problem>},
                    {"offset",
                     detail::AddRegisteredCost<OffsetCostFunc<double, 6, 2>,
                                               Problem>},
                    {"lateral_offset", detail::AddRegisteredCost<RoadAxisCost<RoadAxis::Lateral>, Problem>},
                    {"terminal_lateral", detail::AddRegisteredCost<RoadAxisCost<RoadAxis::TerminalLateral>, Problem>},
                    {"progress", detail::AddRegisteredCost<RoadAxisCost<RoadAxis::Progress>, Problem>},
                    {"heading", detail::AddRegisteredCost<HeadingCostFunc, Problem>},
                    {"target_speed",
                     detail::AddRegisteredCost<TargetSpeedCostFunc, Problem>},
                    {"comfort_dist",
                     detail::AddRegisteredCost<
                             ComfortDistanceCostFunc<double, 6, 2>,
                             Problem>},
            },
            {
                    {"acc", detail::MakeConstraint<AccConstraint>},
                    {"jerk", detail::MakeConstraint<JerkConstraint>},
                    {"curve", detail::MakeConstraint<CurveConstraint>},
                    {"lat_acc",
                     detail::MakeConstraint<CentripetalAccConstraint>},
                    {"lat_jerk",
                     detail::MakeConstraint<CentripetalJerkConstraint>},
                    {"safe",
                     detail::MakeConstraint<SafeConstraint<double, 6, 2>>},
                    {"heading", detail::MakeConstraint<HeadingDiffConstraint>},
                    {"vel", detail::MakeConstraint<VelConstraint>},
                    {"speed_limit",
                     [&fcs, &speed_limit_s, &speed_limit_v](
                             const CostTermConfig &config) {
                         return std::make_unique<SpeedLimitBySConstraint>(
                                 config, &fcs, speed_limit_s, speed_limit_v);
                     }},
            },
    };
}

} // namespace altro
