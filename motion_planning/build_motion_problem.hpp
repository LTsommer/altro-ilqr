#pragma once

#include "optimizer/common/solver_config.hpp"
#include "motion_planning/term_registry.hpp"
#include "common/math_utils.h"
#include "common/frenet_coordinate/frenet_coordinate_system.h"
#include "common/math/vec2d.h"
#include "motion_planning/model/mix_model.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace altro {

struct MotionPlanningStart {
    Vec2d position;
    double curvature;
    double speed;
};

namespace detail {

template<class ConstraintFactory>
struct ResolvedConstraint {
    ConstraintFactory make;
    double dual;
    double penalty;
};

template<unsigned StateDim, unsigned ControlDim>
bool ResolveCostsAndConstraints(
        const SolverSettings &settings,
        const SolverTermRegistry<StateDim, ControlDim> &registry,
        const std::string &config_path,
        std::vector<typename SolverTermRegistry<StateDim, ControlDim>::AddCost>
                &costs,
        std::vector<ResolvedConstraint<
                typename SolverTermRegistry<StateDim,
                                            ControlDim>::ConstraintFactory>>
                &constraints) {
    for (const std::string &name : settings.costs) {
        const auto add_cost = registry.FindCost(name);
        if (!add_cost) {
            std::cerr << "Solver config " << config_path
                      << ": unsupported item '" << name << "' in 'costs'\n";
            return false;
        }
        costs.push_back(add_cost);
    }
    for (const SolverSettings::Constraint &term : settings.constraints) {
        const auto *make = registry.FindConstraint(term.name);
        if (!make) {
            std::cerr << "Solver config " << config_path
                      << ": unsupported item '" << term.name
                      << "' in 'constraints'\n";
            return false;
        }
        constraints.push_back({*make, term.dual, term.penalty});
    }
    return true;
}

// Conservative gains avoid oscillation in the initial rollout.
// Curvature per metre of offset (1/m^2).
constexpr double kInitLatGain = 0.02;
// Curvature per radian of heading error (1/m).
constexpr double kInitHeadingGain = 0.3;

inline bool InitializeTrajectory(const MotionPlanningStart &start,
                                 const FrenetCoordinateSystem &fcs,
                                 const CostTermConfig &config,
                                 const MixModel &model,
                                 MixModel::State &x0,
                                 MixModel::Controls &u0) {
    const auto &dt = config.steps;
    x0(mXPos) = start.position.x();
    x0(mYPos) = start.position.y();
    x0(mTheta) = config.yaw.front();
    x0(mKappa) = start.curvature;
    x0(mVel) = start.speed;
    x0(mAcc) = config.acceleration.front();
    // Initial guess: instead of all-zero controls (whose rollout keeps the initial curvature and
    // acceleration and quickly leaves the road), roll the model forward with simple tracking laws:
    //  - curvature: kappa_cmd = kappa_ref(s + v dt) - k_lat * l - k_heading * (theta - theta_ref),
    //    clamped to the curvature limits, reached in one step through kappa_dot;
    //  - speed: follow the reference speed, capped by what the lateral-acceleration limit allows
    //    on the upcoming curvature, through an acceleration command and the jerk control,
    //    both clamped to their limits.
    const double k_lat = kInitLatGain;
    const double k_heading = kInitHeadingGain;
    constexpr double k_speed = 1.0; // 1/s
    auto clamp = [](double v, double lo, double hi) {
        return std::min(hi, std::max(lo, v));
    };
    MixModel::State x = model.PrepareInitialState(x0);
    for (int t = 0; t < static_cast<int>(dt.size()); ++t) {
        Vec2d sl;
        (void)fcs.CartCoord2FrenetCoord(Vec2d(x(mXPos), x(mYPos)), sl);
        const double s_next = std::min(sl.x() + std::max(x(mVel), 0.0) * dt[t],
                                       fcs.s_length());
        const double kappa_ref = fcs.GetRefCurveCurvature(s_next);
        const double heading_err =
                AngleDifference(x(mTheta), fcs.GetRefCurveHeading(sl.x()));
        const double kappa_cmd =
                clamp(kappa_ref - k_lat * sl.y() - k_heading * heading_err,
                      config.kappa_min,
                      config.kappa_max);
        double v_ref = config.velocity[std::min(
                t + 1, static_cast<int>(config.velocity.size()) - 1)];
        v_ref = std::min(v_ref,
                         std::sqrt(config.lat_acc_max /
                                   std::max(std::fabs(kappa_ref), 1e-6)));
        const double acc_cmd = clamp(
                k_speed * (v_ref - x(mVel)), config.acc_min, config.acc_max);
        u0[t](mDotKappa) = (kappa_cmd - x(mKappa)) / dt[t];
        u0[t](mJerk) = clamp(
                (acc_cmd - x(mAcc)) / dt[t], config.jerk_min, config.jerk_max);
        x = model.ForwardCalculation(x, u0[t], dt[t]);
        if (!x.allFinite()) {
            std::cerr << "Invalid motion-planning initial guess at step " << t
                      << '\n';
            return false;
        }
    }
    return true;
}

} // namespace detail

// For motion planning, BuildScene() also prepares the arc-length-indexed
// boundaries and speed limits. config.steps contains time increments (dt).
// SpeedLimitBySConstraint borrows fcs, so the scene must keep it alive through
// the caller's Solve() (step 7).
inline std::unique_ptr<SolverTermRegistry<6, 2>::Problem> BuildMotionProblem(
        const SolverBuildOptions &options,
        const CostTermConfig &scene_config,
        const MotionPlanningStart &start,
        const FrenetCoordinateSystem &fcs,
        const std::vector<double> &speed_limit_s,
        const std::vector<double> &speed_limit_v,
        MixModel::State &x0,
        MixModel::Controls &u0,
        ProjectionMethod *projection = nullptr) {
    // 1. Get the term registry for this model.
    const auto registry =
            MotionPlanningTermRegistry(fcs, speed_limit_s, speed_limit_v);
    using Registry = SolverTermRegistry<6, 2>;
    using Problem = Registry::Problem;

    // 2. Load and validate the ordered term lists and tuning.
    using ConstraintValues = ConstraintValue<double, 6, 2, Inequality>;
    assert(!scene_config.steps.empty());
    SolverConfig file(options.config_path);
    const std::optional<SolverSettings> settings =
            file.Load(scene_config, ProblemKind::MotionPlanning);
    if (!settings) {
        return nullptr;
    }
    std::vector<Registry::AddCost> costs;
    std::vector<detail::ResolvedConstraint<Registry::ConstraintFactory>>
            constraints;
    if (!detail::ResolveCostsAndConstraints(
                *settings, registry, options.config_path, costs, constraints)) {
        return nullptr;
    }
    const auto &config = settings->tuning;
    const auto &steps = config.steps;

    // 3. Build the OCP, create the registered terms, and set duals and penalties.
    auto problem = std::make_unique<Problem>();
    problem->set_config(config);
    problem->SetCostUnion(std::make_unique<CostUnion<double, 6, 2>>(config));
    for (const Registry::AddCost add_cost : costs) {
        add_cost(*problem);
    }
    for (const auto &constraint : constraints) {
        auto constraint_values =
                std::make_unique<ConstraintValues>(steps.size());
        constraint_values->LoadConstraint(constraint.make(config));
        constraint_values->set_dual(constraint.dual);
        constraint_values->set_penalty(constraint.penalty);
        problem->AddIneqConstraint(std::move(constraint_values));
    }

    auto model = std::make_unique<MixModel>();
    const MixModel &initial_model = *model;
    problem->set_model(std::move(model));
    const auto &cost_union = *problem->cost_union_ptr();
    std::cout << "Nums of Inequality Constraints: "
              << cost_union.immutable_ineq_constraints().size() << "\n";
    std::cout << "Nums of Equality Constraints: "
              << cost_union.immutable_eq_constraints().size() << "\n";
    std::cout << "all cost functions, constraints and forward "
                 "model are "
                 "loaded\n";

    // 4. Initialize x0 and u0 with the same tuned configuration as the OCP.
    MixModel::State initial_state;
    MixModel::Controls initial_controls(steps.size(), MixModel::Control::Zero());
    if (!detail::InitializeTrajectory(start,
                                      fcs,
                                      config,
                                      initial_model,
                                      initial_state,
                                      initial_controls)) {
        return nullptr;
    }
    assert(initial_controls.size() == steps.size());

    if (projection != nullptr) {
        *projection = options.projection_override.value_or(settings->projection_method);
    }
    x0 = std::move(initial_state);
    u0 = std::move(initial_controls);
    return problem;
}

} // namespace altro
