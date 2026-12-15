#pragma once

#include "optimizer/altro/polished_altro/altro_solver.hpp"
#include "motion_planning/build_motion_problem.hpp"
#include "motion_planning/model/smooth_kappa_model.h"

namespace altro {

struct CurvatureStart {
    Vec2d position;
    double curvature;
    double curvature_rate;
};

namespace detail {

inline bool InitializeTrajectory(const CurvatureStart &start,
                                 const FrenetCoordinateSystem &fcs,
                                 const CostTermConfig &config,
                                 const SmoothKappaModel &model,
                                 SmoothKappaModel::State &x0,
                                 SmoothKappaModel::Controls &u0) {
    const auto &ds = config.steps;
    x0(kXPos) = start.position.x();
    x0(kYPos) = start.position.y();
    x0(kTheta) = config.yaw.front();
    x0(kKappa) = start.curvature;
    x0(kDkappa) = start.curvature_rate;
    // Initial guess: instead of all-zero controls (whose rollout keeps the initial curvature and
    // quickly leaves the road), roll the model forward with a simple curvature-tracking law so the
    // starting trajectory already follows the reference line:
    //     kappa_cmd = kappa_ref(s + ds) - k_lat * l - k_heading * (theta - theta_ref)
    // where (s, l) is the Frenet projection of the current position. kappa is steered towards
    // kappa_cmd over two steps through dkappa and the control ddkappa.
    const double k_lat = kInitLatGain;
    const double k_heading = kInitHeadingGain;
    SmoothKappaModel::State x = model.PrepareInitialState(x0);
    for (int t = 0; t < static_cast<int>(ds.size()); ++t) {
        Vec2d sl;
        (void)fcs.CartCoord2FrenetCoord(Vec2d(x(kXPos), x(kYPos)), sl);
        const double s_next = std::min(sl.x() + ds[t], fcs.s_length());
        const double heading_err =
                AngleDifference(x(kTheta), fcs.GetRefCurveHeading(sl.x()));
        const double kappa_cmd = fcs.GetRefCurveCurvature(s_next) -
                                 k_lat * sl.y() - k_heading * heading_err;
        const double dkappa_des = (kappa_cmd - x(kKappa)) / (2.0 * ds[t]);
        u0[t](kDDkappa) = std::min(
                config.u_max[t],
                std::max(config.u_min[t], (dkappa_des - x(kDkappa)) / ds[t]));
        x = model.ForwardCalculation(x, u0[t], ds[t]);
        if (!x.allFinite()) {
            std::cerr << "Invalid curvature-tracking initial guess at step "
                      << t << '\n';
            return false;
        }
    }
    return true;
}

} // namespace detail

// Before calling BuildALTROSolver(), use BuildScene() to prepare the
// constraint boundaries, reference trajectory, starting conditions, and
// Frenet reference. For curvature smoothing, config.steps contains arc
// length increments (ds).
inline std::unique_ptr<ALTROSolver<double, 5, 1>> BuildALTROSolver(
        const SolverBuildOptions &options,
        const CostTermConfig &scene_config,
        const CurvatureStart &start,
        const FrenetCoordinateSystem &fcs,
        SmoothKappaModel::State &x0,
        SmoothKappaModel::Controls &u0) {
    // 1. Get the term registry for this model.
    const auto registry = CurvatureTermRegistry();
    using Registry = SolverTermRegistry<5, 1>;
    using Problem = Registry::Problem;

    // 2. Load and validate the ordered term lists and tuning.
    using Solver = ALTROSolver<double, 5, 1>;
    using ConstraintValues = ConstraintValue<double, 5, 1, Inequality>;
    assert(!scene_config.steps.empty());
    SolverConfig file(options.config_path);
    const std::optional<SolverSettings> settings =
            file.Load(scene_config, ProblemKind::Curvature);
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
    problem->SetCostUnion(std::make_unique<CostUnion<double, 5, 1>>(config));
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

    auto model = std::make_unique<SmoothKappaModel>();
    const SmoothKappaModel &initial_model = *model;
    problem->set_model(std::move(model));
    std::cout << "all cost functions and forward model are loaded\n";

    // 4. Initialize x0 and u0 with the same tuned configuration as the OCP.
    Solver::State initial_state;
    Solver::Controls initial_controls(steps.size(), Solver::Control::Zero());
    if (!detail::InitializeTrajectory(start,
                                      fcs,
                                      config,
                                      initial_model,
                                      initial_state,
                                      initial_controls)) {
        return nullptr;
    }
    assert(initial_controls.size() == steps.size());

    // 5. Construct the solver and apply the selected projection method.
    auto solver = std::make_unique<Solver>(std::move(problem), steps);
    solver->set_print_summary(options.print_summary);
    solver->set_update_config(options.update_config);
    solver->set_projection_method(
            options.projection_override.value_or(settings->projection_method));

    x0 = std::move(initial_state);
    u0 = std::move(initial_controls);
    return solver;
}

inline std::unique_ptr<ALTROSolver<double, 6, 2>> BuildALTROSolver(
        const SolverBuildOptions &options,
        const CostTermConfig &scene_config,
        const MotionPlanningStart &start,
        const FrenetCoordinateSystem &fcs,
        const std::vector<double> &speed_limit_s,
        const std::vector<double> &speed_limit_v,
        MixModel::State &x0,
        MixModel::Controls &u0) {
    ProjectionMethod projection;
    auto problem = BuildMotionProblem(options, scene_config, start, fcs,
                                      speed_limit_s, speed_limit_v, x0, u0, &projection);
    if (!problem) {
        return nullptr;
    }
    // 5. Construct the solver and apply the selected projection method.
    const auto &steps = problem->cost_union().config().steps;
    auto solver = std::make_unique<ALTROSolver<double, 6, 2>>(std::move(problem), steps);
    solver->set_print_summary(options.print_summary);
    solver->set_update_config(options.update_config);
    solver->set_projection_method(projection);
    return solver;
}

} // namespace altro
