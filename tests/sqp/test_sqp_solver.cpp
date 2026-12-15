#include <cstdlib>
#include <iostream>
#include <limits>
#include <sstream>

#include "examples/scenarios/mp_scene.hpp"
#include "motion_planning/constraints/constraints.hpp"
#include "optimizer/qp/primal_dual_ipm/primal_dual_ipm_solver.h"
#include "optimizer/qp/hpipm_solver/hpipm_solver.h"
#include "optimizer/sqp/sqp_solver.h"
#include "optimizer/sqp/ocp_qp_builder.h"

using namespace sqp;
void Require(bool condition, const char *message) {
    if (!condition) {
        std::cerr << message << '\n';
        std::exit(EXIT_FAILURE);
    }
}

// Hold geometry, initial state and nominal controls fixed when only perception changes.
void CheckBoundaryPairs() {
    using altro::ObstacleType;
    auto fixture = [](ObstacleType type, double marking) {
        std::srand(1);
        return altro::BuildScene(
                {"typed", 8.0, {1.2}, {0.8, type}, {}, marking, 0.0},
                "adaptive");
    };
    const auto baseline = fixture(ObstacleType::Unknown, 0.0);
    Require(baseline.has_value(), "missing baseline scene");
    const auto &base = baseline->config;
    Require(baseline->geometry.min_obstacle_clearance == 0.15,
            "static swept minimum");
    Require(base.bound_target_l[10] < 0 && base.bound_target_l[20] > 0,
            "reference must move away from either obstacle");
    Require(base.bound_s[10] - base.bound_s[9] < 2.0 &&
                    base.bound_s[10] - base.bound_s[8] > 2.0 &&
                    base.bound_left_safe_dist[9] >
                            base.bound_left_safe_dist[8] &&
                    std::abs(base.bound_left_safe_dist[8] - 1.1) < 1e-10,
            "two metre approach");
    double previous = 0;
    for (auto type : {ObstacleType::FixedObject,
                      ObstacleType::Unknown,
                      ObstacleType::ParkedVehicle,
                      ObstacleType::TwoWheeler,
                      ObstacleType::Pedestrian}) {
        auto scene = fixture(type, 0.45);
        Require(scene.has_value(), "missing typed scene");
        const auto &c = scene->config;
        Require(c.bound_left_safe_dist == base.bound_left_safe_dist &&
                        c.bound_right_safe_dist == base.bound_right_safe_dist &&
                        c.bound_right_safe_dist[20] >= 1.15 &&
                        c.bound_left_safe_dist[10] >= 1.15,
                "type or paint changed hard geometry");
        Require(c.bound_left_comfort_dist[20] >
                                base.bound_left_comfort_dist[20] &&
                        c.bound_right_comfort_dist[20] > previous,
                "side-specific comfort");
        previous = c.bound_right_comfort_dist[20];
        Require(scene->speed_limit_v == baseline->speed_limit_v,
                "type changed speed profile");
    }
    auto impossible = altro::kMpScenarios[0];
    impossible.left.inset = 1.4; // width 2.2 < 2.0 + 0.15 + 0.10
    std::ostringstream diagnostics;
    auto *previous_buffer = std::cerr.rdbuf(diagnostics.rdbuf());
    const auto rejected = altro::BuildScene(impossible, "adaptive");
    std::cerr.rdbuf(previous_buffer);
    Require(!rejected && diagnostics.str().find(
                                 "No lateral clearance at station 10") !=
                                 std::string::npos,
            "empty hard corridor must identify the station");
    Require(!fixture(ObstacleType::Unknown, -0.1),
            "negative marking inset accepted");
    Require(!fixture(static_cast<ObstacleType>(99), 0.0),
            "invalid obstacle type accepted");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    Require(!altro::BuildPathSceneGeometry(
                    *baseline->fcs, 1.8, 1.0, {{0.0, nan, -1.8}}),
            "nonfinite obstacle point accepted");
}

int main() {
    auto built_scene = altro::BuildScene(altro::kMpScenarios[0], "fixed");
    Require(built_scene.has_value(), "default scene");
    auto &scene = *built_scene;
    altro::SolverBuildOptions options;
    options.config_path = MP_CONFIG;
    MixModel model;
    MixModel::State initial;
    MixModel::Controls u;
    auto problem = altro::BuildMotionProblem(options,
                                             scene.config,
                                             scene.start,
                                             *scene.fcs,
                                             scene.speed_limit_s,
                                             scene.speed_limit_v,
                                             initial,
                                             u);
    Require(bool(problem), "assembly");
    auto &costs = *problem->cost_union_ptr();
    MixModel::States x(u.size() + 1);
    x[0] = model.PrepareInitialState(initial);
    Require(Rollout(model, scene.config.steps, x, u), "initial rollout");
    costs.UpdateConfig(x);
    OCPQP qp;
    Require(BuildQuadraticSubproblem(model, costs, x, u, qp), "initial QP");
    Require(qp.back().cost.g.size() == 6 && qp.size() == x.size(), "terminal");
    for (size_t k = 0; k < x.size(); ++k) {
        const auto &s = qp[k];
        Require(s.cost.H.isApprox(s.cost.H.transpose()) &&
                        s.cost.H.llt().info() == Eigen::Success,
                "Hessian");
        Require(s.constraints.G.rows() > 0 &&
                        s.constraints.G.cols() == s.cost.g.size(),
                "constraints");
    }
    // The initial path reaches the exit ramp at k=14. Its local speed
    // derivative used to make the first hard QP infeasible.
    constexpr int exit_stage = 14;
    const auto &exit = qp[exit_stage];
    RawConstraintRows<double, 6, 2> rows;
    int speed = -1;
    for (const auto &term : costs.immutable_ineq_constraints()) {
        if (term->GetTypeIndex() == typeid(SpeedLimitBySConstraint)) {
            speed = static_cast<int>(rows.size());
        }
        Require(term->RawConstraints(
                        exit_stage, x[exit_stage], u[exit_stage], rows),
                "raw rows");
    }
    Require(speed >= 0 && static_cast<size_t>(speed) < rows.size() &&
                    rows[speed].gx.head<2>().norm() > 1.0,
            "exit ramp fixture");
    Require(exit.cost.g.size() == 8 &&
                    exit.constraints.G.rows() == static_cast<int>(rows.size()),
            "hard rows");
    Require(exit.constraints.G.row(speed).transpose().isApprox(
                    Eigen::VectorXd::Unit(8, mVel)) &&
                    std::abs(exit.constraints.upper[speed] + rows[speed].g) <
                            1e-8,
            "speed-only upper bound");
    const double initial_cap =
            exit.constraints.upper[speed] + x[exit_stage](mVel);
    Require(HPIPMSolver().Solve(qp).converged() &&
                    PrimalDualIPMSolver().Solve(qp).converged(),
            "initial hard QP");
    // Independent central differences on an interior stage, with frozen references.
    const int t = 7;
    const auto &s = qp[t];
    const double eps = 1e-6;
    for (int j = 0; j < 8; ++j) {
        const Eigen::VectorXd d = eps * Eigen::VectorXd::Unit(8, j);
        auto eval = [&](double sign) {
            auto xx = x;
            auto uu = u;
            xx[t] += sign * d.head(6);
            uu[t] += sign * d.tail(2);
            TrajectoryEvaluation evaluation;
            Require(EvaluateTrajectory(costs, xx, uu, evaluation),
                    "perturbed trajectory");
            return evaluation.cost;
        };
        const double derivative =
                kQPObjectiveScale * (eval(1) - eval(-1)) / (2 * eps);
        Require(std::abs(derivative - s.cost.g[j]) < 1e-4, "cost gradient");
        auto forward = [&](double sign) {
            return model.ForwardCalculation(x[t] + sign * d.head(6),
                                            u[t] + sign * d.tail(2),
                                            scene.config.steps[t]);
        };
        const Eigen::VectorXd df =
                model.StateDifference(forward(1), forward(-1)) / (2 * eps);
        Require(df.isApprox(
                        j < 6 ? s.dynamics.A.col(j) : s.dynamics.B.col(j - 6),
                        1e-5),
                "dynamics");
    }
    // Solve, then submit exactly the same final hard QP to both implementations.
    const auto initial_controls = u;
    SQPSolver solver(std::move(problem), QPSolverType::HPIPM);
    solver.Solve(initial, initial_controls, x, u);
    TrajectoryEvaluation evaluation;
    Require(solver.solver_status() == SQPSolverStatus::Converged &&
                    EvaluateTrajectory(costs, x, u, evaluation) &&
                    evaluation.max_violation < 1e-5,
            "convergence");
    Require(altro::ValidateSolvedPath(scene.geometry, x, false),
            "independent path check");
    Require(BuildQuadraticSubproblem(model, costs, x, u, qp), "final QP");
    const double new_cap =
            qp[exit_stage].constraints.upper[speed] + x[exit_stage](mVel);
    Require(initial_cap > 6.0 && std::abs(new_cap - 5.0) < 1e-6,
            "cap follows actual station");
    auto trial = x;
    trial[exit_stage](mVel) = 5.5;
    Require(EvaluateTrajectory(costs, trial, u, evaluation) &&
                    evaluation.max_violation >= 0.49999,
            "trial rechecks true speed bound");
    const auto a = HPIPMSolver().Solve(qp);
    const auto b = PrimalDualIPMSolver().Solve(qp);
    Require(a.converged() && b.converged(), "real QP");
    for (size_t k = 0; k < qp.size(); ++k) {
        const auto &q = qp[k];
        for (const auto *step : {&a, &b}) {
            Require((q.constraints.G * step->stage_delta[k] -
                     q.constraints.upper)
                                    .maxCoeff() < 1e-6,
                    "linearized bounds");
            if (k < u.size()) {
                const Eigen::VectorXd dx =
                        q.dynamics.A * step->stage_delta[k].head(6) +
                        q.dynamics.B * step->stage_delta[k].tail(2);
                Require((dx - step->stage_delta[k + 1].head(6)).norm() < 1e-6,
                        "QP dynamics");
            }
        }
        Require((a.stage_delta[k] - b.stage_delta[k]).norm() < 1e-3,
                "QP disagreement");
    }
    // A fixed initial speed above its cap cannot be repaired by any control.
    auto bad = x;
    bad[0](mVel) = 18.0;
    std::ostringstream diagnostics;
    auto *previous_buffer = std::cerr.rdbuf(diagnostics.rdbuf());
    OCPQP rejected;
    const bool accepted =
            BuildQuadraticSubproblem(model, costs, bad, u, rejected);
    std::cerr.rdbuf(previous_buffer);
    Require(!accepted && rejected.empty() &&
                    diagnostics.str().find("speed cap at stage 0") !=
                            std::string::npos,
            "construction must identify the conflicting stage");
    // The speed projection caches its previous station. Compare runs
    // starting with the same projection history, not a cold and a warm OCP.
    const auto first_run = solver.stats();
    MixModel::States repeated_states;
    MixModel::Controls repeated_controls;
    solver.Solve(initial, initial_controls, repeated_states, repeated_controls);
    Require(solver.solver_status() == SQPSolverStatus::Converged &&
                    solver.stats().trace.size() == first_run.trace.size() &&
                    solver.stats().iterations == first_run.iterations &&
                    solver.stats().ipm_iterations == first_run.ipm_iterations,
            "per-solve iteration counters");
    solver.Solve(initial, initial_controls, x, u);
    Require(solver.solver_status() == SQPSolverStatus::Converged &&
                    repeated_states == x && repeated_controls == u,
            "repeated solve with identical projection history");
    auto short_controls = initial_controls;
    short_controls.pop_back();
    Require(!EvaluateTrajectory(costs, x, short_controls, evaluation) &&
                    !BuildQuadraticSubproblem(
                            model, costs, x, short_controls, rejected),
            "invalid trajectory dimensions accepted");
    solver.Solve(initial, short_controls, x, u);
    Require(solver.solver_status() == SQPSolverStatus::InvalidInput &&
                    x.empty() && u.empty() && solver.stats().trace.empty(),
            "failed initialization retained previous output");
    auto invalid = initial_controls;
    invalid.front()(mJerk) = std::numeric_limits<double>::quiet_NaN();
    solver.Solve(initial, invalid, x, u);
    Require(solver.solver_status() ==
                            SQPSolverStatus::InvalidInitialTrajectory &&
                    x.empty() && u.empty(),
            "nonfinite rollout accepted");
    solver.Solve(bad.front(), initial_controls, x, u);
    Require(solver.solver_status() == SQPSolverStatus::QPBuildFailed &&
                    solver.stats().ipm_iterations == 0,
            "inconsistent cap reached the QP solver");
    CheckBoundaryPairs();
    return 0;
}
