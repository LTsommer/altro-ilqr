#include "optimizer/sqp/sqp_solver.h"

#include "optimizer/qp/hpipm_solver/hpipm_solver.h"
#include "optimizer/qp/primal_dual_ipm/primal_dual_ipm_solver.h"
#include "optimizer/sqp/ocp_qp_builder.h"

#include <algorithm>
#include <chrono>
#include <iostream>

namespace sqp {
namespace {
constexpr int kMaxIterations = 60;
constexpr double kConstraintTolerance = 1e-5;
constexpr double kStepTolerance = 1e-3;
constexpr double kMinStepSize = 1.0 / 4096;
constexpr double kArmijoCoefficient = 1e-4;
using Clock = std::chrono::steady_clock;

double ElapsedMilliseconds(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start)
            .count();
}

struct PredictedChange {
    double linear = 0.0;
    double quadratic = 0.0;
    double step_norm = 0.0;
};

PredictedChange EvaluateDirection(const OCPQP &qp,
                                  const QPSolution &direction) {
    PredictedChange change;
    for (size_t t = 0; t < qp.size(); ++t) {
        const auto &cost = qp[t].cost;
        const auto &delta = direction.stage_delta[t];
        change.linear += cost.g.dot(delta);
        change.quadratic += 0.5 * delta.dot(cost.H * delta);
        change.step_norm =
                std::max(change.step_norm, delta.lpNorm<Eigen::Infinity>());
    }
    return change;
}

// A hard QP step predicts zero remaining constraint violation. Raise the
// L1 penalty only when the predicted cost increase would prevent descent.
double UpdateMeritPenalty(const PredictedChange &change,
                          double violation,
                          double penalty) {
    if (violation > 1e-8) {
        return std::max(penalty,
                        (change.linear + change.quadratic) / (0.9 * violation));
    }
    return penalty;
}
} // namespace

std::string SQPSolverStatusName(SQPSolverStatus status, int qp_status_code) {
    switch (status) {
        case SQPSolverStatus::Unsolved:
            return "unsolved";
        case SQPSolverStatus::Converged:
            return "ok";
        case SQPSolverStatus::MaxIterationReached:
            return "iteration_limit";
        case SQPSolverStatus::ReferenceMatchFailed:
            return "match_failed";
        case SQPSolverStatus::QPSolveFailed:
            return "qp_" + std::to_string(qp_status_code);
        case SQPSolverStatus::LineSearchFailed:
            return "line_search_failed";
        case SQPSolverStatus::FeasibleStalled:
            return "feasible_stalled";
        case SQPSolverStatus::InvalidInput:
            return "invalid_input";
        case SQPSolverStatus::InvalidInitialTrajectory:
            return "invalid_initial_trajectory";
        case SQPSolverStatus::EvaluationFailed:
            return "evaluation_failed";
        case SQPSolverStatus::QPBuildFailed:
            return "qp_build_failed";
    }
    std::cerr << "Unknown SQP status " << static_cast<int>(status) << '\n';
    return "unknown";
}

SQPSolver::SQPSolver(std::unique_ptr<ProblemType> &&problem,
                     QPSolverType solver_type)
    : problem_(std::move(problem)), solver_type_(solver_type) {}

void SQPSolver::Solve(const State &x0,
                      const Controls &u0,
                      States &x_res_seq,
                      Controls &u_res_seq) {
    const auto start = Clock::now();
    status_ = SQPSolverStatus::Unsolved;
    stats_ = {};
    const auto &model = *problem().model();
    const auto &steps = problem().cost_union().config().steps;
    const auto fail_initialization = [&](SQPSolverStatus status) {
        status_ = status;
        x_res_seq.clear();
        u_res_seq.clear();
        stats_.solve_time_ms = ElapsedMilliseconds(start);
    };
    if (u0.size() != steps.size()) {
        std::cerr << "Expected one control per time step, got " << u0.size()
                  << " controls and " << steps.size() << " steps\n";
        fail_initialization(SQPSolverStatus::InvalidInput);
        return;
    }
    SQPSolverState state(model.PrepareInitialState(x0), u0);
    if (!Rollout(model, steps, state.x_seq, state.u_seq)) {
        const auto invalid = std::find_if(
                state.x_seq.begin(), state.x_seq.end(), [](const State &x) {
                    return !x.allFinite();
                });
        std::cerr << "Invalid initial rollout at stage "
                  << (invalid - state.x_seq.begin()) << '\n';
        fail_initialization(SQPSolverStatus::InvalidInitialTrajectory);
        return;
    }
    status_ = GenerateTrajectory(state, start);
    x_res_seq = std::move(state.x_seq);
    u_res_seq = std::move(state.u_seq);
    stats_.solve_time_ms = ElapsedMilliseconds(start);
}

SQPSolverStatus SQPSolver::GenerateTrajectory(SQPSolverState &state,
                                              Clock::time_point start) {
    const auto &model = *problem().model();
    auto &costs = *problem().cost_union_ptr();
    // Warm starts are confined to consecutive QPs in this solve.
    HPIPMSolver hpipm_solver;
    PrimalDualIPMSolver primal_dual_solver;
    for (int iter = 0; iter <= kMaxIterations; ++iter) {
        // Match the accepted trajectory once per SQP iteration. The QP and
        // all line-search trials share these references until a step is accepted.
        if (!costs.MatchConstraints(state.x_seq)) {
            return SQPSolverStatus::ReferenceMatchFailed;
        }
        costs.RefreshCostReferences();
        if (iter == 0) {
            ScaleInitialCosts(costs, state.x_seq, state.u_seq);
        }
        if (!EvaluateTrajectory(
                    costs, state.x_seq, state.u_seq, state.evaluation)) {
            return SQPSolverStatus::EvaluationFailed;
        }
        stats_.trace.push_back(
                {iter, ElapsedMilliseconds(start), state.evaluation});
        if (iter == kMaxIterations) {
            break;
        }
        ++stats_.iterations;
        auto timer = Clock::now();
        OCPQP qp;
        const bool built = BuildQuadraticSubproblem(
                model, costs, state.x_seq, state.u_seq, qp);
        stats_.build_time_ms += ElapsedMilliseconds(timer);
        if (!built) {
            return SQPSolverStatus::QPBuildFailed;
        }

        timer = Clock::now();
        const auto direction = solver_type_ == QPSolverType::HPIPM
                                       ? hpipm_solver.Solve(qp)
                                       : primal_dual_solver.Solve(qp);
        stats_.qp_time_ms += ElapsedMilliseconds(timer);
        stats_.ipm_iterations += direction.iterations;
        stats_.qp_status_code = direction.status_code;
        if (!direction.converged()) {
            return SQPSolverStatus::QPSolveFailed;
        }

        const auto change = EvaluateDirection(qp, direction);
        const bool feasible =
                state.evaluation.max_violation <= kConstraintTolerance;
        if (feasible && change.step_norm <= kStepTolerance) {
            return SQPSolverStatus::Converged;
        }
        const double violation = state.evaluation.l1_violation;
        state.penalty = UpdateMeritPenalty(change, violation, state.penalty);
        timer = Clock::now();
        const auto result = LineSearch(
                direction, change.linear - state.penalty * violation, state);
        stats_.line_search_time_ms += ElapsedMilliseconds(timer);
        if (result == LineSearchResult::EvaluationFailed) {
            return SQPSolverStatus::EvaluationFailed;
        }
        if (result == LineSearchResult::Rejected) {
            return feasible ? SQPSolverStatus::FeasibleStalled
                            : SQPSolverStatus::LineSearchFailed;
        }
    }
    return SQPSolverStatus::MaxIterationReached;
}

SQPSolver::LineSearchResult SQPSolver::LineSearch(const QPSolution &direction,
                                                  double directional_derivative,
                                                  SQPSolverState &state) const {
    const auto &costs = problem().cost_union();
    const auto &model = *problem().model();
    const auto &current = state.evaluation;
    for (double alpha = 1.0; alpha >= kMinStepSize; alpha *= 0.5) {
        for (size_t t = 0; t < state.u_seq.size(); ++t) {
            const auto du =
                    direction.stage_delta[t].tail<Control::RowsAtCompileTime>();
            state.trial_controls[t] = state.u_seq[t] + alpha * du;
        }
        // The QP predicts dx using linearized dynamics. Apply only du and
        // recompute the trial states with the nonlinear vehicle model.
        if (!Rollout(model,
                     costs.config().steps,
                     state.trial_states,
                     state.trial_controls)) {
            continue;
        }
        TrajectoryEvaluation trial;
        if (!EvaluateTrajectory(
                    costs, state.trial_states, state.trial_controls, trial)) {
            return LineSearchResult::EvaluationFailed;
        }
        const double change =
                kQPObjectiveScale * (trial.cost - current.cost) +
                state.penalty * (trial.l1_violation - current.l1_violation);
        if (change < 0 &&
            change <= kArmijoCoefficient * alpha * directional_derivative) {
            state.x_seq.swap(state.trial_states);
            state.u_seq.swap(state.trial_controls);
            return LineSearchResult::Accepted;
        }
    }
    return LineSearchResult::Rejected;
}
} // namespace sqp
