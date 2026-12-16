#include "examples/solver_comparison.h"

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <system_error>
#include <string_view>
#include <utility>
#include <vector>

#include "optimizer/altro/polished_altro/altro_solver.hpp"
#include "examples/scenarios/mp_scene.hpp"
#include "optimizer/sqp/sqp_solver.h"
#include "optimizer/sqp/trajectory_evaluation.h"

namespace sqp {
namespace {
namespace fs = std::filesystem;
using Problem = OCPInterface<double, 6, 2>;
using Clock = std::chrono::steady_clock;

// The CLI reports backward passes for AL/ALTRO and outer iterations for SQP.
struct SolverResult {
    MixModel::States states;
    MixModel::Controls controls;
    std::string status;
    int iterations = 0;
    int ipm_iterations = 0;
    double solve_time_ms = 0;
    double qp_time_ms = 0;
    double build_time_ms = 0;
    double line_search_time_ms = 0;
    std::vector<IterationRecord> trace;
};

struct PathMetrics {
    TrajectoryEvaluation evaluation;
    double dynamics = 0;
    std::optional<altro::PathValidationFailure> failure;
    double clearance = std::numeric_limits<double>::infinity();
    double left_clearance = 0;
    double right_clearance = 0;
};

std::optional<altro::Scene> SelectScene(std::string_view name,
                                        std::string_view weights) {
    const auto &cases = altro::kMpScenarios;
    const auto scenario = std::find_if(
            std::begin(cases), std::end(cases), [&](const auto &s) {
                return s.name == name;
            });
    if (scenario == std::end(cases) ||
        (weights != "adaptive" && weights != "fixed")) {
        std::cerr << "Unknown scene or weights: " << name << ", " << weights
                  << '\n';
        return std::nullopt;
    }
    return altro::BuildScene(*scenario, weights);
}

std::unique_ptr<Problem> BuildProblem(const altro::Scene &scene,
                                      const altro::SolverBuildOptions &options,
                                      MixModel::State &x0,
                                      MixModel::Controls &u0) {
    auto problem = altro::BuildMotionProblem(options,
                                             scene.config,
                                             scene.start,
                                             *scene.fcs,
                                             scene.speed_limit_s,
                                             scene.speed_limit_v,
                                             x0,
                                             u0);
    if (!problem) {
        std::cerr << "Cannot construct motion problem\n";
    }
    return problem;
}

// Freeze the evaluator's initial cost scales before the solver modifies its own terms.
std::unique_ptr<Problem> PrepareEvaluation(
        const altro::Scene &scene, const altro::SolverBuildOptions &options) {
    MixModel::State x0;
    MixModel::Controls u0;
    auto problem = BuildProblem(scene, options, x0, u0);
    if (!problem) {
        return nullptr;
    }
    const auto &model = *problem->model();
    const auto &dt = scene.config.steps;
    MixModel::States states(dt.size() + 1);
    states.front() = model.PrepareInitialState(x0);
    if (!Rollout(model, dt, states, u0)) {
        std::cerr << "Invalid initial trajectory\n";
        return nullptr;
    }
    auto &costs = *problem->cost_union_ptr();
    if (!costs.MatchConstraints(states)) {
        std::cerr << "Cannot match initial trajectory\n";
        return nullptr;
    }
    costs.RefreshCostReferences();
    ScaleInitialCosts(costs, states, u0);
    return problem;
}

double ElapsedMilliseconds(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start)
            .count();
}

std::optional<SolverResult> SolveProblem(
        std::string_view backend,
        const altro::Scene &scene,
        const altro::SolverBuildOptions &options) {
    MixModel::State x0;
    MixModel::Controls u0;
    auto problem = BuildProblem(scene, options, x0, u0);
    if (!problem) {
        return std::nullopt;
    }
    const auto &dt = scene.config.steps;
    SolverResult result;
    result.states.resize(dt.size() + 1);
    result.controls = u0;
    if (backend == "al") {
        ALILQRSolver<double, 6, 2> solver(std::move(problem), dt);
        solver.set_update_config(options.update_config);
        solver.set_print_summary(false);
        const auto start = Clock::now();
        solver.Solve(x0, u0, result.states, result.controls);
        result.solve_time_ms = ElapsedMilliseconds(start);
        result.iterations = solver.stats().backward_calls;
        result.status = solver.solver_status() == SolverStatus::OCPSolved
                                ? "ok"
                                : "al_incomplete";
    } else if (backend == "altro") {
        ALTROSolver<double, 6, 2> solver(std::move(problem), dt);
        solver.set_update_config(options.update_config);
        solver.set_print_summary(false);
        solver.set_projection_method(altro::ProjectionMethod::Riccati);
        solver.UsePredictiveActiveSet();
        const auto start = Clock::now();
        const auto projection =
                solver.Solve(x0, u0, result.states, result.controls);
        result.solve_time_ms = ElapsedMilliseconds(start);
        result.iterations = solver.al_stats().backward_calls;
        result.status =
                projection == altro::ProjectionStatus::Converged
                        ? "ok"
                        : std::string(altro::ProjectionStatusName(projection));
    } else if (backend == "native" || backend == "official") {
        const auto type = backend == "native" ? QPSolverType::PrimalDualIPM
                                              : QPSolverType::HPIPM;
        SQPSolver solver(std::move(problem), type);
        solver.Solve(x0, u0, result.states, result.controls);
        const auto &stats = solver.stats();
        result.status = SQPSolverStatusName(solver.solver_status(),
                                            stats.qp_status_code);
        switch (solver.solver_status()) {
            case SQPSolverStatus::InvalidInput:
            case SQPSolverStatus::InvalidInitialTrajectory:
            case SQPSolverStatus::EvaluationFailed:
            case SQPSolverStatus::QPBuildFailed:
                std::cerr << "SQP failed: " << result.status << '\n';
                return std::nullopt;
            default:
                break;
        }
        result.iterations = stats.iterations;
        result.ipm_iterations = stats.ipm_iterations;
        result.solve_time_ms = stats.solve_time_ms;
        result.qp_time_ms = stats.qp_time_ms;
        result.build_time_ms = stats.build_time_ms;
        result.line_search_time_ms = stats.line_search_time_ms;
        result.trace = stats.trace;
    } else {
        std::cerr << "Unknown solver: " << backend << '\n';
        return std::nullopt;
    }
    return result;
}

std::optional<PathMetrics> CheckTrajectory(const altro::Scene &scene,
                                           Problem &evaluator,
                                           const SolverResult &result) {
    const auto &x = result.states;
    const auto &u = result.controls;
    auto &costs = *evaluator.cost_union_ptr();
    if (!costs.MatchConstraints(x)) {
        std::cerr << "Cannot match final trajectory\n";
        return std::nullopt;
    }
    costs.RefreshCostReferences();
    PathMetrics metrics;
    if (!EvaluateTrajectory(costs, x, u, metrics.evaluation)) {
        return std::nullopt;
    }

    const auto &model = *evaluator.model();
    std::vector<Vec2d> points;
    points.reserve(x.size());
    for (size_t k = 0; k < x.size(); ++k) {
        points.emplace_back(x[k][mXPos], x[k][mYPos]);
        if (k < u.size()) {
            const auto next =
                    model.ForwardCalculation(x[k], u[k], scene.config.steps[k]);
            const auto diff = model.StateDifference(next, x[k + 1]);
            metrics.dynamics =
                    std::max(metrics.dynamics, diff.lpNorm<Eigen::Infinity>());
        }
    }
    std::vector<altro::PathClearance> clearances;
    metrics.failure = altro::ValidatePath(scene.geometry, points, &clearances);
    const auto radius = scene.geometry.vehicle_radius;
    for (const auto &c : clearances) {
        metrics.clearance =
                std::min(metrics.clearance, c.center_distance - radius);
    }
    if (clearances.size() < 2) {
        std::cerr << "Missing road clearance: "
                  << (metrics.failure ? metrics.failure->reason
                                      : "incomplete geometry")
                  << '\n';
        return std::nullopt;
    }
    metrics.left_clearance = clearances[0].center_distance - radius;
    metrics.right_clearance = clearances[1].center_distance - radius;
    return metrics;
}

bool FinishOutput(std::ofstream &stream, const fs::path &path) {
    stream.close();
    if (!stream) {
        std::cerr << "Cannot write " << path << '\n';
        return false;
    }
    return true;
}

bool ExportTrajectory(const fs::path &dir,
                      const SolverResult &result,
                      const std::vector<double> &target_speed) {
    if (target_speed.size() < result.states.size()) {
        std::cerr << "Incomplete target speed profile\n";
        return false;
    }
    const auto file = dir / "trajectory.csv";
    std::ofstream path(file);
    path << std::setprecision(17);
    path << "x,y,theta,kappa,v,a,jerk,dkappa,target_v\n";
    for (size_t k = 0; k < result.states.size(); ++k) {
        for (int i = 0; i < 6; ++i) {
            path << result.states[k][i] << ',';
        }
        if (k < result.controls.size()) {
            path << result.controls[k][mJerk] << ','
                 << result.controls[k][mDotKappa];
        } else {
            path << ',';
        }
        path << ',' << target_speed[k] << '\n';
    }
    return FinishOutput(path, file);
}

bool ExportMetrics(const fs::path &dir,
                   const SolverResult &result,
                   const PathMetrics &path) {
    const auto trace_file = dir / "trace.csv";
    std::ofstream trace(trace_file);
    trace << std::setprecision(17);
    trace << "iter,ms,cost,violation\n";
    for (const auto &record : result.trace) {
        trace << record.iteration << ',' << record.elapsed_ms << ','
              << record.evaluation.cost << ','
              << record.evaluation.max_violation << '\n';
    }
    if (!FinishOutput(trace, trace_file)) {
        return false;
    }
    const auto metrics_file = dir / "metrics.csv";
    std::ofstream metrics(metrics_file);
    metrics << std::setprecision(17);
    metrics << "status,ms,cost,violation,dynamics,geometry,clearance,"
               "iterations,ipm,qp_ms,build_ms,"
               "line_ms,left_clearance,right_clearance\n"
            << result.status << ',' << result.solve_time_ms << ','
            << path.evaluation.cost << ',' << path.evaluation.max_violation
            << ',' << path.dynamics << ',' << !path.failure << ','
            << path.clearance << ',' << result.iterations << ','
            << result.ipm_iterations << ',' << result.qp_time_ms << ','
            << result.build_time_ms << ',' << result.line_search_time_ms << ','
            << path.left_clearance << ',' << path.right_clearance << '\n';
    return FinishOutput(metrics, metrics_file);
}
} // namespace

int RunSolverComparison(int argc, char **argv, const std::string &config_path) {
    if (argc != 5) {
        std::cerr << "Usage: sqp_mp al|altro|official|native SCENARIO "
                     "fixed|adaptive OUTPUT_DIR\n";
        return 1;
    }
    const auto scene = SelectScene(argv[2], argv[3]);
    if (!scene) {
        return 1;
    }
    altro::SolverBuildOptions options;
    options.config_path = config_path;
    options.update_config = true;
    auto evaluator = PrepareEvaluation(*scene, options);
    if (!evaluator) {
        return 1;
    }
    const auto result = SolveProblem(argv[1], *scene, options);
    if (!result) {
        return 1;
    }
    const auto metrics = CheckTrajectory(*scene, *evaluator, *result);
    if (!metrics) {
        return 1;
    }
    const fs::path dir = argv[4];
    std::error_code error;
    fs::create_directories(dir, error);
    if (error) {
        std::cerr << "Cannot create " << dir << ": " << error.message() << '\n';
        return 1;
    }
    if (!ExportTrajectory(
                dir, *result, evaluator->cost_union().config().velocity) ||
        !ExportMetrics(dir, *result, *metrics)) {
        return 1;
    }
    if (metrics->failure) {
        std::cerr << "Rejected trajectory: " << metrics->failure->reason
                  << '\n';
    }
    std::cout << result->status << " cost=" << metrics->evaluation.cost
              << " violation=" << metrics->evaluation.max_violation
              << " ms=" << result->solve_time_ms
              << " geometry=" << !metrics->failure << '\n';
    return metrics->failure ? 2 : 0;
}
} // namespace sqp
