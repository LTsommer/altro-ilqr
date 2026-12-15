#ifndef SQP_PROCESS_HPP
#define SQP_PROCESS_HPP

#include "optimizer/sqp/trajectory_evaluation.h"

namespace sqp {

enum class SQPSolverStatus {
    Unsolved,
    Converged,
    MaxIterationReached,
    ReferenceMatchFailed,
    QPSolveFailed,
    LineSearchFailed,
    FeasibleStalled,
    InvalidInput,
    InvalidInitialTrajectory,
    EvaluationFailed,
    QPBuildFailed,
};

struct IterationRecord {
    int iteration;
    double elapsed_ms;
    TrajectoryEvaluation evaluation;
};

struct SolveStats {
    int iterations = 0;
    int ipm_iterations = 0;
    int qp_status_code = 0;
    double solve_time_ms = 0.0;
    double qp_time_ms = 0.0;
    double build_time_ms = 0.0;
    double line_search_time_ms = 0.0;
    std::vector<IterationRecord> trace;
};

// Local to one Solve call. Only an accepted step swaps the trial buffers
// into the nominal trajectory.
struct SQPSolverState {
    SQPSolverState(const MotionModel::State &initial_state,
                   const MotionModel::Controls &initial_controls)
        : x_seq(initial_controls.size() + 1),
          u_seq(initial_controls),
          trial_states(initial_controls.size() + 1),
          trial_controls(initial_controls.size()) {
        x_seq.front() = trial_states.front() = initial_state;
    }

    MotionModel::States x_seq;
    MotionModel::Controls u_seq;
    MotionModel::States trial_states;
    MotionModel::Controls trial_controls;
    TrajectoryEvaluation evaluation;
    double penalty = 10.0;
};

} // namespace sqp
#endif // SQP_PROCESS_HPP
