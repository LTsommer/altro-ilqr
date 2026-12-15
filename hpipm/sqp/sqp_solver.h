#ifndef SQP_SOLVER_H
#define SQP_SOLVER_H

#include <chrono>
#include "augmented_ilqr/ocp_problem.hpp"
#include "ocp_qp/ocp_qp.h"
#include "sqp/sqp_process.hpp"

namespace sqp {

std::string SQPSolverStatusName(SQPSolverStatus status, int qp_status_code);

class SQPSolver {
public:
    OCP_VARIABLES(double, 6, 2)
    using ProblemType = OCPInterface<double, 6, 2>;

    explicit SQPSolver(std::unique_ptr<ProblemType> &&problem,
                       QPSolverType solver_type);
    SQPSolver(const SQPSolver &) = delete;
    SQPSolver &operator=(const SQPSolver &) = delete;

    // Initialization failure clears both outputs. A later failure returns
    // the last accepted trajectory.
    void Solve(const State &x0,
               const Controls &u0,
               States &x_res_seq,
               Controls &u_res_seq);

    SQPSolverStatus GetSolverStatus() const { return status_; }
    const SolveStats &Stats() const { return stats_; }
    const ProblemType &Problem() const { return *problem_; }

private:
    SQPSolverStatus GenerateTrajectory(
            SQPSolverState &state, std::chrono::steady_clock::time_point start);
    enum class LineSearchResult {
        Accepted,
        Rejected,
        EvaluationFailed
    };
    LineSearchResult LineSearch(const QPSolution &direction,
                                double directional_derivative,
                                SQPSolverState &state) const;

    std::unique_ptr<ProblemType> problem_;
    QPSolverType solver_type_;
    SQPSolverStatus status_ = SQPSolverStatus::Unsolved;
    SolveStats stats_;
};

} // namespace sqp
#endif // SQP_SOLVER_H
