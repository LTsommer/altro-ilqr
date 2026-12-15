#include "optimizer/altro/polished_altro/projection_active_set.h"

#include <cstdlib>
#include <iostream>
#include <vector>

namespace {

using Dynamics = altro::LinearDynamics<double, 6, 2>;
using Quadratic = altro::StageQuadratic<double, 6, 2>;
using Step = altro::ProjectionStep<double, 6, 2>;

Quadratic ZeroQuadratic() {
    Quadratic q;
    q.Qxx.setZero();
    q.Quu.setZero();
    q.Qux.setZero();
    q.qx.setZero();
    q.qu.setZero();
    return q;
}

Dynamics MakeDynamics() {
    Dynamics dynamics;
    dynamics.A.setIdentity();
    dynamics.B.setZero();
    return dynamics;
}

using Row = altro::ProjectionRow<double, 6, 2>;

bool CheckWorkingSet() {
    auto stage = MakeDynamics();
    stage.B.topRows<2>().setIdentity();
    const std::vector<Dynamics> dynamics{stage, stage};
    std::vector<Quadratic> q(3, ZeroQuadratic());
    q[0].Quu.setIdentity();
    q[1].Quu.setIdentity();
    // QDLDL eliminates the primal block first, as in the regularized solver.
    for (auto &block : q) {
        block.Qxx.diagonal().setConstant(1e-6);
    }
    q[0].qu(0) = -0.15;
    const auto zero_x = Eigen::Matrix<double, 6, 1>::Zero();
    const auto zero_u = Eigen::Vector2d::Zero();
    const auto unit_x = Eigen::Matrix<double, 6, 1>::Unit(0);
    const std::vector<Row> rows{
        {1, -0.10, unit_x, zero_u, true},
        {1, -0.01, -unit_x, zero_u, true},
        {2, -0.20, unit_x, zero_u, true}};
    for (const auto method : {altro::ProjectionMethod::Riccati,
                              altro::ProjectionMethod::KKTEigen,
                              altro::ProjectionMethod::KKTQdldl}) {
        Step step;
        altro::WorkingSetStats stats;
        if (altro::SolveWorkingSet(method, dynamics, q, rows, 1e-7, step, stats)
                    != altro::DirectionStatus::Solved ||
            std::abs(step.control_delta[0](0) - 0.10) > 1e-7 ||
            stats.added != 1 || stats.resolves != 1) {
            return false;
        }
    }
    Step trial;
    trial.control_delta = {Eigen::Vector2d(0.08, 0), Eigen::Vector2d::Zero()};
    trial.feedback.resize(2);
    for (auto &K : trial.feedback) {
        K.setZero();
    }
    trial.feedback[1](0, 0) = 2;
    std::vector<unsigned char> active{1, 0, 0};
    altro::WorkingSetStats stats;
    return altro::PredictActiveRows(dynamics, trial, rows, active, stats) &&
           active == std::vector<unsigned char>{0, 0, 1} &&
           stats.released == 1 && stats.added == 1;
}

// x[t+1] = u[t], desired u[t] = 1, u[t] <= x[t] + 0.1.
// Each re-solve exposes the next blocking row.
bool CheckChainedRows(int horizon, altro::DirectionStatus expected) {
    auto stage = MakeDynamics();
    stage.A.setZero();
    stage.B(0, 0) = 1.0;
    const std::vector<Dynamics> dynamics(horizon, stage);
    std::vector<Quadratic> q(horizon + 1, ZeroQuadratic());
    std::vector<Row> rows;
    for (int t = 0; t < horizon; ++t) {
        q[t].Quu.setIdentity();
        q[t].qu(0) = -1.0;
        rows.push_back({t, -0.1, -Eigen::Matrix<double, 6, 1>::Unit(0),
                        Eigen::Vector2d::Unit(0), true});
    }
    Step step;
    altro::WorkingSetStats stats;
    const auto status = altro::SolveWorkingSet(
            altro::ProjectionMethod::Riccati, dynamics, q, rows, 1e-7, step, stats);
    if (status != expected) {
        return false;
    }
    if (status == altro::DirectionStatus::Unstable) {
        return stats.exhausted == 1;
    }
    return stats.resolves == horizon && stats.added == horizon;
}

bool RejectsActiveRowSaddle() {
    const std::vector<Dynamics> dynamics{MakeDynamics()};
    std::vector<Quadratic> q(2, ZeroQuadratic());
    // H = diag(-1.001, 1), active row [1, 1], violation 0.01, and damping 1e-6.
    q[0].Quu << 1.0e6 - 1.001, 1.0e6, 1.0e6, 1.0e6 + 1.0;
    q[0].qu.setConstant(1.0e4);
    Step step;
    return !altro::SolveProjection(altro::ProjectionMethod::KKTEigen, dynamics, q, step);
}

bool RejectsNegativeCurvatureFromTerminalCost() {
    auto stage = MakeDynamics();
    stage.B.topRows<2>().setIdentity();
    const std::vector<Dynamics> dynamics{stage, stage};
    std::vector<Quadratic> q(3, ZeroQuadratic());
    q[0].Quu.setIdentity();
    q[1].Quu = 3.0 * Eigen::Matrix2d::Identity();
    q[2].Qxx(0, 0) = -1.0;
    q[0].qu(0) = 1.0;
    // The first control component has reduced Hessian [[0, -1], [-1, 2]].
    Step step;
    return !altro::SolveProjection(altro::ProjectionMethod::KKTEigen, dynamics, q, step);
}

bool AcceptsPositiveReducedHessian() {
    auto stage = MakeDynamics();
    stage.B.topRows<2>().setIdentity();
    const std::vector<Dynamics> dynamics{stage, stage};
    std::vector<Quadratic> q(3, ZeroQuadratic());
    q[0].Quu.diagonal() << -1.0, 1.0;
    q[0].qu << 1.0, -1.0;
    q[1].Quu = 3.0 * Eigen::Matrix2d::Identity();
    q[2].Qxx.topLeftCorner<2, 2>() = 2.0 * Eigen::Matrix2d::Identity();
    Step step;
    if (!altro::SolveProjection(altro::ProjectionMethod::KKTEigen, dynamics, q, step)) {
        return false;
    }
    // Substituting x_2 = u_0 + u_1 into the objective gives these two control increments.
    return step.control_delta.size() == 2 && step.feedback.empty() &&
           step.control_delta[0].isApprox(Eigen::Vector2d(-5.0, 5.0 / 11.0), 1.0e-10) &&
           step.control_delta[1].isApprox(Eigen::Vector2d(2.0, -2.0 / 11.0), 1.0e-10);
}

} // namespace

int main() {
    bool passed = CheckWorkingSet();
    if (!passed) {
        std::cerr << "Projection working set mismatch\n";
    }
    if (!CheckChainedRows(3, altro::DirectionStatus::Solved) ||
        !CheckChainedRows(10, altro::DirectionStatus::Unstable)) {
        std::cerr << "Unexpected chained working set result\n";
        passed = false;
    }
    if (!RejectsActiveRowSaddle()) {
        std::cerr << "Eigen KKT accepted a saddle with a small stationarity residual\n";
        passed = false;
    }
    if (!RejectsNegativeCurvatureFromTerminalCost()) {
        std::cerr << "Eigen KKT accepted negative curvature propagated from the terminal cost\n";
        passed = false;
    }
    if (!AcceptsPositiveReducedHessian()) {
        std::cerr << "Eigen KKT failed to solve a positive reduced Hessian with an indefinite stage Hessian\n";
        passed = false;
    }
    return passed ? EXIT_SUCCESS : EXIT_FAILURE;
}
