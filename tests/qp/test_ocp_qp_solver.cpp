#include <functional>
#include <cmath>
#include <iostream>
#include <limits>

#include "optimizer/qp/primal_dual_ipm/primal_dual_ipm_solver.h"
#include "optimizer/qp/hpipm_solver/hpipm_solver.h"

namespace {

using namespace sqp;
constexpr double inf = std::numeric_limits<double>::infinity();

// x0 = 0, x1 = [u; 0] + b. Eliminating x1 leaves
// ||u - (3, 1)||^2 plus a constant, so the answers are Euclidean projections.
OCPQP Problem() {
    OCPQP qp(2);
    auto &first = qp.front();
    first.dynamics.A = Eigen::MatrixXd::Identity(6, 6);
    first.dynamics.B = Eigen::MatrixXd::Identity(6, 2);
    first.dynamics.b = Eigen::VectorXd::Zero(6);
    first.dynamics.b.head(2) << 0.5, -0.25;
    first.cost.H = Eigen::MatrixXd::Identity(8, 8);
    first.cost.g = Eigen::VectorXd::Zero(8);
    first.cost.g.tail(2) << -6.5, -1.75;
    first.constraints.G = Eigen::MatrixXd::Zero(0, 8);
    qp.back().cost.H = Eigen::MatrixXd::Identity(6, 6);
    qp.back().cost.g = Eigen::VectorXd::Zero(6);
    qp.back().constraints.G = Eigen::MatrixXd::Zero(0, 6);
    return qp;
}

bool Check(const char *backend,
           const char *name,
           const QPSolution &r,
           double u,
           double v) {
    Eigen::VectorXd first = Eigen::VectorXd::Zero(8);
    first.tail(2) << u, v;
    Eigen::VectorXd last = Eigen::VectorXd::Zero(6);
    last.head(2) << u + 0.5, v - 0.25;
    if (r.converged() && r.stage_delta.size() == 2 &&
        r.stage_delta[0].size() == 8 && r.stage_delta[1].size() == 6 &&
        (r.stage_delta[0] - first).norm() < 1e-6 &&
        (r.stage_delta[1] - last).norm() < 1e-6) {
        return true;
    }
    std::cerr << backend << " failed " << name << ", status " << r.status_code
              << '\n';
    return false;
}

bool Run(const char *backend,
         const std::function<QPSolution(const OCPQP &)> &solve) {
    OCPQP qp = Problem();
    bool ok = Check(backend, "unconstrained", solve(qp), 3, 1);
    auto &last = qp.back();
    last.constraints.G = Eigen::MatrixXd::Zero(1, 6);
    last.constraints.G.row(0).head(2) << 1, 2;
    last.constraints.lower = Eigen::VectorXd::Constant(1, -inf);
    last.constraints.upper = Eigen::VectorXd::Zero(1);
    ok &= Check(backend, "terminal upper", solve(qp), 2, -1);
    last.constraints.upper[0] = 2.5;
    ok &= Check(backend, "new RHS", solve(qp), 2.5, 0);
    last.constraints.lower[0] = 10;
    last.constraints.upper[0] = inf;
    ok &= Check(backend, "terminal lower", solve(qp), 4, 3);

    auto &first = qp.front();
    first.constraints.G = Eigen::MatrixXd::Zero(1, 8);
    first.constraints.G(0, 6) = 1;
    first.constraints.lower = Eigen::VectorXd::Constant(1, -1);
    first.constraints.upper = Eigen::VectorXd::Constant(1, 1);
    last.constraints.lower[0] = -10;
    last.constraints.upper[0] = 10;
    ok &= Check(backend, "control box", solve(qp), 1, 1);
    last.constraints.upper[0] = -3;
    ok &= Check(backend, "box and terminal", solve(qp), 1, -2);

    // u[0] <= 1 and x1[0] = u[0] + 0.5 >= 2 cannot both hold.
    last.constraints.G(0, 1) = 0;
    last.constraints.lower[0] = 2;
    last.constraints.upper[0] = 3;
    if (solve(qp).converged()) {
        std::cerr << backend
                  << " reported success on infeasible dynamics and bounds\n";
        ok = false;
    }
    return ok;
}

bool CheckValidation(HPIPMSolver &official) {
    auto valid = Problem();
    auto &bounds = valid.front().constraints;
    bounds.G = Eigen::MatrixXd::Zero(1, 8);
    bounds.G(0, 6) = 1;
    bounds.lower = Eigen::VectorXd::Constant(1, -inf);
    bounds.upper = Eigen::VectorXd::Constant(1, 2);
    const auto cold = official.Solve(valid);
    if (!Check("official", "before invalid input", cold, 2, 1)) {
        return false;
    }

    const auto reject = [&](const OCPQP &problem) {
        const auto result = official.Solve(problem);
        if (result.converged() || !result.stage_delta.empty()) {
            std::cerr << "HPIPM returned a direction for invalid input\n";
            return false;
        }
        return true;
    };
    auto invalid = valid;
    invalid.front().dynamics.B = Eigen::MatrixXd::Zero(6, 1);
    bool ok = reject(invalid);
    invalid = valid;
    invalid.back().cost.H = Eigen::MatrixXd::Zero(5, 5);
    ok &= reject(invalid);
    invalid = valid;
    invalid.front().constraints.upper[0] =
            std::numeric_limits<double>::quiet_NaN();
    ok &= reject(invalid);
    ok &= reject({});

    // Same dimensions and bounds as before the failures, but a cold solve.
    const auto recovered = official.Solve(valid);
    if (recovered.iterations != cold.iterations) {
        std::cerr << "HPIPM did not restart cold after invalid input\n";
        return false;
    }
    return ok && Check("official", "after invalid input", recovered, 2, 1);
}

bool MixedBoxes(HPIPMSolver &official) {
    // x1 = u0, x2 = 0. Stage 1 has both state and control bounds, in
    // the opposite order from HPIPM's [u, x] indexing.
    OCPQP qp(3);
    for (int k = 0; k < 3; ++k) {
        auto &s = qp[k];
        const int n = k == 2 ? 1 : 2;
        s.cost.H = Eigen::MatrixXd::Identity(n, n);
        s.cost.g = Eigen::VectorXd::Zero(n);
        if (k < 2) {
            s.dynamics.A = Eigen::MatrixXd::Zero(1, 1);
            s.dynamics.B = Eigen::MatrixXd::Constant(1, 1, k == 0 ? 1 : 0);
            s.dynamics.b = Eigen::VectorXd::Zero(1);
        }
    }
    auto &middle = qp[1];
    middle.constraints.G = Eigen::MatrixXd::Identity(2, 2);
    middle.constraints.lower = Eigen::VectorXd(2);
    middle.constraints.upper = Eigen::VectorXd(2);
    for (double sign : {-1.0, 1.0}) {
        middle.constraints.lower << (sign < 0 ? -inf : 2),
                (sign < 0 ? 3 : -inf);
        middle.constraints.upper << (sign < 0 ? -2 : inf),
                (sign < 0 ? inf : -3);
        const auto r = official.Solve(qp);
        if (r.converged() == false ||
            std::abs(r.stage_delta[0][1] - sign * 2) > 1e-6 ||
            std::abs(r.stage_delta[1][0] - sign * 2) > 1e-6 ||
            std::abs(r.stage_delta[1][1] + sign * 3) > 1e-6) {
            std::cerr << "mixed state/control bounds failed\n";
            return false;
        }
    }
    return true;
}

bool CheckPacking(HPIPMSolver &official) {
    auto qp = Problem();
    auto &start = qp[0];
    start.constraints.G = Eigen::MatrixXd::Zero(4, 8);
    start.constraints.G(0, 0) = 2; // constant after eliminating x0
    start.constraints.G(1, 6) = 1;
    start.constraints.G(2, 6) = -1;
    start.constraints.G(3, 6) = 1;
    start.constraints.lower = Eigen::VectorXd::Constant(4, -inf);
    start.constraints.upper = Eigen::VectorXd(4);
    start.constraints.upper << 0, 2.5, -1, 2;
    bool ok = Check("official", "repeated box", official.Solve(qp), 2, 1);
    start.constraints.upper[2] = -2.25;
    if (official.Solve(qp).converged()) {
        std::cerr << "conflicting boxes accepted\n";
        ok = false;
    }
    start.constraints.upper[2] = -1;
    start.constraints.upper[0] = -1;
    if (official.Solve(qp).converged()) {
        std::cerr << "infeasible fixed initial state accepted\n";
        ok = false;
    }
    start.constraints.upper[0] = 0;
    start.constraints.G.row(3).tail(2) << 1, 2;
    start.constraints.G.row(1).tail(2) << -1, -2;
    start.constraints.upper << 0, 2, 1, 0;
    ok &= Check("official", "opposite rows", official.Solve(qp), 2, -1);
    start.constraints.upper[1] = -10;
    start.constraints.upper[3] = 12;
    ok &= Check("official", "active lower", official.Solve(qp), 4, 3);
    start.constraints.upper[1] = -13;
    if (official.Solve(qp).converged()) {
        std::cerr << "conflicting general rows accepted\n";
        ok = false;
    }
    return ok;
}

} // namespace

int main() {
    sqp::PrimalDualIPMSolver native;
    sqp::HPIPMSolver official;
    const bool native_ok = Run("native", [&](const sqp::OCPQP &problem) {
        return native.Solve(problem);
    });
    const bool official_ok = Run("official", [&](const sqp::OCPQP &qp) {
        return official.Solve(qp);
    });
    return native_ok && official_ok && CheckPacking(official) &&
                           MixedBoxes(official) && CheckValidation(official)
                   ? 0
                   : 1;
}
