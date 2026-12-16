#include "primal_dual_ipm_solver.h"
#include "riccati_solver.h"

#include <algorithm>
#include <cmath>

namespace sqp {
namespace {

constexpr int kMaxIterations = 80;
constexpr double kTolerance = 1e-7;
constexpr double kMinStepSize = 1e-14;
constexpr double kFractionToBoundary = 0.995;

enum class NewtonStep {
    Predictor,
    Corrector
};

bool InitializeStage(const OCPQPStage &q, int nx, bool last, IPMStage &stage) {
    const int nz = q.cost.g.size();
    const int nu = nz - nx;
    const int rows = q.constraints.G.rows();
    if (!q.HasValidCostAndConstraints(nx)) {
        return false;
    }
    if (!last) {
        if (!q.HasValidDynamics(nx)) {
            return false;
        }
        stage.F.resize(nx, nz);
        stage.F.leftCols(nx) = q.dynamics.A;
        stage.F.rightCols(nu) = q.dynamics.B;
    }
    // Convert each finite side of lower <= G*z <= upper to C*z <= h.
    // A two-sided row therefore needs two slack and dual pairs.
    const int m =
            q.constraints.lower.allFinite() && q.constraints.upper.allFinite()
                    ? 2 * rows
                    : q.constraints.lower.array().isFinite().count() +
                              q.constraints.upper.array().isFinite().count();
    stage.C.resize(m, nz);
    stage.h.resize(m);
    int i = 0;
    for (int j = 0; j < rows; ++j) {
        if (!(q.constraints.lower[j] <= q.constraints.upper[j]) ||
            (!std::isfinite(q.constraints.lower[j]) &&
             q.constraints.lower[j] > 0) ||
            (!std::isfinite(q.constraints.upper[j]) &&
             q.constraints.upper[j] < 0)) {
            return false;
        }
        if (std::isfinite(q.constraints.lower[j])) {
            stage.C.row(i) = -q.constraints.G.row(j);
            stage.h[i++] = -q.constraints.lower[j];
        }
        if (std::isfinite(q.constraints.upper[j])) {
            stage.C.row(i) = q.constraints.G.row(j);
            stage.h[i++] = q.constraints.upper[j];
        }
    }
    stage.s = stage.h.cwiseMax(1.0);
    stage.y = stage.s.cwiseInverse();
    stage.pi = Eigen::VectorXd::Zero(nx);
    stage.direction.dz = Eigen::VectorXd::Zero(nz);
    return true;
}

double InfinityNorm(const Eigen::VectorXd &v) {
    return v.size() ? v.cwiseAbs().maxCoeff() : 0;
}

// Use the original KKT equations for convergence, not the eliminated system.
bool EvaluateKKTResiduals(const OCPQP &problem,
                          IPMProcess &stages,
                          QPSolution &out,
                          double &mu) {
    const int nx = problem.back().cost.g.size();
    double sum = 0;
    int count = 0;
    out.residual = {};
    for (size_t t = 0; t < problem.size(); ++t) {
        auto &stage = stages[t];
        const auto &z = out.stage_delta[t];
        stage.residual.stationarity = problem[t].cost.H * z + problem[t].cost.g;
        stage.residual.stationarity.head(nx) -= stage.pi;
        stage.residual.stationarity.noalias() += stage.C.transpose() * stage.y;
        if (t + 1 < problem.size()) {
            stage.residual.stationarity.noalias() +=
                    stage.F.transpose() * stages[t + 1].pi;
            stage.residual.defect = stage.F * z + problem[t].dynamics.b -
                                    out.stage_delta[t + 1].head(nx);
        }
        stage.residual.inequality = stage.C * z + stage.s - stage.h;
        stage.residual.complementarity = stage.s.cwiseProduct(stage.y);
        if (!stage.residual.stationarity.allFinite() ||
            !stage.residual.defect.allFinite() ||
            !stage.residual.inequality.allFinite() ||
            !stage.residual.complementarity.allFinite()) {
            return false;
        }
        sum += stage.residual.complementarity.sum();
        count += stage.s.size();
        out.residual.stationarity =
                std::max(out.residual.stationarity,
                         InfinityNorm(stage.residual.stationarity));
        out.residual.equality = std::max(out.residual.equality,
                                         InfinityNorm(stage.residual.defect));
        out.residual.inequality =
                std::max(out.residual.inequality,
                         InfinityNorm(stage.residual.inequality));
        out.residual.complementarity =
                std::max(out.residual.complementarity,
                         InfinityNorm(stage.residual.complementarity));
    }
    mu = count ? sum / count : 0.0;
    return std::isfinite(mu);
}

struct StepLength {
    double primal = 1.0;
    double dual = 1.0;
};

double FractionToBoundary(const Eigen::VectorXd &x,
                          const Eigen::VectorXd &dx,
                          double fraction) {
    double step = 1;
    for (int i = 0; i < dx.size(); ++i) {
        if (dx[i] < 0) {
            step = std::min(step, -fraction * x[i] / dx[i]);
        }
    }
    return step;
}

StepLength ComputeDirection(IPMProcess &stages,
                            RiccatiSolver &riccati,
                            NewtonStep method,
                            double target) {
    for (size_t t = stages.size(); t-- > 0;) {
        auto &stage = stages[t];
        // dy = eta + diag(y/s) C dz. Store eta until the state direction is known.
        Eigen::VectorXd rc = stage.residual.complementarity;
        if (method == NewtonStep::Corrector) {
            rc.array() +=
                    stage.direction.ds.array() * stage.direction.dy.array() -
                    target;
        }
        stage.direction.dy =
                (stage.y.cwiseProduct(stage.residual.inequality) - rc)
                        .cwiseQuotient(stage.s);
    }
    riccati.BackwardPass(stages);
    riccati.ForwardPass(stages);
    StepLength step;
    const double fraction =
            method == NewtonStep::Corrector ? kFractionToBoundary : 1.0;
    for (auto &stage : stages) {
        const Eigen::VectorXd change = stage.C * stage.direction.dz;
        stage.direction.ds = -stage.residual.inequality - change;
        stage.direction.dy.array() +=
                (stage.y.array() / stage.s.array()) * change.array();
        step.primal = std::min(
                step.primal,
                FractionToBoundary(stage.s, stage.direction.ds, fraction));
        step.dual = std::min(
                step.dual,
                FractionToBoundary(stage.y, stage.direction.dy, fraction));
    }
    return step;
}

double ComputeCenteringTarget(const IPMProcess &stages,
                              StepLength affine,
                              double mu) {
    double sum = 0;
    int count = 0;
    for (const auto &stage : stages) {
        sum += (stage.s + affine.primal * stage.direction.ds)
                       .dot(stage.y + affine.dual * stage.direction.dy);
        count += stage.s.size();
    }
    if (count == 0 || mu == 0) {
        return 0;
    }
    const double ratio = std::clamp(sum / (mu * count), 0.0, 1.0);
    return ratio * ratio * ratio * mu;
}

} // namespace

QPSolution PrimalDualIPMSolver::Solve(const OCPQP &problem) {
    QPSolution out;
    if (problem.empty() || !problem.back().cost.g.size()) {
        return out;
    }
    const int nx = problem.back().cost.g.size();
    IPMProcess stages(problem.size());
    RiccatiSolver riccati;
    for (size_t t = 0; t < problem.size(); ++t) {
        if (!InitializeStage(
                    problem[t], nx, t + 1 == problem.size(), stages[t])) {
            return out;
        }
        out.stage_delta.push_back(
                Eigen::VectorXd::Zero(problem[t].cost.g.size()));
    }
    for (;; ++out.iterations) {
        double mu = 0;
        if (!EvaluateKKTResiduals(problem, stages, out, mu)) {
            out.status_code = NumericalFailure;
            return out;
        }
        if (out.residual.MaxNorm() <= kTolerance) {
            out.status_code = Converged;
            return out;
        }
        if (out.iterations == kMaxIterations) {
            out.status_code = IterationLimit;
            return out;
        }
        if (!riccati.Factorize(problem, stages)) {
            out.status_code = NumericalFailure;
            return out;
        }
        // The predictor and corrector use the same s and y, so the Riccati
        // factors stay valid. The corrector changes the right-hand side using
        // the predictor's ds * dy and the new complementarity target.
        const auto affine =
                ComputeDirection(stages, riccati, NewtonStep::Predictor, 0);
        const auto step = ComputeDirection(
                stages,
                riccati,
                NewtonStep::Corrector,
                std::max(0.01 * mu,
                         ComputeCenteringTarget(stages, affine, mu)));
        if (std::min(step.primal, step.dual) < kMinStepSize) {
            out.status_code = StepTooSmall;
            return out;
        }
        for (size_t t = 0; t < problem.size(); ++t) {
            auto &stage = stages[t];
            out.stage_delta[t] += step.primal * stage.direction.dz;
            stage.s += step.primal * stage.direction.ds;
            stage.pi += step.dual * stage.direction.dpi;
            stage.y += step.dual * stage.direction.dy;
        }
    }
}

} // namespace sqp
