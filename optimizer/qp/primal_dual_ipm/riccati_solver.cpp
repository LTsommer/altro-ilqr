#include "riccati_solver.h"

namespace sqp {

bool RiccatiSolver::Factorize(const OCPQP &problem, const IPMProcess &stages) {
    const int nx = problem.back().cost.g.size();
    factors_.resize(stages.size());
    for (size_t t = stages.size(); t-- > 0;) {
        const auto &stage = stages[t];
        auto &factor = factors_[t];
        // Eliminating ds and dy adds C' diag(y/s) C to the stage Hessian.
        // The remaining Newton equations have the usual LQR structure.
        Eigen::MatrixXd M = problem[t].cost.H;
        M.noalias() += stage.C.transpose() *
                       stage.y.cwiseQuotient(stage.s).asDiagonal() * stage.C;
        if (t + 1 == stages.size()) {
            factor.P = M;
            continue;
        }
        const int nu = M.rows() - nx;
        M.noalias() += stage.F.transpose() * factors_[t + 1].P * stage.F;
        factor.P = M.topLeftCorner(nx, nx);
        if (nu > 0) {
            factor.control_factor.compute(M.bottomRightCorner(nu, nu));
            if (factor.control_factor.info() != Eigen::Success) {
                return false;
            }
            // With z = [x, u], the lower-right block is Quu. Eliminating du
            // leaves P = Qxx + Qxu K with K = -Quu^(-1) Qux.
            const auto ux = M.bottomLeftCorner(nu, nx);
            factor.K = -factor.control_factor.solve(ux);
            factor.P.noalias() += ux.transpose() * factor.K;
            factor.P = (0.5 * (factor.P + factor.P.transpose())).eval();
        }
        if (!factor.P.allFinite()) {
            return false;
        }
    }
    return true;
}

void RiccatiSolver::BackwardPass(const IPMProcess &stages) {
    const int nx = factors_.back().P.rows();
    for (size_t t = stages.size(); t-- > 0;) {
        const auto &stage = stages[t];
        auto &factor = factors_[t];
        const auto &residual = stage.residual;
        // At this point dy holds only the residual term eta. Its dependence
        // on dz is already included in the factored stage Hessian.
        Eigen::VectorXd gradient = residual.stationarity +
                                   stage.C.transpose() * stage.direction.dy;
        if (t + 1 < stages.size()) {
            const auto &next = factors_[t + 1];
            gradient.noalias() +=
                    stage.F.transpose() * (next.p + next.P * residual.defect);
        }
        factor.p = gradient.head(nx);
        const int nu = gradient.size() - nx;
        if (nu > 0) {
            factor.k = -factor.control_factor.solve(gradient.tail(nu));
            factor.p.noalias() += factor.K.transpose() * gradient.tail(nu);
        }
    }
}

void RiccatiSolver::ForwardPass(IPMProcess &stages) const {
    const int nx = factors_.back().P.rows();
    for (size_t t = 0; t < stages.size(); ++t) {
        auto &step = stages[t].direction;
        const auto &factor = factors_[t];
        const int nu = step.dz.size() - nx;
        const auto dx = step.dz.head(nx);
        if (nu > 0) {
            step.dz.tail(nu).noalias() = factor.k + factor.K * dx;
        }
        if (t + 1 < stages.size()) {
            // Propagate the Newton direction through F = [A, B]. The current
            // IPM iterate may violate dynamics, so the defect must travel with it.
            stages[t + 1].direction.dz.head(nx).noalias() =
                    stages[t].F * step.dz + stages[t].residual.defect;
        }
        step.dpi = factor.P * dx + factor.p;
    }
}

} // namespace sqp
