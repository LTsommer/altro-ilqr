#include "sqp/ocp_qp_builder.h"

#include "motion_planning/constraints/constraints.hpp"
#include "motion_planning/cost_functions/cost_terms.hpp"
#include <algorithm>
#include <iostream>
#include <limits>
#include <utility>

namespace sqp {
namespace {
constexpr int kStateDim = MotionModel::State::RowsAtCompileTime;
constexpr int kControlDim = MotionModel::Control::RowsAtCompileTime;
constexpr double kMinHessianEigenvalue = 1e-6;
constexpr double kResidualCostThreshold = 1e-16;

bool BuildQuadraticCost(const MotionCosts &costs,
                        int step,
                        const MotionModel::State &x,
                        const MotionModel::Control &u,
                        int dimension,
                        QuadraticCost &cost) {
    MotionModel::MatrixHZ H = MotionModel::MatrixHZ::Zero();
    MotionModel::MatrixZ g = MotionModel::MatrixZ::Zero();
    for (const auto &term : costs.GetCostTerms()) {
        MotionModel::MatrixZ gradient;
        gradient.setZero();
        term->Gradient(step,
                       x,
                       u,
                       gradient.head<kStateDim>(),
                       gradient.tail<kControlDim>());
        g += gradient;
        // This approximation is local to the SQP subproblem. For l = w*r^2/2,
        // grad(l) grad(l)' / (2l) gives w J'J without a second residual API.
        // Use the term's Hessian near zero to avoid dividing by a tiny cost.
        double value = 0;
        if ((dynamic_cast<CentripetalAccCostFunc *>(term.get()) ||
             dynamic_cast<CentripetalJerkCostFunc *>(term.get())) &&
            term->Evaluate(step, x, u, value) &&
            value > kResidualCostThreshold) {
            H.noalias() += (0.5 / value) * gradient * gradient.transpose();
        } else {
            MotionModel::MatrixLXX lxx;
            MotionModel::MatrixLXU lxu;
            MotionModel::MatrixLUU luu;
            lxx.setZero();
            lxu.setZero();
            luu.setZero();
            term->Hessian(step, x, u, lxx, luu, lxu);
            H.topLeftCorner<kStateDim, kStateDim>() += lxx;
            H.topRightCorner<kStateDim, kControlDim>() += lxu;
            H.bottomLeftCorner<kControlDim, kStateDim>() += lxu.transpose();
            H.bottomRightCorner<kControlDim, kControlDim>() += luu;
        }
    }
    cost.g = kQPObjectiveScale * g.head(dimension);
    cost.H = kQPObjectiveScale * H.topLeftCorner(dimension, dimension);
    cost.H.diagonal().array() += kMinHessianEigenvalue;
    if (cost.H.llt().info() != Eigen::Success) {
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(cost.H);
        if (eig.info() != Eigen::Success) {
            std::cerr << "Invalid stage Hessian at stage " << step << '\n';
            return false;
        }
        cost.H =
                eig.eigenvectors() *
                eig.eigenvalues().cwiseMax(kMinHessianEigenvalue).asDiagonal() *
                eig.eigenvectors().transpose();
    }
    return true;
}

bool BuildLinearConstraints(const MotionCosts &costs,
                            int step,
                            const MotionModel::State &x,
                            const MotionModel::Control &u,
                            int dimension,
                            bool has_velocity_bounds,
                            RawConstraintRows<double, 6, 2> &rows,
                            LinearConstraints &constraints) {
    int speed_row;
    if (!CollectConstraintRows(costs, step, x, u, rows, speed_row)) {
        return false;
    }
    if (speed_row >= 0) {
        // Freeze the cap at the current station for this QP. Extending a ramp
        // past its endpoints can imply negative speeds on a different segment.
        // EvaluateTrajectory() still projects every trial at its actual position.
        auto &cap = rows[speed_row];
        const double limit = x(mVel) - cap.g;
        if ((has_velocity_bounds && limit < costs.GetConfig().vel_min) ||
            (step == 0 && cap.g > 0)) {
            std::cerr << "Inconsistent speed cap at stage " << step
                      << ", limit=" << std::to_string(limit) << '\n';
            return false;
        }
        cap.gx.head<2>().setZero();
    }
    // For g(x,u) <= 0, the QP row is [gx, gu] * [dx, du] <= -g.
    // At the terminal node only the state increment remains.
    constraints.G.resize(rows.size(), dimension);
    constraints.lower = Eigen::VectorXd::Constant(
            rows.size(), -std::numeric_limits<double>::infinity());
    constraints.upper.resize(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        constraints.G.row(i).head(kStateDim) = rows[i].gx.transpose();
        if (dimension > kStateDim) {
            constraints.G.row(i).tail(kControlDim) = rows[i].gu.transpose();
        }
        constraints.upper[i] = -rows[i].g;
    }
    return true;
}
} // namespace

bool BuildQuadraticSubproblem(const MotionModel &model,
                              const MotionCosts &costs,
                              const MotionModel::States &x_seq,
                              const MotionModel::Controls &u_seq,
                              OCPQP &qp) {
    if (x_seq.size() != u_seq.size() + 1 ||
        u_seq.size() != costs.GetConfig().steps.size()) {
        std::cerr << "Invalid trajectory dimensions for QP construction\n";
        return false;
    }
    const auto &terms = costs.GetImmutableIneqConstraints();
    const bool has_velocity_bounds =
            std::any_of(terms.begin(), terms.end(), [](const auto &term) {
                return term->GetTypeIndex() == typeid(VelConstraint);
            });
    OCPQP problem(x_seq.size());
    RawConstraintRows<double, 6, 2> rows;
    const MotionModel::Control zero = MotionModel::Control::Zero();
    for (size_t t = 0; t < x_seq.size(); ++t) {
        const bool terminal = t == u_seq.size();
        const int dimension = terminal ? kStateDim : kStateDim + kControlDim;
        const auto &x = x_seq[t];
        const auto &u = terminal ? zero : u_seq[t];
        auto &stage = problem[t];
        if (!terminal) {
            const double dt = costs.GetConfig().steps[t];
            MotionModel::A fx;
            MotionModel::B fu;
            model.Jacobians(x, u, dt, fx, fu);
            stage.dynamics.A = fx;
            stage.dynamics.B = fu;
            // The nominal states come from a rollout, so the dynamics defect
            // f(x[t], u[t]) - x[t+1] is zero in the increment equation.
            stage.dynamics.b = MotionModel::State::Zero();
        }
        if (!BuildQuadraticCost(costs, t, x, u, dimension, stage.cost) ||
            !BuildLinearConstraints(costs,
                                    t,
                                    x,
                                    u,
                                    dimension,
                                    has_velocity_bounds,
                                    rows,
                                    stage.constraints)) {
            return false;
        }
    }
    qp = std::move(problem);
    return true;
}
} // namespace sqp
