#include "hpipm_solver.h"

#include "hpipm_constraint.h"

#include <hpipm_d_ocp_qp_ipm.h>

#include <cmath>
#include <iostream>
#include <limits>

namespace sqp {
namespace {

// The HPIPM setters pack their inputs immediately but lack const qualifiers.
double *Data(const Eigen::MatrixXd &m) {
    return const_cast<double *>(m.data());
}
double *Data(const Eigen::VectorXd &v) {
    return const_cast<double *>(v.data());
}

bool Validate(const OCPQP &qp) {
    if (qp.size() < 2) {
        std::cerr << "HPIPM requires a running and a terminal stage, got "
                  << qp.size() << " stages\n";
        return false;
    }
    if (!qp.back().cost.g.size()) {
        std::cerr << "HPIPM missing state at terminal stage " << qp.size() - 1
                  << '\n';
        return false;
    }
    const int nx = qp.back().cost.g.size();
    for (size_t k = 0; k < qp.size(); ++k) {
        const auto &constraints = qp[k].constraints;
        const int m = constraints.G.rows();
        if (!qp[k].HasValidCostAndConstraints(nx)) {
            std::cerr << "HPIPM invalid cost or constraints at stage " << k
                      << " (dimension mismatch or nonfinite coefficient)\n";
            return false;
        }
        if (k + 1 < qp.size() && !qp[k].HasValidDynamics(nx)) {
            std::cerr << "HPIPM invalid dynamics at stage " << k
                      << " (dimension mismatch or nonfinite coefficient)\n";
            return false;
        }
        for (int i = 0; i < m; ++i) {
            if (std::isnan(constraints.lower[i]) ||
                std::isnan(constraints.upper[i]) ||
                constraints.lower[i] ==
                        std::numeric_limits<double>::infinity() ||
                constraints.upper[i] ==
                        -std::numeric_limits<double>::infinity()) {
                std::cerr << "HPIPM invalid bounds at stage " << k << ", row "
                          << i << " [" << constraints.lower[i] << ", "
                          << constraints.upper[i] << "]\n";
                return false;
            }
        }
    }
    return true;
}

} // namespace

class HPIPMSolver::Workspace {
public:
    QPSolution Solve(const OCPQP &problem);

private:
    QPSolution ReadSolution(const OCPQP &problem);
    d_ocp_qp_dim dimensions_{};
    d_ocp_qp qp_{};
    d_ocp_qp_sol solution_{};
    d_ocp_qp_ipm_arg options_{};
    d_ocp_qp_ipm_ws workspace_{};
    std::vector<unsigned char> dimension_memory_, qp_memory_, solution_memory_,
            option_memory_, workspace_memory_;
    bool previous_success_ = false;
    std::vector<HPIPMConstraint> constraints_;
    std::vector<int> box_indices_;
    Eigen::MatrixXd Q_, R_, S_, G_;
    Eigen::VectorXd lower_, upper_, lower_mask_, upper_mask_;

    void AllocateWorkspace(const OCPQP &problem) {
        const int N = problem.size() - 1;
        const int states = problem.back().cost.g.size();
        std::vector<int> nx(N + 1, states), nu(N + 1), ng(N + 1), nbx(N + 1),
                nbu(N + 1), zero(N + 1);
        // The measured initial state is fixed, so its increment dx[0] is
        // zero. Eliminate that block while keeping the first control free.
        nx[0] = 0;
        for (int k = 0; k <= N; ++k) {
            nu[k] = problem[k].cost.g.size() - states;
            ng[k] = constraints_[k].general().size();
            nbu[k] = constraints_[k].control_bound_count();
            nbx[k] = constraints_[k].boxes().size() - nbu[k];
        }
        dimension_memory_.resize(d_ocp_qp_dim_memsize(N));
        d_ocp_qp_dim_create(N, &dimensions_, dimension_memory_.data());
        d_ocp_qp_dim_set_all(nx.data(),
                             nu.data(),
                             nbx.data(),
                             nbu.data(),
                             ng.data(),
                             zero.data(),
                             &dimensions_);
        qp_memory_.resize(d_ocp_qp_memsize(&dimensions_));
        d_ocp_qp_create(&dimensions_, &qp_, qp_memory_.data());
        solution_memory_.resize(d_ocp_qp_sol_memsize(&dimensions_));
        d_ocp_qp_sol_create(&dimensions_, &solution_, solution_memory_.data());
        option_memory_.resize(d_ocp_qp_ipm_arg_memsize(&dimensions_));
        d_ocp_qp_ipm_arg_create(&dimensions_, &options_, option_memory_.data());
        d_ocp_qp_ipm_arg_set_default(BALANCE, &options_);
        int max_iter = 80;
        double tol = 1e-7;
        d_ocp_qp_ipm_arg_set_iter_max(&max_iter, &options_);
        d_ocp_qp_ipm_arg_set_tol_stat(&tol, &options_);
        d_ocp_qp_ipm_arg_set_tol_eq(&tol, &options_);
        d_ocp_qp_ipm_arg_set_tol_ineq(&tol, &options_);
        d_ocp_qp_ipm_arg_set_tol_comp(&tol, &options_);
        workspace_memory_.resize(
                d_ocp_qp_ipm_ws_memsize(&dimensions_, &options_));
        d_ocp_qp_ipm_ws_create(
                &dimensions_, &options_, &workspace_, workspace_memory_.data());
    }

    bool DimensionsMatch(const OCPQP &problem) const {
        if (dimension_memory_.empty() ||
            problem.size() != static_cast<size_t>(dimensions_.N + 1) ||
            problem.back().cost.g.size() != dimensions_.nx[dimensions_.N]) {
            return false;
        }
        for (int k = 0; k <= dimensions_.N; ++k) {
            if (problem[k].cost.g.size() !=
                        dimensions_.nx[dimensions_.N] + dimensions_.nu[k] ||
                int(constraints_[k].general().size()) != dimensions_.ng[k] ||
                constraints_[k].control_bound_count() != dimensions_.nbu[k] ||
                int(constraints_[k].boxes().size()) != dimensions_.nb[k]) {
                return false;
            }
        }
        return true;
    }

    // Both variable bounds and general rows use masks for missing sides.
    void PrepareBounds(const std::vector<HPIPMBound> &rows) {
        const int n = rows.size();
        lower_.resize(n);
        upper_.resize(n);
        lower_mask_.resize(n);
        upper_mask_.resize(n);
        for (int i = 0; i < n; ++i) {
            lower_mask_[i] = std::isfinite(rows[i].lower);
            upper_mask_[i] = std::isfinite(rows[i].upper);
            lower_[i] = lower_mask_[i] ? rows[i].lower : 0;
            upper_[i] = upper_mask_[i] ? rows[i].upper : 0;
        }
    }

    void LoadStage(int k, const OCPQPStage &stage) {
        const auto &cost = stage.cost;
        const auto &dynamics = stage.dynamics;
        const int nx = dimensions_.nx[dimensions_.N];
        const int nu = dimensions_.nu[k];
        if (k < dimensions_.N) {
            if (k > 0) {
                d_ocp_qp_set_A(k, Data(dynamics.A), &qp_);
            }
            d_ocp_qp_set_B(k, Data(dynamics.B), &qp_);
            d_ocp_qp_set_b(k, Data(dynamics.b), &qp_);
        }
        // The SQP Hessian uses [dx, du]. HPIPM expects Q = Hxx, R = Huu
        // and S = Hux. Pack the strided blocks into contiguous columns.
        if (k > 0) {
            Q_ = cost.H.topLeftCorner(nx, nx);
            d_ocp_qp_set_Q(k, Q_.data(), &qp_);
            d_ocp_qp_set_q(k, Data(cost.g), &qp_);
        }
        if (nu) {
            R_ = cost.H.bottomRightCorner(nu, nu);
            d_ocp_qp_set_R(k, R_.data(), &qp_);
            d_ocp_qp_set_r(k, Data(cost.g) + nx, &qp_);
            if (k > 0) {
                S_ = cost.H.bottomLeftCorner(nu, nx);
                d_ocp_qp_set_S(k, S_.data(), &qp_);
            }
        }
        LoadConstraints(k, stage.constraints);
    }

    void LoadConstraints(int k, const LinearConstraints &constraints) {
        const int nx = dimensions_.nx[dimensions_.N];
        const int nu = dimensions_.nu[k];
        if (dimensions_.nb[k]) {
            PrepareBounds(constraints_[k].boxes());
            box_indices_.resize(dimensions_.nb[k]);
            for (int i = 0; i < dimensions_.nb[k]; ++i) {
                box_indices_[i] = constraints_[k].boxes()[i].index;
            }
            d_ocp_qp_set_idxb(k, box_indices_.data(), &qp_);
            d_ocp_qp_set_lb(k, lower_.data(), &qp_);
            d_ocp_qp_set_ub(k, upper_.data(), &qp_);
            d_ocp_qp_set_lb_mask(k, lower_mask_.data(), &qp_);
            d_ocp_qp_set_ub_mask(k, upper_mask_.data(), &qp_);
        }
        if (!dimensions_.ng[k]) {
            return;
        }
        PrepareBounds(constraints_[k].general());
        G_.resize(dimensions_.ng[k], constraints.G.cols());
        for (int i = 0; i < dimensions_.ng[k]; ++i) {
            G_.row(i) = constraints.G.row(constraints_[k].general()[i].index);
        }
        if (k > 0) {
            d_ocp_qp_set_C(k, G_.data(), &qp_);
        }
        if (nu) {
            d_ocp_qp_set_D(k, G_.data() + nx * dimensions_.ng[k], &qp_);
        }
        d_ocp_qp_set_lg(k, lower_.data(), &qp_);
        d_ocp_qp_set_ug(k, upper_.data(), &qp_);
        d_ocp_qp_set_lg_mask(k, lower_mask_.data(), &qp_);
        d_ocp_qp_set_ug_mask(k, upper_mask_.data(), &qp_);
    }
};

HPIPMSolver::HPIPMSolver() : workspace_(std::make_unique<Workspace>()) {}
HPIPMSolver::~HPIPMSolver() = default;

QPSolution HPIPMSolver::Solve(const OCPQP &problem) {
    return workspace_->Solve(problem);
}

QPSolution HPIPMSolver::Workspace::Solve(const OCPQP &problem) {
    // Reuse duals and slacks only if the last QP converged and each row
    // still maps to the same bound. Pack checks this even at equal dimensions.
    bool warm_start = previous_success_;
    previous_success_ = false;
    if (!Validate(problem)) {
        return {};
    }
    const int nx = problem.back().cost.g.size();
    constraints_.resize(problem.size());
    for (size_t k = 0; k < problem.size(); ++k) {
        if (!constraints_[k].Pack(problem[k].constraints,
                                  nx,
                                  problem[k].cost.g.size() - nx,
                                  k == 0,
                                  warm_start)) {
            return {}; // inconsistent bounds
        }
    }
    if (!DimensionsMatch(problem)) {
        AllocateWorkspace(problem);
        warm_start = false;
    }
    for (int k = 0; k <= dimensions_.N; ++k) {
        LoadStage(k, problem[k]);
    }
    // HPIPM mode 2 uses the previous primal, dual and slack iterates with clipping.
    int mode = warm_start ? 2 : 0;
    d_ocp_qp_ipm_arg_set_warm_start(&mode, &options_);
    d_ocp_qp_ipm_solve(&qp_, &solution_, &options_, &workspace_);
    return ReadSolution(problem);
}

QPSolution HPIPMSolver::Workspace::ReadSolution(const OCPQP &problem) {
    const int nx = problem.back().cost.g.size();
    QPSolution result;
    d_ocp_qp_ipm_get_status(&workspace_, &result.status_code);
    d_ocp_qp_ipm_get_iter(&workspace_, &result.iterations);
    d_ocp_qp_ipm_get_max_res_stat(&workspace_, &result.residual.stationarity);
    d_ocp_qp_ipm_get_max_res_eq(&workspace_, &result.residual.equality);
    d_ocp_qp_ipm_get_max_res_ineq(&workspace_, &result.residual.inequality);
    d_ocp_qp_ipm_get_max_res_comp(&workspace_,
                                  &result.residual.complementarity);
    if (!result.converged()) {
        return result;
    }
    result.stage_delta.reserve(problem.size());
    for (int k = 0; k <= dimensions_.N; ++k) {
        Eigen::VectorXd z = Eigen::VectorXd::Zero(problem[k].cost.g.size());
        if (k > 0) {
            d_ocp_qp_sol_get_x(k, &solution_, z.data());
        }
        if (dimensions_.nu[k]) {
            d_ocp_qp_sol_get_u(k, &solution_, z.data() + nx);
        }
        result.stage_delta.push_back(std::move(z));
    }
    previous_success_ = true;
    return result;
}

} // namespace sqp
