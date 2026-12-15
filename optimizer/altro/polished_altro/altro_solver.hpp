//
// Created by LTsommer on 2024/6/25.
//

#ifndef ALTRO_SOLVER_HPP
#define ALTRO_SOLVER_HPP

#include "optimizer/altro/alilqr_solver.h"
#include "optimizer/common/cost_calc.h"
#include "optimizer/altro/polished_altro/projection_active_set.h"
#include "common/clock.hpp"
#include <iostream>
#include <numeric>
#include <algorithm>
#include <cassert>
#include <string_view>
#include <vector>

namespace altro {

enum class ProjectionStatus {
    Skipped,
    Converged,
    BackendFailed,
    NoImprovingStep,
    Stalled,
    UnstableWorkingSet,
    ReferenceMismatch,
    ReferenceUnavailable,
    IterationLimit,
};

inline constexpr bool ProjectionIncomplete(ProjectionStatus status) {
    return status != ProjectionStatus::Skipped &&
           status != ProjectionStatus::Converged;
}

inline constexpr std::string_view ProjectionStatusName(
        ProjectionStatus status) {
    switch (status) {
        case ProjectionStatus::Skipped:
            return "skipped";
        case ProjectionStatus::Converged:
            return "converged";
        case ProjectionStatus::BackendFailed:
            return "backend failed";
        case ProjectionStatus::NoImprovingStep:
            return "no improving step";
        case ProjectionStatus::ReferenceMismatch:
            return "reference mismatch";
        case ProjectionStatus::ReferenceUnavailable:
            return "reference unavailable";
        case ProjectionStatus::UnstableWorkingSet:
            return "unstable working set";
        case ProjectionStatus::Stalled:
            return "stalled";
        case ProjectionStatus::IterationLimit:
            return "iteration limit";
    }
    return "unknown";
}

} // namespace altro

enum class JacSize {
    None,
    Gradient,
    Jacobian,
};

template<typename T, unsigned M, unsigned N>
class ALTROSolver {
public:
    using CostUnionType = CostUnion<T, M, N>;
    template<class ConsType>
    using ConstraintValues =
            typename CostUnionType::template ConstraintValues<ConsType>;
    constexpr static double kDefaultConstraintEpsilon = 1.0e-3;
    constexpr static double kDefaultProjectionTrigger = 0.1;
    constexpr static double kTol = 1.0e-6;
    constexpr static double kConvRateTol = 0.9;
    constexpr static int kMaxLineSearchIter = 20;
    constexpr static int kMaxInnerIter = 10;
    constexpr static int kMaxOuterIter = 10;

public:
    OCP_VARIABLES(T, M, N)
    explicit ALTROSolver(std::unique_ptr<OCPInterface<T, M, N>> &&ocp_interface,
                         const vector<double> &steps)
        : step_sizes_(steps) {
        steps_num_ = steps.size();
        solver_.reset(
                new ALILQRSolver<T, M, N>(std::move(ocp_interface), steps));
        // ALTRO prints the combined summary after both clocks have stopped.
        solver_->set_print_summary(false);
    };

    virtual ~ALTROSolver() = default;

    // The outputs hold the last accepted trajectory, including when polishing stops short.
    altro::ProjectionStatus Solve(const State &x0,
                                  const Controls &u0,
                                  States &x_res_seq,
                                  Controls &u_res_seq) {
        StopWatch timer;
        timer.Start();
        working_set_ = {};
        States alilqr_x;
        Controls alilqr_u;
        solver_->Solve(x0, u0, alilqr_x, alilqr_u);
        const double alilqr_violation = solver_->max_violation();
        StopWatch proj_timer;
        proj_timer.Start();
        // Polishing is a local correction: from a trajectory still far from feasible, projecting
        // onto the linearized constraints can change it a lot and raise the cost, so it only
        // runs once AL-iLQR is close.
        const bool project = alilqr_violation < projection_trigger_;
        const auto projection = Polish(alilqr_x, alilqr_u, project);
        const double proj_ms = proj_timer.ElapsedMicroseconds() / 1.0e3;
        x_res_seq = alilqr_x;
        u_res_seq = alilqr_u;
        solver_->problem().cost_union_ptr()->EvaluateConstraints(x_res_seq,
                                                                  u_res_seq);
        const double dyn_residual = MaxDynamicsResidual(x_res_seq, u_res_seq);
        const double total_ms = timer.ElapsedMicroseconds() / 1.0e3;

        PrintSummary(alilqr_violation,
                     project,
                     projection,
                     proj_ms,
                     dyn_residual,
                     total_ms);
        if (report_costs_) {
            PrintSoftCosts(x_res_seq, u_res_seq);
        }
        return projection.status;
    }

    void SetCostReport(bool enabled) {
        report_costs_ = enabled;
        solver_->set_collect_initial_costs(enabled);
    }

    const auto &al_stats() const { return solver_->stats(); }

    bool reference_matched() const { return check_.matched; }

    const CostUnionType &costs() const {
        return solver_->problem().cost_union();
    }

    void set_verbose(const bool verbose) { solver_->set_verbose(verbose); }

    void set_print_summary(bool print) { print_summary_ = print; }

    // During polishing, satisfied constraints whose first-order distance to the boundary
    // (g / |grad g|, in z-space) is below this value are held in place.
    void SetActiveTolerance(double dist) {
        predictive_ = false;
        active_dist_ = dist;
    }

    void UsePredictiveActiveSet() { predictive_ = true; }

    // Polishing runs only when the AL-iLQR violation is below this value.
    void set_projection_trigger(const double violation) {
        projection_trigger_ = violation;
    }

    void set_projection_method(altro::ProjectionMethod method) {
        projection_method_ = method;
    }

    void set_update_config(const bool update) {
        solver_->set_update_config(update);
        check_reference_ = update;
    }

    MatrixXd CalcAllViolations(States &x,
                               Controls &u,
                               std::unordered_map<std::string, vector<double>>
                                       &violation_record) const {
        const auto &cost_union = solver_->problem().cost_union_ptr();
        vector<double> violations;
        violations.reserve((cost_union->immutable_eq_constraints().size() +
                            cost_union->immutable_ineq_constraints().size()) *
                           steps_num_);
        int rows = 0;
        for (const auto &cons_ptr : cost_union->immutable_eq_constraints()) {
            vector<double> vio;
            vio.reserve(steps_num_);
            std::cout << cons_ptr->GetName() << "\n";
            for (int t = 0; t < steps_num_; ++t) {
                bool success = cons_ptr->Evaluate(t, x[t], u[t]);
                if (success) {
                    double violation = cons_ptr->constraint_value();
                    violations.emplace_back(violation);
                    vio.emplace_back(violation);
                }
            }
            std::string name =
                    cost_union->type_names().at(cons_ptr->GetTypeIndex());
            violation_record[name] = vio;
            ++rows;
        }

        for (const auto &cons_ptr : cost_union->immutable_ineq_constraints()) {
            vector<double> vio;
            vio.reserve(steps_num_);
            std::cout << cons_ptr->GetName() << "\n";
            for (int t = 0; t < steps_num_; ++t) {
                bool success = cons_ptr->Evaluate(t, x[t], u[t]);
                if (success) {
                    double violation = cons_ptr->constraint_value();
                    violations.emplace_back(violation);
                    vio.emplace_back(violation);
                }
            }
            std::string name =
                    cost_union->type_names().at(cons_ptr->GetTypeIndex());
            violation_record[name] = vio;
            ++rows;
        }

        Eigen::Map<Eigen::Matrix<T,
                                 Eigen::Dynamic,
                                 Eigen::Dynamic,
                                 Eigen::RowMajor>>
                Violations(violations.data(), rows, steps_num_);
        return Violations;
    }

private:
    // ------------------------------------------------------------------------------
    // Solution polishing (ALTRO, Howell et al. 2019, Sec. IV-C).
    // The trajectory is projected onto the active constraints, weighted by the cost Hessian H:
    //     min 1/2 dz^T H dz + 1/(2 delta) |C dz + c|^2
    //     s.t. dx_{t+1} = A_t dx_t + B_t du_t,   dx_0 = 0
    // where C dz + c = 0 are the linearized active constraint rows. The dynamics are kept
    // exactly; the constraints enter as a 1/delta penalty, which for small delta approaches the
    // exact projection and, when the rows cannot all be met (more active rows than controls, or
    // conflicting rows), gives a damped least-squares compromise. delta is adapted like
    // Levenberg-Marquardt: it shrinks after an accepted step and grows after a rejected one.
    //
    // Riccati and sparse KKT solve the same linearized problem. Both apply the control
    // correction by a nonlinear rollout from x_0, with feedback gains when using Riccati.
    // ------------------------------------------------------------------------------
    // relative to the normalized H, keeps it positive definite
    constexpr static double kHessianReg = 1.0e-6;
    constexpr static double kDampingInit = 1.0e-6;
    constexpr static double kDampingMin = 1.0e-10;
    constexpr static int kMaxDampingTries = 8;
    constexpr static int kMaxProjectionLineSearch = 6;
    constexpr static int kMaxProjectionIter = 30;
    // relative decrease per step
    constexpr static double kMinProjectionProgress = 1.0e-3;

    using StageQuadratic = altro::StageQuadratic<T, M, N>;

    // The metric is the soft Hessian scaled to unit mean diagonal before
    // regularization. The linear term comes only from the active rows.
    std::vector<StageQuadratic> BuildCostHessian(const States &x,
                                                const Controls &u) const {
        const auto &cost_union = solver_->problem().cost_union_ptr();
        std::vector<StageQuadratic> h(steps_num_ + 1);
        double diag_sum = 0.0;
        for (int t = 0; t <= steps_num_; ++t) {
            const Control u_t = t < steps_num_ ? u[t] : Control::Zero();
            h[t].Qxx.setZero();
            h[t].Quu.setZero();
            h[t].Qux.setZero();
            h[t].qx.setZero();
            h[t].qu.setZero();
            for (const auto &ct : cost_union->cost_terms()) {
                MatrixLXX cur_lxx = MatrixLXX::Zero();
                MatrixLUU cur_luu = MatrixLUU::Zero();
                MatrixLXU cur_lxu = MatrixLXU::Zero();
                if (ct->Hessian(t, x[t], u_t, cur_lxx, cur_luu, cur_lxu)) {
                    h[t].Qxx += cur_lxx;
                    h[t].Quu += cur_luu;
                    h[t].Qux += cur_lxu.transpose();
                }
            }
            if (t >= 1) {
                diag_sum += h[t].Qxx.diagonal().cwiseAbs().sum(); // x_0 is fixed
            }
            if (t < steps_num_) {
                diag_sum += h[t].Quu.diagonal().cwiseAbs().sum();
            }
        }
        const double scale = std::max(
                diag_sum / (steps_num_ * static_cast<double>(M + N)), 1e-12);
        for (auto &b : h) {
            b.Qxx = b.Qxx / scale + kHessianReg * MatrixLXX::Identity();
            b.Quu = b.Quu / scale + kHessianReg * MatrixLUU::Identity();
            b.Qux /= scale;
        }
        return h;
    }

    using ActiveRow = altro::ProjectionRow<T, M, N>;

    // Largest violation of the original (hinge) constraints: |c| for equalities, max(c, 0)
    // for inequalities. This is what the solver reports and what the line search compares.
    double MaxConstraintViolation(const States &x, const Controls &u,
                                  bool record = false) {
        auto &cost_union = solver_->problem().cost_union_ptr();
        double v = 0.0;
        if (record) {
            check_.worst = "none";
            check_.stage = -1;
        }
        auto count = [&](double g, const auto &constraint, int t) {
            if (!std::isfinite(g)) {
                g = std::numeric_limits<double>::infinity();
            }
            if (g > v) {
                v = g;
                if (record) {
                    check_.worst = constraint->GetName();
                    check_.stage = t;
                }
            }
        };
        for (int t = 0; t <= steps_num_; ++t) {
            const Control u_t = t < steps_num_ ? u[t] : Control::Zero();
            for (auto &c : cost_union->eq_constraints()) {
                if (c->Evaluate(t, x[t], u_t)) {
                    count(std::fabs(c->constraint_value()), c, t);
                }
            }
            for (auto &c : cost_union->ineq_constraints()) {
                if (c->Evaluate(t, x[t], u_t)) {
                    count(c->constraint_value(), c, t);
                }
            }
        }
        return v;
    }

    double MaxDynamicsResidual(const States &x, const Controls &u) const {
        const auto &model = solver_->problem().model();
        double v = 0.0;
        for (int t = 0; t < steps_num_; ++t) {
            v = std::max(
                    v,
                    model->StateDifference(x[t + 1],
                                           model->ForwardCalculation(
                                                   x[t], u[t], step_sizes_[t]))
                            .template lpNorm<Eigen::Infinity>());
        }
        return v;
    }

    // Keep feasible rows as candidates only for predictive selection.
    std::vector<ActiveRow> CollectActiveRows(const States &x,
                                             const Controls &u) const {
        auto &cost_union = solver_->problem().cost_union_ptr();
        std::vector<ActiveRow> rows;
        const size_t per_stage = predictive_
                ? 2 * cost_union->immutable_ineq_constraints().size() +
                  cost_union->immutable_eq_constraints().size()
                : 4;
        rows.reserve(per_stage * (steps_num_ + 1));
        RawConstraintRows<T, M, N> raw;
        for (int t = 0; t <= steps_num_; ++t) {
            const Control u_t = t < steps_num_ ? u[t] : Control::Zero();
            for (auto &c : cost_union->eq_constraints()) {
                if (!c->Evaluate(t, x[t], u_t)) {
                    continue;
                }
                c->Gradient(t, x[t], u_t);
                rows.push_back({t, c->constraint_value(), c->gradient_x(),
                                c->gradient_u(), false});
            }
            for (auto &c : cost_union->ineq_constraints()) {
                if (!c->Evaluate(t, x[t], u_t)) {
                    continue;
                }
                raw.clear();
                if (c->RawConstraints(t, x[t], u_t, raw)) {
                    for (const auto &r : raw) {
                        if (predictive_) {
                            rows.push_back({t, r.g, r.gx, r.gu, r.g <= 0.0});
                            continue;
                        }
                        const double norm = std::max(
                                std::sqrt(r.gx.squaredNorm() + r.gu.squaredNorm()), 1e-12);
                        if (r.g > kTol || r.g / norm > -active_dist_) {
                            rows.push_back({t, std::max(r.g, 0.0), r.gx, r.gu, false});
                        }
                    }
                } else if (c->constraint_value() > kTol) {
                    c->Gradient(t, x[t], u_t);
                    rows.push_back({t, c->constraint_value(), c->gradient_x(),
                                    c->gradient_u(), false});
                }
            }
        }
        return rows;
    }

    // Applies the step by a nonlinear rollout from x_0, optionally with feedback gains. Returns
    // false, without calling the model further, as soon as a state or control is not finite.
    bool Rollout(const States &x,
                 const Controls &u,
                 const std::vector<VecU> &k,
                 const std::vector<Eigen::Matrix<T, N, M>> &K,
                 const double alpha,
                 States &x_new,
                 Controls &u_new) const {
        const auto &model = solver_->problem().model();
        x_new.resize(steps_num_ + 1);
        u_new.resize(steps_num_);
        x_new[0] = x[0];
        for (int t = 0; t < steps_num_; ++t) {
            if (K.empty()) {
                u_new[t] = u[t] + alpha * k[t];
            } else {
                u_new[t] = u[t] + alpha * k[t] +
                           K[t] * model->StateDifference(x_new[t], x[t]);
            }
            if (!x_new[t].allFinite() or !u_new[t].allFinite()) {
                return false;
            }
            x_new[t + 1] = model->ForwardCalculation(
                    x_new[t], u_new[t], step_sizes_[t]);
        }
        return x_new[steps_num_].allFinite();
    }

    struct ProjectionResult {
        altro::ProjectionStatus status;
        int accepted_steps;
    };

    struct ReferenceCheck {
        int corrections = 0;
        double frozen = 0.0;
        double first_fresh = std::numeric_limits<double>::quiet_NaN();
        double fresh = std::numeric_limits<double>::quiet_NaN();
        std::string worst;
        int stage = -1;
        bool matched = false;
    } check_;

    ProjectionResult Polish(States &x, Controls &u, bool project) {
        using Status = altro::ProjectionStatus;
        check_ = {};
        auto &costs = *solver_->problem().cost_union_ptr();
        int used = 0;
        double previous = std::numeric_limits<double>::infinity();
        for (;;) {
            const auto result = project
                    ? ProjectTrajectory(x, u, kMaxProjectionIter - used)
                    : ProjectionResult{Status::Skipped, 0};
            used += result.accepted_steps;
            if (!check_reference_) {
                return {result.status, used};
            }
            check_.frozen = MaxConstraintViolation(x, u);
            check_.matched = costs.MatchConstraints(x);
            if (!check_.matched) {
                check_.fresh = std::numeric_limits<double>::quiet_NaN();
                check_.worst = "unavailable";
                check_.stage = -1;
                return {result.status == Status::Converged
                                ? Status::ReferenceUnavailable : result.status, used};
            }
            check_.fresh = MaxConstraintViolation(x, u, true);
            if (check_.corrections == 0) {
                check_.first_fresh = check_.fresh;
            }
            if (solver_->verbose()) {
                std::cout << "Projection after rematch " << check_.corrections
                          << ": " << check_.frozen << " -> " << check_.fresh
                          << " " << check_.worst << " " << check_.stage << "\n";
            }
            if (result.status != Status::Converged || check_.fresh < kTol) {
                return {result.status, used};
            }
            // A new reference starts a new linearization, never a new budget.
            if (used >= kMaxProjectionIter || !(check_.fresh < previous) ||
                (check_.corrections > 0 && result.accepted_steps == 0)) {
                return {Status::ReferenceMismatch, used};
            }
            previous = check_.fresh;
            ++check_.corrections;
            costs.RefreshCostReferences();
        }
    }

    ProjectionResult ProjectTrajectory(States &x, Controls &u, int budget) {
        using altro::ProjectionStatus;
        // Start from a dynamically consistent trajectory (AL-iLQR already gives one; this only
        // removes round-off) so both methods can use zero dynamics residuals.
        {
            const std::vector<VecU> k0(steps_num_, VecU::Zero());
            States x_r;
            Controls u_r;
            // AL-iLQR only returns finite trajectories, so this cannot fail.
            const bool rollout_ok = Rollout(x, u, k0, {}, 0.0, x_r, u_r);
            assert(rollout_ok &&
                   "ALTRO: the AL-iLQR trajectory must be finite");
            (void)rollout_ok;
            x = std::move(x_r);
        }
        const std::vector<StageQuadratic> h = BuildCostHessian(x, u);
        double delta = kDampingInit;
        int accepted_steps = 0;
        double v_prev = std::numeric_limits<double>::infinity();
        const auto &model = solver_->problem().model();
        std::vector<altro::LinearDynamics<T, M, N>> dynamics;
        dynamics.reserve(steps_num_);

        for (int iter = 0; iter < budget; ++iter) {
            const double v = MaxConstraintViolation(x, u);
            if (solver_->verbose()) {
                std::cout << "ALTRO projection iter " << iter
                     << ": max violation = " << v << "\n";
            }
            if (v < kTol) {
                return {ProjectionStatus::Converged, accepted_steps};
            }
            // Conflicting rows: the steps converge to a least-squares compromise and stop
            // making progress.
            if (v > (1.0 - kMinProjectionProgress) * v_prev) {
                if (solver_->verbose()) {
                    std::cout << "ALTRO projection: violation stalled, stop\n";
                }
                return {ProjectionStatus::Stalled, accepted_steps};
            }
            v_prev = v;

            const std::vector<ActiveRow> rows = CollectActiveRows(x, u);
            // The projection trajectory may have moved since the last iLQR pass.
            // Linearize here once and reuse A and B across damping retries.
            dynamics.clear();
            for (int t = 0; t < steps_num_; ++t) {
                auto &stage = dynamics.emplace_back();
                model->Jacobians(x[t], u[t], step_sizes_[t], stage.A, stage.B);
            }
            bool accepted = false;
            bool backend_solved = false;
            bool unstable = false;
            for (int tries = 0; tries < kMaxDampingTries and !accepted;
                 ++tries) {
                altro::ProjectionStep<T, M, N> step;
                const auto before = working_set_;
                const auto direction = altro::SolveWorkingSet(
                        projection_method_, dynamics, h, rows, delta, step, working_set_);
                if (predictive_ && solver_->verbose()) {
                    std::cout << "Working set: mandatory=" << working_set_.mandatory
                              << " added=" << working_set_.added - before.added
                              << " released=" << working_set_.released - before.released
                              << " resolves=" << working_set_.resolves - before.resolves << "\n";
                }
                unstable |= direction == altro::DirectionStatus::Unstable;
                if (direction == altro::DirectionStatus::Solved) {
                    backend_solved = true;
                    // Backtracking on the max constraint violation.
                    double alpha = 1.0;
                    for (int ls = 0; ls < kMaxProjectionLineSearch; ++ls) {
                        States x_n;
                        Controls u_n;
                        // A non-finite trial is rejected like one that does not reduce the
                        // violation.
                        if (Rollout(x,
                                    u,
                                    step.control_delta,
                                    step.feedback,
                                    alpha,
                                    x_n,
                                    u_n) and
                            MaxConstraintViolation(x_n, u_n) < v) {
                            x = std::move(x_n);
                            u = std::move(u_n);
                            accepted = true;
                            break;
                        }
                        alpha *= 0.5;
                    }
                } else if (solver_->verbose()) {
                    std::cout << "ALTRO projection: "
                         << altro::ProjectionMethodName(projection_method_)
                         << " failed to find a stable direction at damping " << delta << "\n";
                }
                delta = accepted ? std::max(delta / 10.0, kDampingMin)
                                 : delta * 100.0;
            }
            if (!accepted) {
                if (!backend_solved && unstable) {
                    return {ProjectionStatus::UnstableWorkingSet, accepted_steps};
                }
                return {backend_solved ? ProjectionStatus::NoImprovingStep
                                       : ProjectionStatus::BackendFailed,
                        accepted_steps};
            }
            ++accepted_steps;
        }
        // The final accepted step may have reached tolerance at the iteration limit.
        return {MaxConstraintViolation(x, u) < kTol
                        ? ProjectionStatus::Converged
                        : ProjectionStatus::IterationLimit,
                accepted_steps};
    }

    void PrintSoftCosts(const States &x, const Controls &u) const {
        // Keep the reference used by polishing. Do not re-anchor for reporting.
        const auto &costs = solver_->problem().cost_union();
        const auto &initial = solver_->initial_costs();
        const auto final = costs.SoftCosts(x, u);
        const double total = std::accumulate(final.begin(), final.end(), 0.0);
        std::cout << "Soft costs (excluding AL)\nTerm\tInitial (raw)\tScale\tFinal\tFinal %\n";
        for (size_t i = 0; i < final.size(); ++i) {
            std::cout << costs.cost_terms()[i]->GetName() << '\t'
                      << initial[i] << '\t'
                      << costs.cost_terms()[i]->initial_scale() << '\t'
                      << final[i] << '\t'
                      << (total > 0.0 ? 100.0 * final[i] / total : 0.0) << '\n';
        }
        std::cout << "Total\t"
                  << std::accumulate(initial.begin(), initial.end(), 0.0)
                  << "\t-\t" << total << '\n';
    }

    void PrintSummary(double alilqr_violation,
                      bool project,
                      const ProjectionResult &projection,
                      double proj_ms,
                      double dyn_residual,
                      double total_ms) const {
        if (!print_summary_) {
            return;
        }

        std::cout << "AL-iLQR Solver Status : ";
        solver_->ShowSolverState();
        std::cout << "AL-iLQR iterations : " << solver_->total_iterations()
             << ", time : " << solver_->solve_time_ms() << " ms\n";
        const auto &stats = solver_->stats();
        std::cout << "AL-iLQR us (derivatives, backward, forward, update) : "
                  << stats.derivative_us << " " << stats.backward_us << " "
                  << stats.forward_us << " " << stats.update_us << "\n"
                  << "AL-iLQR counts (outer, backward, derivatives, searches, trials) : "
                  << stats.outer << " " << stats.backward_calls << " "
                  << stats.derivative_calls << " " << stats.searches << " "
                  << stats.trials << "\n";
        std::cout << "AL-iLQR max_violation : " << alilqr_violation << "\n";
        if (project) {
            std::cout << "ALTRO projection method : "
                 << altro::ProjectionMethodName(projection_method_) << "\n";
            std::cout << "ALTRO projection : " << projection.accepted_steps
                 << " steps, " << proj_ms << " ms\n";
        } else {
            std::cout << "ALTRO projection skipped: AL-iLQR violation above "
                 << projection_trigger_ << "\n";
        }
        std::cout << "ALTRO projection status : "
             << altro::ProjectionStatusName(projection.status) << "\n";
        if (predictive_) {
            std::cout << "Active set (mandatory last, added, released, resolves, cycles, exhausted) : "
                      << working_set_.mandatory << " " << working_set_.added << " "
                      << working_set_.released << " " << working_set_.resolves << " "
                      << working_set_.cycles << " " << working_set_.exhausted << "\n";
        }
        if (check_reference_) {
            std::cout << "Reference check : "
                      << (!check_.matched ? "unavailable" :
                          check_.fresh < kTol ? "passed" : "failed") << "\n"
                      << "Reference corrections : " << check_.corrections << "\n"
                      << "First fresh violation : " << check_.first_fresh << "\n"
                      << "Frozen violation : " << check_.frozen << "\n"
                      << "Fresh violation : " << check_.fresh << "\n"
                      << "Worst constraint : " << check_.worst << " " << check_.stage << "\n";
        }
        std::cout << "ALTRO solver max violation : " << max_violation() << "\n";
        const auto &cost_union = solver_->problem().cost_union_ptr();
        for (const auto &cons_ptr : cost_union->immutable_eq_constraints()) {
            std::cout << "  " << cons_ptr->GetName()
                 << " max violation : " << cons_ptr->GetMaxViolation() << "\n";
        }
        for (const auto &cons_ptr : cost_union->immutable_ineq_constraints()) {
            std::cout << "  " << cons_ptr->GetName()
                 << " max violation : " << cons_ptr->GetMaxViolation() << "\n";
        }
        std::cout << "ALTRO dynamics residual : " << dyn_residual << "\n";
        std::cout << "altro solver consumes : " << total_ms << " ms\n";
    }

    const double max_violation() const {
        return solver_->problem().cost_union_ptr()->max_violation();
    }

private:
    std::unique_ptr<ALILQRSolver<T, M, N>> solver_;
    std::vector<double> step_sizes_;
    int steps_num_;
    bool check_reference_ = false;
    bool predictive_ = false;
    altro::WorkingSetStats working_set_;
    double active_dist_ = 0.05;
    double projection_trigger_ = kDefaultProjectionTrigger;
    bool print_summary_ = true;
    bool report_costs_ = false;
    altro::ProjectionMethod projection_method_ =
            altro::ProjectionMethod::Riccati;
};

#endif //ALTRO_SOLVER_HPP
