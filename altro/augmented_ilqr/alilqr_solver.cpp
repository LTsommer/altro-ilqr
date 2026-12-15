//
// Created by LTsommer on 2024/5/30.
//

#include "augmented_ilqr/alilqr_solver.h"
#include "clock.hpp"
#include "common/math_utils.h"
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <cmath>
#include <numeric>
#include <limits>

using std::cout;

template<typename T, unsigned int M, unsigned int N>
void ALILQRSolver<T, M, N>::Solve(const State &x0,
                                  const Controls &u0,
                                  States &x_res_seq,
                                  Controls &u_res_seq) {
    std::unique_ptr<ILQRSolverState<T, M, N>> ilqr_state =
            std::make_unique<ILQRSolverState<T, M, N>>(step_sizes().size());
    // A reused solver must start with unscaled soft terms.
    const auto &costs = Problem().GetCostUnion();
    if (costs.GetConfig().initial_cost_limit > 0.0) {
        for (const auto &term : costs.GetCostTerms()) {
            term->ResetInitialScale();
        }
    }
    // A nonfinite initial rollout leaves no valid trajectory to return.
    const State initial_state = Problem().GetModel()->PrepareInitialState(x0);
    if (!std::isfinite(InitTraj(initial_state, u0, ilqr_state.get()))) {
        assert(false && "ALILQRSolver: initial rollout must be finite and within the model input range");
        std::abort();
    }
    GenerateTrajectory(ilqr_state.get());
    x_res_seq = ilqr_state->x_seq_;
    u_res_seq = ilqr_state->u_seq_;
}

template<typename T, unsigned int M, unsigned int N>
double ALILQRSolver<T, M, N>::InitTraj(
        const State &x_0,
        const Controls &u_0,
        ILQRSolverState<T, M, N> *ilqr_state) const {
    // Extra initialization
    ilqr_state->x0_ = x_0;
    ilqr_state->x_seq_[0] = x_0;
    ilqr_state->trial_u_seq_ = u_0;
    ilqr_state->dV_ = Vector2d::Zero();

    // The first rollout uses u0 with zero feedback gains. Its result becomes
    // the nominal trajectory for the first backward pass.
    ilqr_state->cost_ = RollOut(ilqr_state);
    ilqr_state->x_seq_.swap(ilqr_state->trial_x_seq_);
    ilqr_state->u_seq_.swap(ilqr_state->trial_u_seq_);

    return ilqr_state->cost_;
}

template<typename T, unsigned int M, unsigned int N>
void ALILQRSolver<T, M, N>::GenerateTrajectory(
        ILQRSolverState<T, M, N> *ilqr_state) {
    StopWatch stop_watch_total;
    stop_watch_total.start();
    stats_ = {};

    const auto &cost_union = Problem().GetCostUnionPtr();
    const double limit = cost_union->GetConfig().initial_cost_limit;
    max_penalty_ = 0.0;
    ilqr_state->status_ = SolverStatus::OCPUnsolved;
    int total_iters = 0;
    double prev_max_violation = std::numeric_limits<double>::infinity();

    // Outer loop: augmented Lagrangian. Each outer iteration solves the unconstrained
    // problem for fixed multipliers / penalties, then updates them once.
    for (int outer = 0; outer < kMaxOuterIter_; ++outer) {
        ++stats_.outer;
        bool need_to_recompute = true; // if to recompute derivatives
        bool inner_failed = false;

        // Re-anchor reference points / heading / boundaries to the current trajectory once per
        // outer iteration, so every inner iLQR solve minimizes one fixed objective (changing it
        // after each accepted step would make the line search compare costs of different
        // problems). The cost of the current trajectory changes with it.
        const bool measure = outer == 0 && (collect_costs_ || limit > 0.0);
        if (update_config_ || measure) {
            StopWatch stop_watch;
            stop_watch.start();
            if (update_config_) {
                cost_union->UpdateConfig(ilqr_state->x_seq());
            }
            if (measure) {
                initial_costs_ = cost_union->SoftCosts(ilqr_state->x_seq(),
                                                      ilqr_state->u_seq());
                const auto &terms = cost_union->GetCostTerms();
                if (limit > 0.0) {
                    for (size_t i = 0; i < terms.size(); ++i) {
                        terms[i]->ScaleFromInitialCost(initial_costs_[i], limit);
                    }
                }
            }
            if (update_config_ || limit > 0.0) {
                ilqr_state->cost_ = EvaluateTotalCost(ilqr_state->x_seq(),
                                                      ilqr_state->u_seq());
            }
            stats_.update_us +=
                    stop_watch.elapsed_microseconds();
        }

        // Inner loop: plain iLQR on the current augmented Lagrangian.
        for (int iter = 0; iter < kMaxIter_; ++iter, ++total_iters) {

            //--------------------------------------------------------------------------
            // STEP 1: Differentiate dynamics and cost along new trajectory
            StopWatch stop_watch;
            stop_watch.start();
            if (need_to_recompute) {
                ++stats_.derivative_calls;
                InitializeILQRSolverState(ilqr_state);
                need_to_recompute = false;
            }
            stats_.derivative_us += stop_watch.elapsed_microseconds();

            //--------------------------------------------------------------------------
            // STEP 2: Backward pass, compute optimal control law and cost-to-go
            stop_watch.start();
            ++stats_.backward_calls;
            const bool backward_ok = BackwardProcess(ilqr_state);
            stats_.backward_us += stop_watch.elapsed_microseconds();
            if (!backward_ok) {
                if (verbose_) {
                    cout << "EXIT inner loop: regularization failed\n";
                }
                inner_failed = true;
                break;
            }

            // Inner convergence, part 1: the quadratic model predicts a negligible decrease
            // for a full step, relative to the current cost. Measured in cost units, so it does
            // not depend on how large the controls happen to be (the old test on |k| / (|u| + 1)
            // stopped almost immediately when the controls are tiny, e.g. ddkappa ~ 1e-2).
            const double cost_scale =
                    std::max(1.0, std::fabs(ilqr_state->cost_));
            // A negative prediction means the local model is not trustworthy here (e.g. an
            // indefinite cost Hessian), not that we have converged; let the line search decide.
            const double expected_full =
                    -(ilqr_state->dV_(0) + ilqr_state->dV_(1));
            if (expected_full >= 0.0 and
                expected_full < kTolExpRel_ * cost_scale) {
                break;
            }

            //--------------------------------------------------------------------------
            // STEP 3: Forward pass / line-search to find new control sequence,
            // trajectory, cost
            stop_watch.start();
            double dcost = 0.0;    // cost decrease
            double ratio = 0.0;    // ratio of actual vs expected cost reduction
            double expected = 0.0; // expected cost reduction
            double new_cost = 0.0; // cost after forward pass
            ++stats_.searches;
            const bool is_fwd_pass_done = ForwardProcess(&new_cost,
                                                         &dcost,
                                                         &expected,
                                                         &ratio,
                                                         ilqr_state);
            stats_.forward_us += stop_watch.elapsed_microseconds();

            ilqr_state->g_norm_ =
                    GetGradientNorm(ilqr_state->k_, ilqr_state->u_seq_);

            //--------------------------------------------------------------------------
            // STEP 4: accept step (or not), check inner convergence
            if (is_fwd_pass_done) {
                need_to_recompute = true;
                // Inner convergence, part 2: the accepted step barely reduced the cost.
                if (dcost < kTolFunRel_ * cost_scale) {
                    break;
                }
            } else {
                IncreaseRho(ilqr_state->drho_, ilqr_state->rho_);
                if (ilqr_state->rho_ >= krhoMax_) {
                    if (verbose_) {
                        cout << "EXIT inner loop: rho > rhoMax\n";
                    }
                    inner_failed = true;
                    break;
                }
            }
        }

        // Evaluate constraints on the accepted trajectory (this also refreshes the values
        // the dual update below uses, instead of the last rejected line-search trial).
        cost_union->EvaluateConstraints(ilqr_state->x_seq(),
                                        ilqr_state->u_seq());
        const double max_violation = cost_union->GetMaxViolation();
        if (verbose_) {
            cout << "AL outer iter " << outer
                 << ": max_violation = " << max_violation
                 << ", max_penalty = " << max_penalty_ << "\n";
        }

        if (max_violation < kViolationTol_) {
            ilqr_state->status_ = SolverStatus::OCPSolved;
            break;
        }
        if (inner_failed) {
            ilqr_state->status_ = SolverStatus::RegularizationFailed;
            break;
        }

        // Penalties are capped (ConstraintValue::kMaxPenalty), so reaching the cap is not a
        // failure by itself: the multipliers keep improving. Stop only when some penalty is
        // already at the cap and the violation has stopped decreasing.
        if (AnyPenaltyAtMax() and
            max_violation > kStallRatio_ * prev_max_violation) {
            if (verbose_) {
                cout << "EXIT: penalty at its cap and no further progress\n";
            }
            ilqr_state->status_ = SolverStatus::MaxPenalty;
            break;
        }
        prev_max_violation = max_violation;

        UpdateDualsAndPenalties();
        UpdateConvergenceState();

        // Multipliers and penalties changed, so the AL cost of the current trajectory changed.
        ilqr_state->cost_ =
                EvaluateTotalCost(ilqr_state->x_seq(), ilqr_state->u_seq());

        if (outer == kMaxOuterIter_ - 1) {
            if (verbose_) {
                cout << "EXIT: Maximum outer iterations reached\n";
            }
            ilqr_state->status_ = SolverStatus::MaxIterReached;
        }
    } // end AL outer loop

    status_ = ilqr_state->status_;
    // Report violations against the boundaries at the final positions.
    if (update_config_) {
        cost_union->UpdateConfig(ilqr_state->x_seq());
    }
    cost_union->EvaluateConstraints(ilqr_state->x_seq(), ilqr_state->u_seq());
    const double max_violation = cost_union->GetMaxViolation();
    // Stop the clock before printing, so console output is not counted as solve time.
    const auto total_time_microseconds =
            stop_watch_total.elapsed_microseconds();
    total_iters_ = total_iters;
    solve_time_ms_ = total_time_microseconds / 1.0e3;
    PrintSummary(max_violation, total_time_microseconds);
}

template<typename T, unsigned int M, unsigned int N>
void ALILQRSolver<T, M, N>::PrintSummary(
        double max_violation, std::uint64_t total_time_microseconds) const {
    if (!print_summary_) {
        return;
    }

    const auto &cost_union = Problem().GetCostUnionPtr();
    cout << "Solver Status : ";
    ShowSolverState();
    cout << "total iLQR iterations : " << total_iters_ << "\n";
    cout << "max_violation : " << max_violation << "\n";
    for (const auto &cons_ptr : cost_union->GetImmutableEqConstraints()) {
        cout << "  " << cons_ptr->GetName()
             << " max violation : " << cons_ptr->GetMaxViolation() << "\n";
    }
    for (const auto &cons_ptr : cost_union->GetImmutableIneqConstraints()) {
        cout << "  " << cons_ptr->GetName()
             << " max violation : " << cons_ptr->GetMaxViolation() << "\n";
    }
    cout << "AL-iLQR total time : " << total_time_microseconds / 1.0e3 << "ms\n"
         << "calc Gradient and Hessian : "
         << stats_.derivative_us / 1.0e3 << "ms\n"
         << "backward process : " << stats_.backward_us / 1.0e3
         << "ms\n"
         << "forward process : " << stats_.forward_us / 1.0e3 << "ms\n"
         << "update boundary, ref_points, ref_angle etc :"
         << stats_.update_us / 1.0e3 << "ms\n"
         << "unknown consumption : "
         << (total_time_microseconds -
             (stats_.derivative_us + stats_.backward_us +
              stats_.forward_us + stats_.update_us)) /
                    1.0e3
         << "ms\n";
}

template<typename T, unsigned int M, unsigned int N>
double ALILQRSolver<T, M, N>::EvaluateTotalCost(const States &x,
                                                const Controls &u) const {
    const auto &problem = Problem();
    double total_cost = 0.0;
    const uint32_t step_nums = step_sizes_.size();
    for (int t = 0; t < static_cast<int>(step_nums); ++t) {
        total_cost += problem.Evaluate(t, x[t], u[t]);
    }
    total_cost += problem.Evaluate(step_nums, x[step_nums], Control::Zero());
    return total_cost;
}

template<typename T, unsigned M, unsigned N>
void ALILQRSolver<T, M, N>::UpdateDualsAndPenalties() const {
    const auto &cost_union = Problem().GetCostUnionPtr();
    for (auto &cons_ptr : cost_union->GetEqConstraints()) {
        cons_ptr->UpdateDual();
        cons_ptr->UpdatePenalty();
    }

    for (auto &cons_ptr : cost_union->GetIneqConstraints()) {
        cons_ptr->UpdateDual();
        cons_ptr->UpdatePenalty();
    }
}

template<typename T, unsigned M, unsigned N>
bool ALILQRSolver<T, M, N>::AnyPenaltyAtMax() const {
    const auto &cost_union = Problem().GetCostUnionPtr();
    for (const auto &cons_ptr : cost_union->GetImmutableEqConstraints()) {
        if (cons_ptr->AnyPenaltyAtMax()) {
            return true;
        }
    }
    for (const auto &cons_ptr : cost_union->GetImmutableIneqConstraints()) {
        if (cons_ptr->AnyPenaltyAtMax()) {
            return true;
        }
    }
    return false;
}

template<typename T, unsigned M, unsigned N>
void ALILQRSolver<T, M, N>::UpdateConvergenceState() {
    const auto &cost_union = Problem().GetCostUnionPtr();
    for (const auto &cons_ptr : cost_union->GetImmutableEqConstraints()) {
        max_penalty_ = std::max(max_penalty_, cons_ptr->GetMaxPenalty());
    }
    for (const auto &cons_ptr : cost_union->GetImmutableIneqConstraints()) {
        max_penalty_ = std::max(max_penalty_, cons_ptr->GetMaxPenalty());
    }
}

template<typename T, unsigned int M, unsigned int N>
bool ALILQRSolver<T, M, N>::ForwardProcess(
        double *new_cost,
        double *dcost,
        double *expected,
        double *ratio,
        ILQRSolverState<T, M, N> *ilqr_state) {
    bool is_fwd_pass_done = false;
    double alpha = 1.0;
    double gamma = 0.5;
    for (int i = 0; i < 20; ++i) {
        // Start each trial from the same nominal controls. RollOut adds feedback
        // in place, so reusing the previous trial's values would apply it twice.
        auto &trial_u = ilqr_state->trial_u_seq_;
        for (int j = 0; j < static_cast<int>(ilqr_state->u_seq_.size()); j++) {
            trial_u[j] = ilqr_state->u_seq_[j] + ilqr_state->k_[j] * alpha;
        }

        ++stats_.trials;
        *new_cost = RollOut(ilqr_state);
        // A trial whose state, control or cost is not finite is rejected explicitly (it used to
        // be rejected only because comparisons with NaN are false).
        if (!std::isfinite(*new_cost)) {
            if (verbose_) {
                cout << "Line search: alpha = " << alpha
                     << " gives a non-finite trajectory, rejected\n";
            }
            alpha *= gamma;
            continue;
        }

        *dcost = ilqr_state->cost_ - *new_cost;
        *expected = -alpha * (ilqr_state->dV_(0) + alpha * ilqr_state->dV_(1));

        if (*expected > 0) {
            *ratio = *dcost / *expected;
        } else {
            *ratio = sgn(*dcost);
            ilqr_state->status_ = SolverStatus::CostIncrease;
            if (verbose_) {
                cout << "Warning: non-positive expected reduction\n";
            }
        }

        // Armijo-like acceptance as in [Tassa 2012]: only a lower bound on the ratio.
        // (Previously compared against krhoMax_, which was a typo for kRationMax_.)
        if (*ratio > kRatioMin_) {
            is_fwd_pass_done = true;
            DecreaseRho(ilqr_state->drho_, ilqr_state->rho_);
            // Accept states and controls together. Rejected trials leave both
            // nominal sequences intact, even if a rollout stopped early.
            ilqr_state->x_seq_.swap(ilqr_state->trial_x_seq_);
            ilqr_state->u_seq_.swap(ilqr_state->trial_u_seq_);
            ilqr_state->cost_ = *new_cost;
            break;
        }
        alpha *= gamma;
    }

    return is_fwd_pass_done;
}

// Apply feedback in place to the trial controls and propagate trial states.
// The caller only accepts a completed rollout.
template<typename T, unsigned int M, unsigned int N>
double ALILQRSolver<T, M, N>::RollOut(
        ILQRSolverState<T, M, N> *ilqr_state) const {
    const auto &x0 = ilqr_state->x0_;
    auto &x_new = ilqr_state->trial_x_seq_;
    auto &u = ilqr_state->trial_u_seq_;
    double total_cost = 0;
    const auto &problem = Problem();
    const auto &model = problem.GetModel();

    State x_curr = x0;
    Control u_curr;

    const uint32_t step_nums = step_sizes_.size();
    x_new[0] = x0;
    for (int t = 0; t < static_cast<int>(step_nums); t++) {
        u_curr = u[t];
        if (ilqr_state->K_.size() > 0) {
            // u_trial = u_nominal + alpha * k + K * (x_trial - x_nominal).
            // StateDifference handles heading wrap before K is applied.
            u_curr += ilqr_state->K_[t] *
                      model->StateDifference(x_new[t], ilqr_state->x_seq_[t]);
        }
        // The model is only defined for finite inputs: stop here and report the rollout as
        // invalid (infinite cost) instead of passing NaN / inf on.
        if (!x_curr.allFinite() or !u_curr.allFinite()) {
            return std::numeric_limits<double>::infinity();
        }

        u[t] = u_curr;
        total_cost += problem.Evaluate(t, x_curr, u_curr);
        x_curr = model->ForwardCalculation(x_curr, u_curr, step_sizes_[t]);
        x_new[t + 1] = x_curr;
    }

    if (!x_new[step_nums].allFinite()) {
        return std::numeric_limits<double>::infinity();
    }
    total_cost +=
            problem.Evaluate(step_nums, x_new[step_nums], Control::Zero());
    return total_cost;
}

/*
  Perform the Ricatti solution based backward pass
   INPUTS
      cx: M * (T+1)        cu: N * (T+1)
      cuu: N * N * (T+1)   cxx: M * M * (T+1)  cxu: M * N * (T+1)
      fx: M * M * (T+1)    fu: M * N * (T+1)   fxx: none
      fxu: None            fuu: none           u: N * T
    OUTPUTS
      Vx: M * (T+1)      Vxx: M * M * (T+1)      k: N * T
      K: N * M * T         dV: 2 * 1
*/
template<typename T, unsigned int M, unsigned int N>
bool ALILQRSolver<T, M, N>::BackwardProcess(
        ILQRSolverState<T, M, N> *ilqr_state) const {
    const uint32_t step_nums = step_sizes().size();
    if (step_nums == 0) {
        cout << "iLQR backward_pass: planning horizon length is zero\n";
        return false;
    }
    // Counted across retries (it used to be reset inside the loop, which could spin forever).
    int reg_count = 0;

    while (true) {
        bool positive_definite = true;
        ilqr_state->dV_.setZero();
        for (int i = static_cast<int>(step_nums - 1); i >= 0; i--) {
            // backward from the end
            ilqr_state->Qx_ =
                    ilqr_state->lx_[i] +
                    (ilqr_state->fx_[i].transpose() * ilqr_state->Vx_[i + 1]) +
                    ilqr_state->cx_[i];
            ilqr_state->Qu_ =
                    ilqr_state->lu_[i] +
                    (ilqr_state->fu_[i].transpose() * ilqr_state->Vx_[i + 1]) +
                    ilqr_state->cu_[i];
            ilqr_state->Qxx_ = ilqr_state->lxx_[i] +
                               (ilqr_state->fx_[i].transpose() *
                                ilqr_state->Vxx_[i + 1] * ilqr_state->fx_[i]) +
                               ilqr_state->cxx_[i];
            // With A = fx and B = fu, the future cost contributes B' Vxx A to
            // Qux and B' Vxx B to Quu. Both use Vxx from the next stage.
            const MatrixLUX BtV =
                    ilqr_state->fu_[i].transpose() * ilqr_state->Vxx_[i + 1];
            ilqr_state->Qux_ = ilqr_state->lxu_[i].transpose() +
                               BtV * ilqr_state->fx_[i] +
                               ilqr_state->cxu_[i].transpose();
            ilqr_state->Quu_ = ilqr_state->luu_[i] + BtV * ilqr_state->fu_[i] +
                               ilqr_state->cuu_[i];

            // Use rho to stabilize the gain solve. Keep the original Quu below
            // when evaluating the predicted cost change and updating Vx and Vxx.
            ilqr_state->QuuF_ =
                    ilqr_state->Quu_ + ilqr_state->rho_ * MatrixLUU::Identity();

            // An invertible Quu can still have a negative curvature direction.
            // For a 2x2 symmetric matrix, Sylvester's criterion requires both
            // H(0,0) > 0 and det(H) > 0. For 1x1 they coincide. Keep the existing
            // determinant floor to reject nearly singular control blocks.
            static_assert(N == 1 || N == 2, "Check all leading minors for larger controls");
            constexpr double kMinDeterminant = 1.0e-6;
            const auto &regularized = ilqr_state->QuuF_;
            const MatrixLUU symmetric = 0.5 * (regularized + regularized.transpose());
            const double determinant = symmetric.determinant();
            if (symmetric(0, 0) <= 0.0 || !std::isfinite(determinant) ||
                determinant <= kMinDeterminant) {
                positive_definite = false;
                break;
            }

            // Compute the control gain
            const MatrixLUU QuuF_inv = regularized.inverse();
            ilqr_state->k_i_ = -QuuF_inv * ilqr_state->Qu_;
            ilqr_state->K_i_ = -QuuF_inv * ilqr_state->Qux_;

            // Update cost-to-go approximation. Equations 11 in [Tassa 2012]
            ilqr_state->dV_(0) +=
                    ilqr_state->k_i_.transpose() * ilqr_state->Qu_;
            ilqr_state->dV_(1) +=
                    0.5 * (ilqr_state->k_i_.transpose() * ilqr_state->Quu_ *
                           ilqr_state->k_i_)[0];
            ilqr_state->Vx_[i] =
                    ilqr_state->Qx_ +
                    ilqr_state->K_i_.transpose() * ilqr_state->Quu_ *
                            ilqr_state->k_i_ +
                    ilqr_state->K_i_.transpose() * ilqr_state->Qu_ +
                    ilqr_state->Qux_.transpose() * ilqr_state->k_i_;
            ilqr_state->Vxx_[i] =
                    ilqr_state->Qxx_ +
                    ilqr_state->K_i_.transpose() * ilqr_state->Quu_ *
                            ilqr_state->K_i_ +
                    ilqr_state->K_i_.transpose() * ilqr_state->Qux_ +
                    ilqr_state->Qux_.transpose() * ilqr_state->K_i_;
            ilqr_state->Vxx_[i] = 0.5 * (ilqr_state->Vxx_[i] +
                                         ilqr_state->Vxx_[i].transpose());

            // save controls/gains
            ilqr_state->k_[i] = ilqr_state->k_i_;
            ilqr_state->K_[i] = ilqr_state->K_i_;
        }

        if (positive_definite) {
            return true;
        }
        // Changing rho changes downstream gains and thus Vxx at this stage.
        // Restart at the terminal cost before trying a forward step. Allow one
        // attempt at the cap even if IncreaseRho reaches it on this retry.
        const bool rho_at_max = ilqr_state->rho_ >= krhoMax_;
        IncreaseRho(ilqr_state->drho_, ilqr_state->rho_);
        if (rho_at_max or ++reg_count > kMaxRegCount_) {
            ilqr_state->status_ = SolverStatus::RegularizationFailed;
            return false;
        }
    }
}

template<typename T, unsigned int M, unsigned int N>
void ALILQRSolver<T, M, N>::IncreaseRho(double &drho, double &rho) const {
    drho = std::max(drho * krhoFactor_, krhoFactor_);
    rho = std::max(rho * drho, krhoMin_);
    rho = std::min(rho, krhoMax_);
}

template<typename T, unsigned int M, unsigned int N>
void ALILQRSolver<T, M, N>::DecreaseRho(double &drho, double &rho) const {
    drho = std::min(drho / krhoFactor_, 1 / krhoFactor_);
    rho = std::max(rho * drho, krhoMin_);
    rho = std::min(rho, krhoMax_);
}

template<typename T, unsigned int M, unsigned int N>
double ALILQRSolver<T, M, N>::GetGradientNorm(const VecUs &l,
                                              const Controls &u) const {
    // Fixed-size expression and a running sum: called once per iLQR iteration, no heap use.
    double sum = 0.0;
    for (int i = 0; i < static_cast<int>(l.size()); i++) {
        sum += (l[i].cwiseAbs().array() / (u[i].cwiseAbs().array() + 1))
                       .maxCoeff();
    }
    return sum / l.size();
}

template<typename T, unsigned M, unsigned N>
double ALILQRSolver<T, M, N>::GetMaxViolation() const {
    return Problem().GetCostUnionPtr()->GetMaxViolation();
}

template<typename T, unsigned M, unsigned N>
void ALILQRSolver<T, M, N>::InitializeILQRSolverState(
        ILQRSolverState<T, M, N> *ilqr_state) const {
    const uint32_t step_nums = step_sizes().size();
    const States &x = ilqr_state->x_seq();
    const Controls &u = ilqr_state->u_seq();
    CalcKinematicsDerivatives(x, u, &(ilqr_state->fx_), &(ilqr_state->fu_));
    const auto &cost_union = Problem().GetCostUnionPtr();
    for (int t = 0; t < static_cast<int>(step_nums); ++t) {
        // Refresh the constraint residuals at the nominal point. The derivative
        // pass reads these cached values when selecting active penalties.
        (void)cost_union->Evaluate(t, x[t], u[t]);
        cost_union->CalcCostGradient(
                t, x[t], u[t], ilqr_state->lx_[t], ilqr_state->lu_[t]);
        cost_union->CalcCostHessian(t,
                                    x[t],
                                    u[t],
                                    ilqr_state->lxx_[t],
                                    ilqr_state->luu_[t],
                                    ilqr_state->lxu_[t]);
        cost_union->CalcAugLagConstraintDerivatives(
                t,
                x[t],
                u[t],
                ilqr_state->cx_[t],
                ilqr_state->cu_[t],
                ilqr_state->cxx_[t],
                ilqr_state->cuu_[t],
                ilqr_state->cxu_[t]);
    }
    cost_union->CalcTerminalCostToGo(x[step_nums]);
    ilqr_state->Vx_[step_nums] = cost_union->GetFinalCostToGoGradient();
    ilqr_state->Vxx_[step_nums] = cost_union->GetFinalCostToGoHessian();
}

template<typename T, unsigned int M, unsigned int N>
void ALILQRSolver<T, M, N>::CalcKinematicsDerivatives(const States &x,
                                                      const Controls &u,
                                                      MatrixLXXs *f_x,
                                                      MatrixLXUs *f_u) const {
    const uint32_t step_nums = step_sizes().size();
    const auto &model = Problem().GetModel();
    for (int t = 0; t < static_cast<int>(step_nums); t++) {
        model->Jacobians(x[t], u[t], step_sizes_[t], (*f_x)[t], (*f_u)[t]);
    }
}

template<typename T, unsigned int M, unsigned int N>
const int ALILQRSolver<T, M, N>::kMaxIter_ = 20;

template<typename T, unsigned int M, unsigned int N>
const int ALILQRSolver<T, M, N>::kMaxOuterIter_ = 10;

template<typename T, unsigned int M, unsigned int N>
const double ALILQRSolver<T, M, N>::kTolFunRel_ = 1e-6;

template<typename T, unsigned int M, unsigned int N>
const double ALILQRSolver<T, M, N>::kTolExpRel_ = 1e-7;

template<typename T, unsigned int M, unsigned int N>
const double ALILQRSolver<T, M, N>::kStallRatio_ = 0.99;

template<typename T, unsigned int M, unsigned int N>
const double ALILQRSolver<T, M, N>::krhoFactor_ = 1.6;

template<typename T, unsigned int M, unsigned int N>
const double ALILQRSolver<T, M, N>::krhoMax_ = 1e8;

template<typename T, unsigned int M, unsigned int N>
const double ALILQRSolver<T, M, N>::krhoMin_ = 1e-8;

template<typename T, unsigned int M, unsigned int N>
const double ALILQRSolver<T, M, N>::krhoMinGrad_ = 1e-5;

template<typename T, unsigned int M, unsigned int N>
const double ALILQRSolver<T, M, N>::kRatioMin_ = 1.0e-8;

template<typename T, unsigned M, unsigned N>
const double ALILQRSolver<T, M, N>::kRationMax_ = 10.0;

template<typename T, unsigned M, unsigned N>
const double ALILQRSolver<T, M, N>::kViolationTol_ = 1e-2;

template<typename T, unsigned M, unsigned N>
const int ALILQRSolver<T, M, N>::kMaxRegCount_ = 20;

template<typename T, unsigned int M, unsigned int N>
const std::array<double, 11> ALILQRSolver<T, M, N>::alpha_vec_{1.0000,
                                                               0.5012,
                                                               0.2512,
                                                               0.1259,
                                                               0.0631,
                                                               0.0316,
                                                               0.0158,
                                                               0.0079,
                                                               0.0040,
                                                               0.0020,
                                                               0.0010};

template<typename T, unsigned M, unsigned N>
ALILQRSolver<T, M, N>::ALILQRSolver(
        std::unique_ptr<OCPInterface<T, M, N>> &&ocp_interface,
        const vector<double> &steps)
    : problem_(std::move(ocp_interface)), step_sizes_(steps) {
    for (int t = 0; t < static_cast<int>(step_sizes_.size()); ++t) {
        if (!(std::isfinite(step_sizes_[t]) && step_sizes_[t] > 0.0)) {
            assert(false && "ALILQRSolver: step sizes must be finite and positive");
            std::abort();
        }
    }
}

template<typename T, unsigned M, unsigned N>
void ALILQRSolver<T, M, N>::ShowSolverState() const {
    switch (status_) {
        case SolverStatus::OCPSolved:
            std::cout << "Problem Solved\n";
            break;
        case SolverStatus::OCPUnsolved:
            std::cout << "Problem Unsolved\n";
            break;
        case SolverStatus::MaxIterReached:
            std::cout << "Maximum Iteration Reached\n";
            break;
        case SolverStatus::CostIncrease:
            std::cout << "Problem Not Converge\n";
            break;
        case SolverStatus::MaxPenalty:
            std::cout << "Maximum Penalty Reached\n";
            break;
        case SolverStatus::RegularizationFailed:
            std::cout << "Regularization Failed\n";
            break;
        default:
            std::cout << "Unknown Solver Status\n";
    }
}

template class ALILQRSolver<double, 5, 1>;

template class ALILQRSolver<double, 4, 2>;

template class ALILQRSolver<double, 6, 2>;
