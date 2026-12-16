//
// Created by LTsommer on 2024/5/30.
//

#include "optimizer/common/cost_calc.h"

#include <cmath>
#include <iostream>

template<typename T, unsigned M, unsigned N>
std::vector<double> CostUnion<T, M, N>::SoftCosts(const States &x,
                                                  const Controls &u) const {
    assert(x.size() == u.size() + 1);
    std::vector<double> totals(cost_terms_.size(), 0.0);
    const Control zero = Control::Zero();
    for (size_t t = 0; t < x.size(); ++t) {
        const auto &control = t < u.size() ? u[t] : zero;
        for (size_t i = 0; i < cost_terms_.size(); ++i) {
            double value = 0.0;
            if (cost_terms_[i]->Evaluate(t, x[t], control, value)) {
                totals[i] += value;
            }
        }
    }
    return totals;
}

template<typename T, unsigned M, unsigned int N>
double CostUnion<T, M, N>::Evaluate(const int step,
                                    const State &x,
                                    const Control &u) const {
    // AL-iLQR-tutorial 33
    double total_val = 0.0;
    for (const auto &ct : cost_terms_) {
        double cost_val = 0.0;
        bool success = ct->Evaluate(step, x, u, cost_val);
        if (success) {
            total_val += cost_val;
        }
    }

    for (const auto &cons_ptr : eqs_) {
        bool success = cons_ptr->Evaluate(step, x, u);
        if (success) {
            double cost_val = cons_ptr->aug_lag_value();
            total_val += cost_val;
        }
    }

    for (const auto &cons_ptr : ineqs_) {
        bool success = cons_ptr->Evaluate(step, x, u);
        double cost_val = cons_ptr->aug_lag_value();
        if (success) {
            total_val += cost_val;
        }
    }

    return total_val;
}

template<typename T, unsigned M, unsigned int N>
void CostUnion<T, M, N>::CalcCostGradient(const int step,
                                          const State &x,
                                          const Control &u,
                                          Eigen::Ref<VecX> lx,
                                          Eigen::Ref<VecU> lu) const {
    lx.setZero();
    lu.setZero();
    // AL-iLQR-tutorial 41-43
    for (const auto &ct : cost_terms_) {
        VecX cur_lx;
        VecU cur_lu;
        ct->Gradient(step, x, u, cur_lx, cur_lu);
        lx += cur_lx;
        lu += cur_lu;
    }
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::CalcCostHessian(const int step,
                                         const State &x,
                                         const Control &u,
                                         Eigen::Ref<MatrixLXX> lxx,
                                         Eigen::Ref<MatrixLUU> luu,
                                         Eigen::Ref<MatrixLXU> lxu) const {
    lxx.setZero();
    luu.setZero();
    lxu.setZero();
    // AL-iLQR-tutorial 41-43
    for (const auto &ct : cost_terms_) {
        MatrixLXX cur_lxx;
        MatrixLUU cur_luu;
        MatrixLXU cur_lxu;
        ct->Hessian(step, x, u, cur_lxx, cur_luu, cur_lxu);
        lxx += cur_lxx;
        luu += cur_luu;
        lxu += cur_lxu;
    }
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::CalcAugLagConstraintDerivatives(
        const int step,
        const State &x,
        const Control &u,
        Eigen::Ref<VecX> cx,
        Eigen::Ref<VecU> cu,
        Eigen::Ref<MatrixLXX> cxx,
        Eigen::Ref<MatrixLUU> cuu,
        Eigen::Ref<MatrixLXU> cxu) const {
    cx.setZero();
    cu.setZero();
    cxx.setZero();
    cuu.setZero();
    cxu.setZero();
    // For one constraint c with gradient g = [gx, gu], accumulate
    // (lambda + mu * c) * g and the three blocks of mu * g * g'.
    // Both updates use the same Jacobian at the current stage.
    const auto accumulate = [&](const auto &constraint) {
        // Refresh the cached Jacobian even when the penalty is inactive.
        constraint->Gradient(step, x, u);
        const VecX gx = constraint->gradient_x();
        const VecU gu = constraint->gradient_u();
        const double mu = constraint->ActivePenalty(step);
        const double scale =
                constraint->lambda(step) + mu * constraint->constraint_value();
        // A zero penalty alone does not rule out a multiplier contribution.
        // Preserve nonfinite derivatives rather than masking them with zero.
        if (mu == 0.0 && scale == 0.0 && gx.allFinite() && gu.allFinite()) {
            return;
        }
        // A satisfied hinge can retain a positive multiplier but have a
        // zero Jacobian. Check both blocks exactly, without a tolerance.
        if (std::isfinite(mu) && std::isfinite(scale) &&
            (gx.array() == 0.0).all() && (gu.array() == 0.0).all()) {
            return;
        }
        cx += gx * scale;
        cu += gu * scale;
        cxx += gx * mu * gx.transpose();
        cuu += gu * mu * gu.transpose();
        cxu += gx * mu * gu.transpose();
    };
    for (const auto &constraint : eqs_) {
        accumulate(constraint);
    }
    for (const auto &constraint : ineqs_) {
        accumulate(constraint);
    }
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::CalcAugLagConstraintGradient(
        const int step,
        const State &x,
        const Control &u,
        Eigen::Ref<VecX> lx,
        Eigen::Ref<VecU> lu) const {
    MatrixLXX cxx;
    MatrixLUU cuu;
    MatrixLXU cxu;
    CalcAugLagConstraintDerivatives(step, x, u, lx, lu, cxx, cuu, cxu);
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::CalcAugLagConstraintHessian(
        const int step,
        const State &x,
        const Control &u,
        Eigen::Ref<MatrixLXX> cxx,
        Eigen::Ref<MatrixLUU> cuu,
        Eigen::Ref<MatrixLXU> cxu) const {
    VecX cx;
    VecU cu;
    CalcAugLagConstraintDerivatives(step, x, u, cx, cu, cxx, cuu, cxu);
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::CalcTerminalCostToGo(const State &x) {
    pN.setZero();
    PN.setZero();
    for (const auto &ct : cost_terms_) {
        VecX cur_lx;
        VecU cur_lu;
        bool success =
                ct->Gradient(horizon_, x, Control::Zero(), cur_lx, cur_lu);
        // AL-iLQR-tutorial 38
        if (success) {
            pN += cur_lx;
        }

        MatrixLXX lxx;
        MatrixLUU luu;
        MatrixLXU lxu;
        success = ct->Hessian(horizon_, x, Control::Zero(), lxx, luu, lxu);
        // AL-iLQR-tutorial 39
        if (success) {
            PN += lxx;
        }
    }

    for (const auto &cons_ptr : eqs_) {
        cons_ptr->Evaluate(horizon_, x, Control::Zero());
        cons_ptr->Gradient(horizon_, x, Control::Zero());
        // AL-iLQR-tutorial 38-39
        double lag_cons_val =
                cons_ptr->lambda(horizon_) +
                cons_ptr->ActivePenalty(horizon_) * cons_ptr->constraint_value();
        pN += cons_ptr->gradient_x() * lag_cons_val;
        PN += cons_ptr->gradient_x() * cons_ptr->ActivePenalty(horizon_) *
              cons_ptr->gradient_x().transpose();
    }

    for (const auto &cons_ptr : ineqs_) {
        cons_ptr->Evaluate(horizon_, x, Control::Zero());
        cons_ptr->Gradient(horizon_, x, Control::Zero());
        // AL-iLQR-tutorial 38-39
        double lag_cons_val =
                cons_ptr->lambda(horizon_) +
                cons_ptr->ActivePenalty(horizon_) * cons_ptr->constraint_value();
        pN += cons_ptr->gradient_x() * lag_cons_val;
        PN += cons_ptr->gradient_x() * cons_ptr->ActivePenalty(horizon_) *
              cons_ptr->gradient_x().transpose();
    }
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::EvaluateConstraints(const States &x,
                                             const Controls &u) {
    // Also refreshes every constraint value (including the terminal step), so dual
    // updates afterwards use the accepted trajectory rather than a rejected line-search trial.
    max_violation_ = 0.0;
    for (int t = 0; t <= horizon_; ++t) {
        const Control u_t = t < horizon_ ? u[t] : Control::Zero();
        for (const auto &cons_ptr : eqs_) {
            bool success = cons_ptr->Evaluate(t, x[t], u_t);
            if (success) {
                // equality violation is |c|
                max_violation_ = std::max(max_violation_,
                                          std::fabs(cons_ptr->constraint_value()));
            }
        }

        for (const auto &cons_ptr : ineqs_) {
            bool success = cons_ptr->Evaluate(t, x[t], u_t);
            if (success) {
                // inequality violation is max(c, 0)
                max_violation_ = std::max(max_violation_, cons_ptr->constraint_value());
            }
        }
    }
}

template<typename T, unsigned M, unsigned N>
CostUnion<T, M, N>::CostUnion(const CostTermConfig &config)
    : config_(config), horizon_(config.steps.size()) {
    FrenetCoordinateSystemParameters fcs_params;
    fcs_params.Init();
    fcs_.reset(
            new FrenetCoordinateSystem(config.ref_x, config.ref_y, fcs_params));
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::AddCostTerm(CostFuncPtr<T, M, N> &&cost_term) {
    type_names_[cost_term->GetTypeIndex()] = cost_term->GetName();
    std::cout << cost_term->GetName() << " is loaded\n";
    cost_terms_.emplace_back(std::move(cost_term));
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::AddEqConstraint(
        ConstraintValuePtr<T, M, N, Equality> &&constraint_value) {
    type_names_[constraint_value->GetTypeIndex()] = constraint_value->GetName();
    std::cout << constraint_value->GetName() << " is loaded\n";
    eqs_.emplace_back(std::move(constraint_value));
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::AddIneqConstraint(
        ConstraintValuePtr<T, M, N, Inequality> &&constraint_value) {
    type_names_[constraint_value->GetTypeIndex()] = constraint_value->GetName();
    std::cout << constraint_value->GetName() << " is loaded\n";
    ineqs_.emplace_back(std::move(constraint_value));
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::UpdateConfig(const States &x_res_seq) {
    if (MatchConstraints(x_res_seq)) {
        RefreshCostReferences();
    }
}

template<typename T, unsigned M, unsigned N>
void CostUnion<T, M, N>::RefreshCostReferences() {
    for (const auto &ct : cost_terms_) {
        ct->UpdateConfig(config_);
    }
}

template<typename T, unsigned M, unsigned N>
bool CostUnion<T, M, N>::MatchConstraints(const States &x_res_seq) {
    const size_t num_bounds = config_.bound_s.size();
    const bool spatial_comfort = !config_.bound_left_comfort_dist.empty() ||
                                 !config_.bound_right_comfort_dist.empty();
    if (!fcs_ or num_bounds < 2 or
        config_.bound_segments.size() != num_bounds or
        config_.bound_left_safe_dist.size() != num_bounds or
        config_.bound_right_safe_dist.size() != num_bounds ||
        (spatial_comfort && (config_.bound_left_comfort_dist.size() != num_bounds ||
                             config_.bound_right_comfort_dist.size() != num_bounds)) ||
        (!config_.bound_factors.empty() && config_.bound_factors.size() != num_bounds) ||
        (!config_.bound_target_l.empty() && config_.bound_target_l.size() != num_bounds) ||
        x_res_seq.size() != config_.steps.size() + 1) {
        return false;
    }
    if (!std::is_sorted(config_.bound_s.begin(), config_.bound_s.end()) ||
        !std::all_of(config_.bound_s.begin(), config_.bound_s.end(),
                     [](double s) { return std::isfinite(s); })) {
        return false;
    }
    const int size = x_res_seq.size();
    // Validate the full match before changing any of the published references.
    struct Match {
        double x, y, yaw, s;
        size_t index;
    };
    std::vector<Match> matches(size);
    for (int t = 0; t < size; ++t) {
        Vec2d sl;
        if (!x_res_seq[t].allFinite() ||
            fcs_->CartCoord2FrenetCoord(Vec2d(x_res_seq[t](0), x_res_seq[t](1)), sl)
                    != TRANSFORM_SUCCESS ||
            !std::isfinite(sl.x()) || !std::isfinite(sl.y())) {
            return false;
        }
        const double s = sl.x();
        const auto ref = fcs_->GetRefCurvePoint(s);
        const double yaw = fcs_->GetRefCurveHeading(s);
        if (!std::isfinite(ref.x) || !std::isfinite(ref.y) || !std::isfinite(yaw)) {
            return false;
        }
        // Nearest boundary sample, breaking ties towards the following one.
        const auto &stations = config_.bound_s;
        const auto it = std::upper_bound(stations.begin(), stations.end(), s);
        const size_t i = std::clamp<size_t>(it - stations.begin(), 1, num_bounds - 1);
        const size_t k = s - stations[i - 1] < stations[i] - s ? i - 1 : i;
        const auto &boundary = config_.bound_segments[k];
        if (boundary.size() < 4 ||
            !std::all_of(boundary.begin(), boundary.end(),
                         [](const auto &p) { return p.allFinite(); }) ||
            (boundary[0] - boundary[1]).squaredNorm() == 0.0 ||
            (boundary[2] - boundary[3]).squaredNorm() == 0.0 ||
            !std::isfinite(config_.bound_left_safe_dist[k]) ||
            !std::isfinite(config_.bound_right_safe_dist[k]) ||
            (spatial_comfort && (!std::isfinite(config_.bound_left_comfort_dist[k]) ||
                                 !std::isfinite(config_.bound_right_comfort_dist[k])))) {
            return false;
        }
        if (!config_.bound_target_l.empty() && !std::isfinite(config_.bound_target_l[k])) {
            return false;
        }
        matches[t] = {ref.x, ref.y, yaw, s, k};
    }
    // resize, not assign(size, {}): keeps the buffers of the per-step boundary segments, so the
    // element-wise copies below do not allocate again on every update.
    config_.p_bound.resize(size);
    if (spatial_comfort) {
        config_.left_comfort_dist.resize(size);
        config_.right_comfort_dist.resize(size);
    }
    if (!config_.bound_factors.empty()) {
        config_.ref_factors.resize(size);
        config_.dot_kappa_factors.resize(size);
    }
    config_.s.resize(size);
    config_.p_ref.assign(size, Vector2d::Zero());
    config_.yaw.assign(size, 0.0);
    config_.ref_x.assign(size, 0.0);
    config_.ref_y.assign(size, 0.0);
    config_.left_safe_dist.assign(size, 0.0);
    config_.right_safe_dist.assign(size, 0.0);
    for (int t = 0; t < size; ++t) {
        const auto &[x, y, yaw, s, k] = matches[t];
        config_.s[t] = s;
        if (t == size - 1 && !config_.bound_target_l.empty()) {
            config_.terminal_l = config_.bound_target_l[k];
        }
        config_.p_ref[t] << x, y;
        config_.ref_x[t] = x;
        config_.ref_y[t] = y;
        config_.yaw[t] = yaw;
        config_.p_bound[t] = config_.bound_segments[k];
        if (!config_.bound_factors.empty()) {
            const auto &factors = config_.bound_factors.at(k);
            config_.ref_factors[t] = factors.offset;
            config_.dot_kappa_factors[t] = factors.dot_kappa;
        }
        if (spatial_comfort) {
            config_.left_comfort_dist[t] = config_.bound_left_comfort_dist[k];
            config_.right_comfort_dist[t] = config_.bound_right_comfort_dist[k];
        }
        config_.left_safe_dist[t] = config_.bound_left_safe_dist[k];
        config_.right_safe_dist[t] = config_.bound_right_safe_dist[k];
    }

    for (const auto &cons_ptr : eqs_) {
        cons_ptr->UpdateConfig(config_);
    }

    for (const auto &cons_ptr : ineqs_) {
        cons_ptr->UpdateConfig(config_);
    }
    return true;
}

template class CostUnion<double, 5, 1>;

template class CostUnion<double, 4, 2>;

template class CostUnion<double, 6, 2>;
