#include "sqp/trajectory_evaluation.h"
#include "motion_planning/constraints/constraints.hpp"

#include <algorithm>
#include <numeric>
#include <iostream>

namespace sqp {
bool Rollout(const MotionModel &model,
             const std::vector<double> &steps,
             MotionModel::States &x,
             const MotionModel::Controls &u) {
    if (steps.size() != u.size() || x.size() != u.size() + 1) {
        std::cerr << "Expected N controls and N+1 states\n";
        return false;
    }
    for (size_t step = 0; step < u.size(); ++step) {
        x[step + 1] = model.ForwardCalculation(x[step], u[step], steps[step]);
        if (!x[step + 1].allFinite()) {
            return false;
        }
    }
    return true;
}

void ScaleInitialCosts(MotionCosts &costs,
                       const MotionModel::States &x,
                       const MotionModel::Controls &u) {
    const double limit = costs.GetConfig().initial_cost_limit;
    if (limit > 0) {
        for (const auto &term : costs.GetCostTerms()) {
            term->ResetInitialScale();
        }
        const auto initial = costs.SoftCosts(x, u);
        for (size_t i = 0; i < initial.size(); ++i) {
            costs.GetCostTerms()[i]->ScaleFromInitialCost(initial[i], limit);
        }
    }
}

bool CollectConstraintRows(const MotionCosts &costs,
                           int step,
                           const MotionModel::State &x,
                           const MotionModel::Control &u,
                           RawConstraintRows<double, 6, 2> &rows,
                           int &speed_row) {
    rows.clear();
    speed_row = -1;
    const auto fail = [&](const char *message) {
        std::cerr << message << " at stage " << step << '\n';
        rows.clear();
        speed_row = -1;
        return false;
    };
    for (const auto &term : costs.GetImmutableIneqConstraints()) {
        const auto begin = rows.size();
        if (!term->RawConstraints(step, x, u, rows)) {
            return fail("Missing raw constraint rows");
        }
        if (term->GetTypeIndex() == typeid(SpeedLimitBySConstraint)) {
            if (rows.size() != begin + 1) {
                return fail("Missing speed limit");
            }
            speed_row = static_cast<int>(begin);
        }
    }
    for (const auto &row : rows) {
        if (!std::isfinite(row.g) || !row.gx.allFinite() ||
            !row.gu.allFinite()) {
            return fail("Nonfinite constraint");
        }
    }
    return true;
}

bool EvaluateTrajectory(const MotionCosts &costs,
                        const MotionModel::States &x,
                        const MotionModel::Controls &u,
                        TrajectoryEvaluation &evaluation) {
    if (x.size() != u.size() + 1 ||
        u.size() != costs.GetConfig().steps.size()) {
        std::cerr << "Invalid trajectory dimensions for evaluation\n";
        return false;
    }
    const auto terms = costs.SoftCosts(x, u);
    TrajectoryEvaluation score;
    score.cost = std::accumulate(terms.begin(), terms.end(), 0.0);
    RawConstraintRows<double, 6, 2> rows;
    for (size_t step = 0; step < x.size(); ++step) {
        int speed_row;
        if (!CollectConstraintRows(
                    costs,
                    step,
                    x[step],
                    step < u.size() ? u[step] : MotionModel::Control::Zero(),
                    rows,
                    speed_row)) {
            return false;
        }
        for (const auto &row : rows) {
            // The worst row determines feasibility. The merit function sums
            // all positive violations so improvements in other rows count too.
            score.max_violation = std::max(score.max_violation, row.g);
            score.l1_violation += std::max(row.g, 0.0);
        }
    }
    evaluation = score;
    return true;
}

} // namespace sqp
