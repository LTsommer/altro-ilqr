#pragma once

#include "optimizer/altro/polished_altro/projection_solver.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace altro {

template<typename T, unsigned M, unsigned N>
struct ProjectionRow {
    int t;
    T residual; // Signed g at the nominal point, not the predicted violation.
    Eigen::Matrix<T, M, 1> gx;
    Eigen::Matrix<T, N, 1> gu;
    bool candidate; // A feasible inequality which can enter or leave the set.
};

struct WorkingSetStats {
    int mandatory = 0;
    int added = 0;
    int released = 0;
    int resolves = 0;
    int cycles = 0;
    int exhausted = 0;
};

enum class DirectionStatus { Solved, BackendFailed, Unstable };

// Rows are in stage order. Compute the full-step linear prediction with
// the same feedback convention as the nonlinear rollout. No terminal input.
template<typename T, unsigned M, unsigned N>
bool PredictActiveRows(const std::vector<LinearDynamics<T, M, N>> &dynamics,
                       const ProjectionStep<T, M, N> &step,
                       const std::vector<ProjectionRow<T, M, N>> &rows,
                       std::vector<unsigned char> &active,
                       WorkingSetStats &stats) {
    using State = Eigen::Matrix<T, M, 1>;
    using Control = Eigen::Matrix<T, N, 1>;
    State dx = State::Zero();
    size_t i = 0;
    for (size_t t = 0; t <= dynamics.size(); ++t) {
        Control du = Control::Zero();
        if (t < dynamics.size()) {
            du = step.control_delta[t];
            if (!step.feedback.empty()) {
                du += step.feedback[t] * dx;
            }
        }
        if (!dx.allFinite() || !du.allFinite()) {
            return false;
        }
        for (; i < rows.size() && rows[i].t == static_cast<int>(t); ++i) {
            const auto &r = rows[i];
            if (!r.candidate) {
                continue;
            }
            const T gx = r.gx.dot(dx);
            const T gu = r.gu.dot(du);
            const T predicted = r.residual + gx + gu;
            if (!std::isfinite(predicted)) {
                return false;
            }
            const T eps = 64 * std::numeric_limits<T>::epsilon() *
                          (std::abs(r.residual) + std::abs(gx) + std::abs(gu));
            if (!active[i] && predicted > eps) {
                active[i] = 1;
                ++stats.added;
            } else if (active[i] && predicted < -eps) {
                active[i] = 0;
                ++stats.released;
            }
        }
        if (t < dynamics.size()) {
            dx = (dynamics[t].A * dx + dynamics[t].B * du).eval();
        }
    }
    return i == rows.size();
}

// Each damping attempt starts from the mandatory rows. The linearization
// and the soft Hessian stay frozen until a nonlinear step is accepted.
template<typename T, unsigned M, unsigned N>
DirectionStatus SolveWorkingSet(
        ProjectionMethod method,
        const std::vector<LinearDynamics<T, M, N>> &dynamics,
        const std::vector<StageQuadratic<T, M, N>> &base,
        const std::vector<ProjectionRow<T, M, N>> &rows,
        T delta, ProjectionStep<T, M, N> &step, WorkingSetStats &stats) {
    constexpr int kMaxResolves = 8;
    std::vector<unsigned char> active;
    active.reserve(rows.size());
    int mandatory = 0;
    for (const auto &r : rows) {
        active.push_back(!r.candidate);
        mandatory += !r.candidate;
    }
    stats.mandatory = mandatory;
    const T w = 1 / delta;
    std::vector<std::vector<unsigned char>> history;
    for (int pass = 0; ; ++pass) {
        auto q = base;
        for (size_t i = 0; i < rows.size(); ++i) {
            if (!active[i]) {
                continue;
            }
            const auto &r = rows[i];
            auto &s = q[r.t];
            s.Qxx += w * r.gx * r.gx.transpose();
            s.Quu += w * r.gu * r.gu.transpose();
            s.Qux += w * r.gu * r.gx.transpose();
            s.qx += w * r.residual * r.gx;
            s.qu += w * r.residual * r.gu;
        }
        if (pass > 0) {
            ++stats.resolves;
        }
        if (!SolveProjection(method, dynamics, q, step)) {
            return DirectionStatus::BackendFailed;
        }
        if (mandatory == static_cast<int>(rows.size())) {
            return DirectionStatus::Solved;
        }
        history.push_back(active);
        if (!PredictActiveRows(dynamics, step, rows, active, stats)) {
            return DirectionStatus::Unstable;
        }
        if (active == history.back()) {
            return DirectionStatus::Solved;
        }
        if (std::find(history.begin(), history.end(), active) != history.end()) {
            ++stats.cycles;
            return DirectionStatus::Unstable;
        }
        if (pass == kMaxResolves) {
            ++stats.exhausted;
            return DirectionStatus::Unstable;
        }
    }
}

} // namespace altro
