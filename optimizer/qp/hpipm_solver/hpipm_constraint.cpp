#include "hpipm_constraint.h"

#include <algorithm>
#include <cmath>

namespace sqp {

bool HPIPMBound::Intersect(double new_lower, double new_upper) {
    lower = std::max(lower, new_lower);
    upper = std::min(upper, new_upper);
    return lower <= upper;
}

bool HPIPMConstraint::RowLayout::Matches(const RowLayout &other) const {
    return kind == other.kind && index == other.index &&
           negated == other.negated && has_lower == other.has_lower &&
           has_upper == other.has_upper;
}

bool HPIPMConstraint::Pack(const LinearConstraints &constraints,
                           int nx,
                           int nu,
                           bool initial,
                           bool &warm_start) {
    const int rows = constraints.G.rows();
    warm_start = warm_start && layout_.size() == static_cast<size_t>(rows);
    layout_.resize(rows);
    boxes_.clear();
    general_.clear();
    control_bound_count_ = 0;

    // Eliminate the fixed initial state before classifying the rows.
    const int first_column = initial ? nx : 0;
    for (int i = 0; i < rows; ++i) {
        RowLayout layout;
        if (!PackRow(constraints, i, nx, nu, first_column, layout)) {
            return false;
        }
        warm_start = warm_start && layout_[i].Matches(layout);
        layout_[i] = layout;
    }
    std::sort(boxes_.begin(),
              boxes_.end(),
              [](const HPIPMBound &lhs, const HPIPMBound &rhs) {
                  return lhs.index < rhs.index;
              });
    return true;
}

bool HPIPMConstraint::PackRow(const LinearConstraints &constraints,
                              int row,
                              int nx,
                              int nu,
                              int first_column,
                              RowLayout &layout) {
    const double lower = constraints.lower[row];
    const double upper = constraints.upper[row];
    if (lower > upper) {
        return false;
    }
    layout.has_lower = std::isfinite(lower);
    layout.has_upper = std::isfinite(upper);
    if (!layout.has_lower && !layout.has_upper) {
        return true;
    }
    const auto &G = constraints.G;
    int column = first_column;
    while (column < G.cols() && G(row, column) == 0) {
        ++column;
    }
    if (column == G.cols()) {
        return lower <= 0 && upper >= 0;
    }
    const double coefficient = G(row, column);
    if (std::abs(coefficient) == 1 &&
        G.row(row).tail(G.cols() - column - 1).isZero(0)) {
        // HPIPM indexes [u,x]; the incoming QP uses [x,u].
        layout.kind = RowKind::Box;
        layout.index = column < nx ? nu + column : column - nx;
        layout.negated = coefficient < 0;
        return AddBox(layout, nu, lower, upper);
    }

    // Pair only exact opposites. A near match could change the feasible set.
    layout.kind = RowKind::General;
    const int n = G.cols() - first_column;
    for (auto &bound : general_) {
        if (G.row(row).tail(n) == -G.row(bound.index).tail(n)) {
            layout.index = bound.index;
            layout.negated = true;
            return bound.Intersect(-upper, -lower);
        }
    }
    layout.index = row;
    general_.push_back({row, lower, upper});
    return true;
}

bool HPIPMConstraint::AddBox(const RowLayout &layout,
                             int nu,
                             double lower,
                             double upper) {
    if (layout.negated) {
        std::swap(lower, upper);
        lower = -lower;
        upper = -upper;
    }
    for (auto &bound : boxes_) {
        if (bound.index == layout.index) {
            return bound.Intersect(lower, upper);
        }
    }
    boxes_.push_back({layout.index, lower, upper});
    if (layout.index < nu) {
        ++control_bound_count_;
    }
    return true;
}
} // namespace sqp
