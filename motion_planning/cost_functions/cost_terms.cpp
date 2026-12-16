//
// Created by LTsommer on 2024/6/28.
//

#include "motion_planning/cost_functions/cost_terms.hpp"
#include <limits>
#include <stdexcept>
#include <utility>

CentripetalAccCostFunc::CentripetalAccCostFunc(const CostTermConfig &config)
    : CostFunc(config.weights.at(WeightIndex::WeightLatAcc)) {
    set_horizon(config.steps.size());
}

bool CentripetalAccCostFunc::Evaluate(const int step,
                                      const State &x,
                                      const Control &u,
                                      double &val) const {
    if (step > horizon) {
        return false;
    }

    val = 0.5 * sqr(LateralAcc(x)) * Weight(step);
    return true;
}

bool CentripetalAccCostFunc::Gradient(const int step,
                                      const State &x,
                                      const Control &u,
                                      Eigen::Ref<VecX> lx,
                                      Eigen::Ref<VecU> lu) const {
    lx.setZero();
    lu.setZero();
    if (step > horizon) {
        return false;
    }

    lx(mVel) = doppel(cube(x(mVel)) * sqr(x(mKappa))) * Weight(step);
    lx(mKappa) = sqr(sqr(x(mVel))) * x(mKappa) * Weight(step);
    return true;
}

bool CentripetalAccCostFunc::Hessian(const int step,
                                     const State &x,
                                     const Control &u,
                                     Eigen::Ref<MatrixLXX> lxx,
                                     Eigen::Ref<MatrixLUU> luu,
                                     Eigen::Ref<MatrixLXU> lxu) const {
    lxx.setZero();
    luu.setZero();
    lxu.setZero();
    if (step > horizon) {
        return false;
    }

    lxx(mVel, mVel) = doppel(3 * sqr(x(mVel)) * sqr(x(mKappa))) * Weight(step);
    lxx(mVel, mKappa) = doppel(2 * cube(x(mVel)) * x(mKappa)) * Weight(step);
    lxx(mKappa, mKappa) = sqr(x(mVel)) * sqr(x(mVel)) * Weight(step);
    // was 3 * v^3 * kappa * w; must be symmetric (4 * v^3 * kappa * w)
    lxx(mKappa, mVel) = lxx(mVel, mKappa);
    return true;
}

CentripetalJerkCostFunc::CentripetalJerkCostFunc(const CostTermConfig &config)
    : CostFunc(config.weights.at(WeightIndex::WeightLatJerk)),
      mfob_(config.mfob_lat_jerk) {
    set_horizon(config.steps.size());
}

// Only the soft term changes. Constraints keep d(v²κ)/dt.
double CentripetalJerkCostFunc::Residual(const State &x, const Control &u) const {
    if (!mfob_) {
        return LateralJerk(x, u);
    }
    return 3.0 * x(mVel) * x(mAcc) * x(mKappa) + sqr(x(mVel)) * u(mDotKappa);
}

CentripetalJerkCostFunc::MatrixZ CentripetalJerkCostFunc::MfobJacobian(
        const State &x, const Control &u) {
    MatrixZ jac = MatrixZ::Zero();
    jac(mVel) = 3.0 * x(mAcc) * x(mKappa) + 2.0 * x(mVel) * u(mDotKappa);
    jac(mAcc) = 3.0 * x(mVel) * x(mKappa);
    jac(mKappa) = 3.0 * x(mVel) * x(mAcc);
    jac(State::RowsAtCompileTime + mDotKappa) = sqr(x(mVel));
    return jac;
}

bool CentripetalJerkCostFunc::Evaluate(const int step,
                                       const State &x,
                                       const Control &u,
                                       double &val) const {
    if (step >= horizon) {
        val = 0.0;
        return false;
    }

    const double coe_term = Residual(x, u);
    val = 0.5 * sqr(coe_term) * Weight(step);
    return true;
}

bool CentripetalJerkCostFunc::Gradient(const int step,
                                       const State &x,
                                       const Control &u,
                                       Eigen::Ref<VecX> lx,
                                       Eigen::Ref<VecU> lu) const {
    lx.setZero();
    lu.setZero();
    if (step >= horizon) {
        return false;
    }
    const double coe_term = Residual(x, u);
    if (mfob_) {
        const MatrixZ g = Weight(step) * coe_term * MfobJacobian(x, u);
        lx = g.head<6>();
        lu = g.tail<2>();
        return true;
    }
    lx(mVel) = coe_term * doppel(x(mAcc) * x(mKappa) + x(mVel) * u(mDotKappa)) *
               Weight(step);
    lx(mKappa) = coe_term * doppel(x(mVel) * x(mAcc)) * Weight(step);
    lx(mAcc) = coe_term * doppel(x(mVel) * x(mKappa)) * Weight(step);
    lu(mDotKappa) = coe_term * sqr(x(mVel)) * Weight(step);
    return true;
}

bool CentripetalJerkCostFunc::Hessian(const int step,
                                      const State &x,
                                      const Control &u,
                                      Eigen::Ref<MatrixLXX> lxx,
                                      Eigen::Ref<MatrixLUU> luu,
                                      Eigen::Ref<MatrixLXU> lxu) const {
    lxx.setZero();
    luu.setZero();
    lxu.setZero();
    if (step >= horizon) {
        return false;
    }
    if (mfob_) {
        const auto jac = MfobJacobian(x, u);
        const MatrixHZ gn = Weight(step) * jac * jac.transpose();
        lxx = gn.topLeftCorner<6, 6>();
        luu = gn.bottomRightCorner<2, 2>();
        lxu = gn.topRightCorner<6, 2>();
        return true;
    }
    const double coe_term = LateralJerk(x, u);
    /* df / dv = w * (2 * vel * acc * kappa + vel ^ 2 * kappa_dot) * (2 * acc * kappa + 2 * vel * kappa_dot)
     * df / dk = w * (2 * vel * acc * kappa + vel ^ 2 * kappa_dot) * (2 * vel * acc)
     * df / da = w * (2 * vel * acc * kappa + vel ^ 2 * kappa_dot) * (2 * vel * kappa)
     * df / ddk = w * (2 * vel * acc * kappa + vel ^ 2 * kappa_dot) * vel^2
     * */
    double dv_term = doppel(x(mAcc) * x(mKappa) + x(mVel) * u(mDotKappa));
    double dk_term = doppel(x(mVel) * x(mAcc));
    double da_term = doppel(x(mVel) * x(mKappa));
    // d(df/dv) / dv, da, dk
    lxx(mVel, mVel) =
            (sqr(dv_term) + coe_term * doppel(u(mDotKappa))) * Weight(step);
    lxx(mVel, mAcc) = (doppel(x(mVel) * x(mKappa)) * dv_term +
                       coe_term * doppel(x(mKappa))) *
                      Weight(step);
    lxx(mVel, mKappa) =
            (doppel(x(mVel) * x(mAcc)) * dv_term + coe_term * doppel(x(mAcc))) *
            Weight(step);
    // d(df/dk) / dv, da, dk
    lxx(mKappa, mVel) =
            (doppel(x(mAcc) * x(mKappa) + x(mVel) * u(mDotKappa)) * dk_term +
             coe_term * doppel(x(mAcc))) *
            Weight(step);
    lxx(mKappa, mAcc) = (doppel(x(mVel) * x(mKappa)) * dk_term +
                         coe_term * doppel(x(mVel))) *
                        Weight(step);
    lxx(mKappa, mKappa) = doppel(x(mVel) * x(mAcc)) * dk_term * Weight(step);
    // d(df/da) / dv, da, dk
    lxx(mAcc, mVel) =
            (doppel(x(mAcc) * x(mKappa) + x(mVel) * u(mDotKappa)) * da_term +
             coe_term * doppel(x(mKappa))) *
            Weight(step);
    lxx(mAcc, mAcc) = doppel(x(mVel) * x(mKappa)) * da_term * Weight(step);
    lxx(mAcc, mKappa) =
            (doppel(x(mVel) * x(mAcc)) * da_term + coe_term * doppel(x(mVel))) *
            Weight(step);
    // df(df/dv) / dj ddk
    lxu(mVel, mDotKappa) =
            (sqr(x(mVel)) * dv_term + coe_term * doppel(x(mVel))) * Weight(step);
    lxu(mKappa, mDotKappa) = sqr(x(mVel)) * dk_term * Weight(step);
    lxu(mAcc, mDotKappa) = sqr(x(mVel)) * da_term * Weight(step);

    // df(df/ddk) / dj ddk
    luu(mDotKappa, mDotKappa) = sqr(x(mVel)) * sqr(x(mVel)) * Weight(step);
    return true;
}

DotCurveCostFunc::DotCurveCostFunc(const CostTermConfig &config)
    : CostFunc(config.weights.at(WeightIndex::WeightDotKappa),
               config.dot_kappa_factors), cascade_(config.cascade_dot_kappa) {
    set_horizon(config.steps.size());
}

bool DotCurveCostFunc::Evaluate(const int step,
                                const State &x,
                                const Control &u,
                                double &val) const {
    if (step >= horizon) {
        val = 0.0;
        return false;
    }

    const double rate = u(mDotKappa);
    val = 0.5 * (sqr(rate) + kRateGain * sqr(Excess(rate))) * Weight(step);
    return true;
}

bool DotCurveCostFunc::Gradient(const int step,
                                const State &x,
                                const Control &u,
                                Eigen::Ref<VecX> lx,
                                Eigen::Ref<VecU> lu) const {
    lx.setZero();
    lu.setZero();
    if (step >= horizon) {
        return false;
    }

    const double rate = u(mDotKappa);
    lu(mDotKappa) = Weight(step) * (rate + kRateGain * Excess(rate));
    return true;
}

bool DotCurveCostFunc::Hessian(const int step,
                               const State &x,
                               const Control &u,
                               Eigen::Ref<MatrixLXX> lxx,
                               Eigen::Ref<MatrixLUU> luu,
                               Eigen::Ref<MatrixLXU> lxu) const {
    lxx.setZero();
    luu.setZero();
    lxu.setZero();
    if (step >= horizon) {
        return false;
    }

    // The extra quadratic is inactive exactly at the hinge.
    luu(mDotKappa, mDotKappa) = Weight(step) *
            (Excess(u(mDotKappa)) == 0.0 ? 1.0 : 1.0 + kRateGain);
    return true;
}

LinearJerkCostFunc::LinearJerkCostFunc(const CostTermConfig &config)
    : CostFunc(config.weights.at(WeightIndex::WeightJerk) * config.jerk_factor) {
    set_horizon(config.steps.size());
}

bool LinearJerkCostFunc::Evaluate(const int step,
                                  const State &x,
                                  const Control &u,
                                  double &val) const {
    if (step >= horizon) {
        val = 0.0;
        return false;
    }

    val = 0.5 * sqr(u(mJerk)) * Weight(step);
    return true;
}

bool LinearJerkCostFunc::Gradient(const int step,
                                  const State &x,
                                  const Control &u,
                                  Eigen::Ref<VecX> lx,
                                  Eigen::Ref<VecU> lu) const {
    lx.setZero();
    lu.setZero();
    if (step >= horizon) {
        return false;
    }

    lu(mJerk) = Weight(step) * u(mJerk);
    return true;
}

bool LinearJerkCostFunc::Hessian(const int step,
                                 const State &x,
                                 const Control &u,
                                 Eigen::Ref<MatrixLXX> lxx,
                                 Eigen::Ref<MatrixLUU> luu,
                                 Eigen::Ref<MatrixLXU> lxu) const {
    lxx.setZero();
    luu.setZero();
    lxu.setZero();
    if (step >= horizon) {
        return false;
    }

    luu(mJerk, mJerk) = Weight(step);
    return true;
}

namespace {

// QPlanner FastAngle for the reference-center vectors, not the vehicle yaw.
double ReferenceAngle(double x, double y) {
    const double ax = std::abs(x), ay = std::abs(y);
    const double large = std::max(ax, ay);
    if (large == 0.0) {
        return 0.0;
    }
    const double a = std::min(ax, ay) / large;
    const double s = a * a;
    const double p = std::fma(std::fma(-0.0464964749, s, 0.15931422), s, -0.327622764);
    double r = std::fma(p * s, a, a);
    if (ax < ay) {
        r = kPi / 2.0 - r;
    }
    if (x < 0.0) {
        r = kPi - r;
    }
    return y < 0.0 ? -r : r;
}

} // namespace

HeadingCostFunc::HeadingCostFunc(const CostTermConfig &config,
                                 std::vector<double> headings)
    : CostFunc(config.weights.at(WeightHeading)), headings_(std::move(headings)) {
    set_horizon(config.steps.size());
    const auto &x = config.ref_x;
    const auto &y = config.ref_y;
    const bool from_center = headings_.empty();
    if (x.size() < 3 || x.size() != y.size() ||
        (!from_center && headings_.size() != x.size() - 1)) {
        throw std::invalid_argument("HeadingCostFunc needs aligned stations and headings");
    }
    segments_.reserve(x.size() - 1);
    for (size_t i = 1; i < x.size(); ++i) {
        segments_.emplace_back(Vec2d(x[i - 1], y[i - 1]), Vec2d(x[i], y[i]));
        const double length = segments_.back().length();
        if (!std::isfinite(length) || length < 1e-4) {
            throw std::invalid_argument("Invalid heading station spacing");
        }
        if (from_center) {
            headings_.push_back(ReferenceAngle(x[i] - x[i - 1], y[i] - y[i - 1]));
        }
    }
    for (size_t first = 0; first < segments_.size(); first += kBlockSize) {
        const size_t end = std::min(first + kBlockSize, segments_.size());
        const auto [xmin, xmax] = std::minmax_element(x.begin() + first, x.begin() + end + 1);
        const auto [ymin, ymax] = std::minmax_element(y.begin() + first, y.begin() + end + 1);
        bounds_.push_back({*xmin, *xmax, *ymin, *ymax});
        coordinate_scale_ = std::max({coordinate_scale_, std::abs(*xmin), std::abs(*xmax),
                                      std::abs(*ymin), std::abs(*ymax)});
    }
    // weight.heading is the effective running coefficient at dt_ref = 0.2.
    // Nominal station gain is 1. Terminal gain 10 / running gain 2 = 5.
    for (double dt : config.steps) {
        factors_.push_back(dt / 0.2);
    }
    factors_.push_back(5.0);
    matches_.resize(horizon + 1);
    cutoff_ = horizon + 1;
}

bool HeadingCostFunc::Linearize(int step, const State &x, double &error,
                                Eigen::Vector3d &jacobian) const {
    // The solver visits stages in order. Every new rollout, including
    // a rejected line-search trial, has its own reference cutoff.
    if (step == 0) {
        cutoff_ = horizon + 1;
    }
    if (step < 0 || step > horizon || step > cutoff_) {
        return false;
    }
    auto &match = matches_[step];
    if (!MatchReference(Vec2d(x(mXPos), x(mYPos)), match)) {
        cutoff_ = step;
        return false;
    }
    if (step == cutoff_) {
        cutoff_ = horizon + 1;
    }
    error = AngleDifference(x(mTheta), match.heading);
    jacobian << match.dx, match.dy, 1.0;
    return true;
}

std::size_t HeadingCostFunc::NearestSegment(const Vec2d &position,
                                           Match &match) const {
    const size_t hint = match.segment;
    if (match.valid &&
        position.DistanceSquareTo(match.search_position) < match.reuse_radius_squared) {
        return hint;
    }
    double other_sq = std::numeric_limits<double>::infinity();
    // The previous segment only seeds an upper bound for the NEW position.
    // A distant branch of a hairpin may still win. Keep near-ties inside the
    // search despite rounding in the projection, cross product and square root.
    const double scale = std::max({coordinate_scale_, std::abs(position.x()), std::abs(position.y())});
    const double padding = 64.0 * std::numeric_limits<double>::epsilon() * scale;
    size_t best = hint;
    double distance = segments_[hint].DistanceSquareTo(position);
    double radius = std::sqrt(distance) + padding;
    ++segment_checks_;
    for (size_t b = 0; b < bounds_.size(); ++b) {
        const auto &box = bounds_[b];
        const double gap = std::max(
                std::max(box.min_x - position.x(), position.x() - box.max_x),
                std::max(box.min_y - position.y(), position.y() - box.max_y));
        if (gap > radius) {
            // The box distance bounds every skipped alternative from below.
            other_sq = std::min(other_sq, gap * gap);
            continue;
        }
        const size_t first = b * kBlockSize;
        const size_t end = std::min(first + kBlockSize, segments_.size());
        for (size_t k = first; k < end; ++k) {
            if (k == hint) {
                continue;
            }
            ++segment_checks_;
            const double d = segments_[k].DistanceSquareTo(position);
            // Retain the first segment in reference order on exact ties.
            if (d < distance || (d == distance && k < best)) {
                other_sq = std::min(other_sq, distance);
                best = k;
                distance = d;
                radius = std::sqrt(d) + padding;
            } else {
                other_sq = std::min(other_sq, d);
            }
        }
    }
    // Moving by d can increase the best distance by d and decrease a rival's
    // by d. The same segment wins while 2*d stays below the distance gap.
    // Keep the full-search origin fixed so small moves cannot accumulate
    // past that bound. A tie gives zero reuse radius.
    const double reuse =
            std::max(0.0, 0.5 * (std::sqrt(other_sq) - radius) - padding);
    match.search_position = position;
    match.reuse_radius_squared = reuse * reuse;
    return best;
}

bool HeadingCostFunc::MatchReference(const Vec2d &position, Match &match) const {
    // Reuse the interpolated heading only for identical positions.
    if (match.valid && match.position.x() == position.x() &&
        match.position.y() == position.y()) {
        ++hits_;
        return true;
    }
    ++searches_;
    const size_t i = NearestSegment(position, match);
    if (i + 1 >= headings_.size()) {
        match.valid = false;
        return false;
    }
    const auto &segment = segments_[i];
    const auto &tangent = segment.unit_direction();
    const double arc = segment.length();
    // Clamp only for selecting the nearest segment, not for interpolation.
    const double alpha = segment.ProjectOntoUnit(position) / arc;
    const double turn = AngleDifference(headings_[i + 1], headings_[i]);
    const double slope = -turn / arc;
    match.position = position;
    match.heading = headings_[i] + alpha * turn;
    match.dx = slope * tangent.x();
    match.dy = slope * tangent.y();
    match.valid = true;
    match.segment = i;
    return true;
}

bool HeadingCostFunc::Evaluate(int step, const State &x, const Control &,
                               double &value) const {
    double error;
    Eigen::Vector3d jacobian;
    value = 0.0;
    if (!Linearize(step, x, error, jacobian)) {
        return false;
    }
    value = 0.5 * Weight(step) * sqr(error);
    return true;
}

bool HeadingCostFunc::Gradient(int step, const State &x, const Control &,
                               Eigen::Ref<VecX> lx, Eigen::Ref<VecU> lu) const {
    lx.setZero();
    lu.setZero();
    double error;
    Eigen::Vector3d jacobian;
    if (!Linearize(step, x, error, jacobian)) {
        return false;
    }
    lx.head<3>() = Weight(step) * error * jacobian;
    return true;
}

bool HeadingCostFunc::Hessian(int step, const State &x, const Control &,
                              Eigen::Ref<MatrixLXX> lxx, Eigen::Ref<MatrixLUU> luu,
                              Eigen::Ref<MatrixLXU> lxu) const {
    lxx.setZero();
    luu.setZero();
    lxu.setZero();
    double error;
    Eigen::Vector3d jacobian;
    if (!Linearize(step, x, error, jacobian)) {
        return false;
    }
    lxx.topLeftCorner<3, 3>() = Weight(step) * jacobian * jacobian.transpose();
    return true;
}

TargetSpeedCostFunc::TargetSpeedCostFunc(const CostTermConfig &config)
    : CostFunc(config.weights.at(WeightVelDiff)),
      underspeed_gain_(config.underspeed_gain), velocity_(config.velocity) {
    set_horizon(config.steps.size());
}

bool TargetSpeedCostFunc::Evaluate(const int step,
                                   const State &x,
                                   const Control &u,
                                   double &val) const {
    if (step > horizon) {
        val = 0.0;
        return false;
    }

    val = 0.5 * SpeedWeight(step, x(mVel)) * sqr<double>(x(mVel) - velocity_[step]);
    return true;
}

bool TargetSpeedCostFunc::Gradient(const int step,
                                   const State &x,
                                   const Control &u,
                                   Eigen::Ref<VecX> lx,
                                   Eigen::Ref<VecU> lu) const {
    lx.setZero();
    lu.setZero();
    if (step > horizon) {
        return false;
    }

    lx(mVel) = SpeedWeight(step, x(mVel)) * (x(mVel) - velocity_[step]);
    return true;
}

bool TargetSpeedCostFunc::Hessian(const int step,
                                  const State &x,
                                  const Control &u,
                                  Eigen::Ref<MatrixLXX> lxx,
                                  Eigen::Ref<MatrixLUU> luu,
                                  Eigen::Ref<MatrixLXU> lxu) const {
    lxx.setZero();
    luu.setZero();
    lxu.setZero();
    // same range as Evaluate / Gradient (was >=, dropping the last step)
    if (step > horizon) {
        return false;
    }

    lxx(mVel, mVel) = SpeedWeight(step, x(mVel));
    return true;
}
