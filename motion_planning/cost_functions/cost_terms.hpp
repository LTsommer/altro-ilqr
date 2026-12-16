//
// Created by LTsommer on 2024/6/28.
//

#ifndef ALILQR_COST_TERMS_HPP
#define ALILQR_COST_TERMS_HPP

#include "optimizer/common/ilqr_system_declaration.hpp"
#include "common/math_utils.h"
#include "optimizer/common/cost_function/cost_function.hpp"
#include "optimizer/common/cost_function/cost_term_config.hpp"
#include "motion_planning/model/mix_model.h"
#include "motion_planning/lateral_kinematics.h"
#include "common/math/line_segment2d.h"
#include <algorithm>

/*
 * state     [x, y, theta, kappa, vel, acc]
 * control   [jerk, kappa_dot]
 * state_space function f(x, u) is implemented in mix_model.h
 * calculus is implemented in common/calculus.h by using a Gauss-Legendre Integration.
 * */

/* final state cost function is working when step = horizon
 * otherwise cost function is working as the running cost term
 * */

/* centripetal acceleration term = 1/2 * w * (vel^2 * kappa)^2
 * */
class CentripetalAccCostFunc final : public CostFunc<double, 6, 2> {
public:
    CentripetalAccCostFunc(const CostTermConfig &config);

    ~CentripetalAccCostFunc() = default;

    virtual std::type_index GetTypeIndex() const override {
        return std::type_index(typeid(CentripetalAccCostFunc));
    }

    virtual std::string GetName() const override {
        return std::string("CentripetalAccCostFunc");
    }

    virtual bool Evaluate(const int step,
                          const State &x,
                          const Control &u,
                          double &val) const override;

    /* df / dv: w * kappa^2 * 2 * vel^3
     * df / dk: w * vel^4 * kappa
     * */
    virtual bool Gradient(const int step,
                          const State &x,
                          const Control &u,
                          Eigen::Ref<VecX> lx,
                          Eigen::Ref<VecU> lu) const override;

    /* df / dv: w * 2 * kappa^2 * vel^3
     * df / dk: w * vel^4 * kappa
     * */
    virtual bool Hessian(const int step,
                         const State &x,
                         const Control &u,
                         Eigen::Ref<MatrixLXX> lxx,
                         Eigen::Ref<MatrixLUU> luu,
                         Eigen::Ref<MatrixLXU> lxu) const override;
};

/* centripetal jerk term = 1/2 * w * (2 * vel * acc * kappa + vel ^ 2 * kappa_dot)^2
 * */
class CentripetalJerkCostFunc final : public CostFunc<double, 6, 2> {
public:
    CentripetalJerkCostFunc(const CostTermConfig &config);

    ~CentripetalJerkCostFunc() = default;

    virtual std::type_index GetTypeIndex() const override {
        return std::type_index(typeid(CentripetalJerkCostFunc));
    }

    virtual std::string GetName() const override {
        return mfob_ ? "MfobLateralJerkCost" : "CentripetalJerkCostFunc";
    }

    //    centripetal jerk term = 1/2 * w * (2 * vel * acc * kappa + vel ^ 2 * kappa_dot)^2
    virtual bool Evaluate(const int step,
                          const State &x,
                          const Control &u,
                          double &val) const override;

    /* df / dv = w * (2 * vel * acc * kappa + vel ^ 2 * kappa_dot) * (2 * acc * kappa + 2 * vel * kappa_dot)
     * df / dk = w * (2 * vel * acc * kappa + vel ^ 2 * kappa_dot) * (2 * vel * acc)
     * df / da = w * (2 * vel * acc * kappa + vel ^ 2 * kappa_dot) * (2 * vel * kappa)
     * df / ddk = w * (2 * vel * acc * kappa + vel ^ 2 * kappa_dot) * vel^2
     * */
    virtual bool Gradient(const int step,
                          const State &x,
                          const Control &u,
                          Eigen::Ref<VecX> lx,
                          Eigen::Ref<VecU> lu) const override;

    virtual bool Hessian(const int step,
                         const State &x,
                         const Control &u,
                         Eigen::Ref<MatrixLXX> lxx,
                         Eigen::Ref<MatrixLUU> luu,
                         Eigen::Ref<MatrixLXU> lxu) const override;

private:
    const bool mfob_;
    double Residual(const State &x, const Control &u) const;
    static MatrixZ MfobJacobian(const State &x, const Control &u);
};

/* dot_kappa cost term = 1/2 * w * dot_kappa^2
 * */
class DotCurveCostFunc final : public CostFunc<double, 6, 2> {
public:
    DotCurveCostFunc(const CostTermConfig &config);

    ~DotCurveCostFunc() = default;

    virtual std::type_index GetTypeIndex() const override {
        return std::type_index(typeid(DotCurveCostFunc));
    }

    virtual std::string GetName() const override {
        return cascade_ ? "CascadeDotCurveCost" : "DotCurveCostFunc";
    }

    virtual bool Evaluate(const int step,
                          const State &x,
                          const Control &u,
                          double &val) const override;

    virtual bool Gradient(const int step,
                          const State &x,
                          const Control &u,
                          Eigen::Ref<VecX> lx,
                          Eigen::Ref<VecU> lu) const override;

    virtual bool Hessian(const int step,
                         const State &x,
                         const Control &u,
                         Eigen::Ref<MatrixLXX> lxx,
                         Eigen::Ref<MatrixLUU> luu,
                         Eigen::Ref<MatrixLXU> lxu) const override;

private:
    const bool cascade_;
    static constexpr double kRateBuffer = 0.75 * 0.06; // 1/(m s)
    static constexpr double kRateGain = 15.0;
    double Excess(double rate) const {
        return cascade_ ? rate - std::clamp(rate, -kRateBuffer, kRateBuffer) : 0.0;
    }

    void UpdateConfig(const CostTermConfig &config) override {
        factors_ = config.dot_kappa_factors;
    }
};

/* linear jerk cost term = 1/2 * w * jerk^2
 * */
class LinearJerkCostFunc final : public CostFunc<double, 6, 2> {
public:
    LinearJerkCostFunc(const CostTermConfig &config);

    ~LinearJerkCostFunc() = default;

    virtual std::type_index GetTypeIndex() const override {
        return std::type_index(typeid(LinearJerkCostFunc));
    }

    virtual std::string GetName() const override {
        return std::string("LinearJerkCostFunc");
    }

    virtual bool Evaluate(const int step,
                          const State &x,
                          const Control &u,
                          double &val) const override;

    virtual bool Gradient(const int step,
                          const State &x,
                          const Control &u,
                          Eigen::Ref<VecX> lx,
                          Eigen::Ref<VecU> lu) const override;

    virtual bool Hessian(const int step,
                         const State &x,
                         const Control &u,
                         Eigen::Ref<MatrixLXX> lxx,
                         Eigen::Ref<MatrixLUU> luu,
                         Eigen::Ref<MatrixLXU> lxu) const override;
};

// The station frame is immutable. Evaluate the interpolated reference at
// each trial position, including during line search and polishing.
class HeadingCostFunc final : public CostFunc<double, 6, 2> {
public:
    explicit HeadingCostFunc(const CostTermConfig &config,
                             std::vector<double> headings = {});

    std::size_t searches() const { return searches_; }
    std::size_t segment_checks() const { return segment_checks_; }
    std::size_t cache_hits() const { return hits_; }
    std::string GetName() const override { return "HeadingCostFunc"; }
    std::type_index GetTypeIndex() const override { return typeid(HeadingCostFunc); }

    bool Evaluate(int step, const State &x, const Control &, double &value) const override;
    bool Gradient(int step, const State &x, const Control &, Eigen::Ref<VecX> lx,
                  Eigen::Ref<VecU> lu) const override;
    bool Hessian(int step, const State &, const Control &, Eigen::Ref<MatrixLXX> lxx,
                 Eigen::Ref<MatrixLUU> luu, Eigen::Ref<MatrixLXU> lxu) const override;

private:
    // Only geometry is reusable. Heading, stage weight and cutoff can change
    // between evaluations at exactly the same position.
    struct Match {
        Vec2d position;
        double heading = 0.0;
        double dx = 0.0;
        double dy = 0.0;
        bool valid = false;
        std::size_t segment = 0;
        // position tracks the latest interpolation. search_position only moves
        // when we compare the candidate segment against the rest of the road.
        Vec2d search_position;
        double reuse_radius_squared = 0.0;
    };
    // Extrema of the original vertices, including both ends of each block.
    struct BlockBounds {
        double min_x, max_x, min_y, max_y;
    };
    static constexpr std::size_t kBlockSize = 8;
    std::size_t NearestSegment(const Vec2d &position, Match &match) const;
    bool MatchReference(const Vec2d &position, Match &match) const;
    bool Linearize(int step, const State &x, double &error, Eigen::Vector3d &jacobian) const;
    std::vector<altro::LineSegment2d> segments_;
    std::vector<double> headings_;
    std::vector<BlockBounds> bounds_;
    double coordinate_scale_ = 1.0;
    mutable int cutoff_;
    mutable std::vector<Match> matches_;
    mutable std::size_t searches_ = 0;
    mutable std::size_t segment_checks_ = 0;
    mutable std::size_t hits_ = 0;
};

// Resolve position along the normal or tangent of the same frozen frame
// used for this AL iteration. No change to the constraint references.
enum class RoadAxis { Lateral, TerminalLateral, Progress };

template<RoadAxis Axis>
class RoadAxisCost final : public CostFunc<double, 6, 2> {
public:
    explicit RoadAxisCost(const CostTermConfig &config)
        : CostFunc(config.weights.at(Axis == RoadAxis::Progress ? WeightProgress :
                    Axis == RoadAxis::TerminalLateral ? WeightTerminalLateral :
                    WeightRefOffset)) {
        UpdateConfig(config);
    }

    std::type_index GetTypeIndex() const override { return typeid(RoadAxisCost); }
    std::string GetName() const override {
        if constexpr (Axis == RoadAxis::Progress) {
            return "ProgressCost";
        }
        return Axis == RoadAxis::TerminalLateral ? "TerminalLateralCost" : "LateralCost";
    }

    void UpdateConfig(const CostTermConfig &config) override {
        set_horizon(config.steps.size());
        if constexpr (Axis == RoadAxis::Lateral) {
            factors_ = config.ref_factors;
        } else {
            factors_.assign(horizon + 1, 0.0);
            factors_.back() = 1.0;
        }
        frames_.resize(horizon + 1);
        for (int t = Axis == RoadAxis::Lateral ? 0 : horizon; t <= horizon; ++t) {
            const double yaw = config.yaw.at(t);
            auto &frame = frames_[t];
            frame.origin = config.p_ref.at(t);
            if constexpr (Axis == RoadAxis::Progress) {
                frame.axis << std::cos(yaw), std::sin(yaw);
                frame.origin += (config.goal_s - config.s.at(t)) * frame.axis;
            } else {
                frame.axis << -std::sin(yaw), std::cos(yaw);
                if (Axis == RoadAxis::Lateral && config.use_corridor &&
                    !config.bound_target_l.empty()) {
                    frame.origin += InterpolatePiecewiseLinear(config.bound_s, config.bound_target_l,
                                                               config.s.at(t)) * frame.axis;
                }
                if (Axis == RoadAxis::TerminalLateral && config.use_corridor) {
                    frame.origin += config.terminal_l * frame.axis;
                }
            }
        }
    }

    bool Evaluate(int t, const State &x, const Control &, double &value) const override {
        value = 0.0;
        if (t < 0 || t > horizon) {
            return false;
        }
        const double e = frames_[t].Error(x);
        const double d = Slope(e);
        value = Weight(t) * d * (e - 0.5 * d);
        return true;
    }

    bool Gradient(int t, const State &x, const Control &, Eigen::Ref<VecX> lx,
                  Eigen::Ref<VecU> lu) const override {
        lx.setZero();
        lu.setZero();
        if (t < 0 || t > horizon) {
            return false;
        }
        const auto &frame = frames_[t];
        lx.head<2>() = Weight(t) * Slope(frame.Error(x)) * frame.axis;
        return true;
    }

    bool Hessian(int t, const State &x, const Control &, Eigen::Ref<MatrixLXX> xx,
                 Eigen::Ref<MatrixLUU> uu, Eigen::Ref<MatrixLXU> xu) const override {
        xx.setZero();
        uu.setZero();
        xu.setZero();
        if (t < 0 || t > horizon) {
            return false;
        }
        const auto &frame = frames_[t];
        if (Axis != RoadAxis::Progress || std::abs(frame.Error(x)) < kHuberMeters) {
            xx.topLeftCorner<2, 2>() = Weight(t) * frame.axis * frame.axis.transpose();
        }
        return true;
    }

private:
    struct Frame {
        Vector2d origin = Vector2d::Zero();
        Vector2d axis = Vector2d::Zero();
        double Error(const State &x) const { return axis.dot(x.head<2>() - origin); }
    };
    static constexpr double kHuberMeters = 4.0;
    static double Slope(double error) {
        return Axis == RoadAxis::Progress
                ? std::clamp(error, -kHuberMeters, kHuberMeters) : error;
    }
    std::vector<Frame> frames_;
};

class TargetSpeedCostFunc final : public CostFunc<double, 6, 2> {
public:
    TargetSpeedCostFunc(const CostTermConfig &config);
    ;

    ~TargetSpeedCostFunc() = default;

    virtual std::type_index GetTypeIndex() const override {
        return std::type_index(typeid(TargetSpeedCostFunc));
    }

    void UpdateConfig(const CostTermConfig &config) override {
        velocity_ = config.velocity;
        underspeed_gain_ = config.underspeed_gain;
    }

    std::string GetName() const override {
        return std::string("TargetSpeedCostFunc");
    }

    virtual bool Evaluate(const int step,
                          const State &x,
                          const Control &u,
                          double &val) const override;

    virtual bool Gradient(const int step,
                          const State &x,
                          const Control &u,
                          Eigen::Ref<VecX> lx,
                          Eigen::Ref<VecU> lu) const override;

    virtual bool Hessian(const int step,
                         const State &x,
                         const Control &u,
                         Eigen::Ref<MatrixLXX> lxx,
                         Eigen::Ref<MatrixLUU> luu,
                         Eigen::Ref<MatrixLXU> lxu) const override;

private:
    double SpeedWeight(int step, double v) const {
        const double target = velocity_[step];
        return Weight(step) * (target > 0.0 && v < target ? underspeed_gain_ : 1.0);
    }
    double underspeed_gain_;
    vector<double> velocity_;
};

#endif //ALILQR_COST_TERMS_HPP
