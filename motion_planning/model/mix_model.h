//
// Created by LTsommer on 2024/6/12.
//

#ifndef CILQR_MIX_MODEL_H
#define CILQR_MIX_MODEL_H

#include "optimizer/common/model.h"
#include "optimizer/common/ilqr_system_declaration.hpp"
#include "common/calculus.h"
#include "motion_planning/model/heading.h"
#include "common/math/spline.h"
#include <array>
#include <cmath>
#include <limits>

// https://zhuanlan.zhihu.com/p/681311263

// state    [x, y, theta, kappa, v, a]
// control  [j, kappa_dot]

/* x(k+1) = x(k) + int cos(theta(t)) * v(t) dt   (10-point Gauss-Legendre)
 * y(k+1) = y(k) + int sin(theta(t)) * v(t) dt
 * theta(k+1) = theta(k) + kappa(k) * v(k) * dt + 1/2(kappa(k)*a(k) + v(k)*u2(k)) * dt^2
 *              + 1/3 (1/2 kappa(k)*u1(k) + a(k)*u2(k))dt^3 + 1/8 u1(k)*u2(k)*dt^4
 * kappa(k+1) = kappa(k) + u2(k) * dt
 * v(k+1) = v(k) + a(k) * dt + 1/2 u1(k)*dt^2
 * a(k+1) = a(k) + u1(k) * dt
 * */
enum MModelStateIndex : unsigned int {
    mXPos = 0,
    mYPos,
    mTheta,
    mKappa,
    mVel,
    mAcc,
};

enum MModelActionIndex : unsigned int {
    mJerk = 0,
    mDotKappa,
};

class MixModel final : public ModelBase<double, 6, 2> {
public:
    MixModel() = default;
    ~MixModel() = default;

    State PrepareInitialState(const State &x) const override;

    State StateDifference(const State &x,
                          const State &reference) const override;

    inline A JacobianX(const State &x,
                       const Control &u,
                       const double dt) const override {
        A fx;
        FillStateJacobian(x, u, dt, PositionPartials(x, u, dt), fx);
        return fx;
    }

    inline B JacobianU(const State &x,
                       const Control &u,
                       const double dt) const override {
        B fu;
        FillControlJacobian(x, u, dt, PositionPartials(x, u, dt), fu);
        return fu;
    }

    void Jacobians(const State &x,
                   const Control &u,
                   const double dt,
                   A &fx,
                   B &fu) const override {
        // The x and y rows of both Jacobians differentiate the same position
        // integral. Evaluate its quadrature once for this (x, u, dt).
        const auto partials = PositionPartials(x, u, dt);
        FillStateJacobian(x, u, dt, partials, fx);
        FillControlJacobian(x, u, dt, partials, fu);
    }

    inline State ForwardCalculation(const State &x,
                                    const Control &u,
                                    const double dt) const override {
        const double heading_change = HeadingChange(x, u, dt);
        if (!vehicle_heading::IsSupportedAngle(heading_change)) {
            return State::Constant(std::numeric_limits<double>::quiet_NaN());
        }
        State state;
        state(mTheta) = NormalizeAngle(x(mTheta) + heading_change);
        state(mKappa) = x(mKappa) + u(mDotKappa) * dt;
        state(mVel) = NextVel(x, u, dt);
        state(mAcc) = x(mAcc) + u(mJerk) * dt;
        const Eigen::Vector2d displacement = IntegratePlanarPosition(
                x(mTheta), heading_change, x(mVel), state(mVel), dt);
        state(mXPos) = x(mXPos) + displacement.x();
        state(mYPos) = x(mYPos) + displacement.y();
        return state;
    }

    void SetTrajInfo(const vector<double> &t,
                       const vector<double> &s,
                       const vector<double> &v,
                       const vector<double> &y);

    void set_timer(const double timer) override { timer_ = timer; }

    void UpdateTimer(const double dt) override;

private:
    // The physical turn int_0^dt kappa(t) v(t) dt, before wrapping the next heading.
    static double HeadingChange(const State &x,
                                const Control &u,
                                const double dt);

    static double NextVel(const State &x, const Control &u, const double dt);

    // Partials of the position displacement computed by ForwardCalculation.
    static PlanarPositionPartials PositionPartials(const State &x,
                                                   const Control &u,
                                                   const double dt);

    static void FillStateJacobian(const State &x,
                                  const Control &u,
                                  const double dt,
                                  const PlanarPositionPartials &p,
                                  A &fx) {
        fx.setIdentity();
        // theta / v / a rows: exact derivatives of the closed-form updates.
        // Note: integer literals like 1/6 evaluate to 0 in C++, so use floating-point constants.
        fx(mTheta, mKappa) = x(mVel) * dt + 0.5 * x(mAcc) * sqr<double>(dt) +
                             (1.0 / 6.0) * u(mJerk) * cube<double>(dt);
        fx(mTheta, mVel) =
                x(mKappa) * dt + 0.5 * u(mDotKappa) * sqr<double>(dt);
        fx(mTheta, mAcc) = 0.5 * x(mKappa) * sqr<double>(dt) +
                           (1.0 / 3.0) * u(mDotKappa) * cube<double>(dt);
        fx(mVel, mAcc) = dt;

        // x / y rows: derivatives of the same Gauss-Legendre position increment used in
        // ForwardCalculation (they used to be the Euler approximation, which also missed the
        // dependence on kappa, a and u through theta_{k+1} and v_{k+1}).
        using P = PlanarPositionPartials;
        for (const int r : {mXPos, mYPos}) {
            const std::array<double, 4> &g = r == mXPos ? p.dx : p.dy;
            fx.row(r) =
                    g[P::kTheta1] * fx.row(mTheta) + g[P::kVel1] * fx.row(mVel);
            fx(r, r) += 1.0;
            fx(r, mTheta) += g[P::kTheta0];
            fx(r, mVel) += g[P::kVel0];
        }
    }

    static void FillControlJacobian(const State &x,
                                    const Control &u,
                                    const double dt,
                                    const PlanarPositionPartials &p,
                                    B &fu) {
        fu.setZero();
        fu(mTheta, mJerk) =
                ((1.0 / 6.0) * x(mKappa) + 0.125 * u(mDotKappa) * dt) *
                cube<double>(dt);
        // d(theta)/d(dkappa) = 1/2 v dt^2 + 1/3 a dt^3 + 1/8 j dt^4 (the a-term was missing)
        fu(mTheta, mDotKappa) = (0.5 * x(mVel) + (1.0 / 3.0) * x(mAcc) * dt +
                                 0.125 * u(mJerk) * sqr<double>(dt)) *
                                sqr<double>(dt);
        fu(mKappa, mDotKappa) = dt;
        fu(mVel, mJerk) = 0.5 * sqr<double>(dt);
        fu(mAcc, mJerk) = dt;

        // x / y depend on u only through theta_{k+1} and v_{k+1}
        using P = PlanarPositionPartials;
        fu.row(mXPos) = p.dx[P::kTheta1] * fu.row(mTheta) +
                        p.dx[P::kVel1] * fu.row(mVel);
        fu.row(mYPos) = p.dy[P::kTheta1] * fu.row(mTheta) +
                        p.dy[P::kVel1] * fu.row(mVel);
    }

    spline sy;
    spline ts;
    spline tv;
};

#endif //CILQR_MIX_MODEL_H
