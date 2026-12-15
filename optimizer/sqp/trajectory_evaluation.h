#ifndef SQP_TRAJECTORY_EVALUATION_H
#define SQP_TRAJECTORY_EVALUATION_H

#include "optimizer/common/cost_calc.h"
#include "optimizer/common/model.h"

namespace sqp {

using MotionModel = ModelBase<double, 6, 2>;
using MotionCosts = CostUnion<double, 6, 2>;

struct TrajectoryEvaluation {
    double cost = 0.0;
    double max_violation = 0.0;
    double l1_violation = 0.0;
};

// Roll forward from x_seq.front(). The caller owns the N+1 state slots.
bool Rollout(const MotionModel &model,
             const std::vector<double> &steps,
             MotionModel::States &x_seq,
             const MotionModel::Controls &u_seq);

void ScaleInitialCosts(MotionCosts &costs,
                       const MotionModel::States &x_seq,
                       const MotionModel::Controls &u_seq);

// Evaluate the original soft terms and constraints at the supplied trajectory.
// The caller decides when to refresh spatial references.
bool EvaluateTrajectory(const MotionCosts &costs,
                        const MotionModel::States &x_seq,
                        const MotionModel::Controls &u_seq,
                        TrajectoryEvaluation &evaluation);

// On success speed_row indexes the cap, or is -1 if it is not configured.
// On failure rows is empty and speed_row is -1.
bool CollectConstraintRows(const MotionCosts &costs,
                           int step,
                           const MotionModel::State &x,
                           const MotionModel::Control &u,
                           RawConstraintRows<double, 6, 2> &rows,
                           int &speed_row);

} // namespace sqp
#endif // SQP_TRAJECTORY_EVALUATION_H
