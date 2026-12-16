#ifndef SQP_OCP_QP_BUILDER_H
#define SQP_OCP_QP_BUILDER_H

#include "optimizer/qp/ocp_qp/ocp_qp.h"
#include "optimizer/sqp/trajectory_evaluation.h"

namespace sqp {

// The line search uses the same scale for the nonlinear objective.
inline constexpr double kQPObjectiveScale = 1e-3;

// The nominal trajectory is a nonlinear rollout, hence b = 0 at each step.
bool BuildQuadraticSubproblem(const MotionModel &model,
                              const MotionCosts &costs,
                              const MotionModel::States &x_seq,
                              const MotionModel::Controls &u_seq,
                              OCPQP &qp);

} // namespace sqp
#endif // SQP_OCP_QP_BUILDER_H
