#ifndef SQP_PRIMAL_DUAL_IPM_SOLVER_H
#define SQP_PRIMAL_DUAL_IPM_SOLVER_H

#include "optimizer/qp/ocp_qp/ocp_qp.h"

namespace sqp {

// Infeasible-start primal-dual IPM. The diagnostic code is preserved in QPSolution.
class PrimalDualIPMSolver {
public:
    enum StatusCode {
        InvalidProblem = -1,
        Converged = 0,
        IterationLimit = 1,
        NumericalFailure = 2,
        StepTooSmall = 3,
    };

    QPSolution Solve(const OCPQP &problem);
};

} // namespace sqp

#endif // SQP_PRIMAL_DUAL_IPM_SOLVER_H
