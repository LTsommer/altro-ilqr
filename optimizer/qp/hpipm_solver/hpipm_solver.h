#ifndef SQP_HPIPM_SOLVER_H
#define SQP_HPIPM_SOLVER_H

#include <memory>
#include "optimizer/qp/ocp_qp/ocp_qp.h"

namespace sqp {

// One instance owns the HPIPM buffers and warm-start history for an SQP run.
class HPIPMSolver {
public:
    HPIPMSolver();
    ~HPIPMSolver();
    QPSolution Solve(const OCPQP &problem);

private:
    class Workspace;
    std::unique_ptr<Workspace> workspace_;
};

} // namespace sqp
#endif // SQP_HPIPM_SOLVER_H
