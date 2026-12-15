#ifndef SQP_RICCATI_SOLVER_H
#define SQP_RICCATI_SOLVER_H

#include "ipm_process.hpp"
#include "optimizer/qp/ocp_qp/ocp_qp.h"
#include <Eigen/Cholesky>

namespace sqp {

// One factorization per IPM iteration, shared by predictor and corrector.
class RiccatiSolver {
public:
    bool Factorize(const OCPQP &problem, const IPMProcess &stages);
    void BackwardPass(const IPMProcess &stages);
    void ForwardPass(IPMProcess &stages) const;

private:
    struct RiccatiStage {
        Eigen::MatrixXd P; // Value Hessian
        Eigen::MatrixXd K; // Feedback
        Eigen::LLT<Eigen::MatrixXd> control_factor;
        Eigen::VectorXd p; // Value gradient
        Eigen::VectorXd k; // Feedforward
    };
    std::vector<RiccatiStage> factors_;
};
} // namespace sqp
#endif // SQP_RICCATI_SOLVER_H
