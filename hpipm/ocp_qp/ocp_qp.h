#ifndef SQP_OCP_QP_H
#define SQP_OCP_QP_H

#include <Eigen/Core>
#include <vector>

namespace sqp {

// Each stage uses z = [dx, du]. The terminal stage has no control
// columns or outgoing dynamics. The initial state increment is zero.
struct QPDynamics {
    Eigen::MatrixXd A;
    Eigen::MatrixXd B;
    Eigen::VectorXd b; // dx_next = A dx + B du + b
};

struct QuadraticCost {
    Eigen::MatrixXd H;
    Eigen::VectorXd g; // 0.5 z' H z + g' z
};

struct LinearConstraints {
    Eigen::MatrixXd G;
    Eigen::VectorXd lower;
    Eigen::VectorXd upper; // lower <= G z <= upper
};

struct OCPQPStage {
    QPDynamics dynamics;
    QuadraticCost cost;
    LinearConstraints constraints;

    bool HasValidCostAndConstraints(int state_dim) const;
    bool HasValidDynamics(int state_dim) const;
};

using OCPQP = std::vector<OCPQPStage>;

enum class QPSolverType {
    HPIPM,
    PrimalDualIPM,
};

struct KKTResidual {
    double stationarity = 0.0;
    double equality = 0.0;
    double inequality = 0.0;
    double complementarity = 0.0;

    double MaxNorm() const;
};

struct QPSolution {
    // The direction is valid only on success. Failure codes are backend-specific.
    bool Converged() const { return status_code == 0; }

    std::vector<Eigen::VectorXd> stage_delta;
    int status_code = -1;
    int iterations = 0;
    KKTResidual residual;
};

} // namespace sqp

#endif // SQP_OCP_QP_H
