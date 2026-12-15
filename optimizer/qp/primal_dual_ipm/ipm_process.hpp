#ifndef SQP_IPM_PROCESS_HPP
#define SQP_IPM_PROCESS_HPP

#include <Eigen/Core>
#include <vector>

namespace sqp {

struct StageResidual {
    Eigen::VectorXd stationarity;
    Eigen::VectorXd inequality;
    Eigen::VectorXd defect;
    Eigen::VectorXd complementarity;
};

struct NewtonDirection {
    Eigen::VectorXd dz;
    Eigen::VectorXd ds;
    Eigen::VectorXd dy;
    Eigen::VectorXd dpi;
};

// One workspace per stage for a single solve. Primal z lives in the output.
// pi multiplies F z + b - x_next, with pi[0] for -x0. Each finite side
// of an input bound gets its own slack s and multiplier y.
struct IPMStage {
    Eigen::MatrixXd C; // C z <= h
    Eigen::VectorXd h;
    Eigen::MatrixXd F; // [A B]
    Eigen::VectorXd s;
    Eigen::VectorXd y;
    Eigen::VectorXd pi;
    StageResidual residual;
    NewtonDirection direction;
};

using IPMProcess = std::vector<IPMStage>;

} // namespace sqp
#endif // SQP_IPM_PROCESS_HPP
