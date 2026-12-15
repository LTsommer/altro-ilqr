#include "ocp_qp.h"

#include <algorithm>

namespace sqp {

bool OCPQPStage::HasValidCostAndConstraints(int state_dim) const {
    const auto n = cost.g.size();
    const auto rows = constraints.G.rows();
    return n >= state_dim && cost.H.rows() == n && cost.H.cols() == n &&
           (!rows || constraints.G.cols() == n) &&
           constraints.lower.size() == rows &&
           constraints.upper.size() == rows && cost.H.allFinite() &&
           cost.g.allFinite() && constraints.G.allFinite();
}

bool OCPQPStage::HasValidDynamics(int state_dim) const {
    const auto control_dim = cost.g.size() - state_dim;
    return dynamics.A.rows() == state_dim && dynamics.A.cols() == state_dim &&
           dynamics.B.rows() == state_dim && dynamics.B.cols() == control_dim &&
           dynamics.b.size() == state_dim && dynamics.A.allFinite() &&
           dynamics.B.allFinite() && dynamics.b.allFinite();
}

double KKTResidual::MaxNorm() const {
    return std::max({stationarity, equality, inequality, complementarity});
}

} // namespace sqp
