#ifndef SQP_COMMON_SOLVER_COMPARISON_H
#define SQP_COMMON_SOLVER_COMPARISON_H

#include <string>

namespace sqp {

// Run one configured backend and export its trajectory, trace and metrics.
// Exit code 2 indicates a rejected geometric path, independently of solver status.
int RunSolverComparison(int argc, char **argv, const std::string &config_path);

} // namespace sqp

#endif // SQP_COMMON_SOLVER_COMPARISON_H
