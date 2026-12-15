#pragma once

#include "optimizer/common/solver_config.hpp"

namespace altro {

struct SolverCliOptions {
    std::string output_dir = ".";
    SolverBuildOptions solver;
    std::string_view scenario = "default";
    std::string_view active_set = "predictive";
    std::string_view weights = "adaptive";
};

std::optional<SolverCliOptions> ParseSolverCli(int argc,
                                               char **argv,
                                               const char *default_config,
                                               ProblemKind kind = ProblemKind::Curvature);

} // namespace altro
