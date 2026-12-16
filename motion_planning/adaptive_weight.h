#pragma once

#include "optimizer/common/cost_function/cost_term_config.hpp"

namespace altro {

// Experimental cap per soft term for the 49-interval mp example.
inline constexpr double kMpInitialCostLimit = 240000.0;

RoadWeightFactors RoadWeights(double free_width, double curvature);
double StartJerkFactor(double speed);

} // namespace altro
