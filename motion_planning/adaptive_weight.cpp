#include "motion_planning/adaptive_weight.h"
#include "common/math_utils.h"

namespace altro {

RoadWeightFactors RoadWeights(double free_width, double curvature) {
    // Experimental mp calibration. Width excludes the car and both hard buffers.
    static const std::vector<double> widths{0.2, 0.6, 1.0, 1.4};
    static const std::vector<double> offset{0.1, 0.5, 0.8, 1.0};
    // Relax curvature-rate smoothing between radii of 50 m and 12.5 m.
    static const std::vector<double> kappas{0.02, 0.08};
    static const std::vector<double> rate{1.0, 0.5};
    return {InterpolatePiecewiseLinear(widths, offset, free_width),
            InterpolatePiecewiseLinear(kappas, rate, std::abs(curvature))};
}

double StartJerkFactor(double speed) {
    return speed < 0.5 ? 0.5 : 1.0;
}

} // namespace altro
