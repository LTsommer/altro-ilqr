#pragma once

#include <string_view>

namespace altro {

// All cases use the same map, dynamics and independent path validator.
// Insets are in metres at the original two groups of boundary samples.
struct MpScenario {
    std::string_view name;
    double speed;
    double left_inset;
    double right_inset;
    double tail_left_inset = 0.0;
};

inline constexpr MpScenario kMpScenarios[] = {
        {"default", 8.0, 1.2, 0.8},
        {"open", 8.0, 0.0, 0.0},
        {"left", 8.0, 1.2, 0.0},
        {"right", 8.0, 0.0, 0.8},
        {"alternating", 8.0, 0.8, 1.0},
        {"slow", 5.0, 1.0, 0.8},
        {"launch", 0.3, 0.0, 0.0},
        {"threshold", 0.5, 0.0, 0.0},
        {"tail", 8.0, 1.2, 0.8, 0.85},
};

} // namespace altro
