#pragma once

#include <string_view>

namespace altro {

// All obstacle classes are stationary in these fixtures.
enum class ObstacleType { Unknown, ParkedVehicle, Pedestrian, TwoWheeler, FixedObject };

struct RoadsideObstacle {
    double inset = 0.0;
    ObstacleType type = ObstacleType::Unknown;
};

// All cases use the same map, dynamics and independent path validator.
// Insets are in metres at the original two groups of boundary samples.
struct MpScenario {
    std::string_view name;
    double speed;
    RoadsideObstacle left;
    RoadsideObstacle right;
    RoadsideObstacle tail_left{};
    // Optional white solid lines inside the road. Zero means no borrowable strip.
    double left_marking_inset = 0.0;
    double right_marking_inset = 0.0;
};

inline constexpr MpScenario kMpScenarios[] = {
        {"default", 8.0, {1.2}, {0.8}},
        {"open", 8.0, {0.0}, {0.0}},
        {"left", 8.0, {1.2}, {0.0}},
        {"right", 8.0, {0.0}, {0.8}},
        {"alternating", 8.0, {0.8}, {1.0}},
        {"slow", 5.0, {1.0}, {0.8}},
        {"launch", 0.3, {0.0}, {0.0}},
        {"threshold", 0.5, {0.0}, {0.0}},
        {"tail", 8.0, {1.2}, {0.8}, {0.85}},
};

} // namespace altro
