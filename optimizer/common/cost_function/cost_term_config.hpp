//
// Created by LTsommer on 2024/5/31.
//

#ifndef CILQR_COST_TERM_CONFIG_HPP
#define CILQR_COST_TERM_CONFIG_HPP

#include "optimizer/common/ilqr_system_declaration.hpp"
#include "common/frenet_coordinate/frenet_coordinate_system.h"
#include <unordered_map>
#include <vector>
#include <typeindex>

typedef std::unordered_map<std::type_index, std::string> TypeNames;

enum BoundType {
    Default,
    Others,
};

enum WeightIndex {
    WeightAcc,       // acceleration term
    WeightYawRate,   // yaw rate term
    WeightRefOffset, // reference point term
    WeightVelDiff,   // velocity difference
    WeightKappa,     // Curvature
    WeightDkappa,    // Curvature change rate
    WeightJerk,      // Jerk
    WeightU,         // Control input
    WeightClb,       // Control lower bound
    WeightCub,       // Control upper bound
    WeightPlb,       // Path left bound
    WeightPrb,       // Path right bound
    WeightLatAcc,
    WeightLatJerk,
    WeightDotKappa,
    WeightHeading,
    WeightComfortDist, // keeping the preferred (comfort) distance to the boundaries
    WeightTerminalLateral,
    WeightProgress,
};

struct RoadWeightFactors {
    double offset;
    double dot_kappa;
};

struct CostTermConfig {
    std::unordered_map<WeightIndex, double, std::hash<int>> weights{
            {WeightIndex::WeightAcc, 0.0},
            {WeightIndex::WeightYawRate, 0.0},
            {WeightIndex::WeightRefOffset, 0.0},
            {WeightIndex::WeightVelDiff, 0.0},
            {WeightKappa, 0.0},
            {WeightDkappa, 0.0},
            {WeightU, 0.0},
            {WeightClb, 0.0},
            {WeightCub, 0.0},
            {WeightPlb, 0.0},
            {WeightPrb, 0.0},
            {WeightJerk, 0.0},
            {WeightLatAcc, 0.0},
            {WeightLatJerk, 0.0},
            {WeightDotKappa, 0.0},
            {WeightHeading, 0.0},
            {WeightTerminalLateral, 0.0},
            {WeightProgress, 0.0},
            {WeightComfortDist, 0.0}};
    std::vector<double> velocity{};
    std::vector<double> acceleration{};
    std::vector<double> yaw;
    std::vector<double> s;
    std::vector<double> t;
    std::vector<Vector2d> p_ref; // reference points: p_ref[i] = [x, y]
    std::vector<double> steps;
    std::vector<double> ref_factors; // weight discount factor for each p_ref[i]
    std::vector<double> dot_kappa_factors;
    std::vector<RoadWeightFactors> bound_factors; // indexed like bound_s
    // Optional mp experiments. The goal is fixed, the terminal frame is rematched.
    bool use_corridor = false;
    bool cascade_dot_kappa = false;
    bool mfob_lat_jerk = false;
    double underspeed_gain = 1.0;
    double goal_s = 0.0;
    double terminal_l = 0.0;
    std::vector<double> bound_target_l;
    double jerk_factor = 1.0;
    double initial_cost_limit = 0.0; // zero disables per-term initial scaling
    std::vector<double> u_min{};
    std::vector<double> u_max{};
    std::vector<double> ref_x;
    std::vector<double> ref_y;
    std::vector<std::vector<Vector2d>> p_bound; // left bound p1->p2 and right
    // Boundary data indexed by boundary point (not by time step), used to re-anchor p_bound /
    // left_safe_dist / right_safe_dist to where the vehicle actually is.
    vector<double> bound_s; // s of each boundary point (increasing)
    // {p1, p2, p3, p4} at each boundary point
    std::vector<std::vector<Vector2d>> bound_segments;
    vector<double> bound_left_safe_dist;
    vector<double> bound_right_safe_dist;
    // Optional spatial pair. Empty preserves the time-indexed comfort margins.
    vector<double> bound_left_comfort_dist;
    vector<double> bound_right_comfort_dist;
    // Per step. safe_dist: minimum distance to the boundaries (hard constraint);
    // comfort_dist: preferred distance, kept by a soft cost so it can give way in narrow places.
    std::vector<double> left_safe_dist;
    std::vector<double> right_safe_dist;
    std::vector<double> left_comfort_dist;
    std::vector<double> right_comfort_dist;
    // bound p3->p4 of each ref point
    // p_bound[i] = {p1, p2, p3, p4}
    std::array<std::vector<BoundType>, 2> boundary_types;
    double safe_dist = 1.0;
    double final_yaw_rate;
    double final_yaw;
    double kappa_max;
    double kappa_min;
    double acc_max;
    double acc_min;
    double lat_acc_max;
    double lat_acc_min;
    double lat_jerk_max;
    double lat_jerk_min;
    double jerk_max;
    double jerk_min;
    double vel_min;
    double vel_max;
    double yaw_diff_max;
    double yaw_diff_min;
    double lambda;
    double mu;
    double mu_factor;
    double start_s;
    double lane_width;
    double buffer_dis;
    double min_safe_buffer;
    double max_safe_buffer;
    double half_veh_length;
    std::string name{""};
    TypeNames type_names;
};

#endif //CILQR_COST_TERM_CONFIG_HPP
