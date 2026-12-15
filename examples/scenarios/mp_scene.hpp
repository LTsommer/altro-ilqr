#pragma once

#include "motion_planning/build_motion_problem.hpp"
#include "examples/path_validation.hpp"
#include "motion_planning/adaptive_weight.h"
#include "examples/scenarios/mp_scenarios.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <optional>
#include <string_view>
#include <vector>

namespace altro {

struct Scene {
    CostTermConfig config{};
    altro::PathSceneGeometry geometry;
    std::unique_ptr<FrenetCoordinateSystem> fcs;
    altro::MotionPlanningStart start;
    double ref_vel_min, ref_vel_max, ref_lat_acc;
    vector<double> lb_x, lb_y, rb_x, rb_y;
    vector<double> ref_x, ref_y, ref_velocity, time;
    vector<double> speed_limit_s, speed_limit_v;
};

// These are experimental comfort preferences, not physical collision margins.
inline std::optional<double> ObstacleComfort(ObstacleType type) {
    switch (type) {
        case ObstacleType::FixedObject: return 0.45;
        case ObstacleType::ParkedVehicle: return 0.60;
        case ObstacleType::TwoWheeler: return 0.65;
        case ObstacleType::Pedestrian: return 0.75;
        case ObstacleType::Unknown: return 0.55;
    }
    return std::nullopt;
}

inline std::optional<Scene> BuildScene(const MpScenario &scenario,
                                       std::string_view weights) {
    const bool local_weights = weights != "fixed";
    for (const auto &object : {scenario.left, scenario.right, scenario.tail_left}) {
        if (!std::isfinite(object.inset) || object.inset < 0.0) {
            std::cerr << "Expected a finite nonnegative obstacle inset in "
                      << scenario.name << '\n';
            return std::nullopt;
        }
    }
    auto vector_norm = [](vector<double> &rx) {
        const auto min_ele = *std::min_element(rx.begin(), rx.end()) + 50;
        for (double &value : rx) {
            value -= min_ele;
        }
    };
    auto random = [](double lb, double ub) {
        const double r = std::rand() % 1000 / 1000.0f;
        return lb + (ub - lb) * r;
    };

    // Lower speed where the passage is narrow: v_lim = kNarrowSpeedBase + kNarrowSpeedGain * free,
    // Use nominal road buffers here so obstacle classes do not change the speed profile.
    // e.g. free = 0.2 m -> 5 m/s, 0.6 m -> 9 m/s; the normal lane (1.4 m) is not limited.
    constexpr double kNarrowSpeedBase = 3.0;  // m/s
    constexpr double kNarrowSpeedGain = 10.0; // (m/s) per meter of free width
    // The limit is never set below what the vehicle can reach from its initial speed with this
    // (comfortable) deceleration, otherwise a passage close ahead would make the problem infeasible.
    // m/s^2, below the |acc_min| = 2 limit to leave room for jerk
    constexpr double kNarrowBrakeDecel = 1.5;
    // m/s^2, comfortable acceleration of the target speed profile
    constexpr double kSpeedProfileAccel = 1.0;

    constexpr int kNarrowLeftBegin = 10, kNarrowLeftEnd = 13;
    constexpr int kNarrowRightBegin = 20, kNarrowRightEnd = 23;

    Scene scene;
    auto &config = scene.config;
    if (local_weights) {
        config.jerk_factor = altro::StartJerkFactor(scenario.speed);
    }
    bool visualize = false;
    vector<double> centerline_x{
            458826.4544207164,  458828.53126436437, 458830.61546950776,
            458832.7064482603,  458834.79742701043, 458836.88840576046,
            458838.97938451247, 458841.07036325993, 458843.16134201374,
            458845.252320763,   458847.34329951426, 458849.4342782653,
            458851.5236426195,  458853.6099811353,  458855.28036619513,
            458856.3180312012,  458857.35569667764, 458858.39336168376,
            458859.43102715584, 458860.39632774034, 458862.47631880885,
            458864.5563098777,  458866.63630094484, 458868.7157781697,
            458870.7828980542,  458872.85001793865, 458873.8835776474,
            458874.91713782307, 458875.9506975317,  458876.9842577073,
            458877.98604426556, 458878.98783128127, 458879.5912861882,
            458880.1947412999,  458880.2913817152,  458880.38802213175,
            458880.4846625475,  458880.5813029623,  458880.6779433763,
            458880.77304845705, 458880.82541630074, 458880.8179323919,
            458880.7511199279,  458880.6246768579,  458880.43791652855,
            458880.1906926864,  458879.88172611984, 458879.51037498855,
            458879.07589149766, 458878.5254063772,  458877.9256015499,
            458877.32579672226, 458876.72599189205, 458875.89673135534,
            458874.2032267701,  458872.5097217082,  458870.8162171199,
            458869.1227120615,  458867.4292074746,  458865.73570241313,
            458864.0421978275,  458862.34869276744, 458860.65518817876,
            458858.96168312,    458855.5746734753,  458852.1876638267,
            458848.80065417854, 458845.4136445309,  458842.0266348838,
            458838.63963219716, 458836.88095205155};
    vector<double> centerline_y{
            4404758.26058061,   4404754.841996041,  4404751.427904584,
            4404748.0179474205, 4404744.607990254,  4404741.198033092,
            4404737.788075925,  4404734.378118761,  4404730.968161597,
            4404727.558204432,  4404724.148247269,  4404720.738290103,
            4404717.327344503,  4404713.914546299,  4404711.182157907,
            4404709.472406139,  4404707.7626545215, 4404706.052902755,
            4404704.343151138,  4404702.752634045,  4404699.335963569,
            4404695.919293091,  4404692.502622611,  4404689.085640642,
            4404685.661167634,  4404682.236694625,  4404680.524458046,
            4404678.8122216165, 4404677.099985038,  4404675.387748607,
            4404673.6584856855, 4404671.929222899,  4404670.649989229,
            4404669.370755611,  4404668.37543625,   4404667.380116888,
            4404666.384797528,  4404665.3894781675, 4404664.394158806,
            4404663.398702398,  4404662.4002310075, 4404661.400414442,
            4404660.4028074015, 4404659.41099599,   4404658.428759468,
            4404657.459983135,  4404656.509103856,  4404655.580833947,
            4404654.680393556,  4404653.848514664,  4404653.048368321,
            4404652.24822198,   4404651.448075639,  4404650.341832818,
            4404649.277858284,  4404648.213884123,  4404647.14990959,
            4404646.085935428,  4404645.021960894,  4404643.957986732,
            4404642.894012198,  4404641.830038036,  4404640.766063504,
            4404639.702089342,  4404637.5741406465, 4404635.446191951,
            4404633.318243254,  4404631.19029456,   4404629.062345863,
            4404626.934386091,  4404625.829429328};
    vector_norm(centerline_x);
    vector_norm(centerline_y);
    vector<double> rx, ry;
    int start_node = 20;
    int end_node = 70;
    rx.assign(centerline_x.begin() + start_node,
              centerline_x.begin() + end_node);
    ry.assign(centerline_y.begin() + start_node,
              centerline_y.begin() + end_node);
    vector<double> kappa, yaw, velocity, acceleration, ds, s, dt, T;
    vector<Vector2d> p_ref;

    FrenetCoordinateSystemParameters fcs_params;
    fcs_params.Init();
    std::unique_ptr<FrenetCoordinateSystem> fcs(
            new FrenetCoordinateSystem(centerline_x, centerline_y, fcs_params));
    double vel_max = 10.0;
    double vel_min = 6.0;
    double g = 9.8;
    double acc_max = 0.1 * g;
    double s_old = 0.0;
    double s_new = 0.0;
    double kappa_ = 0.0;
    double dkappa_ = 0.0;
    double lane_width = 1.8;
    double buffer_dis = 0.2;
    double start_s = 0.0;
    for (int i = 1; i < start_node; ++i) {
        Vec2d prev(centerline_x[i - 1], centerline_y[i - 1]);
        Vec2d curr(centerline_x[i], centerline_y[i]);
        start_s += (curr - prev).Length();
    }
    vector<vector<Vector2d>> p_bounds;
    Vec2d start_point(rx[0], ry[0]);
    Vec2d start_frenet_point;
    if (fcs->CartCoord2FrenetCoord(start_point, start_frenet_point) !=
        TRANSFORM_SUCCESS) {
        std::cerr << "Cannot project scene start at sample 0\n";
        return std::nullopt;
    }
    double ss = start_frenet_point.x();
    double cur_x = rx[0];
    double cur_y = ry[0];
    double delta_t = 0.2;
    double acc = 0.0;
    double v0 = scenario.speed;
    double safe_dist = 1.0;
    vector<double> ref_x, ref_y;
    double half_veh_width = 1.0;
    double max_safe_buffer = 0.3;
    double min_safe_buffer = 0.1;
    constexpr double kObstacleClearance = 0.15; // hard minimum from vehicle edge
    vector<double> lb_x, lb_y, rb_x, rb_y;
    vector<double> left_safe_dist, right_safe_dist;
    vector<double> left_comfort_dist, right_comfort_dist;
    std::vector<std::array<RoadsideObstacle, 2>> objects;
    // narrow-passage speed limit along s
    vector<double> speed_limit_s, speed_limit_v;
    vector<altro::RoadBoundarySample> boundary_samples;
    vector<double> bound_s;
    // One entry per reference point (dt / acceleration have one fewer).
    p_ref.reserve(rx.size());
    p_bounds.reserve(rx.size());
    ref_x.reserve(rx.size());
    ref_y.reserve(rx.size());
    left_safe_dist.reserve(rx.size());
    right_safe_dist.reserve(rx.size());
    left_comfort_dist.reserve(rx.size());
    right_comfort_dist.reserve(rx.size());
    speed_limit_s.reserve(rx.size());
    speed_limit_v.reserve(rx.size());
    boundary_samples.reserve(rx.size());
    bound_s.reserve(rx.size());
    yaw.reserve(rx.size());
    kappa.reserve(rx.size());
    velocity.reserve(rx.size());
    s.reserve(rx.size());
    T.reserve(rx.size());
    dt.reserve(rx.size());
    acceleration.reserve(rx.size());
    for (int i = 0; i < rx.size(); ++i) {
        Vec2d frenet_pt;
        if (fcs->CartCoord2FrenetCoord(Vec2d(cur_x, cur_y), frenet_pt) !=
            TRANSFORM_SUCCESS) {
            std::cerr << "Cannot project reference at sample " << i << '\n';
            return std::nullopt;
        }
        double h = fcs->GetRefCurveHeading(frenet_pt.x());
        double k = fcs->GetRefCurveCurvature(frenet_pt.x());
        double v = std::min(vel_max, std::max(std::sqrt(acc_max / k), vel_min));
        double s_front = std::max(frenet_pt.x() - buffer_dis, 0.0);
        double s_back = std::min(frenet_pt.x() + buffer_dis, fcs->s_length());
        const RoadsideObstacle left_object = i >= kNarrowLeftBegin && i <= kNarrowLeftEnd
                ? scenario.left : (i >= 35 ? scenario.tail_left : RoadsideObstacle{});
        const RoadsideObstacle right_object = i >= kNarrowRightBegin && i <= kNarrowRightEnd
                ? scenario.right : RoadsideObstacle{};
        const double left_offset = lane_width - left_object.inset;
        const double right_offset = -lane_width + right_object.inset;
        boundary_samples.push_back({s_front, left_offset, right_offset});
        bound_s.emplace_back(s_front);
        const vector<Vec2d> bound_points{{s_front, left_offset},
                                         {s_back, left_offset},
                                         {s_front, right_offset},
                                         {s_back, right_offset}};
        vector<Vector2d> p_bound;
        p_bound.reserve(bound_points.size());
        for (const auto &f_point : bound_points) {
            Vec2d c_point;
            if (fcs->FrenetCoord2CartCoord(f_point, c_point) !=
                TRANSFORM_SUCCESS) {
                std::cerr << "Cannot transform boundary at sample " << i
                          << " (s=" << f_point.x() << ", l=" << f_point.y()
                          << ")\n";
                return std::nullopt;
            }
            p_bound.emplace_back(c_point.x(), c_point.y());
        }
        p_bounds.emplace_back(p_bound);
        objects.push_back({left_object, right_object});
        // The existing speed profile is based on road width, independent of object type.
        const double free_width = bound_points[0].y() - bound_points[2].y() -
                                  2.0 * (half_veh_width + min_safe_buffer);
        if (local_weights) {
            config.bound_factors.push_back(altro::RoadWeights(free_width, k));
        }
        speed_limit_s.emplace_back(frenet_pt.x());
        speed_limit_v.emplace_back(kNarrowSpeedBase +
                                   kNarrowSpeedGain *
                                           std::max(0.0, free_width));
        yaw.emplace_back(h);
        kappa.emplace_back(k);
        velocity.emplace_back(v);
        s_new = frenet_pt.x();
        if (i == 0) {
            s.emplace_back(0.0);
            T.emplace_back(0.0);
            kappa_ = fcs->GetRefCurveCurvature(s.back());
            dkappa_ = fcs->GetRefCurveDCurvature(s.back());
            Vector2d ref;
            ref << cur_x, cur_y;
            ref_x.emplace_back(cur_x);
            ref_y.emplace_back(cur_y);
            p_ref.emplace_back(ref);
        } else {
            Vec2d prev(rx[i - 1], ry[i - 1]);
            Vec2d curr(cur_x, cur_y);
            s.emplace_back((curr - prev).Length() + s.back());
        }
        if (i > 0) {
            double jerk = random(-1.0, 1.0);
            acc += jerk * delta_t;
            v0 = v0 + acc * delta_t + 0.5 * jerk * sqr(delta_t);
            v0 = std::min(vel_max, std::max(std::min(v0, v), vel_min));
            s_new = s_old + v0 * delta_t + 0.5 * acc * sqr(delta_t) +
                    (1.0 / 6.0) * jerk * cube(delta_t);
            if (s_new > fcs->s_length()) {
                break;
            }
            Point2D cur_point = fcs->GetRefCurvePoint(s_new);
            cur_x = cur_point.x;
            cur_y = cur_point.y;
            Vector2d ref;
            ref << cur_x, cur_y;
            p_ref.emplace_back(ref);
            ref_x.emplace_back(cur_x);
            ref_y.emplace_back(cur_y);

            dt.emplace_back(delta_t);
            acceleration.emplace_back(acc);

            T.emplace_back(T.back() + delta_t);
        }
        s_old = s_new;
    }

    lb_x.reserve(p_bounds.size());
    lb_y.reserve(p_bounds.size());
    rb_x.reserve(p_bounds.size());
    rb_y.reserve(p_bounds.size());
    for (const auto &bound : p_bounds) {
        lb_x.emplace_back(bound.front()(0));
        lb_y.emplace_back(bound.front()(1));
        rb_x.emplace_back(bound[2](0));
        rb_y.emplace_back(bound[2](1));
    }

    // Construct both sides at the same station. Measure all margins from the
    // physical road edges first, then convert to the local inset boundary lines.
    // Taper over two metres both before entry and after the obstacle ends.
    constexpr double kPreview = 2.0; // m along the reference curve
    constexpr double kComfortTaper = 1.0; // metres of preference released over kPreview
    constexpr double kSweepReserve = 0.05; // extra room for chords between nodes
    const double half_room = lane_width - half_veh_width;
    std::array<double, 2> road_preference{scenario.left_marking_inset, scenario.right_marking_inset};
    for (double &margin : road_preference) {
        if (!std::isfinite(margin) || margin < 0.0 || margin >= lane_width) {
            std::cerr << "Invalid white marking inset in " << scenario.name
                      << '\n';
            return std::nullopt;
        }
        if (margin == 0.0) {
            margin = max_safe_buffer;
        }
    }
    for (size_t i = 0; i < objects.size(); ++i) {
        std::array<double, 2> safe{min_safe_buffer, min_safe_buffer};
        // White markings and obstacle types affect the preferred clearance.
        // Only the physical geometry and safety margins restrict the corridor.
        auto preferred = road_preference;
        const auto first = std::lower_bound(bound_s.begin(), bound_s.end(), bound_s[i] - kPreview);
        for (size_t j = first - bound_s.begin();
             j < objects.size() && bound_s[j] <= bound_s[i] + kPreview; ++j) {
            const double t = std::abs(bound_s[i] - bound_s[j]) / kPreview;
            for (size_t side = 0; side < 2; ++side) {
                const auto &object = objects[j][side];
                if (object.inset <= 0.0) {
                    continue;
                }
                const double reach = object.inset * (1.0 - t);
                safe[side] = std::max(safe[side], reach + kObstacleClearance);
                const auto comfort = ObstacleComfort(object.type);
                if (!comfort) {
                    std::cerr << "Invalid obstacle type at sample " << j
                              << (side == 0 ? " (left)" : " (right)") << '\n';
                    return std::nullopt;
                }
                preferred[side] = std::max(preferred[side],
                        object.inset + *comfort - kComfortTaper * t);
            }
        }
        // Both sides draw from the same free width at this station. Check the
        // hard margins first, then share any spare width between affected sides.
        const double room = 2.0 * half_room - safe[0] - safe[1];
        if (room < -1e-9) {
            std::cerr << "No lateral clearance at station " << i << '\n';
            return std::nullopt;
        }
        const int sides = (safe[0] > min_safe_buffer) + (safe[1] > min_safe_buffer);
        for (size_t side = 0; side < 2; ++side) {
            if (safe[side] > min_safe_buffer) {
                safe[side] += std::min(kSweepReserve, std::max(0.0, room) / sides);
            }
            preferred[side] = std::max(preferred[side], safe[side]);
        }
        const double lower = safe[1] - half_room;
        const double upper = std::max(lower, half_room - safe[0]);
        const auto left = objects[i][0].inset;
        const auto right = objects[i][1].inset;
        // The solver measures from the inset lines. Subtract each local inset
        // once so the obstacle width is not counted again as clearance.
        left_safe_dist.push_back(half_veh_width + safe[0] - left);
        right_safe_dist.push_back(half_veh_width + safe[1] - right);
        left_comfort_dist.push_back(half_veh_width + preferred[0] - left);
        right_comfort_dist.push_back(half_veh_width + preferred[1] - right);
        const double goal = std::max(0.0, preferred[1] + half_veh_width - lane_width)
                          - std::max(0.0, preferred[0] + half_veh_width - lane_width);
        config.bound_target_l.push_back(std::clamp(goal, lower, upper));
    }
    // Speed limit along s: never below what the vehicle can reach from its initial speed with a
    // comfortable deceleration, v^2 = v0^2 - 2 * a * (s - s0), so the constraint stays feasible.
    for (int i = 0; i < static_cast<int>(speed_limit_s.size()); ++i) {
        const double v_reach_sq =
                sqr(scenario.speed) -
                2.0 * kNarrowBrakeDecel *
                        std::max(0.0, speed_limit_s[i] - speed_limit_s.front());
        speed_limit_v[i] = std::max(speed_limit_v[i],
                                    std::sqrt(std::max(0.0, v_reach_sq)));
    }
    // Target speed per time step that respects the limit ahead: a backward pass gives the highest
    // speed at each s from which the vehicle can still brake down to every limit ahead, then a
    // forward rollout from the initial speed with bounded acceleration turns it into a time
    // profile. Without this the target speed (10 m/s everywhere) pulls the vehicle up to speed
    // right before the narrow passage and it has to brake hard.
    vector<double> target_speed(velocity.size());
    {
        vector<double> envelope = speed_limit_v;
        for (int i = static_cast<int>(envelope.size()) - 2; i >= 0; --i) {
            const double ds_i =
                    std::max(0.0, speed_limit_s[i + 1] - speed_limit_s[i]);
            envelope[i] = std::min(envelope[i],
                                   std::sqrt(sqr(envelope[i + 1]) +
                                             2.0 * kNarrowBrakeDecel * ds_i));
        }
        double v_cur = scenario.speed;
        double s_cur = speed_limit_s.front();
        for (int t = 0; t < static_cast<int>(target_speed.size()); ++t) {
            target_speed[t] = v_cur;
            if (t >= static_cast<int>(dt.size())) {
                continue;
            }
            const double v_envelope = InterpolatePiecewiseLinear(
                    speed_limit_s, envelope, s_cur + v_cur * dt[t]);
            const double v_next = std::max(
                    v_cur - kNarrowBrakeDecel * dt[t],
                    std::min({velocity[std::min(
                                      t + 1,
                                      static_cast<int>(velocity.size()) - 1)],
                              v_envelope,
                              v_cur + kSpeedProfileAccel * dt[t]}));
            s_cur += 0.5 * (v_cur + v_next) * dt[t];
            v_cur = v_next;
        }
        config.goal_s = std::min(s_cur, fcs->s_length());
        config.s = speed_limit_s;
        config.s.back() = s_old;
        config.terminal_l = config.bound_target_l.back();
    }


    config.velocity = std::move(target_speed);
    config.acceleration = std::move(acceleration);
    config.yaw = std::move(yaw);
    config.final_yaw_rate = 0.0;
    config.final_yaw = config.yaw.back();
    config.ref_x = std::move(centerline_x);
    config.ref_y = std::move(centerline_y);
    for (auto &types : config.boundary_types) {
        types.assign(velocity.size(), BoundType::Others);
    }
    config.p_ref = std::move(p_ref);
    config.steps = std::move(dt);
    config.start_s = start_s;
    config.p_bound = std::move(p_bounds);
    config.safe_dist = safe_dist;
    config.buffer_dis = buffer_dis;
    config.lane_width = lane_width;
    config.bound_s = std::move(bound_s);
    config.bound_segments = config.p_bound;
    config.bound_left_safe_dist = left_safe_dist;
    config.bound_right_safe_dist = right_safe_dist;
    config.bound_left_comfort_dist = left_comfort_dist;
    config.bound_right_comfort_dist = right_comfort_dist;
    config.left_comfort_dist = std::move(left_comfort_dist);
    config.right_comfort_dist = std::move(right_comfort_dist);
    config.left_safe_dist = std::move(left_safe_dist);
    config.right_safe_dist = std::move(right_safe_dist);
    config.half_veh_length = half_veh_width;
    config.max_safe_buffer = max_safe_buffer;
    config.min_safe_buffer = min_safe_buffer;

    auto geometry = altro::BuildPathSceneGeometry(
            *fcs, lane_width, half_veh_width, boundary_samples);
    if (!geometry) {
        return std::nullopt;
    }
    scene.geometry = std::move(*geometry);
    scene.geometry.min_obstacle_clearance = kObstacleClearance;
    scene.fcs = std::move(fcs);
    scene.start = {Vec2d(rx.front(), ry.front()), kappa_, scenario.speed};
    scene.ref_vel_min = vel_min;
    scene.ref_vel_max = vel_max;
    scene.ref_lat_acc = acc_max;
    scene.lb_x = std::move(lb_x);
    scene.lb_y = std::move(lb_y);
    scene.rb_x = std::move(rb_x);
    scene.rb_y = std::move(rb_y);
    scene.ref_x = std::move(ref_x);
    scene.ref_y = std::move(ref_y);
    scene.ref_velocity = std::move(velocity);
    scene.time = std::move(T);
    scene.speed_limit_s = std::move(speed_limit_s);
    scene.speed_limit_v = std::move(speed_limit_v);
    if (weights == "adaptive") {
        config.initial_cost_limit = kMpInitialCostLimit;
    }
    return scene;
}

} // namespace altro
