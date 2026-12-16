//
// Created by LTsommer on 2024/6/28.
//
#include "motion_planning/model/mix_model.h"
#include "motion_planning/adaptive_weight.h"
#include "examples/scenarios/mp_scene.hpp"
#include "optimizer/common/ilqr_system_declaration.hpp"
#include "common/math_utils.h"
#include "optimizer/common/cost_function/cost_function.hpp"
#include "motion_planning/cost_functions/cost_terms.hpp"
#include "optimizer/common/cost_function/cost_terms.h"
#include "common/csv_writer.hpp"
#include "common/math/vec2d.h"
#include "common/frenet_coordinate/frenet_coordinate_system.h"
#include "motion_planning/basic_constraint/basic_constraint.hpp"
#include "motion_planning/constraints/constraints.hpp"
#include "optimizer/altro/build_altro_solver.hpp"
#include "examples/path_validation.hpp"
#include "examples/solver_cli.hpp"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <limits>
#include <typeindex>
#include <unordered_map>
#include <string>
#include <memory>
#include <cmath>

namespace {

using altro::BuildALTROSolver;
using altro::ParseSolverCli;
using altro::Scene;

using Model = MixModel;
using State = Model::State;
using Controls = Model::Controls;

void ExportPathValidation(
        const std::string &output_dir,
        const altro::PathSceneGeometry &geometry,
        const vector<Vec2d> &path,
        const std::optional<altro::PathValidationFailure> &failure,
        const vector<altro::PathClearance> &clearances) {
    const std::string filename = output_dir + "/mp_path_validation.json";
    std::ofstream out(filename);
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto write_number = [&out](double value) {
        if (std::isfinite(value)) {
            out << value;
        } else {
            out << "null";
        }
    };
    const auto write_point = [&](const Vec2d &point) {
        out << '[';
        write_number(point.x());
        out << ',';
        write_number(point.y());
        out << ']';
    };
    const auto write_points = [&](const vector<Vec2d> &points) {
        out << '[';
        for (std::size_t i = 0; i < points.size(); ++i) {
            if (i != 0) {
                out << ',';
            }
            write_point(points[i]);
        }
        out << ']';
    };

    out << "{\n  \"vehicle_radius\": ";
    write_number(geometry.vehicle_radius);
    out << ",\n  \"path\": ";
    write_points(path);
    out << ",\n  \"left_boundary\": ";
    write_points(geometry.left_boundary);
    out << ",\n  \"right_boundary\": ";
    write_points(geometry.right_boundary);
    out << ",\n  \"obstacles\": [";
    for (std::size_t i = 0; i < geometry.obstacles.size(); ++i) {
        if (i != 0) {
            out << ',';
        }
        write_points(geometry.obstacles[i]);
    }
    out << "],\n  \"failure\": ";
    if (failure) {
        out << "{\"reason\":" << std::quoted(failure->reason)
            << ",\"segment\":";
        if (failure->segment) {
            out << *failure->segment;
        } else {
            out << "null";
        }
        out << '}';
    } else {
        out << "null";
    }
    out << ",\n  \"clearances\": [";
    bool first = true;
    for (const auto &closest : clearances) {
        if (!closest.segment) {
            continue;
        }
        out << (first ? "\n    {" : ",\n    {");
        first = false;
        out << "\"object\":" << std::quoted(closest.object)
            << ",\"segment\":" << *closest.segment
            << ",\"center_distance\":" << closest.center_distance
            << ",\"path_point\":";
        write_point(closest.path_point);
        out << ",\"object_point\":";
        write_point(closest.object_point);
        out << '}';
    }
    out << "\n  ]\n}\n";
    out.close();
    if (!out) {
        std::cerr << "cannot write " << filename << '\n';
    }
}

// Write the data consumed by scripts/plot_results.py.
void ExportResults(const std::string &output_dir,
                   const Scene &scene,
                   const Model::States &x_res_seq,
                   const Controls &u_res_seq,
                   bool projection_incomplete) {
    vector<double> ilqr_x, ilqr_y, ilqr_h, ilqr_k, ilqr_dk, ilqr_v, ilqr_a,
            ilqr_j;
    ilqr_x.reserve(x_res_seq.size());
    ilqr_y.reserve(x_res_seq.size());
    ilqr_h.reserve(x_res_seq.size());
    ilqr_k.reserve(x_res_seq.size());
    ilqr_dk.reserve(x_res_seq.size());
    ilqr_v.reserve(x_res_seq.size());
    ilqr_a.reserve(x_res_seq.size());
    ilqr_j.reserve(x_res_seq.size());
    for (int i = 0; i < x_res_seq.size(); ++i) {
        ilqr_x.emplace_back(x_res_seq[i][mXPos]);
        ilqr_y.emplace_back(x_res_seq[i][mYPos]);
        ilqr_h.emplace_back(x_res_seq[i][mTheta]);
        ilqr_k.emplace_back(x_res_seq[i][mKappa]);
        ilqr_v.emplace_back(x_res_seq[i][mVel]);
        ilqr_a.emplace_back(x_res_seq[i][mAcc]);
        if (i < u_res_seq.size()) {
            ilqr_j.emplace_back(u_res_seq[i][mJerk]);
            ilqr_dk.emplace_back(u_res_seq[i][mDotKappa]);
        } else {
            ilqr_j.emplace_back(ilqr_j.back());
            ilqr_dk.emplace_back(ilqr_dk.back());
        }
    }

    vector<double> smooth_v;
    smooth_v.reserve(ilqr_k.size());
    std::for_each(
            ilqr_k.begin(), ilqr_k.end(), [&scene, &smooth_v](const double k) {
                double v =
                        std::min(scene.ref_vel_max,
                                 std::max(std::sqrt(scene.ref_lat_acc / abs(k)),
                                          scene.ref_vel_min));
                smooth_v.emplace_back(v);
            });

    if (projection_incomplete) {
        std::cerr << "ALTRO projection did not reach tolerance. Exporting the "
                     "approximate result.\n";
    }
    WriteCsv(output_dir + "/mp_trajectory.csv",
             {{"t", scene.time},
              {"ref_yaw", scene.config.yaw},
              {"ref_v", scene.ref_velocity},
              {"x", ilqr_x},
              {"y", ilqr_y},
              {"theta", ilqr_h},
              {"kappa", ilqr_k},
              {"v", ilqr_v},
              {"a", ilqr_a},
              {"jerk", ilqr_j},
              {"dkappa", ilqr_dk}});
    WriteCsv(output_dir + "/mp_road.csv",
             {{"ref_x", scene.ref_x},
              {"ref_y", scene.ref_y},
              {"left_x", scene.lb_x},
              {"left_y", scene.lb_y},
              {"right_x", scene.rb_x},
              {"right_y", scene.rb_y}});
}

} // namespace

int main(int argc, char **argv) {
    auto options = ParseSolverCli(argc, argv, ALTRO_DEFAULT_CONFIG,
                                  altro::ProblemKind::MotionPlanning);
    if (!options) {
        return 1;
    }
    options->solver.update_config = true;
    // 1. Build scene data and constraint boundaries.
    if (options->scenario == "list") {
        for (const auto &item : altro::kMpScenarios) {
            std::cout << item.name << '\n';
        }
        return 0;
    }
    const auto scenario = std::find_if(
            std::begin(altro::kMpScenarios), std::end(altro::kMpScenarios),
            [&](const auto &s) { return s.name == options->scenario; });
    if (scenario == std::end(altro::kMpScenarios)) {
        std::cerr << "Unknown mp scenario: " << options->scenario << '\n';
        return 1;
    }
    const auto built_scene = altro::BuildScene(*scenario, options->weights);
    if (!built_scene) {
        return 1;
    }
    const auto &scene = *built_scene;

    // 2. Build the solver and initial trajectory.
    State x0;
    Controls u0;
    auto solver = BuildALTROSolver(options->solver,
                                   scene.config,
                                   scene.start,
                                   *scene.fcs,
                                   scene.speed_limit_s,
                                   scene.speed_limit_v,
                                   x0,
                                   u0);
    if (!solver) {
        return 1;
    }

    // 3. Solve with the configured solver and initial trajectory.
    Model::States x_res_seq;
    Controls u_res_seq;
    if (options->active_set == "predictive") {
        solver->UsePredictiveActiveSet();
    } else {
        solver->SetActiveTolerance(options->active_set == "0.05" ? 0.05 : 0.001);
    }
    if (options->solver.print_summary) {
        std::ofstream out(options->output_dir + "/mp_initial.csv");
        out << std::setprecision(std::numeric_limits<double>::max_digits10);
        out << "x,y,theta,kappa,v,a,jerk,dkappa\n";
        for (size_t t = 0; t < u0.size(); ++t) {
            for (int i = 0; i < x0.size(); ++i) {
                if (t == 0) {
                    out << x0(i);
                }
                out << ',';
            }
            out << u0[t](mJerk) << ',' << u0[t](mDotKappa) << '\n';
        }
    }
    solver->SetCostReport(options->solver.print_summary);
    const auto projection_status = solver->Solve(x0, u0, x_res_seq, u_res_seq);

    // Rechecked geometry uses the final positions. Term weights below are
    // from the last solve, before the independent reference check.
    if (options->solver.print_summary) {
        const auto &matched = solver->costs().config();
        const LateralOffsetConstraint<double, 6, 2> left(matched, true);
        const LateralOffsetConstraint<double, 6, 2> right(matched, false);
        std::vector<double> heading_error, left_slack, right_slack;
        double speed_error = 0.0;
        double max_heading_error = 0.0;
        for (size_t t = 0; t < x_res_seq.size(); ++t) {
            speed_error += sqr(x_res_seq[t][mVel] - scene.config.velocity[t]);
            const double angle = AngleDifference(x_res_seq[t][mTheta], matched.yaw[t]);
            max_heading_error = std::max(max_heading_error, std::abs(angle));
            heading_error.push_back(angle);
            double l = 0.0, r = 0.0;
            if (!left.Evaluate(t, x_res_seq[t], Model::Control::Zero(), l) ||
                !right.Evaluate(t, x_res_seq[t], Model::Control::Zero(), r)) {
                std::cerr << "Missing boundary at state " << t << "\n";
                return 1;
            }
            left_slack.push_back(-l);
            right_slack.push_back(-r);
        }
        if (solver->reference_matched()) {
            std::vector<double> lateral;
            for (size_t t = 0; t < x_res_seq.size(); ++t) {
                const Vector2d normal(-std::sin(matched.yaw[t]), std::cos(matched.yaw[t]));
                lateral.push_back(normal.dot(x_res_seq[t].head<2>() - matched.p_ref[t]));
            }
            WriteCsv(options->output_dir + "/mp_diagnostics.csv",
                     {{"t", scene.time}, {"s", matched.s}, {"l", lateral},
                      {"target_v", matched.velocity}});
            std::cout << "Target station (m) : " << matched.goal_s << "\n"
                      << "Corridor target (m) : " << matched.terminal_l << "\n";
            WriteCsv(options->output_dir + "/mp_recheck.csv",
                     {{"t", scene.time}, {"heading_error_rad", heading_error},
                      {"left_slack_m", left_slack}, {"right_slack_m", right_slack}});
        } else {
            max_heading_error = std::numeric_limits<double>::quiet_NaN();
        }
        std::cout << "Peak heading error (rad) : " << max_heading_error << "\n";
        std::cout << "Target speed RMSE : "
                  << std::sqrt(speed_error / x_res_seq.size()) << "\n";
        std::vector<CsvColumn> columns{{"t", scene.time}};
        for (const auto &term : solver->costs().cost_terms()) {
            // Includes initial rollout, polishing and final cost reporting,
            // but not the evaluations used to export the weights below.
            if (const auto *heading = dynamic_cast<const HeadingCostFunc *>(term.get())) {
                std::cout << "Heading searches : " << heading->searches() << "\n"
                          << "Heading segment checks : " << heading->segment_checks() << "\n"
                          << "Heading cache hits : " << heading->cache_hits() << "\n";
            }
            std::vector<double> weights;
            for (size_t t = 0; t < x_res_seq.size(); ++t) {
                double value = 0.0;
                const auto u = t < u_res_seq.size() ? u_res_seq[t]
                                                     : Model::Control::Zero();
                if (term->Evaluate(t, x_res_seq[t], u, value)) {
                    weights.push_back(term->Weight(t));
                }
            }
            columns.emplace_back(term->GetName(), std::move(weights));
        }
        WriteCsv(options->output_dir + "/mp_weights.csv", columns);
    }

    // 4. Validate the solved path against the scene geometry.
    vector<Vec2d> path;
    path.reserve(x_res_seq.size());
    for (const auto &state : x_res_seq) {
        path.emplace_back(state[mXPos], state[mYPos]);
    }
    vector<altro::PathClearance> clearances;
    const auto failure = altro::ValidatePath(scene.geometry, path, &clearances);
    const bool path_valid =
            altro::ReportPathValidation(failure, options->solver.print_summary);

    // 5. Export the results for plotting.
    const bool projection_incomplete =
            projection_status != altro::ProjectionStatus::Converged;
    ExportResults(options->output_dir,
                  scene,
                  x_res_seq,
                  u_res_seq,
                  projection_incomplete);
    ExportPathValidation(
            options->output_dir, scene.geometry, path, failure, clearances);
    return path_valid && !projection_incomplete ? 0 : 1;
}
