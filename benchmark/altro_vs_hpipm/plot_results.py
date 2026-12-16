#!/usr/bin/env python3
"""Plot a case from run_benchmark.py using Matplotlib."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from run_benchmark import BACKENDS, read_csv, trajectory

LABELS = ("AL-iLQR", "ALTRO", "SQP / HPIPM", "SQP / native IPM")
COLORS = ("#8570AE", "#D77014", "#1C6298", "#008472")
STYLES = ("-", "--", "-", ":")
DT = .2  # Fixed time step in mp_scene.hpp


def draw_road(ax, directory):
    report = directory / "mp_path_validation.json"
    if report.exists():
        geometry = json.loads(report.read_text())
        for side in ("left_boundary", "right_boundary"):
            ax.plot(*zip(*geometry[side]), color="#565E67", lw=1)
        for obstacle in geometry["obstacles"]:
            ax.fill(*zip(*obstacle), color="#BAC2CD")
        return geometry["vehicle_radius"]
    road = read_csv(directory / "mp_road.csv")
    for prefix in ("left_", "right_"):
        ax.plot(*zip(*[(float(r[prefix + "x"]), float(r[prefix + "y"]))
                      for r in road if r[prefix + "x"]]), color="#565E67", lw=1)
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--scene-dir", type=Path, help="matching mp output with road geometry")
    parser.add_argument("--weights", default="fixed")
    parser.add_argument("--scenario", default="default")
    args = parser.parse_args()
    case = args.outdir / args.weights / args.scenario
    results = {r["backend"]: r for r in read_csv(args.outdir / "summary.csv")
               if r["scenario"] == args.scenario and r["weights"] == args.weights}
    limits = {}
    for line in (args.outdir / "mp.conf").read_text().splitlines():
        if line.startswith("limit."):
            key, value = line.split("=")
            limits[key] = float(value)
    states = {name: trajectory(case / name / "trajectory.csv") for name in BACKENDS}
    title = f"{args.scenario}  /  {args.weights} weights"
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.axisbelow": True, "axes.grid": True, "grid.alpha": .18})

    def finish(fig, name):
        fig.suptitle(title, fontweight="bold")
        fig.savefig(case / (name + ".png"), dpi=150, bbox_inches="tight")
        plt.close(fig)

    fig, axes = plt.subplots(1, 4, figsize=(13, 7), sharex=True, sharey=True, layout="constrained")
    for ax, name, label, color in zip(axes, BACKENDS, LABELS, COLORS):
        radius = draw_road(ax, args.scene_dir) if args.scene_dir else 0
        x, y = zip(*[(s["x"], s["y"]) for s in states[name]])
        if radius:
            for px, py in zip(x, y):
                ax.add_patch(plt.Circle((px, py), radius, color=color, alpha=.12, lw=0))
        ax.plot(x, y, color=color, lw=1.8)
        ax.set(aspect="equal", title=f'{label}\n{results[name]["status"]}', xlabel="x (m)")
    # The map extends well beyond the optimization horizon. Keep one scale
    # and the same crop across solvers, showing every optimized sample.
    for key, set_limit in (("x", axes[0].set_xlim), ("y", axes[0].set_ylim)):
        points = [p[key] for traj in states.values() for p in traj]
        set_limit(min(points) - 3, max(points) + 3)
    axes[0].set_ylabel("y (m)")
    finish(fig, "paths")

    fig, axes = plt.subplots(4, 2, figsize=(11, 11), layout="constrained")
    for ax, (key, label, bound_key) in zip(axes.flat, [
        ("v", "Speed (m/s)", None), ("kappa", "Curvature (1/m)", None),
        ("a", "Acceleration (m/s²)", "acc"), ("lat_acc", "Lateral acceleration (m/s²)", "lat_acc"),
        ("jerk", "Jerk (m/s³)", "jerk"), ("lat_jerk", "Lateral jerk (m/s³)", "lat_jerk"),
        ("dkappa", "Curvature rate (1/m/s)", None), ("theta", "Heading (rad)", None)]):
        for n, color, style, legend in zip(BACKENDS, COLORS, STYLES, LABELS):
            values = [s[key] for s in states[n] if key in s]
            ax.plot([i * DT for i in range(len(values))], values, style, color=color, label=legend)
        if bound_key:
            for end in ("min", "max"):
                ax.axhline(limits[f"limit.{bound_key}_{end}"], color="#AA4040", ls="--", lw=.8)
        ax.set_title(label)
    speed = [s["target_v"] for s in states["altro"]]
    axes[0, 0].plot([i * DT for i in range(len(speed))], speed, color="#363E47",
                    ls="--", lw=.9, label="Target")
    axes[0, 0].legend(ncol=2, fontsize=8)
    for ax in axes[-1]:
        ax.set_xlabel("Time (s)")
    finish(fig, "motion")

    fig, axes = plt.subplots(2, 2, figsize=(12, 7), layout="constrained")
    for ax, key, label in zip(axes.flat[:2], ("ms_p50", "clearance"),
                              ("Median solve time (ms)", "Minimum clearance (m)")):
        labels = [f'{label}\n{results[n]["status"]}' for label, n in zip(LABELS, BACKENDS)]
        ax.bar(labels, [float(results[n][key]) for n in BACKENDS], color=COLORS)
        ax.set_title(label)
        ax.axhline(0, lw=.7, color="black")
    for ax, key, label in zip(axes.flat[2:], ("cost", "violation"),
                              ("Original cost", "Max raw violation")):
        for n, color, legend in zip(BACKENDS[2:], COLORS[2:], LABELS[2:]):
            rows = read_csv(case / n / "trace.csv")
            ax.plot([float(r["ms"]) for r in rows], [float(r[key]) for r in rows],
                    ".-", color=color, label=legend)
        ax.set(title=label, xlabel="Elapsed time (ms)")
        ax.legend()
    axes[1, 1].set_yscale("symlog", linthresh=1e-7)
    finish(fig, "comparison")


if __name__ == "__main__":
    main()
