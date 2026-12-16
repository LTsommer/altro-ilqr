#!/usr/bin/env python3
"""Measure the two physical clearances at each trajectory's closest approach."""
import argparse
import json
import math
from pathlib import Path

from run_benchmark import read_csv, write_csv


def project(point, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    n = dx * dx + dy * dy
    t = ((point[0] - a[0]) * dx + (point[1] - a[1]) * dy) / n if n else 0
    t = min(1, max(0, t))
    return a[0] + t * dx, a[1] + t * dy


def segment_distance(a, b, c, d):
    """Distance and witness on path segment AB to obstacle edge CD."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    ux, uy = d[0] - c[0], d[1] - c[1]
    det = dx * uy - dy * ux
    if det:
        x, y = c[0] - a[0], c[1] - a[1]
        t, u = (x * uy - y * ux) / det, (x * dy - y * dx) / det
        if 0 <= t <= 1 and 0 <= u <= 1:
            return 0, (a[0] + t * dx, a[1] + t * dy)
    # A minimum between disjoint segments is attained by an endpoint projection.
    pairs = [(a, project(a, c, d)), (b, project(b, c, d)),
             (project(c, a, b), c), (project(d, a, b), d)]
    return min((math.dist(p, q), p) for p, q in pairs)


def closest(path, polygon):
    edges = list(zip(polygon, polygon[1:] + polygon[:1]))
    x, y = path[0]
    if sum((a[1] > y) != (b[1] > y) and
           x < a[0] + (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1])
           for a, b in edges) % 2:
        return 0, path[0]
    return min(segment_distance(a, b, c, d)
               for a, b in zip(path, path[1:]) for c, d in edges)


def clearance(path, polygon, road, radius):
    distance, center = closest(path, polygon)
    across = min(math.dist(center, project(center, p, q)) for p, q in zip(road, road[1:]))
    return distance - radius, across - radius, center


def compare(before, after, scenes):
    rows = []
    for sample in read_csv(after / "summary.csv"):
        weights, scenario, backend = (sample[k] for k in ("weights", "scenario", "backend"))
        scene = json.loads((scenes / scenario / "mp_path_validation.json").read_text())
        relative = Path(weights) / scenario / backend
        paths = [[(float(r["x"]), float(r["y"])) for r in read_csv(root / relative / "trajectory.csv")]
                 for root in (before, after)]
        for path in paths:
            if len(path) < 2 or not all(math.isfinite(v) for p in path for v in p):
                raise ValueError(f"Invalid trajectory: {relative}")
        for i, polygon in enumerate(scene["obstacles"], 1):
            # BuildPathSceneGeometry closes each roadside polygon with vertices
            # copied from the physical boundary. The opposite side is unambiguous.
            sides = [s for s in ("left", "right") if polygon[-1] in scene[s + "_boundary"]]
            side, = sides
            road = scene["right_boundary" if side == "left" else "left_boundary"]
            old, new = [clearance(p, polygon, road, scene["vehicle_radius"]) for p in paths]
            rows.append(dict(weights=weights, scenario=scenario, backend=backend,
                             status=sample["status"], geometry=sample["geometry"],
                             obstacle=i, side=side, before_m=old[0], after_m=new[0],
                             delta_m=new[0] - old[0], opposite_before_m=old[1],
                             opposite_after_m=new[1], opposite_delta_m=new[1] - old[1],
                             before_x=old[2][0], before_y=old[2][1],
                             after_x=new[2][0], after_y=new[2][1]))
    return rows


def plot(rows, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    indices = sorted({r["obstacle"] for r in rows})
    fig, axes = plt.subplots(len(indices), 2, figsize=(10, 3.2 * len(indices)),
                             sharey=True, squeeze=False, layout="constrained")
    for i, pair in zip(indices, axes):
        subset = [r for r in rows if r["obstacle"] == i]
        labels = {"official": "HPIPM", "native": "Native IPM", "al": "AL-iLQR", "altro": "ALTRO"}
        for ax, prefix, title in zip(pair, ("", "opposite_"), ("Obstacle", "Opposite road edge")):
            ax.set_title(f"{i} ({subset[0]['side']})  ·  {title}")
            ax.set_xticks(range(len(subset)), [labels[r["backend"]] for r in subset])
            ax.set_axisbelow(True)
            ax.grid(axis="y", alpha=.25)
            for label, offset, color in (("before", -.19, "#8694A2"), ("after", .19, "#00796B")):
                bars = ax.bar([j + offset for j in range(len(subset))],
                              [r[prefix + label + "_m"] for r in subset],
                              .36, color=color, label=label)
                ax.bar_label(bars, fmt="%.3f", fontsize=8, padding=2)
            ax.margins(y=.15)
        pair[0].set_ylabel("Vehicle clearance (m)")
    axes[0, 0].legend(ncol=2)
    fig.suptitle("Default scene  /  adaptive weights  /  same center point per approach")
    fig.savefig(output / "clearance_default_adaptive.png", dpi=150)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--scenes", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or args.after
    output.mkdir(parents=True, exist_ok=True)
    rows = compare(args.before, args.after, args.scenes)
    if not rows:
        parser.error("No obstacles in selected scenarios")
    write_csv(output / "clearance_delta.csv", rows)
    default = [r for r in rows if r["weights"] == "adaptive" and r["scenario"] == "default"]
    if default:
        plot(default, output)


if __name__ == "__main__":
    main()
