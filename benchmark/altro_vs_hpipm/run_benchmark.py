#!/usr/bin/env python3
"""Run the same process-isolated comparison for every configured motion scene."""
import argparse
import csv
import math
import re
import shutil
import statistics
import subprocess
import tempfile
from pathlib import Path

BACKENDS = ("al", "altro", "official", "native")
SCENES = Path(__file__).resolve().parents[2] / "examples/scenarios/mp_scenarios.h"


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def trajectory(path):
    rows = read_csv(path)
    # Terminal state has no control. Do not extrapolate its jerk.
    for i, row in enumerate(rows):
        for key, value in row.items():
            row[key] = float(value) if value else math.nan
        row["lat_acc"] = row["v"]**2 * row["kappa"]
        if i + 1 < len(rows):
            row["lat_jerk"] = (2 * row["v"] * row["a"] * row["kappa"]
                               + row["v"]**2 * row["dkappa"])
    return rows


def physical_metrics(path):
    states = trajectory(path)
    if len(states) < 2:
        raise ValueError(f"missing trajectory in {path}")
    metrics = {"distance_m": sum(math.hypot(q["x"] - p["x"], q["y"] - p["y"])
                                 for p, q in zip(states, states[1:])),
               "end_v": states[-1]["v"]}
    for key in ("a", "kappa", "lat_acc", "jerk", "dkappa", "lat_jerk"):
        samples = states[:-1] if key in ("jerk", "dkappa", "lat_jerk") else states
        values = [abs(s[key]) for s in samples]
        metrics["max_abs_" + key] = max(values) if all(map(math.isfinite, values)) else math.nan
    if "target_v" in states[0]:
        metrics["speed_rmse"] = math.sqrt(statistics.mean(
            (s["v"] - s["target_v"])**2 for s in states))
    return metrics


def run_case(exe, out, weights, scenario, backend):
    out.mkdir(parents=True, exist_ok=True)
    subprocess.run([exe, backend, scenario, weights, out], check=True, stdout=subprocess.DEVNULL)
    metrics, = read_csv(out / "metrics.csv")
    return {"weights": weights, "scenario": scenario, "backend": backend,
            **metrics, **physical_metrics(out / "trajectory.csv")}


def summarize(samples):
    # The first trajectory and its metrics stay together. Only timings are pooled.
    metrics = samples[0].copy()
    times = sorted(float(s["ms"]) for s in samples)
    pos = .95 * (len(times) - 1)
    lo, hi = math.floor(pos), math.ceil(pos)
    p95 = times[lo] + (pos - lo) * (times[hi] - times[lo])
    for key in ("build_ms", "qp_ms", "line_ms"):
        metrics[key + "_p50"] = statistics.median(float(s[key]) for s in samples)
        del metrics[key]
    del metrics["ms"]
    return {**metrics, "runs": len(samples),
            "solver_ok": sum(s["status"] == "ok" for s in samples),
            "geometry_ok": sum(s["geometry"] == "1" for s in samples),
            "ms_p50": statistics.median(times), "ms_p95": p95, "ms_max": max(times)}


def main():
    scenarios = re.findall(r'^\s*\{\s*"([^"]+)"', SCENES.read_text(), re.MULTILINE)
    if not scenarios:
        raise ValueError(f"No scenarios found in {SCENES}")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--weights", choices=["fixed", "adaptive"], nargs="+", default=["fixed", "adaptive"])
    parser.add_argument("--scenarios", choices=scenarios, nargs="+", default=scenarios)
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be at least one")

    args.outdir.mkdir(parents=True, exist_ok=True)
    config = args.exe.resolve().with_name("mp.conf")
    snapshot = args.outdir / "mp.conf"
    if config != snapshot.resolve():
        shutil.copyfile(config, snapshot)
    runs, summary = [], []
    for weights in args.weights:
        for scenario in args.scenarios:
            print(f"{weights} / {scenario}", flush=True)
            per_backend = {name: [] for name in BACKENDS}
            for i in range(args.repeats):
                # Rotate start order so the same backend does not always run first.
                start = i % len(BACKENDS)
                for backend in BACKENDS[start:] + BACKENDS[:start]:
                    with tempfile.TemporaryDirectory() as temp:
                        out = args.outdir / weights / scenario / backend if i == 0 else Path(temp)
                        row = run_case(args.exe.resolve(), out, weights, scenario, backend)
                    per_backend[backend].append(row)
                    runs.append({"run": i + 1, **row})
            summary.extend(summarize(samples) for samples in per_backend.values())
    write_csv(args.outdir / "runs.csv", runs)
    write_csv(args.outdir / "summary.csv", summary)


if __name__ == "__main__":
    main()
