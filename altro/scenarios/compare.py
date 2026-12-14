"""Compare mp modes on identical scenario inputs. Requires Python 3.9+."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
from statistics import median
import subprocess


def field(log, name):
    match = re.search(r"^" + re.escape(name) + r" : (.+)$", log, re.M)
    if not match:
        raise ValueError(f"No {name!r} in solver output")
    return match.group(1)


def measure(mp, folder, case, mode, repeat, backend, policy, config):
    folder.mkdir(parents=True, exist_ok=False)
    times = []
    for i in range(repeat):
        process = subprocess.run(
            [mp, folder, backend, "--scenario", case, "--weights", mode,
             "--active-set", policy, "--summary"] + (["--config", config] if config else []),
            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        )
        log = process.stdout
        (folder / "summary.txt").write_text(log)
        if process.returncode not in (0, 1):
            raise RuntimeError(f"{case}/{mode} crashed, see {folder}")
        result = (process.returncode, field(log, "ALTRO projection status"),
                  field(log, "Reference check"))
        if i and result != previous:
            raise RuntimeError(f"Inconsistent status for {case}/{mode}")
        previous = result
        times.append(float(field(log, "altro solver consumes").split()[0]))

    geometry = json.loads((folder / "mp_path_validation.json").read_text())
    clearance = {c["object"]: c["center_distance"] - geometry["vehicle_radius"]
                 for c in geometry["clearances"] if c["center_distance"] is not None}
    with (folder / "mp_trajectory.csv").open() as stream:
        states = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    with (folder / "mp_weights.csv").open() as stream:
        weights = list(csv.DictReader(stream))
    if [float(w["t"]) for w in weights] != [x["t"] for x in states]:
        raise ValueError(f"Weight/time alignment failed for {case}/{mode}")
    # The last row repeats the last control solely for plotting.
    jerk = [x["jerk"] for x in states[:-1]]
    lateral = [x["v"] ** 2 * x["kappa"] for x in states]
    lateral_jerk = [2*x["v"]*x["a"]*x["kappa"] + x["v"]**2*x["dkappa"]
                    for x in states[:-1]]
    slack = None
    if result[2] != "unavailable":
        with (folder / "mp_recheck.csv").open() as stream:
            checks = list(csv.DictReader(stream))
        if [float(r["t"]) for r in checks] != [x["t"] for x in states]:
            raise ValueError(f"Reference/time alignment failed for {case}/{mode}")
        slack = min(min(float(r["left_slack_m"]), float(r["right_slack_m"]))
                    for r in checks)
    counts = [0] * 6
    if policy == "predictive":
        counts = list(map(int, field(
            log, "Active set (mandatory last, added, released, resolves, cycles, exhausted)"
        ).split()))
    return dict(
        scenario=case, mode=mode, backend=backend, active_set=policy,
        exit_code=result[0], projection=result[1], recheck=result[2],
        corrections=int(field(log, "Reference corrections")),
        first_fresh=float(field(log, "First fresh violation")),
        frozen=float(field(log, "Frozen violation")),
        fresh=float(field(log, "Fresh violation")),
        worst=field(log, "Worst constraint"),
        dynamics=float(field(log, "ALTRO dynamics residual")),
        added=counts[1], released=counts[2], resolves=counts[3],
        cycles=counts[4], exhausted=counts[5],
        p95_ms=sorted(times)[math.ceil(0.95 * repeat) - 1],
        speed_rmse=float(field(log, "Target speed RMSE")),
        peak_heading_rad=float(field(log, "Peak heading error (rad)")),
        peak_step=max(range(len(jerk)), key=lambda i: abs(jerk[i])),
        path_ok=geometry["failure"] is None,
        iterations=int(field(log, "AL-iLQR iterations").split(",")[0]),
        median_ms=median(times), max_violation=float(field(log, "ALTRO solver max violation")),
        node_slack_m=slack,
        clearance_m=min(clearance.values(), default=None),
        left_m=clearance.get("left road boundary"), right_m=clearance.get("right road boundary"),
        obstacle1_m=clearance.get("obstacle 1"), obstacle2_m=clearance.get("obstacle 2"),
        jerk_rms=math.sqrt(sum(j*j for j in jerk) / len(jerk)),
        peak_jerk=max(map(abs, jerk)), peak_lat_acc=max(map(abs, lateral)),
        peak_lat_jerk=max(map(abs, lateral_jerk)),
    )


def passes(row):
    return (not row["exit_code"] and row["path_ok"] and row["projection"] == "converged"
            and row["recheck"] == "passed" and row["fresh"] < 1e-6
            and row["dynamics"] < 1e-6 and row["node_slack_m"] is not None
            and row["node_slack_m"] > -1e-6)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mp", type=Path)
    parser.add_argument("output", type=Path, help="new directory for this run")
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--all-backends", action="store_true")
    parser.add_argument("--active-set", choices=["predictive", "0.05", "0.001"],
                        default="predictive")
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    mp = args.mp.resolve()
    cases = subprocess.check_output([mp, "--scenario", "list"], text=True).splitlines()
    args.output.mkdir(parents=True, exist_ok=False)
    rows = []
    backends = ["riccati", "kkt-eigen", "kkt-qdldl"] if args.all_backends else ["riccati"]
    for backend in backends:
        root = args.output / backend if args.all_backends else args.output
        for case in cases:
            for mode in ("fixed", "local", "adaptive"):
                row = measure(mp, root / case / mode, case, mode,
                              args.repeat, backend, args.active_set, args.config)
                rows.append(row)
                print(backend, case, mode, row["projection"], row["recheck"],
                      "path_ok", row["path_ok"])
    with (args.output / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    # Preserve failed cases in the report. A skipped projection is not convergence.
    failed = [r for r in rows if not passes(r)]
    print(f"{len(failed)} of {len(rows)} combinations did not pass")
    return int(bool(failed))


if __name__ == "__main__":
    raise SystemExit(main())
