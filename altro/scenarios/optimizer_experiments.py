"""Run paired mp experiments using the existing scenario runner. Python 3.9+."""
import argparse
import csv
import math
import re
from pathlib import Path
import subprocess

from compare import field, measure, passes


def profile(base, beta=1, lateral=False, corridor=False, gain=1, progress=0):
    costs = next(line[6:].split(",") for line in base.splitlines()
                 if line.startswith("costs="))
    weight = float(next(line.split("=")[1] for line in base.splitlines()
                        if line.startswith("weight.ref_offset=")))
    old = "costs=" + ",".join(costs)
    extra = []
    if lateral:
        costs[costs.index("offset")] = "lateral_offset"
    if beta > 1:
        costs.append("terminal_lateral")
        extra.append(f"weight.terminal_lateral={(beta-1)*weight}")
        if corridor:
            extra.append("terminal.target=corridor")
    if gain != 1:
        extra.append(f"speed.underspeed_gain={gain}")
    if progress:
        costs.append("progress")
        extra.append(f"weight.progress={progress}")
    return base.replace(old, "costs=" + ",".join(costs)).rstrip() + "\n" + "".join(k + "\n" for k in extra)


def read(folder, name):
    with (folder / f"mp_{name}.csv").open() as f:
        return [{k: float(v) for k, v in x.items()} for x in csv.DictReader(f)]


def steering_metrics(states, sl):
    # Use road stations only to clip the comparison window. Arc length
    # for curvature derivatives comes from the vehicle's own speed.
    s0 = sl[0]["s"]
    length = energy = rate_peak = jerk_peak = mfob_peak = 0.0
    at_limit = 0.0
    complete = sl[-1]["s"] - s0 >= 36.0
    for i, x in enumerate(states[:-1]):
        dt = states[i+1]["t"] - x["t"]
        s, end = sl[i]["s"] - s0, sl[i+1]["s"] - s0
        v0, a0, j, q = x["v"], x["a"], x["jerk"], x["dkappa"]
        if end < s:
            complete = False
        # Include both one-sided limits at switches in the 10 ms check.
        for n in range(21):
            t = dt * n / 20
            v = v0 + a0*t + 0.5*j*t*t
            a, k = a0 + j*t, x["kappa"] + q*t
            jerk_peak = max(jerk_peak, abs(2*v*a*k + v*v*q))
            mfob_peak = max(mfob_peak, abs(3*v*a*k + v*v*q))
            if n < 20 and abs(v*v*k) >= 1.99:
                at_limit += dt/20
        if end <= 12 or s >= 36 or end <= s:
            continue
        lo = dt * max(0, (12-s)/(end-s))
        hi = dt * min(1, (36-s)/(end-s))
        # A quadratic speed reaches its minimum at an end or a stationary point.
        times = [lo, hi]
        if j and lo < -a0/j < hi:
            times.append(-a0/j)
        minimum = min(v0 + a0*t + 0.5*j*t*t for t in times)
        if minimum <= 0:
            complete = False
            continue
        rate_peak = max(rate_peak, abs(q)/minimum)
        step = (hi-lo)/20
        for n in range(20):
            t = lo + (n+0.5)*step
            v = v0 + a0*t + 0.5*j*t*t
            length += v*step
            energy += q*q/v*step
    valid = complete and length > 0
    return dict(segment_dk_ds=rate_peak if valid else None,
                segment_jerk_5=125*rate_peak if valid else None,
                segment_rms_5=125*math.sqrt(energy/length) if valid else None,
                jerk_10ms=jerk_peak, mfob_10ms=mfob_peak, near_limit_s=at_limit)


def metrics(folder, steering=False):
    x, sl, checks = (read(folder, n) for n in ("trajectory", "diagnostics", "recheck"))
    if not all(a["t"] == b["t"] == c["t"] for a, b, c in zip(x, sl, checks)) or not (
            len(x) == len(sl) == len(checks)):
        raise ValueError(f"Time mismatch in {folder}")
    log = (folder / "summary.txt").read_text()
    corridor = float(field(log, "Corridor target (m)"))
    vl = [a["v"] * math.sin(c["heading_error_rad"]) for a, c in zip(x, checks)]
    tail = [i for i, v in enumerate(x) if v["t"] >= x[-1]["t"] - 1 - 1e-8]
    lat_jerk = [2*a["v"]*a["a"]*a["kappa"] + a["v"]**2*a["dkappa"] for a in x[:-1]]
    def rms(values):
        return math.sqrt(sum(v*v for v in values) / len(values))
    result = dict(l=sl[-1]["l"], corridor=corridor, goal_error=abs(sl[-1]["l"] - corridor),
                tail_l=max(abs(sl[i]["l"]) for i in tail),
                theta_deg=math.degrees(checks[-1]["heading_error_rad"]), vl=vl[-1],
                tail_vl=rms([vl[i] for i in tail]), lat_rms=rms(lat_jerk),
                tail_lat_rms=rms([lat_jerk[i] for i in tail[:-1]]),
                v=x[-1]["v"], a=x[-1]["a"], kappa=x[-1]["kappa"],
                ds=sl[-1]["s"]-sl[0]["s"], goal_s=float(field(log, "Target station (m)")),
                distance=sum(math.hypot(b["x"]-a["x"], b["y"]-a["y"]) for a,b in zip(x,x[1:])))
    if steering:
        result.update(steering_metrics(x, sl))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mp", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--steering", action="store_true", help="paired steering trials vs C")
    parser.add_argument("--matrix", action="store_true", help="three backends and weight modes")
    parser.add_argument("--profiles", nargs="+", help="subset of the named experiments")
    args = parser.parse_args()
    base = (Path(__file__).resolve().parents[1] / "config/mp_xy.conf").read_text()
    profiles = {"base": base, "lat": profile(base, lateral=True)}
    for b in (2, 5, 10, 20, 50, 100, 250):
        profiles[f"end{b}"] = profile(base, beta=b)
        profiles[f"corr{b}"] = profile(base, beta=b, corridor=True)
    for g in (0, 0.2):
        for p in (0, 100, 500, 1000, 3000, 10000):
            profiles[f"speed{g}-{p}"] = profile(base, gain=g, progress=p)
    for b in (20, 50, 100, 250):
        for p in (0, 100, 500, 1000):
            profiles[f"mix{b}-{p}"] = profile(base, beta=b, corridor=True, gain=0.2, progress=p)
        profiles[f"lat{b}"] = profile(base, beta=b, lateral=True, corridor=True)
        profiles[f"latmix{b}"] = profile(base, beta=b, lateral=True, corridor=True,
                                         gain=0.2, progress=500)
    for p in (750, 1000, 1250, 1500, 2000, 2500, 3000):
        profiles[f"match{p}"] = profile(base, beta=50, lateral=True, corridor=True,
                                       gain=0.2, progress=p)
    if args.steering:
        c = profiles["latmix50"]
        rate = "dot_kappa.model=cascade\n"
        jerk = "lat_jerk.model=mfob\n"
        both = rate + jerk
        profiles = {"base": base, "C": c, "rate": c+rate, "jerk": c+jerk, "both": c+both}
        for p in (250, 750, 1000):
            trial = profile(base, beta=50, lateral=True, corridor=True, gain=0.2, progress=p)
            profiles[f"C-p{p}"] = trial
            profiles[f"both-p{p}"] = trial + both
        for key, weights in (("dot_kappa", (10000, 30000)), ("lat_acc", (100, 200)),
                             ("ref_offset", (1500, 600)), ("lat_jerk", (10,))):
            for w in weights:
                trial = re.sub(rf"(?m)^weight\.{key}=.*$", f"weight.{key}={w}", c)
                profiles[f"C-{key}{w}"] = trial
                profiles[f"both-{key}{w}"] = trial + both
        high_rate = profiles["C-dot_kappa30000"]
        profiles["rate30"] = high_rate + rate
        profiles["jerk30"] = high_rate + jerk
        # Match the documented relative scales to the unchanged longitudinal jerk.
        profiles["scaled"] = re.sub(r"(?m)^weight\.lat_jerk=.*$", "weight.lat_jerk=10",
                                    profiles["both-dot_kappa30000"])
    unknown = set(args.profiles or []) - profiles.keys()
    if unknown:
        parser.error(f"Unknown profiles: {sorted(unknown)}")
    mp = args.mp.resolve()
    cases = subprocess.check_output([mp, "--scenario", "list"], text=True).splitlines()
    modes = ["fixed", "local", "adaptive"] if args.matrix else ["adaptive"]
    backends = ["riccati", "kkt-eigen", "kkt-qdldl"] if args.matrix else ["riccati"]
    args.out.mkdir(parents=True, exist_ok=False)
    failures = 0
    with (args.out / "metrics.csv").open("w", newline="") as f:
        writer = None
        for name in dict.fromkeys(["base"] + (args.profiles or list(profiles))):
            config = args.out / (name + ".conf")
            config.write_text(profiles[name])
            bad = 0
            for backend in backends:
                for case in cases:
                    for mode in modes:
                        path = Path(backend, case, mode)
                        folder = args.out / name / path
                        row = measure(mp, folder, case, mode, 1, backend, "predictive", config)
                        for file in ("mp_initial.csv", "mp_road.csv"):
                            if (folder/file).read_bytes() != (args.out/"base"/path/file).read_bytes():
                                raise ValueError(f"Changed input {folder/file}")
                        passed = passes(row)
                        bad += int(not passed)
                        result = dict(profile=name, passed=passed, **row)
                        if (folder / "mp_diagnostics.csv").exists():
                            if args.steering:
                                reference = args.out / "base" / path
                                if [x["target_v"] for x in read(reference, "diagnostics")] != [
                                        x["target_v"] for x in read(folder, "diagnostics")]:
                                    raise ValueError(f"Changed speed target {folder}")
                            result.update(metrics(folder, args.steering))
                        if writer is None:
                            writer = csv.DictWriter(f, fieldnames=result.keys())
                            writer.writeheader()
                        writer.writerow(result)
            f.flush()
            print(name, "failed", bad, flush=True)
            failures += bad
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
