#!/usr/bin/env python3
"""Release benchmark using Martin and Moyce's normalized station times.

Run after building SOLAR and the box/check tools. Criteria and source are in
docs/research/10-free-surface.md. Only the Python standard library is needed.
"""
import argparse
import csv
import datetime
import json
import math
from pathlib import Path
import subprocess
import sys

if __package__:
    from .provenance import SOLAR, checked_run, full_history
else:
    from provenance import SOLAR, checked_run, full_history

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / "cases/dambreak.json"
RUNS = ROOT / "runs/dambreak"


def require(test, message):
    if not test:
        raise ValueError(message)


def reference():
    with (ROOT / "data/dambreak.csv").open() as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    require(len(rows) == 7, "expected one anchor and six observations")
    for row in rows:
        z, t = float(row["Z"]), float(row["T_mean"])
        require(abs(float(row["x_m"]) - z * 0.05715) < 1e-10, "station conversion")
        dt = (t - 0.80) * math.sqrt(0.05715 / 9.81)
        require(abs(float(row["travel_s"]) - dt) < 1e-10, "time conversion")
    require(float(rows[0]["Z"]) == 1.44 and float(rows[0]["travel_s"]) == 0, "normalization station")
    return rows


def invoke(*args):
    subprocess.run([str(v) for v in args], cwd=ROOT, check=True)


def generate(batch, level, blocks):
    folder = batch / "meshes"
    invoke("mesh/bin/box", "dambreak", level, folder, "--size", "0.3429", "0.1143",
           "--cells", "96", "32", "--blocks", blocks, 1, "--side", "xmin=WALL:rear",
           "--side", "xmax=WALL:end", "--side", "zmin=WALL:bed", "--side", "zmax=OPEN:top")
    invoke("mesh/bin/check", folder / "dambreak" / level)


def crossing(history, x):
    for (start, a), (end, b) in zip(history, history[1:]):
        if a < x <= b:
            return start + (end - start) * (x - a) / (b - a)
    raise ValueError(f"no advancing front crossing at {x} m")


def compare(a, b, length):
    require(len(a) == len(b) and len(b) == 6, "expected six scored times")
    return math.sqrt(sum((u - v) ** 2 for u, v in zip(a, b)) / len(a)) / length


def measure(batch, level, gpu, rows, prior):
    label = level + ("-gpu" if gpu else "-cpu")
    folder = batch / label
    shape = [96, 1, 32] if level == "coarse" else [192, 1, 64]
    status = checked_run(folder, json.loads(CASE.read_text()), device="gpu" if gpu else "cpu",
                         level=level, blocks=1 if level == "coarse" else 3,
                         shape=shape, spacing=.3429/shape[0])
    history = [(float(row["time"]), float(row["front_x"])) for row in full_history(folder, status)]
    arrivals = [crossing(history, float(row["x_m"])) for row in rows]
    require(all(x < .3429 for t, x in history if t < arrivals[-1]), f"{label}: premature impact")
    travel = [t - arrivals[0] for t in arrivals]
    observed = [float(row["travel_s"]) for row in rows]
    length = observed[-1]
    rms = compare(travel[1:], observed[1:], length)
    final = abs(travel[-1] - length) / length
    change = compare(travel[1:], prior[1:], length) if prior else None
    drift = status["max_abs_balance1"] / status["initial_volume1"]
    passed = (rms < .12 and final < .15 and drift < (1e-4 if gpu else 1e-6)
              and (change is None or change < (.01 if gpu else .08))
              and status["alpha_min"] >= -1e-6 and status["alpha_max"] <= 1 + 1e-6
              and arrivals[-1] < status["time"])
    summary = dict(run=label, blocks=status["blocks"], cells=status["cells"], steps=status["steps"],
                   rms_over_L=rms, last_abs_over_L=final, rms_vs_coarse_cpu=change, peak_rel_balance=drift,
                   net_water_in_m3=status["net_volume_in1"], peak_div_s_inv=status["peak_divergence"],
                   pressure_misses=status["pressure_misses"], viscous_misses=status["viscous_misses"],
                   passed=passed)
    stations = [dict(run=label, Z=row["Z"], x_m=row["x_m"], measured_s=ref, crossing_s=t,
                     computed_s=sim, error_s=sim-ref)
                for row, ref, t, sim in zip(rows, observed, arrivals, travel)]
    print(f"{label}  RMS/L {rms:.6f}  final error/L {final:.6f}  peak balance {drift:.3g}"
          f"  {'PASS' if passed else 'FAIL'}", flush=True)
    return summary, stations, travel


def write(path, records):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        for record in records:
            writer.writerow({k: format(v, ".10g") if isinstance(v, float) else v for k, v in record.items()})


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metal", action="store_true", help="include coarse Metal single precision")
    batch_option = parser.add_mutually_exclusive_group()
    batch_option.add_argument("--out", type=Path, help="new work directory")
    batch_option.add_argument("--read", type=Path, help="evaluate an existing batch without running the solver")
    parser.add_argument("--results", type=Path, help="directory for new CSVs (defaults to a fresh subfolder when reading)")
    args = parser.parse_args()
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    batch = (args.read or args.out or RUNS / stamp).resolve()
    results = args.results or (batch / f"review_{stamp}" if args.read else batch)
    if not args.read:
        batch.mkdir(parents=True)
    print(f"Batch {batch}", flush=True)
    rows = reference()
    joblist = [("coarse", False), ("medium", False)]
    if args.metal:
        joblist.append(("coarse", True))
    prior = None
    summaries, stations = [], []
    for level, gpu in joblist:
        if not args.read:
            if not gpu:
                generate(batch, level, 1 if level == "coarse" else 3)
            device = "gpu" if gpu else "cpu"
            invoke(*SOLAR, "--case", CASE, "--grid", batch / "meshes/dambreak" / level,
                   "--out", batch / f"{level}-{device}", "--device", device,
                   "--precision", "single" if gpu else "double")
        summary, details, travel = measure(batch, level, gpu, rows, prior)
        if prior is None:
            prior = travel
        summaries.append(summary)
        stations.extend(details)
    results.mkdir(parents=True, exist_ok=True)
    write(results / "dambreak.csv", stations)
    write(results / "dambreak_summary.csv", summaries)
    print(f"Station comparison and summary saved under {results}")
    return 0 if all(item["passed"] for item in summaries) else 1


if __name__ == "__main__":
    try:
        sys.exit(run())
    except (OSError, KeyError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"Dam-break validation failed: {error}")
