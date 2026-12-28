#!/usr/bin/env python3
"""Translating-sphere regressions, see docs/research/11-spatial.md.

Requires mesh/bin/{box,check}, solver/bin/solar, and Python 3.9 or newer.
A new batch is created for each invocation unless --read is given.
"""
import argparse
from array import array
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
RUNS = ROOT / "runs/spatial"
R, U, END = 0.1875, 2., 0.25
VOLUME, JUMP = 4*math.pi*R**3/3, 2/R


def require(test, message):
    if not test:
        raise ValueError(message)


def invoke(*args):
    subprocess.run([str(a) for a in args], cwd=ROOT, check=True)


def grids(batch, geometry, level, single_block):
    base = batch / ("baseline" if single_block else "grids")
    name = f"spatial_{geometry}"
    if geometry == "cube":
        args = ["--size", 1, 1, 1, "--cells", 32, 32, 32, "--blocks"] + [1 if single_block else 2]*3
        for side in ("xmin", "xmax", "ymin", "ymax"):
            args.extend(["--side", side+"=SLIP_WALL"])
    else:
        args = ["--size", .5, 1, "--cells", 16, 32, "--blocks", 1, 2,
                "--side", "xmin=AXIS", "--side", "xmax=SLIP_WALL"]
    invoke("mesh/bin/box", name, level, base, *args, "--side", "zmin=PERIODIC")
    path = base / name / level
    invoke("mesh/bin/check", path)
    return path


def frame(folder, index, count):
    label = f"fields_{index:06d}"
    meta = json.loads((folder / (label+".json")).read_text())
    require(meta["dtype"] == "<f4" and meta["shape"][0] == 7 and math.prod(meta["shape"]) == count*7,
            f"{label}: field layout")
    require(abs(meta["time"]-index*END/4) < 1e-12, f"{label}: frame time")
    with (folder / (label+".bin")).open("rb") as f:
        values = array("f")
        values.fromfile(f, count*7)
    if sys.byteorder != "little":
        values.byteswap()
    C, u, v, w = (values[d*count:(d+1)*count] for d in (0, 2, 3, 4))
    max_du = math.sqrt(max(x*x+y*y+(z-U)*(z-U) for x, y, z in zip(u, v, w))) / U
    return C, max_du


def field_errors(folder, n, cube):
    nx, ny = (n, n) if cube else (n//2, 1)
    plane, count = nx*ny, nx*ny*n
    # Common factors cancel in all ratios. Cylindrical shell weights
    # scale linearly with the radius at the cell centre.
    weight = [1.]*plane if cube else [i+.5 for i in range(nx)]
    initial, peak_du = frame(folder, 0, count)
    mass = sum(weight[q % plane]*v for q, v in enumerate(initial))
    errors = []
    for j in range(1, 5):
        q, du = frame(folder, j, count)
        peak_du = max(peak_du, du)
        if j in (2, 4):
            delta = j*count//8
            err = sum(weight[o % plane]*abs(v - initial[o-delta]) for o, v in enumerate(q))
            errors.append(err/mass)
    mirror = 0.
    reflect = exchange = 0. if cube else None
    for k in range(n):
        kr = (3*n//2-1-k) % n
        for p in range(plane):
            mirror += weight[p]*abs(q[k*plane+p]-q[kr*plane+p])
    if cube:
        mx = my = xy = 0.
        for k in range(n):
            for j in range(n):
                for i in range(n):
                    row = (k*n+j)*n
                    c = q[row+i]
                    mx += abs(c-q[row+n-1-i])
                    my += abs(c-q[(k*n+n-1-j)*n+i])
                    xy += abs(c-q[(k*n+i)*n+j])
        reflect, exchange = max(mx,my)/mass, xy/mass
    return dict(mid_L1=errors[0], final_L1=errors[1], mirror_z=mirror/mass,
                mirror_xy=reflect, exchange_xy=exchange, max_du_over_U=peak_du)


def evaluate(folder, n, geom, mode, device, blocks, case):
    gpu, cube, cap = device == "gpu", geom == "cube", mode == "capillary"
    state = checked_run(folder, json.loads(case.read_text()), device=device, blocks=blocks,
                        level={32:"coarse",64:"medium",128:"fine",160:"fine"}[n], spacing=1/n,
                        shape=(n,n,n) if cube else (n//2,1,n))
    require(state["time"] == END and state["frames"] == 5 and state["axisymmetric"] == (not cube)
            and state["sigma"] == int(cap), f"unexpected configuration {folder}")
    rows = full_history(folder, state)
    diagnostics = field_errors(folder, n, cube)
    speed = max(float(r["max_speed"]) for r in rows)
    # The frame components are float32. The history adds an independent
    # measure at the solver's own precision, including between frames.
    mean_du = max(abs(float(r["rise_speed"])/U-1) for r in rows)
    drift = state["max_abs_balance1"] / state["initial_volume1"]
    err0 = abs(state["initial_volume1"]/VOLUME-1)
    displacement = max(abs(float(r["centroid_z"])-.25-U*float(r["time"])) for r in rows)/R
    div_dt = max(float(r["dt"])*float(r["max_divergence"]) for r in rows)
    jump = jump_err = rms = None
    if cap:
        samples = [(float(r["dt"]),float(r["pressure1"])-float(r["pressure2"])) for r in rows[1:]]
        require(abs(sum(dt for dt,_ in samples)-END) < 1e-10, "wrong integration time")
        jump = sum(dt*p for dt,p in samples)/END
        jump_err = abs(jump/JUMP-1)
        rms = math.sqrt(sum(dt*(p/JUMP-1)**2 for dt,p in samples)/END)
    coarse = n == 32
    passed = (state["alpha_min"] >= -1e-6 and state["alpha_max"] <= 1+1e-6 and div_dt < 1e-3
              and max(err0, drift) < (2e-5 if gpu else 1e-7)
              and diagnostics["final_L1"] < (.06 if coarse else .03)
              and max(diagnostics["mirror_z"], diagnostics["mirror_xy"] or 0.,
                      diagnostics["exchange_xy"] or 0.) < .06 and displacement < .02
              and diagnostics["max_du_over_U"] < (.05 if cap else 1e-5 if gpu else 1e-8)
              and speed < 1.1*U
              and (not cap or (jump_err < (.1 if coarse else .06) and rms < (.25 if coarse else .15))))
    record = dict(geometry=geom, test=mode, device=device, N=n, blocks=blocks, steps=state["steps"],
                  initial_rel_err=err0, peak_rel_drift=drift, max_centroid_over_R=displacement,
                  **diagnostics, peak_speed=speed, peak_rel_phase_speed_err=mean_du, peak_div_dt=div_dt, mean_jump_Pa=jump, rel_jump_err=jump_err,
                  rel_jump_rms=rms, peak_p_resid=state["peak_pressure_residual"],
                  pressure_misses=state["pressure_misses"], passed=passed)
    print(f"{folder.name}  final L1 {diagnostics['final_L1']:.5g}  velocity {diagnostics['max_du_over_U']:.4g}"
          f"  jump {jump}  {'PASS' if passed else 'FAIL'}", flush=True)
    return record


def write(path, records):
    with path.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        for row in records:
            writer.writerow({k: format(v, ".10g") if isinstance(v, float) else v for k, v in row.items()})


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metal", action="store_true", help="also test Metal on both meshes")
    batch_option = parser.add_mutually_exclusive_group()
    batch_option.add_argument("--out", type=Path, help="new work directory")
    batch_option.add_argument("--read", type=Path, help="evaluate a saved batch without running the solver")
    parser.add_argument("--results", type=Path, help="directory for new CSVs (defaults to a fresh subfolder when reading)")
    args = parser.parse_args()
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    batch = (args.read or args.out or RUNS / stamp).resolve()
    if not args.read:
        batch.mkdir(parents=True)
    print(f"Batch {batch}", flush=True)
    records = {}
    for geom in ("axis", "cube"):
        for n,level in ((32,"coarse"),(64,"medium")):
            if not args.read:
                grid = grids(batch, geom, level, False)
            for mode in ("matched","capillary"):
                case = ROOT / f"cases/spatial_{geom}_{mode}.json"
                devices = ["cpu","gpu"] if args.metal else ["cpu"]
                if (geom, n, mode) == ("cube",32,"matched"):
                    devices.append("baseline")
                for label in devices:
                    base = label == "baseline"
                    device = "cpu" if base else label
                    directory = batch / f"{geom}-{n}-{mode}-{label}"
                    if not args.read:
                        path = grids(batch, geom, level, True) if base else grid
                        invoke(*SOLAR, "--case", case, "--grid", path, "--out", directory,
                               "--device", device, "--precision", "single" if device=="gpu" else "double")
                    blocks = 1 if base else 8 if geom=="cube" else 2
                    records[geom,n,mode,label] = evaluate(directory,n,geom,mode,device,blocks,case)
    checks = []
    def compare(name, metric, bound):
        checks.append(dict(comparison=name, value=metric, upper_limit=bound, passed=metric<bound))
    final = "fields_000004.bin"
    same = ((batch / "cube-32-matched-cpu" / final).read_bytes() ==
            (batch / "cube-32-matched-baseline" / final).read_bytes())
    compare("changed_binary_field_8_vs_1_block", int(not same), 1)
    for (geom,n,mode,label),rec in records.items():
        if label == "baseline":
            continue
        if n == 64:
            coarse = records[geom,32,mode,label]
            compare(f"L1_64_over_32_{geom}_{mode}_{label}",rec["final_L1"]/coarse["final_L1"],1.)
        if mode == "capillary" and label == "gpu":
            cpu = records[geom,n,mode,"cpu"]
            compare(f"jump_gpu_vs_cpu_{geom}_{n}",abs(rec["mean_jump_Pa"]-cpu["mean_jump_Pa"])/JUMP,.02)
    directory = args.results or (batch / f"review_{stamp}" if args.read else batch)
    directory.mkdir(parents=True,exist_ok=True)
    write(directory / "spatial.csv",list(records.values()))
    write(directory / "spatial_checks.csv",checks)
    passed = all(rec["passed"] for rec in list(records.values()) + checks)
    print("PASS" if passed else "FAIL", "spatial",directory)
    return 0 if passed else 1


if __name__ == "__main__":
    try:
        sys.exit(run())
    except (OSError, KeyError, ValueError, EOFError, subprocess.CalledProcessError) as exc:
        sys.exit(f"Spatial validation failed: {exc}")
