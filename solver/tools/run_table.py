#!/usr/bin/env python3
"""Summarize one or more completed validate.py batches, preserving failed study verdicts."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

if __package__:
    from .validate import NAMES, EXTRA, COUNTS
else:
    from validate import NAMES, EXTRA, COUNTS

COMMON = ("status","mode","device","precision","cells","blocks","steps","time","frames",
          "wall_seconds","alpha_min","alpha_max")
LOW = ("pressure_refinements","pressure_misses","viscous_misses","peak_pressure_residual",
       "peak_viscous_residual","peak_divergence")
GAS = ("retries","repair_patches","first_order_steps","peak_cfl","min_pressure")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def record(folder, root, study_ok):
    s = json.loads((folder/"status.json").read_text())
    part = folder.relative_to(root)
    require(s["status"] == "complete" and s["steps"] > 0 and math.prod(s["shape"]) == s["cells"],
            f"unfinished run or inconsistent size in {folder}")
    require(s["mode"] in ("lowspeed","compressible") and (s["device"],s["precision"])
            in (("cpu","double"),("gpu","single")), f"unrecognized mode in {folder}")
    with (folder/"history.csv").open(newline="") as stream:
        history = csv.DictReader(stream)
        step, t = -1, -1
        for row in history:
            i, u = int(row["step"]), float(row["time"])
            require(i > step and u > t and (step >= 0 or (i == 0 and u == 0)), f"bad history in {folder}")
            step, t = i, u
    require((step,t) == (s["steps"],s["time"]), f"history endpoint mismatch in {folder}")
    row = dict(study=part.parts[0],run=Path(*part.parts[1:]).as_posix(),study_passed=study_ok)
    mode = LOW if s["mode"]=="lowspeed" else GAS
    for key in COMMON+LOW+GAS:
        val = s[key] if key in COMMON+mode else ""
        require(isinstance(val,str) or math.isfinite(val), f"nonfinite {key} in {folder}")
        row[key] = val
    for name, path in (("input","case.json"),("history","history.csv")):
        row[name+"_sha256"] = hashlib.sha256((folder/path).read_bytes()).hexdigest()
    return row


def collect(batches, complete=False):
    rows, seen = [], set()
    for root in batches:
        p = json.loads((root/"progress.json").read_text())
        names, studies = p["requested"], p["studies"]
        require(isinstance(p["metal"],bool) and names and set(names)<=set(COUNTS) and
                len(set(names))==len(names) and not seen.intersection(names),
                "unknown or repeated study")
        seen.update(names)
        expected = sum(COUNTS[name][int(p["metal"])] for name in names)
        require(p["expected_runs"] == p["completed_runs"] == expected and p["failed_runs"] == 0,
                f"incomplete batch {root}")
        require(len(list(root.rglob("status.json"))) == expected, f"unexpected run count in {root}")
        batch = []
        for name in names:
            state = studies[name]
            files = sorted((root/name).rglob("status.json"))
            require(len(files) == state["actual_runs"] == state["expected_runs"] ==
                    COUNTS[name][int(p["metal"])], f"run count mismatch in {name}")
            batch.extend(record(f.parent,root,state["returncode"]==0) for f in files)
        for label in ("pressure_misses","viscous_misses","pressure_refinements"):
            require(sum(r[label] or 0 for r in batch)==p[label],f"incorrect {label} in {root}")
        success = not (p["pressure_misses"] or p["viscous_misses"] or
                       any(job["returncode"] for job in studies.values()))
        require(p["passed"] is success, f"inconsistent batch verdict in {root}")
        rows.extend(batch)
    require(not complete or seen == set(COUNTS), "some standard or extended studies are missing")
    return sorted(rows,key=lambda r:((NAMES+EXTRA).index(r["study"]),r["run"]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("batches",nargs="+",type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--complete",action="store_true",help="require all standard and optional studies")
    a = p.parse_args()
    try:
        rows = collect(a.batches,a.complete)
        a.out.parent.mkdir(parents=True,exist_ok=True)
        with a.out.open("x",newline="") as f:
            w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(a.out,len(rows),"complete runs,",sum(r["steps"] for r in rows),"steps",
              dict(Counter(r["device"] for r in rows)))
        failed = sorted({r["study"] for r in rows if not r["study_passed"]})
        if failed:
            print("Studies with failed checks:",", ".join(failed))
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as e:
        sys.exit(f"Run summary failed: {e}")


if __name__ == "__main__":
    main()
