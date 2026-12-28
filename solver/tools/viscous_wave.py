#!/usr/bin/env python3
"""Run or rescore the equal-kinematic-viscosity standing waves in study 28."""
import argparse
from array import array
import csv
from functools import lru_cache
import json
import math
from pathlib import Path
import struct
import subprocess
import sys

if __package__:
    from .provenance import ROOT, SOLAR, checked_run, full_history
    from .snapshots import FIELDS, check, frame_info, read_json
    from .wave_reference import XI, amplitude
else:
    from provenance import ROOT, SOLAR, checked_run, full_history
    from snapshots import FIELDS, check, frame_info, read_json
    from wave_reference import XI, amplitude


# SI. One wavelength in x and equal depths of 1.5 wavelengths.
K = 2*math.pi
OMEGA = math.sqrt(K**3/2)
PERIOD = 2*math.pi/OMEGA
NU = XI*OMEGA/K**2
INTERVALS = 64
HEIGHT = .01
NAME = "viscous_wave"
RATIOS = (1,10)
# Grid label, samples per wavelength, minimum steps per period, RMS bound.
GRIDS = {"coarse": (24,320,.12), "medium": (48,960,.07), "fine": (96,2688,.04)}
FLAGS = ["--size","1","3","--cells","24","72","--blocks","2","3","--any-count",
         "--side","xmin=PERIODIC","--side","zmin=SLIP_WALL","--side","zmax=SLIP_WALL"]


def plan(metal):
    for level in GRIDS:
        yield level, level, "cpu", 1
    yield "medium_half", "medium", "cpu", 2
    if metal:
        for level in ("medium","fine"):
            yield level+"_metal", level, "gpu", 1


def specification(ratio, level, factor):
    n, steps, limit = GRIDS[level]
    lower, upper = 2*ratio/(1+ratio), 2/(1+ratio)
    case = dict(name=f"viscous_wave_r{ratio}", mode="lowspeed", grid=NAME,
                fluids=["water","air"], T=293.15, gravity=[0,0,0],
                overrides=dict(water=dict(rho=lower,mu=NU*lower),air=dict(rho=upper,mu=NU*upper)),
                sigma={"air|water":1},capillary_factor=.5,
                initial=dict(background="air", velocity=[0,0,0],pressure=0, shapes=[
                    dict(type="wave",fluid="water",z0=1.5,amplitude=HEIGHT,wavelength=1)]),
                t_end=2*PERIOD,dt_max=PERIOD/(steps*factor),
                output=dict(every=PERIOD/INTERVALS,history_every=1,probes=[]))
    return case, n, limit


def step_limit(case,n):
    """Apply the capillary bound as well as the user time step, in seconds."""
    rho = sum(case["overrides"][f]["rho"] for f in case["fluids"])
    cap = case["capillary_factor"]*math.sqrt(rho/(4*math.pi*n**3*case["sigma"]["air|water"]))
    return min(case["dt_max"],cap)


def map_lines(n):
    """Boundary conditions, periodic pairs and internal joins of the six blocks."""
    nx, nz = n//2+1,n+1
    lines = ["6"]+[f"{b} {nx} 2 {nz}" for b in range(1,7)]
    edges = [None,(nx,2),(nx,2),(2,nz),(2,nz),(nz,nx),(nz,nx)]
    def patch(b,side):
        u,v = edges[side]
        return f"{b} {side} 1 {u} 1 {v}"
    for b in range(1,7):
        lines.extend("Symmetry-Y "+patch(b,side) for side in (5,6))
        if b <= 2 or b >= 5:
            lines.append("SLIP_WALL "+patch(b,1 if b<=2 else 2))
    for b in (1,3,5):
        lines.append(f"PERIODIC {patch(b,3)} {patch(b+1,4)} FALSE")
    for b in range(1,7):
        if b%2:
            lines.append(f"ONE_TO_ONE {patch(b,4)} {patch(b+1,3)} FALSE")
        if b<=4:
            lines.append(f"ONE_TO_ONE {patch(b,2)} {patch(b+2,1)} FALSE")
    return lines


def check_grid(grid, level):
    n = GRIDS[level][0]
    meta = read_json(grid/"grid.json")
    lines = [" ".join(s.partition("#")[0].split()) for s in (grid/"grid.nmf").read_text().splitlines()]
    check(meta["command"].split()==["box",NAME,level,*FLAGS] and meta["kind"]=="uniform"
          and meta["geometry"]==NAME and meta["level"]==level and meta["dimensions"]==2
          and meta["cells_total"]==3*n*n and meta["cells_per_block"]==[n*n//2]*6
          and [s for s in lines if s]==map_lines(n), f"{grid}: mesh input or joins differ")
    nx,nz = n//2+1,n+1
    header = struct.pack("<i",6)+struct.pack("<3i",nx,2,nz)*6
    with (grid/"grid.x").open("rb") as stream:
        check(stream.read(len(header))==header, f"{grid}: invalid grid dimensions")
        for b in range(6):
            for axis in range(3):
                for k in range(nz):
                    for j in range(2):
                        values = struct.unpack(f"<{nx}d",stream.read(8*nx))
                        check(all(abs(v-(b%2*.5+i/n,j/n,b//2+k/n)[axis]) < 1.e-12
                                  for i,v in enumerate(values)), f"{grid}: grid coordinates differ")
        check(not stream.read(1),f"{grid}: unexpected coordinates")


def mesh(batch,level,solve):
    root = batch/"grids"
    grid = root/NAME/level
    if solve:
        with (batch/f"grid_{level}.log").open("x") as stream:
            subprocess.run([ROOT/"mesh/bin/box",NAME,level,root,*FLAGS],
                           stdout=stream,stderr=subprocess.STDOUT,check=True)
            subprocess.run([ROOT/"mesh/bin/check",grid],stdout=stream,stderr=subprocess.STDOUT,check=True)
    check_grid(grid,level)
    return grid


def launch(folder,grid,case,device):
    input_path = folder.with_suffix(".json")
    with input_path.open("x") as f:
        json.dump(case,f,indent=2)
        f.write("\n")
    with folder.with_suffix(".log").open("x") as stream:
        subprocess.run([*SOLAR,"--case",input_path,"--grid",grid,"--out",folder,
                        "--device",device,"--precision","single" if device=="gpu" else "double"],
                       cwd=ROOT,stdout=stream,stderr=subprocess.STDOUT,check=True)


def cosine(a,n):
    """Signed fundamental of the column integral. Volume fractions are i-fastest."""
    heights = [math.fsum(a[i::n])/n for i in range(n)]
    return 2/n*math.fsum((z-1.5)*math.cos(K*(i+.5)/n) for i,z in enumerate(heights))


def samples(folder,status,history,n):
    count = 3*n*n
    check(status["frames"]==2*INTERVALS+1,f"{folder}: wrong number of fields")
    previous = -1
    values = []
    for i in range(status["frames"]):
        path,t,step = frame_info(folder,status,i,FIELDS["lowspeed"])
        check(abs(t-i*PERIOD/INTERVALS)<1.e-12 and previous<step<len(history)
              and t==float(history[step]["time"]),f"{folder}: inconsistent time or step at frame {i}")
        previous = step
        data = array("f")
        with path.open("rb") as stream:
            data.fromfile(stream,count*7)
        if sys.byteorder!="little":
            data.byteswap()
        check(all(map(math.isfinite,data)),f"{folder}: nonfinite field at frame {i}")
        a = data[:count]
        check(0<=min(a)<=max(a)<=1 and all(v==1 for v in data[count*6:])
              and all(abs(x+y-1)<1.e-6 for x,y in zip(a,data[count:2*count])),
              f"{folder}: invalid fractions or solid cells")
        check(abs(math.fsum(a)/n**3-float(history[step]["volume1"]))<1.e-7/n,
              f"{folder}: field and history volumes disagree")
        values.append(cosine(a,n))
    return values


def rms(a,b):
    check(len(a)==len(b)>0,"different or empty sample sets")
    return math.sqrt(math.fsum((x-y)**2 for x,y in zip(a,b))/len(a))


def first_zero(series):
    for i,(a,b) in enumerate(zip(series,series[1:])):
        if a>0>=b:
            return (i+a/(a-b))/INTERVALS
    return None


@lru_cache(None)
def reference(ratio):
    return tuple(amplitude(i*2*math.pi/INTERVALS,ratio) for i in range(2*INTERVALS+1))


def score(folder,ratio,tag,level,device,factor):
    case,n,limit = specification(ratio,level,factor)
    s = checked_run(folder,case,device=device,level=level,blocks=6,shape=(n,1,3*n),spacing=1/n)
    check(s["closed"] and s["startup_projection"] and s["capillary_startup_projection"],
          f"{folder}: unexpected setup")
    rows = full_history(folder,s,step_limit(case,n))
    data = samples(folder,s,rows,n)
    check(data[0]>0 and abs(s["initial_volume1"]-1.5/n)<2.e-6/n,f"{folder}: wrong initial wave")
    base_error = abs(data[0]/(HEIGHT*math.sin(math.pi/n)/(math.pi/n))-1)
    y = [x/data[0] for x in data]
    ref = reference(ratio)
    error = rms(y,ref)
    zero,exact = first_zero(y),first_zero(ref)
    zero_error = abs(zero-exact) if zero is not None else None
    e1,e2 = abs(y[INTERVALS]-ref[INTERVALS]),abs(y[-1]-ref[-1])
    drift = max(abs(float(row["volume1"])/s["initial_volume1"]-1) for row in rows)
    bounded = all(0<=float(r["alpha_min"])<=float(r["alpha_max"])<=1 for r in rows)
    numeric = (drift < (2e-5 if device=="gpu" else 1e-8) and bounded and base_error<2e-5
               and s["pressure_misses"]==s["viscous_misses"]==0)
    accurate = error < limit and (level!="fine" or
               (zero_error is not None and zero_error<.025 and max(e1,e2)<.06))
    record = dict(ratio=ratio,run=tag,device=device,n=n,steps=s["steps"],initial_error=base_error,
                  volume_drift=drift,bounded=bounded,pressure_misses=s["pressure_misses"],
                  viscous_misses=s["viscous_misses"],numeric=numeric,rms=error,rms_limit=limit,
                  first_zero_periods=zero,zero_error_periods=zero_error,
                  amplitude_1=y[INTERVALS],error_1=e1,amplitude_2=y[-1],error_2=e2,
                  accurate=accurate,passed=accurate and numeric)
    return record,y


def compare(ratio,records,curves,metal):
    result = []
    def test(name,value,limit):
        result.append(dict(ratio=ratio,comparison=name,value=value,limit=limit,passed=value<limit))
    def decreasing(a,b):
        test("rms_"+b+"_below_"+a,records[b]["rms"],records[a]["rms"])
    decreasing("coarse","medium")
    decreasing("medium","fine")
    test("half_step",rms(curves["medium"],curves["medium_half"]),.02)
    if metal:
        decreasing("medium_metal","fine_metal")
        for label in ("medium","fine"):
            test(label+"_cpu_metal",rms(curves[label],curves[label+"_metal"]),.01)
    return result


def batch_plan(batch,solve,metal):
    """Remember all requested runs even if a batch stops before the GPU stage."""
    protocol = batch/"protocol.json"
    def protocol_for(use_gpu):
        folders = [f"r{ratio}_{tag}" for ratio in RATIOS for tag,*_ in plan(use_gpu)]
        return dict(study=NAME, version=1, runs=folders)
    if solve:
        with protocol.open("x") as stream:
            json.dump(protocol_for(metal),stream,indent=2)
            stream.write("\n")
    else:
        saved = read_json(protocol)
        gpu = saved==protocol_for(True)
        check(gpu or saved==protocol_for(False),f"{batch}: unrecognized list of runs")
        check(gpu or not metal,"requested Metal scores on a CPU-only study")
        expected = set(saved["runs"])
        actual = {p.name for p in batch.glob("r[0-9]*_*") if p.is_dir()}
        check(actual==expected,f"{batch}: missing or extra runs {sorted(actual ^ expected)}")
        metal = gpu
    return metal


def study(batch, solve, metal):
    metal = batch_plan(batch,solve,metal)
    grids = {level:mesh(batch,level,solve) for level in GRIDS}
    runs,series,checks = [],[],[]
    for ratio in RATIOS:
        records,curves = {},{}
        for tag,level,device,factor in plan(metal):
            folder = batch/f"r{ratio}_{tag}"
            if solve:
                case,_,_ = specification(ratio,level,factor)
                launch(folder,grids[level],case,device)
            record,y = score(folder,ratio,tag,level,device,factor)
            curves[tag] = y
            records[tag] = record
            runs.append(record)
            print(f"{folder.name:18} {record['steps']:6d} steps  RMS {record['rms']:.6f}  "
                  f"pass {record['passed']}",flush=True)
        checks.extend(compare(ratio,records,curves,metal))
        for i,value in enumerate(reference(ratio)):
            series.append(dict(ratio=ratio,frame=i,periods=i/INTERVALS,time=i*PERIOD/INTERVALS,
                               reference=value,**{name:y[i] for name,y in curves.items()}))
    return runs,series,checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path,help="launch into a new batch directory")
    mode.add_argument("--read",type=Path,help="read and validate a complete batch")
    parser.add_argument("--results",type=Path,help="new directory when reading a saved batch")
    parser.add_argument("--metal",action="store_true",help="include the two GPU repeats per density ratio")
    args = parser.parse_args()
    if bool(args.read)!=bool(args.results):
        parser.error("--read and --results must be supplied together")
    batch = (args.out or args.read).resolve()
    target = args.out or args.results
    if target.exists() or target.is_symlink() or (args.read and batch in target.resolve().parents):
        parser.error("choose a new results directory outside any existing batch")
    try:
        if args.out:
            batch.mkdir(parents=True)
        runs,series,checks = study(batch,bool(args.out),args.metal)
        if args.read:
            target.mkdir(parents=True)
        for suffix,rows in (("",runs),("_series",series),("_checks",checks)):
            with (target/f"viscous_wave{suffix}.csv").open("x",newline="") as stream:
                writer = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        failures = sum(not r["passed"] for r in runs+checks)
        print(f"{len(runs)} runs, {len(checks)} comparisons, {failures} failed")
        return 1 if failures else 0
    except (OSError,ValueError,KeyError,IndexError,TypeError,EOFError,ArithmeticError,
            struct.error,csv.Error,subprocess.CalledProcessError) as err:
        parser.error(str(err))


if __name__=="__main__":
    sys.exit(main())
