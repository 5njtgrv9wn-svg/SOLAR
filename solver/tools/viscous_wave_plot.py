#!/usr/bin/env python3
"""Plot the two signed viscous waves from the supplementary series CSV."""
import argparse
import csv
import math
from pathlib import Path

if __package__:
    from .interfaces import Figure, check, rows, COARSE, INK, NOTE, FINE, EDGE
    from . import viscous_wave as wave
else:
    from interfaces import Figure, check, rows, COARSE, INK, NOTE, FINE, EDGE
    import viscous_wave as wave


def parse(table):
    count = wave.INTERVALS*2+1
    check(len(table)==len(wave.RATIOS)*count, "unexpected number of wave samples")
    metal = "fine_metal" in table[0]
    keys = ["reference"]+[r[0] for r in wave.plan(metal)]
    expected = set(keys+["ratio","frame","periods","time"])
    curves = {}
    for ratio in wave.RATIOS:
        records = [r for r in table if int(r["ratio"])==ratio]
        check(len(records)==count, "missing density ratio or frame")
        for i,row in enumerate(records):
            t = i/wave.INTERVALS
            check(row.keys()==expected and int(row["frame"])==i and float(row["periods"])==t
                  and abs(float(row["time"])-t*wave.PERIOD)<1e-12, "unexpected wave time or layout")
        curves[ratio] = {k:[float(r[k]) for r in records] for k in keys}
        for y in curves[ratio].values():
            check(abs(y[0]-1)<1.e-10 and all(abs(x)<1.1 for x in y), "invalid normalized amplitude")
        check(wave.rms(curves[ratio]["reference"],wave.reference(ratio))<1.e-11,
              "wrong analytical reference")
    return curves,metal


def figure(table):
    data,metal = parse(table)
    f = Figure("Viscous decay of a standing wave",
               "Analytical and simulated normalized height at two density ratios. "
               "The lower panels compare the signed error at three grid spacings.",847)
    f.text(42,86,"Two fluids with equal kinematic viscosity   ·   Wavelength 1 m   ·   No gravity   ·   Six blocks",18)
    f.key(43,152,"Linear theory",INK)
    sample = "fine_metal" if metal else "fine"
    for x in (265,282,299):
        f.dot(x,146,4,COARSE)
    f.text(316,152,("Metal" if metal else "CPU")+" at 96 cells per wavelength",17,INK)
    f.text(1177,152,"Time in inviscid periods",16,NOTE,400,"end")
    ticks = [0,.5,1,1.5,2]
    styles = {"coarse":(COARSE,"8 4"),"medium":("#6b55a2","3 4"),"fine":(FINE,"")}
    f.text(43,499,"CPU error relative to initial amplitude",21,INK,700)
    for x,n,(color,dash) in zip((616,746,876),(24,48,96),styles.values()):
        f.key(x,499,str(n),color,dash)
    f.text(989,499,"cells per wavelength",16)
    largest = max(100*abs(y-a) for d in data.values() for k in styles for y,a in zip(d[k],d["reference"]))
    span = max(2.,2.*math.ceil(largest/2))
    for x,(ratio,d) in zip((100,689),data.items()):
        f.text(x,202,f"Density ratio {ratio} to 1",21,INK,700)
        top = f.axes(x,225,475,194,(0,2),(-1.1,1.1),ticks,(-1,-.5,0,.5,1),"","A / A₀")
        def points(view,ys):
            return [view(i/wave.INTERVALS,y) for i,y in enumerate(ys)]
        f.path(points(top,d["reference"]),INK,2.6)
        for x0,y0 in points(top,d[sample])[::4]:
            f.dot(x0,y0,3.8,COARSE)
        for tick in ticks:
            f.text(top(tick,0)[0],443,f"{tick:g}",15,anchor="middle")
        bottom = f.axes(x,535,475,167,(0,2),(-span,span),ticks,
                        (-span,-span/2,0,span/2,span),"Time / T₀","Error (%)")
        for key,(color,dash) in styles.items():
            err = [100*(y-a) for y,a in zip(d[key],d["reference"])]
            f.path(points(bottom,err),color,2.5,dash)
        value = wave.rms(d["fine"],d["reference"])
        f.text(x,791,f"CPU RMS at 96 cells per wavelength     {100*value:.3f}%",17,INK,600)
    f.path([(42,808),(1178,808)],EDGE,1)
    f.text(42,833,"Error equals simulated amplitude minus the analytical value. RMS uses all 129 samples. Dots show every fourth sample.",16)
    return f


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=Path)
    p.add_argument("out",type=Path)
    args = p.parse_args()
    if args.out.exists() or args.out.is_symlink() or args.out.suffix.lower()!=".svg":
        p.error("choose a new SVG file")
    try:
        figure(rows(args.series)).save(args.out)
    except (OSError,ValueError,KeyError,IndexError,TypeError,ArithmeticError,csv.Error) as e:
        p.error(str(e))
