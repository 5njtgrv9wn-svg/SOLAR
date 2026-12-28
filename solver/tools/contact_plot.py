#!/usr/bin/env python3
"""Plot contact density errors from the two compact score tables."""
import argparse
import csv
import math
from pathlib import Path
if __package__:
    from .interfaces import COARSE, DASH, FINE, INK, Figure, check
else:
    from interfaces import COARSE, DASH, FINE, INK, Figure, check


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def plot(tubes, travel, dest):
    a = [r for r in read(tubes) if r["case"]=="contact" and int(r["order"])==2]
    b = read(travel)
    for order in (1,2):
        check(sorted(int(r["n"]) for r in b if int(r["order"])==order) == [100,200,400,800,1600],
              "expected five grids for both methods")
    check(sorted(int(r["n"]) for r in a)==[100,200,400] and len(b)==10,
          "expected the short and full travel tables")
    check(all(abs(float(r["travel_m"])-.1)<1e-12 and float(r['cut_fraction'])==0 and
              abs(float(r["L1_rho"])-float(r["L1_rho_sharp"]))<1e-11 for r in b),
          "expected face-aligned contacts after 100 mm")
    fig = Figure("How far has the water–air interface moved?",
                 "Density errors of a piecewise-constant solution compared with an exact step "
                 "and its cell averages. The two definitions coincide at an aligned front.",584)
    fig.text(43,87,"One-dimensional transport at 10 m/s    /    CPU double    /    Each refinement halves the cell width",18)
    for x,title in [(43,"2.5 mm of travel"),(636,"100 mm of travel")]:
        fig.text(x,152,title,22,INK,700)
    fig.key(95,188,"Sharp step",FINE)
    fig.key(277,188,"Exact cell averages",COARSE,DASH)
    fig.key(688,188,"Second order",FINE)
    fig.key(911,188,"First order",COARSE,DASH)

    def axes(x,count,top,spacing):
        coords=fig.axes(x,216,440,219,(0,count-1),(0,top),range(count),
                        [k*spacing for k in range(1+round(top/spacing))],
                        "","Relative density L¹ (%)")
        for k in range(count):
            fig.text(coords(k,0)[0],461,str(100*2**k),16,anchor="middle")
        fig.text(x+220,487,"Axial cells",16,INK,600,"middle")
        return coords

    def line(coords,rows,field,top,color,dash,offset):
        values=[(int(r["n"]),100*float(r[field])) for r in rows]
        check(all(math.isfinite(v) and 0<=v<=top for _,v in values),"error outside plotted range")
        points=[coords(math.log2(n/100),v) for n,v in sorted(values)]
        fig.path(points,color,3,dash)
        for (x,y),(n,v) in zip(points,sorted(values)):
            fig.dot(x,y,5.5,color)
            if dash:
                fig.dot(x,y,2.8,"white")
            if len(points)==3 and n==400 and dash:
                continue
            if len(points)==3 or n in (100,1600):
                fig.text(x+(26 if n==100 else 0),y+offset,f"{v:.3f}",15,color,600,"middle")
    left = axes(106,3,.8,.2)
    line(left,a,"L1_rho_sharp",.8,FINE,"",-12)
    line(left,a,"L1_rho",.8,COARSE,DASH,-12)
    right = axes(701,5,5,1)
    line(right,[r for r in b if int(r["order"])==1],"L1_rho",5,COARSE,DASH,-12)
    line(right,[r for r in b if int(r["order"])==2],"L1_rho",5,FINE,"",-12)
    fig.text(43,537,"Second order. The front moves ¼, ½ and 1 cell.",17,INK)
    fig.text(43,560,"Only the finest grid has the exact step on a face.",17)
    fig.text(636,537,"The front ends on a face on all five meshes.",17,INK)
    fig.text(636,560,"Both error definitions give the same value.",17)
    check(not dest.exists(),f"refusing to replace {dest}")
    fig.save(dest)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tubes",type=Path,required=True)
    p.add_argument("--travel",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    opts = p.parse_args()
    plot(opts.tubes,opts.travel,opts.out)
