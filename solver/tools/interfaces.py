#!/usr/bin/env python3
"""Plot the two planar Hysing cases and Martin–Moyce release from completed CPU runs.

Use Python 3.9+ from a SOLAR checkout. Only the standard library is needed.
See docs/research/13-interface-figures.md for the field and timing conventions.
"""
import argparse
from array import array
import csv
import json
import math
from pathlib import Path
import sys
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[2]
INK, NOTE, GRID, EDGE = "#162f44", "#456174", "#dbe5e9", "#98aeb9"
FINE, LIGHT, COARSE = "#006c70", "#dcf2ef", "#c04d1c"
DASH = "7 5"


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(s for s in f if not s.startswith("#")))


def contours(x, z, a):
    """March at 0.5 between centres, extending wall-adjacent values to the wall."""
    def centres(edges):
        return [edges[0]] + [(l+r)/2 for l,r in zip(edges,edges[1:])] + [edges[-1]]

    x, z = centres(x), centres(z)
    nx, nz = len(x)-2, len(z)-2
    values = []
    for k in range(nz):
        row = [v-.5 for v in a[k*nx:(k+1)*nx]]
        values.append(row[:1] + row + row[-1:])
    values = values[:1] + values + values[-1:]
    # The shared edge, rather than a rounded crossing coordinate, identifies a vertex.
    graph, xy = {}, {}
    for k in range(nz+1):
        for i in range(nx+1):
            v = values[k][i:i+2] + values[k+1][i:i+2][::-1]
            if min(v) >= 0 or max(v) < 0:
                continue
            corners = [(i,k), (i+1,k), (i+1,k+1), (i,k+1)]
            cut = []
            for j, (p,q) in enumerate(corners):
                l = (j+1) % 4
                if (v[j] >= 0) == (v[l] >= 0):
                    continue
                r,s = corners[l]
                u = v[j]/(v[j]-v[l])
                key = (min(p,r),min(q,s),q == s)
                xy[key] = x[p]+u*(x[r]-x[p]), z[q]+u*(z[s]-z[q])
                cut.append(key)
            # Asymptotic decider for bilinear saddles.
            if len(cut) == 4 and v[0]*v[2] < v[1]*v[3]:
                cut = cut[1:] + cut[:1]
            for p,q in zip(cut[::2],cut[1::2]):
                graph.setdefault(p,[]).append(q)
                graph.setdefault(q,[]).append(p)
    paths = []
    for first in sorted(graph, key=lambda p: len(graph[p])):
        if first not in graph:
            continue
        path = [xy[first]]
        prev, p = None, first
        while p in graph:
            nxt = next((q for q in graph.pop(p) if q != prev), None)
            if nxt is None:
                break
            path.append(xy[nxt])
            prev,p = p,nxt
        paths.append(path)
    return paths


class Run:
    def __init__(self, path, name, nx, nz, end):
        self.path = path
        s = self.info = json.loads((path/"status.json").read_text())
        check((s["name"],s["status"],s["shape"],s["device"],s["precision"],s["time"]) ==
              (name,"complete",[nx,1,nz],"cpu","double",end) and not s["axisymmetric"],
              f"unexpected run {path}")
        self.history = rows(path/"history.csv")
        check(len(self.history) == s["steps"]+1 and float(self.history[-1]["time"]) == end,
              f"incomplete history in {path}")
        self.drift = s["max_abs_balance1"]/s["initial_volume1"]
        check(0 <= self.drift < 1e-6 and s["alpha_min"] >= 0 and s["alpha_max"] <= 1,
              f"phase budget or fraction bounds failed in {path}")
        self.axis = json.loads((path/"axes.json").read_text())
        self.frames = {}
        for f in sorted(path.glob("fields_*.json")):
            m = json.loads(f.read_text())
            self.frames[round(m["time"],8)] = (f.with_suffix(".bin"),m)
        print(f"{name} {nx} × {nz}  peak relative volume balance {self.drift:.3g}")

    def at(self, time):
        f,m = self.frames[time]
        nx,_,nz = self.info["shape"]
        check(m["shape"] == [7,nz,1,nx] and m["dtype"] == "<f4" and m["variables"][0] == "alpha1"
              and m["layout"] == "variable,k,j,i" and f.stat().st_size == 7*nx*nz*4, f"bad layout {f}")
        a = array("f")
        with f.open("rb") as fd:
            a.fromfile(fd,nx*nz)
        if sys.byteorder != "little":
            a.byteswap()
        x,y,z = (self.axis[d] for d in "xyz")
        weights = [c*(x[j%nx+1]-x[j%nx])*(z[j//nx+1]-z[j//nx]) for j,c in enumerate(a)]
        area = math.fsum(weights)
        vol = area*(y[1]-y[0])
        xc = math.fsum(w*(x[j%nx]+x[j%nx+1])*.5 for j,w in enumerate(weights))/area
        zc = math.fsum(w*(z[j//nx]+z[j//nx+1])*.5 for j,w in enumerate(weights))/area
        sample = self.history[m["step"]]
        check(abs(float(sample["time"])-time)<1e-8 and math.isclose(vol,float(sample["volume1"]),rel_tol=1e-6)
              and math.isclose(zc,float(sample["centroid_z"]),rel_tol=1e-6), f"field disagrees with history {f}")
        paths = contours(x,z,a)
        check(paths, f"no 0.5 contour in {f}")
        detail = ""
        if len(paths) > 1:
            def enclosed(line):
                return abs(math.fsum((q-x)*(z+r) for (x,z),(q,r) in zip(line,line[1:])))/2
            small = sum(p[0] == p[-1] and enclosed(p) < self.info["h_min"]**2 for p in paths)
            detail = f"   {small} enclosing less than one cell"
        print(f"  {time:.3f} s   {len(paths)} contour(s){detail}   phase area {area:.9g} m²")
        return paths,(xc,zc)

    def travel(self, stations):
        h = [(float(row["time"]),float(row["front_x"])) for row in self.history]
        def crossing(x):
            for (t,a),(u,b) in zip(h,h[1:]):
                if a < x <= b:
                    return t+(x-a)*(u-t)/(b-a)
            raise ValueError(f"no crossing at {x} m")
        times = [crossing(x) for x in stations]
        return [(t-times[0])*1000 for t in times]


class Figure:
    """Fixed-size vector graphics. All text is escaped and styles are local."""
    def __init__(self, title, description, height):
        self.parts = [f'<svg xmlns="http://www.w3.org/2000/svg" preserveAspectRatio="xMidYMid meet" '
                      f'viewBox="0 0 1220 {height}" role="img" aria-labelledby="title desc">',
                      f'<title id="title">{escape(title)}</title><desc id="desc">{escape(description)}</desc>',
                      f'<rect width="1220" height="{height}" fill="white"/>',
                      '<g font-family="Arial, Helvetica, sans-serif" stroke-linejoin="round">']
        self.text(42,53,title,32,INK,700)
        self.path([(42,111),(1178,111)],EDGE,1)

    def text(self,x,y,label,size=16,color=NOTE,weight=400,anchor="start",vertical=False):
        rot = f' transform="rotate(-90 {x} {y})"' if vertical else ""
        self.parts.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" '
                          f'font-weight="{weight}" text-anchor="{anchor}"{rot}>{escape(str(label))}</text>')

    def path(self,points,color,width=2,dash="",fill="none"):
        self.paths([points],color,width,dash,fill)

    def paths(self,lines,color,width,dash,fill):
        d = "".join("M"+" ".join(f"{x:.2f},{y:.2f}" for x,y in line) for line in lines)
        style = f' stroke-dasharray="{dash}"' if dash else ""
        self.parts.append(f'<path d="{d}" fill-rule="evenodd" fill="{fill}" stroke="{color}" stroke-width="{width}"{style}/>')

    def dot(self,x,y,r,color):
        self.parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}"/>')

    def key(self,x,y,label,color,dash=""):
        self.path([(x,y-5),(x+45,y-5)],color,3,dash)
        self.text(x+56,y,label,17,INK)

    def axes(self,x,y,w,h,xlim,ylim,xticks,yticks,xlabel,ylabel,labels=True):
        def point(a,b):
            return x+w*(a-xlim[0])/(xlim[1]-xlim[0]), y+h*(ylim[1]-b)/(ylim[1]-ylim[0])
        for t in xticks:
            i,_ = point(t,0)
            self.path([(i,y),(i,y+h)],GRID,1)
            if xlabel:
                self.text(i,y+h+23,f"{t:g}",15,anchor="middle")
        for t in yticks:
            _,j = point(0,t)
            self.path([(x,j),(x+w,j)],EDGE if t == 0 else GRID,1.4 if t == 0 else 1)
            if labels:
                self.text(x-12,j+5,f"{t:g}".replace("-","−"),15,anchor="end")
        self.path([(x,y),(x,y+h),(x+w,y+h)],EDGE,1.2)
        if xlabel:
            self.text(x+w/2,y+h+48,xlabel,16,INK,600,"middle")
        if ylabel:
            self.text(x-52,y+h/2,ylabel,16,INK,600,"middle",True)
        return point

    def save(self,path):
        path.write_text("\n".join(self.parts+["</g></svg>",""]),encoding="utf-8")

    def budget(self,drift):
        mantissa,exp = f"{drift:.2e}".split("e")
        power = str(int(exp)).translate(str.maketrans("-0123456789","⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
        self.text(1178,899,f"Peak relative volume error   {mantissa} × 10{power}",16,NOTE,600,"end")


def bubbles(one,two):
    f = Figure("Rising bubbles at two density ratios",
               "Hysing cases 1 and 2. Each panel overlays a fine solid and a coarse dashed gas contour.",925)
    f.text(43,86,"Hysing benchmark     /     Gas fraction = 0.5     /     Equal scales in x and z",17)
    f.key(776,48,"128 × 256    fine",FINE)
    f.key(776,82,"32 × 64    coarse",COARSE,DASH)
    f.dot(1015,43,4.5,FINE)
    f.text(1030,48,"Fine centroid",17,INK)
    f.text(1011,82,"CPU double",17)
    drift = 0
    for n,folder in enumerate([one,two],1):
        coarse = Run(folder/"coarse",f"hysing{n}",32,64,3)
        fine = Run(folder/"fine",f"hysing{n}",128,256,3)
        drift = max(drift,coarse.drift,fine.drift)
        top = 179+327*(n-1)
        rho = [v["rho"] for v in fine.info["fluids"]]
        f.text(42,top+37,f"Case {n}",25,INK,700)
        f.text(42,top+76,"Density ratio",16)
        f.text(42,top+102,f"{rho[1]/rho[0]:g} ∶ 1",22,INK,600)
        f.text(42,top+142,"Surface tension",16)
        f.text(42,top+168,f"{fine.info['sigma']:g} N/m",21,INK,600)
        f.text(42,top+209,"Final centroid z",16)
        for j,run in enumerate((fine,coarse)):
            f.text(42,top+236+24*j,f"{float(run.history[-1]['centroid_z']):.4f} m",18,(FINE,COARSE)[j],600)
            f.text(124,top+236+24*j,("fine","coarse")[j],14)
        for col,t in enumerate((1.,2.25,3.)):
            left=250+320*col
            if n == 1:
                f.text(left+144,155,f"t = {t:.2f} s",20,INK,600,"middle")
            p = f.axes(left,top,288,288,(0,1),(.4,1.4),[0,.25,.5,.75,1],[.4,.6,.8,1,1.2,1.4],
                       "x (m)" if n == 2 else "", "z (m)" if col == 0 else "", col == 0)
            for run,color,dash,fill in [(fine,FINE,"",LIGHT),(coarse,COARSE,DASH,"none")]:
                paths,ctr = run.at(t)
                if run is fine:
                    centroid = ctr
                for path in paths:
                    check(path[0]==path[-1] and all(.4 <= z <= 1.4 for x,z in path),"bubble clipped or open")
                f.paths([[p(x,z) for x,z in path] for path in paths],color,2.6 if run is fine else 2.1,dash,fill)
            f.dot(*p(*centroid),4.5,FINE)
    f.path([(42,865),(1178,865)],EDGE,1)
    f.text(42,899,"Unfiltered contours retain thin necks and detached regions. Small fragments depend on mesh spacing.",16,INK)
    f.budget(drift)
    return f


def dam(folder):
    coarse = Run(folder/"coarse-cpu","dambreak",96,32,.25)
    medium = Run(folder/"medium-cpu","dambreak",192,64,.25)
    data = rows(ROOT/"data/dambreak.csv")
    x = [float(r["x_m"]) for r in data]
    ref = [1000*float(r["travel_s"]) for r in data]
    cm,mm = coarse.travel(x),medium.travel(x)
    f = Figure("Water front after a dam release",
               "Computed free surfaces above travel times and signed errors relative to the Martin and Moyce experiment.",924)
    f.text(43,86,"Water in air     /     Initial column 57.15 × 57.15 mm     /     CPU double",17)
    f.text(1178,53,"Martin & Moyce (1952)",21,INK,600,"end")
    f.text(1178,86,"Table 1     /     Mean front arrivals",17,anchor="end")
    f.text(42,147,"A    Free surface after release",21,INK,700)
    f.text(1178,147,"192 × 64 cells     /     Water fraction = 0.5     /     Equal scales",16,anchor="end")
    p = f.axes(100,175,1060,260,(0,265),(0,65),range(0,251,50),range(0,61,15),"x (mm)","z (mm)")
    for t,color,h in [(200,FINE,32),(150,"#145d94",36),(100,"#326399",40),(50,"#635794",45),(0,"#664478",61)]:
        paths,_ = medium.at(t/1000)
        check(len(paths)==1,"unexpected disconnected water front")
        line = [(x*1000,z*1000) for x,z in paths[0]]
        if line[0][0] > line[-1][0]:
            line.reverse()
        check(line[0][0]==0 and line[-1][1]==0 and max(x for x,z in line)<265,"unexpected bed front")
        if t == 200:
            f.path([p(x,z) for x,z in line]+[p(0,0)],"none",0,fill=LIGHT)
        f.path([p(x,z) for x,z in line],color,3)
        tip = max(x for x,z in line)
        a,b = min(line,key=lambda pair: abs(pair[0]-(tip-5)) if t else abs(pair[1]-54))
        i,j = p(a,b)
        u,v = p(tip+(10 if t==0 else 0),h)
        f.path([(i,j),(u-6,v+7)],color,1.2)
        f.dot(i,j,3,color)
        f.text(u,v,f"{t} ms",17,color,700,"start" if t==0 else "middle")
    f.text(42,531,"B    Travel from x = 82.296 mm",21,INK,700)
    f.text(652,531,"C    Computed minus measured",21,INK,700)
    f.dot(393,525,4,INK)
    f.text(406,531,"Measured mean",16,INK)
    f.key(655,564,"192 × 64",FINE)
    f.key(845,564,"96 × 32",COARSE,DASH)
    f.text(42,564,"Each curve starts at its own first crossing of the anchor.",16)
    for k in (0,1):
        p = f.axes(100+610*k,590,450,205,(76,242),(-16,4) if k else (0,160),range(80,241,40),
                   range(-16,5,4) if k else range(0,161,40),"Station x (mm)","Error (ms)" if k else "Travel time (ms)")
        for times,color,dash in [(mm,FINE,""),(cm,COARSE,DASH)]:
            samples = [p(1000*a,b-c if k else b) for a,b,c in zip(x,times,ref)]
            f.path(samples,color,2.7,dash)
            if k and times is mm:
                for i,j in samples:
                    f.dot(i,j,4.4,FINE)
                i,j = samples[-1]
                f.text(i-9,j+22,f"{times[-1]-ref[-1]:+.2f} ms".replace("-","−"),16,FINE,700,"end")
        if not k:
            for a,b in zip(x,ref):
                f.dot(*p(a*1000,b),4.5,INK)
    f.path([(42,865),(1178,865)],EDGE,1)
    f.text(42,899,f"Last station    /    {mm[-1]:.2f} ms on 192 × 64    •    {ref[-1]:.2f} ms measured",17,INK,600)
    f.budget(max(coarse.drift,medium.drift))
    return f


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for case in ("hysing1","hysing2"):
        parser.add_argument("--"+case,type=Path,default=ROOT/"runs"/case/"series")
    parser.add_argument("--dam",type=Path,help="dam-break batch directory (defaults to the newest complete CPU pair)")
    parser.add_argument("--out",type=Path,default=ROOT/"docs/results")
    options = parser.parse_args()
    batch = options.dam
    if not batch:
        def complete(status):
            return status.is_file() and json.loads(status.read_text()).get("status") == "complete"
        pairs = [p for p in sorted((ROOT/"runs/dambreak").glob("20*"))
                 if all(complete(p/r/"status.json") for r in ("coarse-cpu","medium-cpu"))]
        check(pairs,"no dam-break CPU runs found")
        batch = pairs[-1]
    print(f"Inputs: {options.hysing1}, {options.hysing2}, {batch}")
    a,b = bubbles(options.hysing1,options.hysing2),dam(batch)
    options.out.mkdir(parents=True,exist_ok=True)
    a.save(options.out/"bubble-shapes.svg")
    b.save(options.out/"dam-front.svg")


if __name__ == "__main__":
    try:
        main()
    except (OSError,EOFError,KeyError,IndexError,ValueError) as exc:
        sys.exit(f"Interface figures failed: {exc}")
