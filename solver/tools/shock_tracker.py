#!/usr/bin/env python3
"""Score the Mach 1.22 helium cylinder from axial pressure and helium fraction.

Use the solver output directory or call analyze(x_faces, samples, impact_s).
Samples are chronological (time_s, p_Pa, alpha_helium) with one value per cell.
The experiment supplies speeds only. Extraction choices, sensitivity tests and
the required sampling schedule are in docs/research/03-compressible.md.
"""
import argparse
import csv
import io
import json
from math import isfinite
from pathlib import Path
import struct
import sys


REF = Path(__file__).resolve().parents[2] / "data" / "shock_bubble.csv"
P0, P2, CORE = 101325., 159060., .95
LEVELS = (.25, .5, .75)
MAX_DT = 4e-6
EPS = 1e-12


def crossing(x, q, i, level):
    """Linear interpolation between cell centers i-1 and i."""
    return x[i-1] + (x[i] - x[i-1]) * (level - q[i-1]) / (q[i] - q[i-1])


def interfaces(x, alpha, level):
    """Downstream and upstream/jet. Require a unique resolved helium interval."""
    if max(alpha[0], alpha[-1]) >= level:
        return None, None
    intervals = []
    for i in range(1, len(x)):
        if alpha[i-1] < level <= alpha[i]:
            start = i
        elif alpha[i-1] >= level > alpha[i] and i - start >= 2:
            intervals.append((crossing(x, alpha, start, level), crossing(x, alpha, i, level)))
    return intervals[0] if len(intervals) == 1 else (None, None)


def front(x, p):
    """Find the first sustained compression from the undisturbed left end.

    Read the fractional rise at the first front. Later diffracted or reflected
    pulses may have larger pressure gradients than the leading wave.
    """
    gate = 0.015 * P0
    missing = (None,) * len(LEVELS)
    if abs(p[0] - P0) >= gate:
        return missing
    first = next((i for i in range(1, len(x)-1)
                  if min(p[i], p[i+1]) > P0 + gate), None)
    if first is None:
        return missing
    end = first
    width = max(.0015, 4 * (x[first] - x[first-1]))
    while end+1 < len(x) and x[end] - x[first] < width and p[end+1] > p[end]:
        end += 1
    rise = p[end] - P0
    if rise < 4 * gate:
        return missing
    values = []
    for factor in LEVELS:
        level = P0 + factor * rise
        i = next((j for j in range(first, end+1) if p[j] >= level), None)
        if i is None or p[i-1] >= level:
            return missing
        values.append(crossing(x, p, i, level))
    return tuple(values)


def line(points):
    """Fit x(t) using every sample. Return signed speed, intercept and max residual."""
    mt = sum(t for t, x in points) / len(points)
    mx = sum(x for t, x in points) / len(points)
    speed = sum((t - mt) * (x - mx) for t, x in points) / sum((t - mt)**2 for t, x in points)
    b = mx - speed * mt
    return speed, b, max(abs(x - b - speed * t) for t, x in points)


def features(x, samples):
    rows = []
    for t, p, a in samples:
        if not isfinite(t) or (rows and t <= rows[-1][0]):
            raise ValueError("times must be finite and strictly increasing")
        if len(p) != len(x) or len(a) != len(x):
            raise ValueError("wrong centerline size")
        if not all(isfinite(v) and v > 0 for v in p) or not all(-1e-6 <= v <= 1+1e-6 for v in a):
            raise ValueError("nonphysical pressure or helium volume fraction")
        edges = [interfaces(x, a, f * CORE) for f in LEVELS]
        left, right = zip(*edges)
        rows.append((t, front(x, p), left, right))
    if not rows:
        raise ValueError("no snapshots")
    return rows


def estimate_impact(rows):
    # Initial upstream rim at the half-core crossing. Fit only the incoming wave.
    rim = rows[0][3][1]
    if rim is None:
        raise ValueError("initial helium interval unresolved")
    before = []
    for t, shock, _, _ in rows:
        if shock[1] is None or shock[1] <= rim + .002:
            break
        before.append((t, shock[1]))
    if len(before) < 5:
        raise ValueError("need pre-impact frames or --impact-s")
    u, b, _ = line(before)
    if u >= 0:
        raise ValueError("incident shock must travel left")
    return (rim - b) / u


def score(rows, impact, ref):
    name = ref["feature"]
    field = {"downstream": 2, "upstream": 3, "jet": 3}.get(name, 1)
    start, end = (1e-6 * float(ref[k]) for k in ("start_us", "end_us"))
    goal, error = (float(ref[k]) for k in ("speed_m_s", "error_m_s"))
    window = [(r[0]-impact, r[field]) for r in rows if start-EPS <= r[0]-impact <= end+EPS]
    issues = []
    out = dict(feature=name, target_m_s=goal, tolerance_m_s=error,
               samples=len(window), issues=issues)
    if (len(window) < 8 or window[0][0]-start > MAX_DT+EPS or end-window[-1][0] > MAX_DT+EPS
            or any(b[0]-a[0] > MAX_DT+EPS for a, b in zip(window, window[1:]))):
        issues.append("insufficient time coverage")
    if any(None in q for _, q in window):
        issues.append("unresolved front or ambiguous interface")
    if issues:
        return out
    fits = [line([(t, q[k]) for t, q in window]) for k in range(len(LEVELS))]
    speeds = [-u for u, _, _ in fits]  # positive only when traveling left
    duration = window[-1][0] - window[0][0]
    out.update(speed_m_s=speeds[1], level_speeds_m_s=speeds,
               max_residual_m=max(r for _, _, r in fits),
               measured_us=[1e6*window[0][0], 1e6*window[-1][0]],
               secant_m_s=(window[0][1][1] - window[-1][1][1]) / duration)
    if any(abs(v-goal) > error for v in speeds):
        issues.append("outside experimental band")
    if out["max_residual_m"] > error * duration:
        issues.append("position residual exceeds distance uncertainty")
    return out


def analyze(x_faces, samples, impact_s=None):
    """Return a JSON-ready report. SI units. The iterator is consumed once."""
    if (len(x_faces) < 6 or not all(map(isfinite, x_faces))
            or any(a >= b for a, b in zip(x_faces, x_faces[1:]))):
        raise ValueError("invalid x faces")
    x = [(a+b)/2 for a, b in zip(x_faces, x_faces[1:])]
    rows = features(x, samples)
    if impact_s is None:
        impact_s = estimate_impact(rows)
    if not isfinite(impact_s):
        raise ValueError("invalid impact time")
    with REF.open() as f:
        results = [score(rows, impact_s, ref) for ref in csv.DictReader(r for r in f if not r.startswith("#"))]
    if len(results) != 6:
        raise ValueError("incomplete reference")
    return dict(impact_s=impact_s, levels=LEVELS, results=results,
                passed=all(not r["issues"] for r in results))


def axial_rows(edges, center):
    """Nearest symmetry row on a half grid or interpolate across a full grid."""
    if not all(map(isfinite, edges)) or any(a >= b for a,b in zip(edges, edges[1:])):
        raise ValueError("invalid transverse faces")
    if not edges[0] <= center <= edges[-1]:
        raise ValueError("centerline outside transverse grid, set --center-m")
    x = [(a+b)/2 for a, b in zip(edges, edges[1:])]
    if center <= x[0]:
        return [(0, 1.)]
    if center >= x[-1]:
        return [(len(x)-1, 1.)]
    i = next(j for j in range(1, len(x)) if x[j] >= center)
    r = (center - x[i-1]) / (x[i] - x[i-1])
    return [(i-1, 1-r), (i, r)]


def centerline(stream, nx):
    """Stream one complete, index-ordered row for each recorded time."""
    raw = csv.reader(stream)
    if next(raw, None) != ["time", "i", "p", "alpha1"]:
        raise ValueError("unexpected centerline header")
    p, a = [], []
    for row in raw:
        t, i, pressure, helium = row
        if not p:
            time = float(t)
        if float(t) != time or int(i) != len(p):
            raise ValueError("incomplete or disordered centerline row")
        p.append(float(pressure))
        a.append(float(helium))
        if len(p) == nx:
            yield time, p, a
            p, a = [], []
    if p:
        raise ValueError("incomplete final centerline row")


def read_run(folder, center=0.):
    """Prefer a dense axial CSV, else read sparse slices of the full arrays."""
    axes = json.loads((folder / "axes.json").read_text())
    nx, ny, nz = (len(axes[k])-1 for k in "xyz")
    if min(ny, nz) != 1 or max(ny, nz) == 1:
        raise ValueError("expected a planar x-y or x-z simulation")
    rows = axial_rows(axes["z" if ny == 1 else "y"], center)

    def samples():
        trace = folder / "centerline.csv"
        if trace.exists():
            if rows != [(0, 1.)]:
                raise ValueError("centerline.csv requires the first row of a half grid")
            with trace.open(newline="") as stream:
                yield from centerline(stream, nx)
            return
        for path in sorted(folder.glob("fields_*.json")):
            meta = json.loads(path.read_text())
            names = meta["variables"]
            if (meta["shape"] != [len(names), nz, ny, nx] or meta["layout"] != "variable,k,j,i"
                    or meta["dtype"] != "<f4" or meta["axes"] != "axes.json"):
                raise ValueError("inconsistent metadata in " + path.name)
            if "fluids" in meta and meta["fluids"] != ["helium", "air"]:
                raise ValueError("expected helium then air")
            data = folder / meta["file"]
            if data.stat().st_size != len(names) * nx * ny * nz * 4:
                raise ValueError("wrong binary size for " + data.name)
            with data.open("rb") as f:
                def field(name):
                    values = [0.] * nx
                    for row, scale in rows:
                        f.seek(4 * nx * (names.index(name) * ny * nz + row))
                        raw = struct.unpack("<%df" % nx, f.read(nx * 4))
                        values = [a + scale*b for a, b in zip(values, raw)]
                    return values
                if "active" in names and min(field("active")) < 1-1e-6:
                    raise ValueError("inactive centerline cells")
                yield meta["time"], field("p"), field("alpha1")
    return axes["x"], samples()


def check():
    # Synthetic paths with a stronger secondary pulse and diffuse interfaces.
    faces = [i * .00025 for i in range(-560, 401)]
    x = [(l+r)/2 for l,r in zip(faces, faces[1:])]

    def ramp(dx):
        return min(1, max(0, .5 + dx/.001))

    def frames():
        for i in range(-64, 245, 2):
            t = 1e-6*i
            first = .025 - 420*t if i <= 0 else .025 - .05*t/52e-6
            if i > 52:
                first = -.025 - 390*(t - 52e-6)
            upstream = .025 - 170 * min(max(0, t), .0001) - 230 * max(0, t-.0001)
            downstream = -.025 - 145 * max(0, t-52e-6)
            a = [CORE * min(ramp(v-downstream), ramp(upstream-v)) for v in x]
            strength = P2 - P0 if i <= 0 else 18000
            p = [P0 + strength*ramp(v-first) + 60000*ramp(v-first-.015) for v in x]
            yield t+64e-6, p, a

    result = analyze(faces, frames())
    expected = (420, .05/52e-6, 390, 170, 145, 230)
    if not result["passed"] or any(abs(r["speed_m_s"]-v) > .01
                                   for r,v in zip(result["results"], expected)):
        raise AssertionError(result)
    if analyze(faces, list(frames())[::4])["passed"]:
        raise AssertionError("sparse outputs must fail")
    if interfaces(x[:8], [0, 1, 1, 0, 0, 1, 1, 0], .5) != (None, None):
        raise AssertionError("ambiguous interfaces")
    if front(x[:8], [P0, P0, P2, P0, P0, P0, P0, P0])[1] is not None:
        raise AssertionError("isolated pressure spike")
    raw = "time,i,p,alpha1\n0,0,101325,0\n0,1,159060,0\n"
    if list(centerline(io.StringIO(raw), 2)) != [(0, [P0, P2], [0, 0])]:
        raise AssertionError("centerline column order")
    try:
        list(centerline(io.StringIO(raw), 3))
    except ValueError:
        pass
    else:
        raise AssertionError("truncated centerline")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", nargs="?", type=Path)
    ap.add_argument("--impact-s", type=float, help="time of first shock contact in seconds")
    ap.add_argument("--center-m", type=float, default=0., help="transverse symmetry coordinate")
    ap.add_argument("--check", action="store_true", help="run synthetic tests only")
    args = ap.parse_args()
    if args.check:
        check()
        print("PASS: six synthetic tracks, sampling, ambiguity and isolated spike rejection")
        return 0
    if not args.run:
        ap.error("provide the run directory or --check")
    try:
        report = analyze(*read_run(args.run, args.center_m), impact_s=args.impact_s)
    except (ValueError, KeyError, OSError, TypeError, struct.error) as exc:
        ap.error(str(exc))
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
