"""C++ and Python must give the same values, and the 32-bit tables must be within 0.1%: test_same.py <dump>."""
import os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from fluids import api

lines, want = [], []
def add(kind, id_, prop, m, rho):
    lo, hi = m["T_range"]; shear = m["model"] in api.SHEAR
    for i in range(-1, 6):  # first and last lie outside the range, to test clamping
        T = lo + (hi - lo + 5) * i / 4
        for p in (101325.0, 2e7):
            for g in ((0.0, 0.01, 1.0, 300.0) if shear else (0.0,)):
                lines.append(f"{kind} {id_} {prop} {T!r} {p!r} {g!r}"); want.append((api.evaluate(m, T, p, g, rho), 1e-11))
    if kind == "fluid" and prop in ("viscosity", "density"):
        lines.append(f"table {id_} {prop} 0 0 0"); want.append((None, 1.0e-3))
for i in api.list_fluids():
    f = api.load(i)
    if f.eos:
        temperatures = (300., 350.) if i == "water" else (298.15, 373.15)
        for T in temperatures:
            if not f.eos.in_range(T): sys.exit(f"{i} EOS parity input outside its range")
            rho = f.eos.rho(101325, T)
            for prop, v in (("rho", rho), ("c", f.eos.sound_speed(101325, rho))):
                lines.append(f"eos {i} {prop} {T} 101325 0")
                want.append((v, 1e-11))
    for k, m in f.models.items(): add("fluid", i, k, m, f.models["density"])
for a, b in api.list_pairs(): add("pair", f"{a}__{b}", "surface_tension", api.pair(a, b).data["surface_tension"], None)
r = subprocess.run([sys.argv[1]], input="\n".join(lines) + "\n", capture_output=True, text=True)
got = [float(x) for x in r.stdout.split()]
if r.returncode or len(got) != len(want): sys.exit(f"{r.stderr}{len(got)} of {len(want)} values")
bad = [(l, g, w) for l, g, (w, tol) in zip(lines, got, want) if not (g <= tol if w is None else abs(g - w) <= tol * abs(w))]
for b in bad[:20]: print("differs:", *b)
print(f"{len(want)} values compared, {len(bad)} differ"); sys.exit(bool(bad))
