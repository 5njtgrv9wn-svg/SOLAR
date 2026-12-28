"""Tests of bin/box and bin/check: good grids must pass, damaged ones must be refused. Run by `make test`."""
import json, math, os, shutil, struct, subprocess, sys, tempfile

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bin")
ROOT = tempfile.mkdtemp(prefix="solar_box_")
done = failed = 0


def note(ok, what, out=""):
    global done, failed
    done += 1
    if not ok:
        failed += 1
        print("FAIL", what, out)


def run(tool, *args):
    r = subprocess.run([os.path.join(BIN, tool)] + [str(a) for a in args], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return r.returncode, r.stdout


def box(name, level, options):
    return run("box", name, level, ROOT, *options.split())


def good(name, options, cells, kind="uniform", levels=("coarse",)):
    code, out = box(name, "all" if len(levels) == 3 else levels[0], options)
    note(code == 0, name + " is made", out)
    for level, n in zip(levels, cells if isinstance(cells, tuple) else (cells,)):
        folder = os.path.join(ROOT, name, level)
        code, out = run("check", folder)
        note(code == 0, name + " passes the check", out)
        info = json.load(open(folder + "/grid.json"))
        note(info["cells_total"] == n and info["kind"] == kind, name + " cells and kind", str(info))
    return json.load(open(os.path.join(ROOT, name, levels[0], "grid.json")))


def refused(name, options, word, level="coarse"):
    code, out = box(name, level, options)
    note(code == 2 and word in out and not os.path.exists(os.path.join(ROOT, name, level, "grid.json")), name + " is refused", out)


def points(name, level="coarse"):
    raw = open(os.path.join(ROOT, name, level, "grid.x"), "rb").read()
    nb = struct.unpack_from("<i", raw)[0]
    dims = [struct.unpack_from("<3i", raw, 4 + 12 * b) for b in range(nb)]
    at, blocks = 4 + 12 * nb, []
    for d in dims:
        n = d[0] * d[1] * d[2]
        blocks.append([struct.unpack_from("<%dd" % n, raw, at + 8 * n * c) for c in range(3)])
        at += 24 * n
    return dims, blocks


try:
    # Good grids.
    good("tank", "--size 1 2 --cells 16 32 --side xmin=SLIP_WALL --side xmax=SLIP_WALL", (512, 2048, 8192), levels=("coarse", "medium", "fine"))
    dims, b = points("tank", "fine")
    note(dims == [(65, 2, 129)] and max(b[0][2]) == 2 and max(b[0][0]) == 1 and max(b[0][1]) == 1 / 64, "tank fine size", str(dims))
    good("cube", "--size 1 1 1 --cells 32 32 32 --blocks 2 1 2 --side xmin=PERIODIC", 32768)
    good("wrap", "--size 1 1 1 --cells 16 16 16 --side xmin=PERIODIC --side ymin=PERIODIC --side zmin=PERIODIC", 4096)
    info = good("pipe", "--size 0.01 0.04 --cells 16 64 --side xmin=AXIS:axis --side xmax=WALL:wall --side zmin=INFLOW:inlet --side zmax=OUTFLOW:outlet", 1024)
    note(info["names"] == ["axis", "wall", "front", "back", "inlet", "outlet"], "names", str(info["names"]))
    good("shifted", "--origin -0.5 0.1 --size 1 0.5 --cells 32 16 --blocks 2 1", 512)
    # Steps and obstacles.
    info = good("obstacle", "--size 0.64 0.64 --cells 80 80 --solid 0.32:0.36,0:0.08=post --side zmax=OPEN", 80 * 80 - 5 * 10)
    note(info["names"].count("post") == 3, "an obstacle on the floor has three faces", str(info["names"]))
    info = good("inside", "--size 1 1 1 --cells 16 16 16 --solid 0.25:0.5,0.25:0.5,0.25:0.5", 4096 - 64)
    note(info["names"].count("solid") == 6, "a solid inside has six faces", str(info["names"]))
    good("step", "--size 4 1 --cells 64 16 --solid 0:1,0:0.5=step", 1024 - 16 * 8)
    # Finer places.
    good("film", "--size 0.1 0.02 --cells 64 64 --at zmin=1e-4 --fine z=0.008:0.012:2e-4 --blocks 2 2", 4096, "stretched")
    dims, b = points("film")
    z = sorted(set(b[0][2]) | set(b[2][2]))
    h = [c - a for a, c in zip(z, z[1:])]
    note(len(h) == 64 and abs(h[0] / 1e-4 - 1) < 0.1, "first cell at the wall", str(h[0]))
    note(all(1.6e-4 < d < 2.02e-4 for a, d in zip(z, h) if a > 0.0081 and a + d < 0.0119), "cells in the fine band", str(h))
    note(max(max(p / q, q / p) for p, q in zip(h, h[1:])) < 1.13, "growth", str(h))
    good("flatcells", "--size 1 1 --cells 32 16", 512, "stretched")

    # Requests that make no sense.
    refused("odd", "--size 1 1 --cells 24 16", "divisible by 16")
    refused("few", "--size 1 1 --cells 16 16 --at zmin=1e-6", "too few cells")
    refused("offline", "--size 1 1 --cells 16 16 --solid 0.3:0.5,0:0.5", "grid line")
    refused("outside", "--size 1 1 --cells 16 16 --solid 0.5:1.5,0:0.5", "out of the box")
    refused("half", "--size 1 1 --cells 16 16 --side xmin=PERIODIC --side xmax=WALL", "PERIODIC")
    refused("onesided", "--size 1 1 --cells 16 16 --side xmin=PERIODIC --solid 0:0.25,0:0.25", "periodic")
    refused("axis", "--origin 1 0 --size 1 1 --cells 16 16 --side xmin=AXIS", "AXIS")
    refused("mixed", "--size 1 1 --cells 16 16 16", "2 numbers")
    refused("huge", "--size 1 1 1 --cells 256 256 256", "above the limit")
    refused("type", "--size 1 1 --cells 16 16 --side xmin=FOO", "unknown boundary")
    refused("nan", "--size 1 nan --cells 16 16", "not a number")

    # Damaged files.
    def damaged(name, base, change, word):
        folder = os.path.join(ROOT, name, "coarse")
        shutil.copytree(os.path.join(ROOT, base, "coarse"), folder)
        change(folder)
        code, out = run("check", folder)
        note(code != 0 and any(word in l for l in out.splitlines() if l.startswith("FAIL")), name + " is refused", out)

    def text(file, a, b):
        def change(folder):
            s = open(folder + "/" + file).read()
            assert a in s, a
            open(folder + "/" + file, "w").write(s.replace(a, b, 1))
        return change

    def move(n, by):  # adds to the n-th coordinate of the first block
        def change(folder):
            raw = bytearray(open(folder + "/grid.x", "rb").read())
            at = 4 + 12 * struct.unpack_from("<i", raw)[0] + 8 * n
            struct.pack_into("<d", raw, at, struct.unpack_from("<d", raw, at)[0] + by)
            open(folder + "/grid.x", "wb").write(raw)
        return change

    damaged("d_short", "tank", lambda f: open(f + "/grid.x", "r+b").truncate(5000), "too short")
    damaged("d_nan", "tank", move(20, float("nan")), "finite")
    damaged("d_moved", "tank", move(20, 0.001), "straight")
    damaged("d_folded", "tank", move(20, 0.2), "volumes")
    damaged("d_join", "cube", move(16, 1e-9), "joins")
    damaged("d_periodic", "wrap", move(16, 1e-6), "joins")
    damaged("d_uncovered", "tank", text("grid.nmf", "WALL 1 1 1 17", "WALL 1 1 1 16"), "covered")
    damaged("d_twice", "tank", text("grid.nmf", "SLIP_WALL 1 4", "SLIP_WALL 1 3"), "covered")
    damaged("d_type", "tank", text("grid.nmf", "SLIP_WALL", "SLIPPERY"), "unknown type")
    damaged("d_names", "tank", text("grid.json", '"left", ', ""), "names")
    damaged("d_kind", "flatcells", text("grid.json", "stretched", "uniform"), "uniform")
    damaged("d_cells", "tank", text("grid.json", '"cells_total": 512', '"cells_total": 513'), "cells")
finally:
    shutil.rmtree(ROOT)
print("%d of %d tests passed" % (done - failed, done))
sys.exit(1 if failed else 0)
