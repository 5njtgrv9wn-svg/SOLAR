#!/usr/bin/env python3
"""Plan SOLAR array memory without loading a 3-D mesh or running the solver.

Use --grid DIR for a generated mesh or --shape NX NY NZ for a proposed box.
The result counts live array allocations. See docs/research/15-memory.md for
the assumptions, validation and limitations of the model.
"""
import argparse
from array import array
from collections import Counter
from itertools import product
import json
from math import isfinite, prod
import os
from pathlib import Path
import struct
import sys

GIB = 1024 ** 3
SOLAR = Path(__file__).resolve().parents[2]
SHEAR = {"power_law", "carreau_yasuda", "cross", "herschel_bulkley", "casson"}


def require(cond, message):
    if not cond:
        raise ValueError(message)


def capacity(n):
    """libc++ push_back growth for vectors starting empty."""
    return 1 << (n - 1).bit_length() if n else 0


def padded(shape):
    return prod(n + 6 for n in shape)


def levels(shape):
    """Includes the finest level. See LowSpeed::hierarchy()."""
    while True:
        yield shape
        smaller = tuple(n // 2 if n > 3 and n % 2 == 0 else n for n in shape)
        if shape == smaller:
            return
        shape = smaller


def proposed(shape, splits, patches):
    require(all(0 < b <= n for n, b in zip(shape, splits)), "blocks must fit positive cell counts")
    require(prod(splits) <= 100000, "more than 100000 blocks")
    if patches is None:
        patches = 2 * sum(prod(splits) // b for b in splits)
    require(patches >= 0, "negative patch count")
    lengths = [[n // b + int(j < n % b) for j in range(b)] for n, b in zip(shape, splits)]
    return tuple(shape), list(product(*lengths)), patches


def read_grid(path, *, lines=None):
    """Read the PLOT3D block header and three 1-D axes per block.

    Union of line coordinates matches the aligned box assembled by grid.cpp.
    Skip most node triples. Full orthogonality and map checks belong to solar.
    """
    meta = json.loads((path / "grid.json").read_text())
    plot = path / "grid.x"
    axes = [set(), set(), set()]
    with plot.open("rb") as f:
        nb, = struct.unpack("<i", f.read(4))
        require(0 < nb <= 100000, "bad block count")
        nodes = [struct.unpack("<3i", f.read(12)) for _ in range(nb)]
        require(all(min(v) >= 2 and max(v) <= 10000000 and prod(v) <= 40000000 for v in nodes),
                "unsupported block extent")
        require(f.tell() + 24 * sum(map(prod, nodes)) == plot.stat().st_size, "grid.x size mismatch")
        for v in nodes:
            for d in range(3):
                start = f.tell()
                stride = 8 * prod(v[:d])
                if stride == 8:
                    axis = array("d")
                    axis.fromfile(f, v[d])
                    if sys.byteorder == "big":
                        axis.byteswap()
                else:
                    axis = array("d")
                    for j in range(v[d]):
                        f.seek(start + j * stride)
                        axis.append(struct.unpack("<d", f.read(8))[0])
                require(all(isfinite(x) and (i == 0 or axis[i-1] < x) for i, x in enumerate(axis)),
                        "grid axes must increase")
                axes[d].update(axis)
                f.seek(start + 8 * prod(v))
    blocks = [tuple(n-1 for n in b) for b in nodes]
    require([prod(b) for b in blocks] == meta["cells_per_block"]
            and sum(map(prod, blocks)) == meta["cells_total"], "grid.json counts disagree with grid.x")
    if lines is not None:
        lines.update({d: sorted(a) for d,a in zip("xyz", axes)})
    return tuple(len(a)-1 for a in axes), blocks, len(meta["names"])


def material_tables(case, database, counts):
    """The adaptive isothermal table has at most 4097 samples per phase."""
    if counts is not None:
        require(all(0 <= v <= 4097 for v in counts), "invalid shear sample count")
        return counts
    samples = [0, 0]
    for i, fluid in enumerate(case.get("fluids", [])):
        if "mu" in case.get("overrides", {}).get(fluid, {}):
            continue
        record = json.loads((database / "fluids" / (fluid + ".json")).read_text())
        if record["properties"]["viscosity"]["model"] in SHEAR:
            samples[i] = 4097
    return samples


def mesh_arrays(blocks, patches, flags, shear):
    # Vectors of appended node coordinates retain capacity after unique().
    nodes = [tuple(n+1 for n in b) for b in blocks]
    global_cap = [capacity(sum(v)) for v in zip(*nodes)]
    lines = 8 * sum(global_cap)
    local = 8 * sum(capacity(n) for b in nodes for n in b)
    bricks = 104 * len(nodes)  # Brick on arm64 with 24-byte std::vector
    largest = 8 * max(map(prod, nodes))
    # An axis and its old allocation temporarily overlap during growth.
    growth = 8 * max(global_cap) // 2
    patch_bytes = 64 * capacity(1+patches)
    common = {"host_flags": flags, "host_axes": lines, "host_patch_table": patch_bytes,
              "host_shear_tables": 8 * sum(shear)}
    reads = {"brick_headers": bricks, "block_axes": local, "host_axes": lines,
             "largest_coordinate": largest, "axis_growth_bound": growth,
             "host_shear_tables": common["host_shear_tables"]}
    mapping = dict(common, brick_headers=bricks, block_axes=local, coverage_mask=flags//4,
                   patch_growth_bound=patch_bytes//2 if patches else 0)
    return common, reads, mapping


def low_buffers(shape, real, patches, samples):
    n = padded(shape)
    dirs = 2 if shape[1] == 1 else 3
    mg = [{"shape": v, "padded": padded(v), "bytes": 7 * real * padded(v)}
          for v in levels(shape)]
    # Counts of actual allocations, including 16-byte dummy bindings.
    a = {"scalar_fields": 13 * real * n, "velocity": 3 * real * n,
         "vector_work": 7 * dirs * real * n, "grid_flags": 4 * n,
         "patch_table": 8 * (patches+1) * real, "geometry": 8 * (max(shape)+6) * real,
         "shear_tables": sum(max(16, real * k) for k in samples),
         "row_reductions": 6 * shape[1] * shape[2] * real,
         "pressure_hierarchy": sum(v["bytes"] for v in mg)}
    return n, a, mg


def shock_buffers(shape, real):
    dirs = sum(n > 1 for n in shape)
    n = prod(v + 4 if v > 1 else 1 for v in shape)
    rows = ((shape[0]+31)//32) * shape[1] * shape[2]
    a = {"states": 21 * n * real, "primitives": 8 * n * real,
         "axis_fluxes": 9 * dirs * n * real, "stage_tests": 6 * n * real,
         "halo_map": 4 * n, "row_reductions": 16 * rows * real}
    return n, a, []


def estimate(shape, blocks, patches, mode, device, precision, axis=False, samples=(0, 0),
             has_regions=True, vortex=False, stiff=False):
    require(precision in ("single", "double") and device in ("cpu", "gpu"), "invalid backend")
    require(device == "cpu" or precision == "single", "Metal requires single precision")
    require(mode in ("compressible", "lowspeed", "transport"), "invalid mode")
    require(not axis or (shape[1] == 1 and mode != "compressible"), "axisymmetry needs a low-speed x-z plane")
    shock = mode == "compressible"
    n, box, p = sum(map(prod, blocks)), prod(shape), padded(shape)
    require(0 < n <= box and max(shape) < 10000000, "invalid assembled geometry")
    require(max(prod(x+1 for x in b) for b in blocks) <= 40000000, "PLOT3D block exceeds 40M nodes")
    require(not shock or (shape[0] > 1 and (shape[2] > 1 or shape[1] == 1) and box == n),
            "HLLC needs a full fluid box along x, x-z or x-y-z with nx>1")
    require(not stiff or (shock and precision == "double"), "stiffened gas needs CPU double HLLC")
    real = 4 if precision == "single" else 8
    common, reads, mapping = mesh_arrays(blocks, patches, 4*p, samples)
    h = sum(common.values())
    fields = (7 if shock else 5) * 8 * p
    stages = {"mesh_coordinates_bound": sum(reads.values()), "mesh_mapping_bound": sum(mapping.values())}
    peaks = {"snapshot": 4 * box}
    if shock:
        compact, buffers, mg = shock_buffers(shape, real)
        # Temporary Config takes a copy of Setup before host Fields exist.
        peaks["config_copy"] = 4 * p + 8 * sum(v+1 for v in shape) + 64 * (1+patches)
        peaks["initial_weights"] = 8 * p * (1 + int(has_regions))
        if stiff:
            # Bad-cell list and 12-ring patch. Allow simultaneous old/new vector storage.
            dim = sum(x > 1 for x in shape)
            ring = sum(sum(map(abs, delta)) <= 12 for delta in product(range(-12, 13), repeat=dim))
            peaks["patch_lists_bound"] = 6 * (capacity(box) + capacity(min(box, ring)))
    else:
        compact, buffers, mg = low_buffers(shape, real, patches, samples)
        # measure() calls perimeter() when both phases are present. Its
        # filtered alpha plane is released before write_frame() is called.
        if not axis and shape[1] == 1 and min(shape[0], shape[2]) >= 3:
            peaks["perimeter_bound"] = 8 * box
        if vortex:
            peaks["vortex_axes"] = 8 * (shape[0]+shape[2]+2)
    backend = sum(buffers.values())
    steady = h + fields + backend
    stages["resident"] = steady
    for key, size in peaks.items():
        stages[key] = steady + size - (fields if key == "config_copy" else 0)
    high = max(stages.values())
    return {"mode": mode, "device": device, "precision": precision, "axisymmetric": axis,
            "shape": shape, "blocks": len(blocks), "patches": patches,
            "block_shapes": [{"cells_xyz": v, "count": k} for v, k in sorted(Counter(blocks).items())],
            "fluid_cells": n, "box_cells": box, "masked_cells": box-n, "padded_cells": p,
            "backend_cells": compact, "padded_limit_ok": p <= 40000000,
            "shear_samples": samples, "pressure_levels": mg,
            "mesh_read_bytes": reads, "mesh_map_bytes": mapping,
            "driver_bytes": dict(common, host_state=fields), "backend_bytes": buffers,
            "transient_bytes": peaks, "live_bytes_by_stage": stages,
            "backend_total_bytes": backend, "resident_bytes": steady,
            "resident_gib_per_million_fluid_cells": steady / GIB * 1e6 / n,
            "peak_stage": max(stages, key=stages.get), "peak_array_bytes": high,
            "peak_gib": high / GIB, "gib_per_million_fluid_cells": high / GIB * 1e6 / n}


def report(r):
    def show(label, value):
        print(f"  {label:30} {value:16,d} B   {value/GIB:10.5f} GiB")

    print(f"SOLAR {r['mode']}  {r['device']} {r['precision']}  {r['shape']}  "
          f"{r['blocks']} blocks  {r['patches']} patches" + ("  axisymmetric" if r["axisymmetric"] else ""))
    print(f"Fluid {r['fluid_cells']:,}  box {r['box_cells']:,}  host padded {r['padded_cells']:,}  "
          f"backend padded {r['backend_cells']:,}")
    if not r["padded_limit_ok"]:
        print("UNSUPPORTED   driver/grid.cpp rejects more than 40,000,000 padded cells")
    for group, key in (("Driver arrays", "driver_bytes"), ("Solver buffers", "backend_bytes")):
        print(group)
        for label, value in r[key].items():
            show(label, value)
    if r["pressure_levels"]:
        print("  Pressure grids    " + "  ".join("x".join(map(str, v["shape"])) for v in r["pressure_levels"]))
    print("Live array totals by stage (overlap already accounted for)")
    for label, value in r["live_bytes_by_stage"].items():
        show(label, value)
    print(f"Resident arrays {r['resident_bytes']/GIB:.4f} GiB  "
          f"({r['resident_gib_per_million_fluid_cells']:.4f} GiB per million fluid cells at this shape)")
    print(f"Peak arrays {r['peak_gib']:.4f} GiB during {r['peak_stage']}  "
          f"({r['gib_per_million_fluid_cells']:.4f} GiB per million fluid cells at this shape)")
    print("Allow additional memory for macOS, libraries, thread stacks, allocators and Metal.")


def check():
    require(list(levels((8, 1, 6))) == [(8, 1, 6), (4, 1, 3), (2, 1, 3)], "pressure hierarchy")
    g = proposed((8, 1, 6), (2, 1, 1), None)
    a = estimate(*g, "lowspeed", "cpu", "double", axis=True)
    require(a["padded_cells"] == 1176 and a["fluid_cells"] == 48 and a["patches"] == 10, "padding")
    low = 8*(30*1176 + 7*(1176+630+504) + 8*14 + 6*6 + 8*11) + 4*1176 + 32
    require(a["backend_total_bytes"] == low and a["peak_array_bytes"] == a["resident_bytes"]+192,
            "low speed allocation")
    planar = estimate(*g, "transport", "cpu", "double")
    require(planar["peak_array_bytes"] == a["resident_bytes"]+384 and
            planar["peak_stage"] == "perimeter_bound", "planar diagnostic")
    b = estimate(*g, "compressible", "gpu", "single")
    shock = 4*((21+8+18+6+1)*120 + 16*6)
    require(b["backend_total_bytes"] == shock and b["peak_array_bytes"] == b["resident_bytes"]+1176*16,
            "shock allocation")
    c = estimate(*proposed((33, 1, 1), (1, 1, 1), 6), "compressible", "cpu", "double")
    require(c["backend_cells"] == 37 and c["backend_bytes"]["row_reductions"] == 256, "1D compaction")
    d = estimate(*proposed((10, 8, 5), (1, 1, 1), 6), "lowspeed", "cpu", "single")
    require(d["backend_bytes"]["vector_work"] == 4*21*16*14*11, "3D vector work")
    e = estimate((10, 8, 5), [(10, 8, 4), (5, 8, 1)], 9, "lowspeed", "cpu", "single")
    require(e["masked_cells"] == 40 and e["backend_cells"] == d["backend_cells"] and
            e["transient_bytes"]["snapshot"] == 1600, "masked box")
    print("PASS   pressure hierarchy, planar diagnostics, axisymmetry, masks, split blocks, HLLC and 3D arrays")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--grid", type=Path, help="directory containing grid.json and grid.x")
    group.add_argument("--shape", type=int, nargs=3, metavar=("NX", "NY", "NZ"), help="unmasked cell box")
    group.add_argument("--self-check", action="store_true")
    ap.add_argument("--blocks", type=int, nargs=3, metavar=("BX", "BY", "BZ"), help="Cartesian splits with --shape")
    ap.add_argument("--patches", type=int, help="named boundary rows for --shape, defaults to all outer block faces")
    ap.add_argument("--case", type=Path)
    ap.add_argument("--mode", choices=("lowspeed", "transport", "compressible"))
    ap.add_argument("--axisymmetric", action="store_true")
    ap.add_argument("--device", choices=("cpu", "gpu"), default="cpu")
    ap.add_argument("--precision", choices=("single", "double"))
    ap.add_argument("--stiffened", action="store_true", help="allow for pressure correction lists")
    ap.add_argument("--database", type=Path, default=Path(os.getenv("SOLAR_FLUIDS") or SOLAR / "fluids/data"))
    ap.add_argument("--shear-samples", type=int, nargs=2, metavar=("N1", "N2"),
                    help="override the 4097-entry upper bound used for each shear law")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()
    if args.self_check:
        check()
        return
    case = json.loads(args.case.read_text()) if args.case else {}
    mode = "transport" if case.get("transport_only") else case.get("mode")
    require(not mode or not args.mode or args.mode == mode, "case and --mode disagree")
    mode = args.mode or mode or "lowspeed"
    precision = args.precision or ("single" if args.device == "gpu" else "double")
    if args.grid:
        require(args.blocks is None and args.patches is None, "use --blocks and --patches only with --shape")
        geometry = read_grid(args.grid)
        meta = json.loads((args.grid / "grid.json").read_text())
        require(not case or meta["geometry"] == case["grid"], "case and grid geometry differ")
    else:
        geometry = proposed(args.shape, args.blocks or (1, 1, 1), args.patches)
    stiff = args.stiffened
    samples = (0, 0)
    if mode == "compressible":
        require(args.shear_samples is None, "HLLC has no shear tables")
        for name in case.get("fluids", []):
            eos = case.get("eos", {}).get(name)
            if eos is None:
                record = json.loads((args.database / "fluids" / (name + ".json")).read_text())
                eos = record.get("eos", {})
            stiff |= eos.get("p_inf", 0) > 0
    else:
        samples = material_tables(case, args.database, args.shear_samples)
    result = estimate(*geometry, mode, args.device, precision, args.axisymmetric or case.get("axisymmetric", False),
                      samples, bool(case.get("initial", {}).get("regions", True)), case.get("vortex_period", 0) > 0, stiff)
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        report(result)
    if not result["padded_limit_ok"]:
        sys.exit(2)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError, TypeError, IndexError, EOFError, struct.error) as exc:
        sys.exit(f"memory: {exc}")
