# Memory per million fluid cells

**[estimate]** A 100 × 100 × 100 box needs about **0.258 GiB** of peak arrays for single-precision low-speed flow and **0.351 GiB** for single-precision compressible flow. A 1000 × 1 × 1000 plane has the same million fluid cells. Its single-precision low-speed estimate rises to **1.363 GiB** because a one-cell y direction still occupies seven planes after padding.

## Plan a run

Use [memory.py](../../solver/tools/memory.py) from the project root with Python 3.9 or newer. The tool can estimate a proposed box without generating a mesh. For an existing mesh it reads the PLOT3D header, coordinate lines and grid metadata. It leaves full point, boundary and join validation to the mesh checker and solver.

```sh
python3 solver/tools/memory.py --shape 100 100 100 --device gpu
python3 solver/tools/memory.py --shape 1000 1 1000 --mode compressible --precision double
python3 solver/tools/memory.py --shape 650 1 89 --blocks 2 1 1 --case cases/shock_bubble.json --device gpu --json
python3 solver/tools/memory.py --self-check
```

For the generated shock-bubble grid, replace `--shape 650 1 89 --blocks 2 1 1` with `--grid grids/shock_bubble/coarse` if that directory contains the mesh. The tool derives the mode, pressure law, shear-table allowance and initial regions from `--case`. The CPU defaults to double precision and also accepts single. Metal uses single precision. A stiffened gas requires CPU double.

**[estimate]** Each row below uses a single filled block, six named outer faces, no shear tables and, for HLLC, at least one initial region. Each box contains 1,000,000 fluid cells. One GiB equals 2³⁰ bytes. The first column of numbers counts solver buffers alone. Resident arrays also include the driver's persistent data. Peak arrays include the largest simultaneous temporary allocation.

| Mode and box | Precision | Solver GiB | Resident GiB | Peak GiB |
|---|---|---:|---:|---:|
| Low speed, 100³ | Single | 0.205 | 0.254 | 0.258 |
| Low speed, 100³ | Double | 0.406 | 0.455 | 0.459 |
| HLLC, 100³ | Single | 0.266 | 0.333 | 0.351 |
| HLLC, 100³ | Double | 0.529 | 0.595 | 0.613 |
| Low speed, 1000 × 1 × 1000 | Single | 1.065 | 1.355 | 1.363 |
| Low speed, 1000 × 1 × 1000 | Double | 2.103 | 2.393 | 2.401 |
| HLLC, 1000 × 1 × 1000 | Single | 0.205 | 0.601 | 0.706 |
| HLLC, 1000 × 1 × 1000 | Double | 0.406 | 0.801 | 0.907 |

Recompute for the intended dimensions. For example, at 256³ the single-precision peak estimates are 3.889 GiB and 5.429 GiB, or 0.232 and 0.324 GiB per million cells. On a 16 GiB unified-memory Mac, macOS, other processes, the solver and Metal share that capacity. The estimates omit allocator and page rounding, thread stacks, runtime libraries, Metal compilation and command storage, input text and small control objects. They cannot guarantee a mesh will fit. Check memory pressure and leave room for these costs.

## What the model counts

**[estimate]** [The grid reader](../../solver/driver/grid.cpp) assembles one aligned box from the union of each block's coordinate lines. Let `B = nx ny nz` be its volume in cells, `C` the sum of fluid cells over the blocks and `P = (nx+6)(ny+6)(nz+6)`. Low-speed masked cells occupy storage across the whole box. Adjacent blocks share the same padded lattice. Dividing by `C` gives the cost per fluid cell, including masks and halos. The reader limits each PLOT3D block to 40 million nodes and the assembled box to 40 million padded cells. Even an HLLC line with 1,000,000 cells exceeds that second limit.

The driver retains one 32-bit flag per padded cell and five low-speed or seven compressible double fields, respectively `44P` or `60P` bytes including flags. These remain double on a single-precision run. Axes, patch rows and shear tables are separate. The loader temporarily holds local block axes and one coordinate component for one block at a time. Boundary mapping uses a byte per padded cell for coverage. The tool estimates vector capacities using Apple libc++ growth and reports conservative bounds for reallocation. With `--shape` the patch count assumes one named row per outer block face. Use `--patches` for a different count or `--grid` to use the actual metadata.

**[estimate]** For the [low-speed solver](../../solver/lowspeed/stepper.cpp), let `s` be 4 or 8 bytes per solver real and `d` be 2 when `ny = 1`, otherwise 3. The main solver buffers use

```text
s × [(13 + 3 + 7d) P + 7 Σ P_level] + 4P bytes.
```

The terms cover 13 scalar fields, all three velocity components, seven work arrays per active direction, seven pressure arrays per level and a separate integer flag array. The pressure sum includes the finest grid. At each level, halve each even dimension greater than three, stop when none change and add six cells along every axis before multiplying. Prescribed transport allocates the same hierarchy. Geometry adds eight rows of `max(nx,ny,nz)+6` reals, patch data use eight reals per row including a dummy row, and reductions use six reals per y-z row. Each shear law gets up to 4097 samples in host doubles and solver precision. `--shear-samples` accepts known table lengths. Each solver table allocation has a 16-byte minimum.

**[estimate]** The [HLLC solver](../../solver/compressible/shock.cpp) requires a filled uniform box along x, x-z or x-y-z. It compacts each unit dimension to one slot and adds four cells to each active dimension. Let `H` be that product and `d` the active dimension count. Its buffers use

```text
s × [(21 + 8 + 9d + 6) H + 16 ceil(nx/32) ny nz] + 4H bytes.
```

The three seven-field states, primitives, directional fluxes and stage checks share the compact layout. The final terms are row reductions and an integer halo map. Inactive flux directions alias an existing buffer. CPU and Metal allocate the same single-precision payload. Count each shared Metal buffer once.

**[estimate]** [Output](../../solver/driver/output.cpp) streams one float field at a time with `4B` bytes of scratch space. The planar low-speed circularity calculation may allocate `8B` bytes when both phases are present, except in axisymmetry or if x or z has fewer than three cells. That temporary is gone before output. Vortex reversal uses two short axis arrays. [HLLC setup](../../solver/driver/shock_run.cpp) releases a copied grid before allocating the host state. [Initial painting](../../solver/driver/shock_problem.cpp) adds `16P` bytes with regions or `8P` without them. Stiffened-gas pressure repair can also allocate integer lists for bad cells and a patch of up to 12 face-connected rings. The estimator takes the maximum across stages and reuses the same buffers across steps.

## Short checks on Apple M6

**[measured]** One step per process on a 16 GiB Apple M6 running macOS 27.2.1, with initial and final snapshots. Each case used its usual settings except for the end time. The cube used `spatial_cube_matched` at 40³ with 2 × 2 × 2 blocks to 10⁻⁴ s. The tank used `hysing1` at 128 × 1 × 256 with 2 × 1 × 2 blocks to 10⁻⁵ s. The shock used `shock_bubble` at 650 × 1 × 89 with 2 × 1 × 1 blocks to 10⁻⁸ s. All nine runs reached the requested time.

| Case | Backend | Estimated peak arrays, MiB | Maximum RSS, MiB | Peak footprint, MiB |
|---|---|---:|---:|---:|
| Cube | CPU single | 21.70 | 28.45 | 23.80 |
| Cube | CPU double | 38.69 | 45.73 | 41.00 |
| Cube | Metal single | 21.70 | 36.66 | 43.28 |
| Tank | CPU single | 48.73 | 55.58 | 50.63 |
| Tank | CPU double | 85.95 | 92.88 | 88.03 |
| Tank | Metal single | 48.73 | 63.64 | 72.13 |
| Shock | CPU single | 44.27 | 52.61 | 46.09 |
| Shock | CPU double | 56.68 | 65.05 | 58.58 |
| Shock | Metal single | 44.27 | 58.81 | 58.14 |

Prefix the usual `solver/bin/solar` command with `/usr/bin/time -l` and divide the reported byte counts by 2²⁰ for MiB. Maximum resident set size and peak memory footprint are different process measurements. They include runtime costs and can peak at different times. The CPU footprint exceeded the estimated array peak by 1.8–2.3 MiB and the Metal footprint by 13.9–23.4 MiB in these runs. These small checks establish scale only. Multiplying the entire process footprint by a mesh-size ratio would scale startup costs along with cell storage.
## Larger measurement

**[measured]** The [moving capillary sphere](11-spatial.md) on 128³ cells in 64 blocks completed 164 Metal steps and five field dumps in 11.21 s solver wall time on the same Apple M6. Maximum RSS was 576,061,440 bytes and the peak process footprint was 586,761,128 bytes (0.546 GiB). This is 0.261 GiB of measured footprint per million cells for this particular mesh. The predicted peak array storage was 559,419,744 bytes (0.521 GiB), about 26.1 MiB below the footprint. The external process timer measured 11.26 s, excluding meshing and scoring.

```sh
python3 solver/tools/large_drop.py --out runs/large --metal --measure
python3 solver/tools/memory.py --grid runs/large/grids/spatial_cube/fine \
  --case cases/spatial_cube_capillary.json --device gpu
cat runs/large/process.log
```
