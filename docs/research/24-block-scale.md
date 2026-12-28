# One moving sphere on one or 1,000 input blocks

This study repeats the [translating capillary sphere](11-spatial.md) on
4,096,000 cells. The [grid reader](../../solver/driver/grid.cpp) assembles
each PLOT3D mesh on one shared Cartesian lattice. This tests whether changing
the input partition affects the numerical solution. It makes no claim about
MPI, domain decomposition across devices or parallel scaling.

## Reproduction

From the SOLAR root with the mesh tools and solver built, use new directories.
The first command runs the Metal plan. The second recomputes the scores in
a separate directory without running the solver or changing the batch.
The third runs offline tests with small synthetic data.

```sh
python3 solver/tools/block_scale.py --out runs/block-scale/batch --metal --measure
python3 solver/tools/block_scale.py --read runs/block-scale/batch --results runs/block-scale/score
python3 solver/tests/test_block_scale.py
```

| Plan | First run | Second run | Third run |
| --- | --- | --- | --- |
| Default | CPU double, 1,000 | CPU double, 1 | — |
| `--metal` | CPU double, 1,000 | Metal single, 1,000 | Metal single, 1 |

Each run saves five 114,688,000-byte field files. Allow space for the fields,
both meshes and logs. The [study driver](../../solver/tools/block_scale.py)
writes `block_scale.csv` for individual runs and `block_scale_checks.csv` for
comparisons. Failed numerical checks remain in the tables and return a
nonzero exit status. Incomplete or inconsistent archives stop scoring.

## Fixed problem and checks

Use the existing [Cartesian capillary case](../../cases/spatial_cube_capillary.json)
without changes. An inviscid sphere of radius 0.1875 m travels in the z
direction at 2 m/s in a 1 m cube. Its centre goes from (0.5, 0.5, 0.25) to
(0.5, 0.5, 0.75) m over 0.25 s. Densities are 1000 and 1 kg/m³, gravity is
zero and surface tension is 1 N/m. The exact pressure jump is 2σ/R =
10.666667 Pa. The z faces are periodic and the four other walls allow slip.

The box generator uses coarse counts of 40 in each direction and the fine
level, giving 160³ cells. The 10 × 10 × 10 layout has 16³ cells per block,
2,700 internal whole-face joins, 100 periodic pairs and 400 slip patches.
The sphere diameter spans 60 cells. The single block has the same cell faces
and physical boundaries. Check the generated meshes with `mesh/bin/check`.
Rescoring checks the grid recipe, point coordinates, joins, boundary labels,
archived case, fluid overrides, precision, device, complete step history and
snapshot schedules. Save fields at 0, 0.0625, 0.125, 0.1875 and 0.25 s.

The following limits are fixed before launching the study.

1. Apply the [spatial evaluator](../../solver/tools/spatial.py) independently
   to every run, using its refined capillary limits. Require fractions within
   10⁻⁶ of [0, 1], peak Δt times maximum absolute divergence below 10⁻³,
   initial volume error and peak volume drift below 10⁻⁷ on CPU or 2 × 10⁻⁵
   on Metal, and peak centroid error below 0.02 R. Require zero missed
   pressure or viscous tolerances, as in the 128³ test.
2. Compare against the saved initial fraction shifted by 40 planes halfway
   through the run and 80 planes at the end. The final volume-normalized
   L¹ error must be below 0.03 and each final reflection or x–y exchange
   error below 0.06. Require maximum vector velocity deviation below 0.05 U
   over the five snapshots and peak speed below 1.1 U in the step history.
   Exclude the initial pressure guess and weight each subsequent pressure
   jump by the preceding step duration. Require relative mean and RMS jump
   errors below 0.06 and 0.15.
3. On the backend with both input layouts, require byte identity of the
   final binary field, all five binary fields, their metadata, the grid axes
   and the complete numerical `history.csv`. Each field includes both
   fractions, the three velocity components, pressure and active mask stored
   as binary32. History includes step times and iteration counts. Timing,
   process statistics and block counts are excluded from byte comparisons.
4. With `--metal`, compare the two 1,000-block runs at matching output times.
   For each frame sum |α₁,CPU − α₁,Metal| over the entire box and divide by
   the initial CPU sum of α₁. Require the maximum of these five ratios below
   0.01. Require the largest cellwise Euclidean velocity difference over all
   five frames below 0.02 U. These bounds are tighter than the individual
   shape and velocity limits. Retain the spatial study's 0.02 limit for
   the absolute difference in time-mean jumps divided by 2σ/R. Backend
   differences include the change in floating-point precision.

## Time and memory

Record pressure and viscosity iteration counts, solver wall time from
`status.json`, mean solver wall time per accepted step and elapsed process
time including startup, grid reading and output. Solver wall time includes
field writes. The mean per step includes fixed overhead. Mesh generation,
checking and Python analysis are outside the process timer. Single runs do
not establish a timing advantage.

Omit `--measure` to leave memory columns empty. On macOS the flag wraps only
the solver in `/usr/bin/time -l`, recording maximum resident set size and,
when available, peak memory footprint in MiB. See the
[memory study](15-memory.md) for their different meanings. On Linux the
flag requires GNU `/usr/bin/time` and records [maximum resident set
size](https://man7.org/linux/man-pages/man1/time.1.html) converted from
[KiB](https://man7.org/linux/man-pages/man2/getrusage.2.html) to MiB.
These are process observations. They do not isolate device allocations.

## Results on Apple M6

All three [integrations](../results/block_scale.csv) passed, with no pressure or viscous tolerance misses. Each completed 204 steps. The two Metal runs had identical [history, axes, snapshot metadata and field bytes](../results/block_scale_checks.csv) at all five outputs, including the last. This covers 573,440,000 bytes of binary fields per run.

| Precision, backend | Input blocks | Mean pressure jump, Pa | Relative jump error | Relative volume drift | Solver time | Peak process footprint |
|---|---:|---:|---:|---:|---:|---:|
| Double, CPU | 1,000 | 10.67503 | 0.0784% | 9.11 × 10⁻¹⁴ | 108.65 s | 1808 MiB |
| Single, Metal | 1,000 | 10.67483 | 0.0765% | 5.05 × 10⁻⁹ | 27.80 s | 1040 MiB |
| Single, Metal | 1 | 10.67483 | 0.0765% | 5.05 × 10⁻⁹ | 27.71 s | 1040 MiB |

Across the five times the largest normalized CPU–Metal fraction L¹ difference was 3.34 × 10⁻⁶. The largest pointwise velocity difference divided by the translation speed was 2.44 × 10⁻⁴. The mean pressure jumps differed by 1.91 × 10⁻⁵ of the exact jump. The CPU ran 3,837 pressure iterations and Metal 1,849. The precision and pressure stopping criteria differ, so the timing ratio cannot isolate the effect of the hardware.
