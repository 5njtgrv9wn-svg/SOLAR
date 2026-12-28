# Water release over a dry horizontal bed

## Choice and evidence

Measure the time for the front of a collapsing rectangular water column to
travel between stations. The primary source is [J. C. Martin and W. J. Moyce
(1952), Part IV, *An experimental study of the collapse of liquid columns on
a rigid horizontal plane*, Philosophical Transactions A 244, 312–324,
Table 1 on page 316](https://www.math.ntu.edu.tw/~shyue/orch08/benchmarks/lowmach/broken-dam/91519.pdf#page=6).
Use the mean for the **2¼ inch** series with n² = 1. The adjacent column
group is a larger experiment. The measurements in [the reference
CSV](../../data/dambreak.csv) were checked against the printed page viewed
in landscape orientation. The online transcription merges some columns
and misplaces the time-origin marker. [opened: Martin and Moyce, Table 1]

Water initially fills the lower corner of a reservoir in air. A waxed
paper barrier is released electrically. The authors observed the bed
front from above using a mirror and a film camera operating at about
300 frames/s. The actual start of flow was unknown. The experimenters
aligned all front times at Z = 1.44, T = 0.80. Those times cannot establish
an absolute gate delay. [opened: Martin and Moyce, sections 2–4 and Table 1]

In their notation Z is distance from the rear plane divided by the
initial horizontal length a. Here Z = x/a, a = 0.05715 m and
T = t √(g/a). The initial depth is also a. Convert each printed mean to a
travel time relative to the marked station by multiplying (T − 0.80) by
√(a/g), with g = 9.81 m/s². This uses their two-decimal station and time
values directly. Keep the measured normalization fixed for every mesh.
[opened: Martin and Moyce, sections 2 and 4] [estimate]

## Model and boundary map

Use `cases/dambreak.json` with the isothermal water and air models at
293.15 K and 101325 Pa and the pair's surface tension. The experiment
does not supply this thermodynamic state or a contact angle. Both phases
start at rest with zero gauge pressure. The first pressure projection
balances gravity and the discontinuous free surface. The numerical barrier
is absent from t = 0. [estimate]

| Location in SOLAR | Treatment |
|---|---|
| 0 ≤ x ≤ a, 0 ≤ z ≤ a | Water, first fluid |
| Remaining 6a by 2a computational box | Air |
| x = 0, rear | Stationary no-slip reservoir wall |
| z = 0, bed | Stationary no-slip dry wall |
| z = 2a, top | Atmospheric opening, zero gauge pressure, air on backflow |
| x = 6a, end | Stationary wall beyond the last station |
| y faces | Planar symmetry, one cell thick |

All walls use a 90° contact angle measured in water. The tank truncation,
air headspace and two-dimensional approximation are model choices.
The approximately 2¼ inch channel width and sidewall drag, film release,
wetting hysteresis and subcell slip at the advancing line are unresolved.
This comparison measures pre-impact spreading. It cannot validate impact
pressure, turbulent entrainment or long-time contact-line modelling.
[opened: Martin and Moyce, section 3] [estimate]

## Protocol and limits fixed before the first run

From the SOLAR directory build the mesh tools and solver, then run
`python3 solver/tools/dambreak.py`. Add `--metal` to include the
coarse-grid GPU cross-check. The driver makes fresh mesh and run folders
under `runs/dambreak`, checks them and writes comparison CSVs. [estimate]

Use one uniform 96 × 32 block at 16 cells per a, then 192 × 64 in
three matching x blocks at 32 cells per a. Spatial resolution doubles,
and the dam front crosses two block joins on the second grid. Both use
CPU double. Keep the same case on both meshes. The CFL limit is 0.30,
the maximum step 0.001 s and the capillary factor 0.4. Save the history
every step to 0.25 s. [estimate]

For each station take the first increasing crossing of the reported
`front_x`, using linear interpolation in time. This diagnostic uses
the largest x at the water fraction 0.5 crossing over all rows. It can
follow a detached splash, so results past impact are excluded. Subtract
the simulated arrival at Z = 1.44 from every simulated time. Compare
the six later stations to the six measured travel times. No additional
time shift or fitted velocity is allowed. [estimate]

Define L as the last experimental travel time. Use the following acceptance
limits, chosen for this screening test. All are dimensionless. [estimate]

- Each CPU grid must reach every station before the end time, with RMS
  travel-time error divided by L below 0.12 and absolute error at the last
  station divided by L below 0.15.
- The RMS change between the two CPU travel-time vectors divided by L
  must be below 0.08. If run, Metal must meet the same physical limits
  and differ from the same coarse CPU vector by less than 0.01 RMS / L.
- Require completion, bounded fractions within 10⁻⁶, no arrival at the end
  wall before the final comparison, and peak water volume budget error
  divided by initial water volume below 10⁻⁶ for double or 10⁻⁴ for single.
  Report residual tolerance misses, divergence and water leaving the tank.

Station-to-station timing is more defensible than elapsed time from the
electrical trigger. At the six scored stations the repeat ranges span
0.08–0.11 in T, or approximately 6–8 ms. The camera interval is about
3.3 ms. The printed T rounding alone corresponds to approximately 0.38 ms
per half increment. The chosen RMS gate amounts to about 17.5 ms. It
allows extra discrepancy for the idealized gate, missing sidewalls and
unknown wetting. It is an engineering threshold, with no interpretation
as a confidence interval. Grid checks use the same angular and material
assumptions throughout. [opened: Martin and Moyce, Table 1 and section 3]
[estimate]

## Results

[measured] All three runs passed the criteria above. The water front
arrived too early at the final station. On the 32-cell-per-a grid, travel
from the normalization point to 4.11a took 132.98 ms compared with
145.78 ms measured. The 12.81 ms difference exceeds the repeat range at
the final station. Refining the grid changed that travel time by less than
0.5 ms. These results establish approximate pre-impact timing and leave
a systematic late-stage speed discrepancy.

| Grid, backend | Blocks | Steps | RMS / L | Last error / L (signed) | Peak relative budget error |
|---|---:|---:|---:|---:|---:|
| 96 × 32 CPU double | 1 | 369 | 4.678% | −9.116% | 4.90×10⁻¹³ |
| 192 × 64 CPU double | 3 | 710 | 4.512% | −8.784% | 1.52×10⁻¹³ |
| 96 × 32 Metal single | 1 | 369 | 4.676% | −9.112% | 6.88×10⁻⁹ |

[measured] The RMS mesh difference normalized by L was 0.199%, and
the coarse Metal versus CPU difference was 0.00365%. No water crossed
the top. Both linear solvers met their respective tolerances at every
step. Peak absolute divergence reached 7.06×10⁻⁸ s⁻¹ or less on CPU
and 1.296×10⁻³ s⁻¹ or less on Metal. At each saved frame through 0.2 s
the cells with water fraction ≥ 0.5 formed one edge-connected region.
Its furthest occupied x index also occurred on the bed. The 25 ms
spacing of those frames cannot exclude brief detachment between samples.

The database returned water and air densities of 998.206523 and 1.20412 kg/m³,
viscosities of 0.00100157 and 1.81425×10⁻⁵ Pa s and pair tension of
0.0727361 N/m. Model volume in the planar grid scales with its single
y-cell thickness. Budget errors are divided by the initial water volume
on that grid. The medium CPU run reached the first station at 51.180 ms
and the final station at 184.157 ms after release. [measured]

[Station data](../results/dambreak.csv) give simulated crossing times
from release and both sets of travel times from the anchor.
[Run summaries](../results/dambreak_summary.csv) include budget and
residual checks. To evaluate saved runs again without solving, pass
`--read <batch-directory> --results <new-directory>` and include
`--metal` if the batch contains the GPU run. [measured]
