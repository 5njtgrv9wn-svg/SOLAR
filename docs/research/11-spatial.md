# Translating sphere across a block junction

## Physical problem

An inviscid sphere of radius R = 0.1875 m in a uniformly moving ambient
fluid translates at U = 2 m/s along z. Gravity is zero and the two densities
are 1000 and 1 kg/m³. These prescribed constants replace database properties
for the verification. The first fluid fills the sphere. Solve momentum,
pressure and volume advection in every case. [estimate]

- With σ = 0 the constant velocity must be unchanged by the large density
  jump. Compare [Arrufat et al., section 4.1](https://arxiv.org/pdf/1811.12327),
  which tests this property for a cylinder. [opened: section 4.1]
- With σ = 1 N/m both principal curvatures are 1/R. The exact pressure
  increase going into the sphere is 2σ/R = 10.666667 Pa. The same pressure
  and shape translate in the uniform stream. The initial pressure guess
  is zero. The first projection must develop the jump from estimated
  curvature. See [Popinet, section 4](https://www.ljll.fr/~frey/papers/interfaces-free_surfaces/Popinet%20S.%2C%20An%20accurate%20adaptive%20solver%20for%20surface-tension%20driven%20interfacial%20flows.pdf)
  for the discrete equilibrium condition. [opened: Popinet, equation 16] [estimate]

The analytic solution holds on both domains because all side walls have
slip and z is periodic. [estimate]

| Geometry | Domain (m) | Blocks | Initial centre (m) | Mesh |
|---|---|---|---|---|
| Cartesian | Unit cube | 2 × 2 × 2 | (0.5, 0.5, 0.25) | N³ |
| Axisymmetric | 0 ≤ r ≤ 0.5, 0 ≤ z ≤ 1 | 1 × 2 | (0, 0, 0.25) | N/2 × N |

Use N = 32 and 64. In the cube the sphere crosses the centre of all eight
blocks at t = 0.125 s. The separate axisymmetric calculation integrates
r-weighted volumes and includes azimuthal curvature. In both domains the
exact centre is at z = 0.75 m at the end time 0.25 s. The sphere never
touches a physical boundary. Maximum step 0.00625 s, CFL 0.4 and capillary
factor 0.4 apply unchanged across meshes. [estimate]

## Protocol fixed before running

Use `python3 solver/tools/spatial.py` from SOLAR after building the
executables. Add `--metal` for corresponding single-precision runs.
The driver keeps all meshes and solver outputs in a fresh batch directory
under `runs/spatial`. The case files are `cases/spatial_*.json`.
The following dimensionless thresholds are engineering acceptance criteria.
They do not come from the cited papers. [estimate]

1. For every run require completion, fractions in [0,1] within 10⁻⁶,
   maximum step divergence times Δt below 10⁻³ and relative phase-volume
   drift below 10⁻⁷ on CPU double or 2×10⁻⁵ on Metal. Initial volume must
   agree with 4πR³/3 within the same relative limit.
2. At the midpoint and end compare the volume fraction against the **actual
   initial cell averages shifted by exactly N/4 and N/2 planes**. Divide
   the sum of volume-weighted absolute differences by sphere volume.
   Require final error below 0.06 at N = 32 and 0.03 at N = 64, with
   improvement on refinement. Require the maximum centroid error over
   time below 0.02 R.
3. At the end reflect C about the moving centre in z. For the cube also
   reflect about x = 0.5, y = 0.5 and exchange x and y. Use the same
   volume-normalized absolute difference. Require each symmetry error
   below 0.06. Include the full domain in each comparison.
4. Use all velocity components from the five saved frames to check the
   maximum Euclidean deviation from the common flow divided by U.
   With zero tension require less than 10⁻⁸ on CPU double or 10⁻⁵ on
   Metal. With tension require below 0.05 and also check that the maximum
   cell speed in the time history remains below 1.1 U.
5. For the capillary case take p₁ − p₂ from volume-weighted regions with
   C > 0.99 and C < 0.01. Exclude the initial pressure guess. Weight each
   error by the time step ending at the sample. Require absolute mean
   pressure error relative to 2σ/R below 10% at N = 32 and 6% at 64.
   Require relative RMS error below 25% and 15%, respectively. Report
   the observed error change with mesh refinement and the difference
   between geometries.
6. Require the Metal and CPU mean jumps for each capillary problem to
   differ by less than 2% of 2σ/R. Repeat the coarse Cartesian matched
   transport with one block on the CPU and compare the final binary field
   byte for byte to check assembly of the eight-block case. [estimate]

The two shape checks use integer translations to avoid resampling. Report
the true pressure residual and failures to meet the requested iterative
tolerance separately. This experiment tests transport, acceleration errors
and capillarity over a finite time in a translating flow. It does not cover
shear-driven breakup. [estimate]

## Measured results

[measured] All 17 runs and the cross-run checks passed. Each grid had
12 or 24 cells across the diameter. The first table compares the
capillary cases to the exact 10.666667 Pa jump. L1 is the fraction-field
error divided by sphere volume at t = 0.25 s. Velocity deviations use
the maximum over the five saved snapshots, divided by U.

| Geometry | Backend | N | Mean jump (Pa) | Mean error | Relative RMS | L1 | Velocity deviation |
|---|---|---:|---:|---:|---:|---:|---:|
| Cube | CPU double | 32 | 10.91035 | 2.285% | 2.287% | 0.003947 | 0.003076 |
| Cube | CPU double | 64 | 10.72594 | 0.556% | 0.556% | 0.000723 | 0.001422 |
| Cube | Metal | 32 | 10.91028 | 2.284% | 2.286% | 0.003949 | 0.002876 |
| Cube | Metal | 64 | 10.72601 | 0.556% | 0.557% | 0.000724 | 0.001432 |
| Axisymmetric | CPU double | 32 | 10.65605 | 0.100% | 0.231% | 0.003713 | 0.000562 |
| Axisymmetric | CPU double | 64 | 10.65671 | 0.093% | 0.111% | 0.000716 | 0.000711 |
| Axisymmetric | Metal | 32 | 10.65603 | 0.100% | 0.230% | 0.003714 | 0.000548 |
| Axisymmetric | Metal | 64 | 10.65667 | 0.094% | 0.111% | 0.000719 | 0.000696 |

[measured] On CPU, the difference between the two geometries' mean jumps
fell from 2.384% to 0.649% of the exact jump. Metal produced 2.384% and
0.650%. The largest discrepancy between backends was 0.000666% of
the exact jump. The axisymmetric peak velocity perturbation increased
slightly on refinement, despite the smaller shape and pressure errors.

### Zero surface tension

| Geometry | CPU double L1, N = 32 | CPU double L1, N = 64 | Metal L1, N = 32 | Metal L1, N = 64 |
|---|---:|---:|---:|---:|
| Cube | 0.003909 | 0.000820 | 0.004004 | 0.000820 |
| Axisymmetric | 0.003871 | 0.000784 | 0.003871 | 0.000784 |

[measured] In all matched-transport runs, the velocity deviation in the
float32 snapshots and the volume-weighted mean axial velocity error in
the history were both zero. The 32³ CPU run with one block produced
a byte-identical final field to the eight-block run. Across both physics
tests, fore–aft reflection error stayed below 0.00492, transverse
reflection below 0.000012 and x–y exchange below 0.000015. The largest
axial centroid error was below 0.00089 R. Maximum relative volume drift
was below 4.1×10⁻¹³ for CPU and 3.4×10⁻⁸ on Metal. No pressure solve
missed its requested tolerance.

[Full diagnostics](../results/spatial.csv) retain the maximum true
relative pressure residual, centroid, velocity and shape checks.
[Cross-run checks](../results/spatial_checks.csv) report both mesh and
backend comparisons. Pass `--read <batch-directory> --results <new-directory>`
with the same Metal option to recalculate the CSVs from an existing batch.

## Optional large-grid check

Run the same moving capillary sphere on 128³ cells split 4 × 4 × 4. Use the N = 64 acceptance limits, including the centroid, relative pressure jump, mass drift and normalized shape error. Require zero pressure and viscous tolerance misses. This extension changes resolution and decomposition together. It tests the full path across 64 blocks and does not isolate strong scaling.

    python3 solver/tools/large_drop.py --out runs/large --metal --measure

The optional memory measurement uses macOS time -l on the solver alone. Remove both device and measurement flags for CPU double.
## Measured large-grid result

[The 64-block Metal run](../results/large_drop.csv) advanced 2,097,152 cells for 164 steps. The mean jump was 10.67996 Pa against 10.66667 Pa, a relative error of 0.125%. The final normalized L¹ shape discrepancy was 0.0001583, down from 0.0007242 on the 64³ Metal grid. The largest centroid offset was 0.0000299 radii, the peak relative volume drift was 7.89 × 10⁻⁹ and no pressure solve missed tolerance. The [memory comparison](15-memory.md) includes the cost of writing five frames.
