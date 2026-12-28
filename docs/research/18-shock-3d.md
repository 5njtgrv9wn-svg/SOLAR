# Planar helium–air waves in a three-dimensional box

This verification checks the integrated compressible driver against the
[independent 1D solution](../../solver/tests/riemann_reference.py). The initial
conditions are synthetic. Coordinate permutations exercise all three normal
fluxes and both transverse momentum components. The waves stay planar, so the
check cannot establish accuracy for curved shocks or fully 3D interactions.

## Reproduction

After building the mesh tools and solver, run from the Solar root with a new
output directory. Omit `--metal` for the six CPU cases alone.

```sh
python3 solver/tools/shock_3d.py --out runs/shock_3d/series --metal
python3 solver/tools/shock_3d.py --out runs/shock_3d/series --metal --summary-only
```

The [script](../../solver/tools/shock_3d.py) generates the inputs, uses
`mesh/bin/box` and `mesh/bin/check`, then invokes `solver/bin/solar` with the
bundled fluid database. The case files omit EOS overrides. The reference uses
ideal helium (γ = 5/3) and air (γ = 1.4), both with zero pressure offset.
The prescribed densities and absolute pressures define the states directly.
The second command rewrites `shock_3d.csv` from the archived cases, statuses,
histories and fields. It checks the mesh axes, case contents, device,
precision and resolved EOS against the study before scoring each run.

## Conditions

Use a 1 m normal length and cubic cells of width h = 1/192 m. Each mesh has
192 × 8 × 12 cells in local coordinates, split into 2 × 2 × 2 aligned blocks.
The [grid reader](../../solver/driver/grid.cpp) assembles these blocks onto
one shared lattice with a single face at each join.
Map the local normal and two transverse axes onto (x, y, z), (y, z, x) and
(z, x, y) in turn. Use extrapolation on both normal ends and periodic sides.
Give both gases uniform transverse velocities (37, −19) m/s. Put pure helium
below s = 7/16 m and pure air above it, with s measured along the normal.

| Case | He density (kg/m³) | Air density (kg/m³) | He / air pressure (kPa) | Initial normal velocity (m/s) |
| --- | ---: | ---: | ---: | ---: |
| Moving contact | 0.16 | 1.2 | 100 / 100 | 250 |
| Shock | 0.64 | 1.2 | 400 / 100 | 0 |

Use second-order HLLC with CFL 0.4. Record every accepted step and save fields
at 0, 160 and 320 μs. Both contacts cross the block join at 0.5 m. The exact
final contact locations are 0.517500 and 0.518536 m, respectively. The shock
case has star pressure 259.777 kPa, normal velocity 253.238 m/s, a rarefaction
from 0.110901 to 0.218950 m and a right-going shock at 0.605749 m. All waves
remain inside the box.

## Acceptance criteria set before the runs

* Use final transverse means. Compare pressure, density and normal velocity
  with values recovered from exact cell averages, with relative L¹ errors
  below 2%, 2% and 5%, respectively. Require mean absolute helium fraction
  error below 0.015. Locate the contact and shock by interpolating the last
  descending crossing of α = 0.5 and of the midpoint between star and right
  pressures. Require each position error below 1.5 cells.
* For every frame check the fractional deviation from each prescribed
  transverse velocity in every cell. For the moving contact also check the
  uniform pressure and normal velocity. Check each plane's range relative
  to its field's peak magnitude over the box. For every field use the
  largest absolute discrepancy between rotated mean profiles relative to the
  reference profile's peak magnitude. Floor peak scales at one in SI units.
  All snapshots use float32 even in CPU runs.
* At every step check the solver's flux balance and independently compare
  the totals with A [s₀ Uₗ + (1 m − s₀) Uᵣ + t (Fₗ − Fᵣ)], where A is the
  transverse area. Use the exact far-field conserved states and fluxes.
  Extend the 1D reference by adding the two transverse momenta and the
  transverse kinetic energy to the state and corresponding fluxes. Normalize
  each discrepancy by the larger magnitude of the initial total and the
  expected net transfer by 320 μs. Take maxima across the two partial masses,
  three momenta, energy and all sampled times.
* Require positive pressure and squared sound speed, nonnegative partial
  densities, α in [0, 1], peak CFL ≤ 0.400001, no repair patches and no
  first-order fallback. Record retries.

| Maximum error | CPU double | Metal single |
| --- | ---: | ---: |
| Uniform-state deviation and transverse range | 10⁻⁶ | 10⁻⁴ |
| Permutation against x-normal run on same backend | 2 × 10⁻⁶ | 2 × 10⁻⁴ |
| Metal against CPU on same axis | — | 5 × 10⁻⁴ |
| Solver budget residual | 10⁻⁹ | 10⁻⁴ |
| Totals against analytic fluxes | 10⁻⁵ | 10⁻⁴ |

## Results

All [12 runs](../results/shock_3d.csv) passed, six per backend. Each moving
contact took 524 steps and each shock took 512. Peak CFL stayed below 0.399
with no retries, repairs or first-order steps. The following maxima cover
the three orientations and both backends. The L¹ columns are percentages.

| Case | Pressure L¹ | Density L¹ | Normal velocity L¹ | Mean absolute α error | Contact error (cells) | Shock error (cells) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Moving contact | 0.00000883% | 0.7221% | 0.00000782% | 0.004595 | 0.1276 | — |
| Shock | 0.4049% | 1.1808% | 1.3503% | 0.004045 | 0.0298 | 0.1851 |

At the moving contact the maximum relative deviations in saved pressure
and normal speed were 8.59 × 10⁻⁷ and 9.77 × 10⁻⁷. Every saved field was
constant within each transverse plane. The rotated CPU profiles agreed
exactly at snapshot precision. Metal's largest discrepancy under rotation
was 6.48 × 10⁻⁶. Across backends, the largest normalized difference was
6.99 × 10⁻⁶.

| Maximum normalized discrepancy | CPU double | Metal single |
| --- | ---: | ---: |
| Solver budget residual | 3.22 × 10⁻¹⁵ | 2.64 × 10⁻⁷ |
| Totals against analytic fluxes | 1.41 × 10⁻¹⁵ | 2.91 × 10⁻⁷ |

The 12 solver timers in `status.json` sum to 20.06 s. Each starts after
input parsing and includes initialization, time stepping and field output.
Mesh generation, checking and Python analysis are excluded. The script
prints these times separately from the numerical CSV.
