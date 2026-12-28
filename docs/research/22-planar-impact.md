# Planar impact at the upstream pole

The [spherical shock comparison](20-shock-sphere.md) measures a moving, curved
interface that accelerates after impact. This separate verification isolates
the initial local interaction. At time zero the shocked air touches the fill
across one plane. Each gas extends far enough for the contact and both
acoustic waves to travel without reaching an end. The exact planar speeds
are constant. They cannot substitute for the experimental spherical speeds.

## Reproduction

Build the mesh tools and solver, then run from the SOLAR root. Use new
directories. The second command only reads the saved series and creates a
new score table. The third runs synthetic tests without the solver.

```sh
python3 solver/tools/planar_impact.py --out runs/planar/series
python3 solver/tools/planar_impact.py --read runs/planar/series --results runs/planar/score
python3 solver/tests/test_planar_impact.py
```

Add `--metal` to the first command to repeat all 12 CPU double cases on
Metal single. Rescoring uses the archived device list. Each
`planar_impact.csv` retains one row per condition, resolution and backend.
The script returns a nonzero exit status for any missed limit. A missing or
inconsistent archive stops scoring.

Rescoring compares the generated and archived inputs, EOS, mesh recipe,
block dimensions, coordinates, boundary map, precision, device and initial
field. It checks snapshot times against the step history and recomputes
partial masses, normal momentum and energy from each binary32 field. A
relative tolerance of 10⁻⁶ allows for rounding during field output.

## Setup and exact solution

The [driver](../../solver/tools/planar_impact.py) uses the
[sphere sensitivity matrix](../../solver/tools/shock_sphere_sensitivity.py)
directly. Air shocked at either prescribed incident speed occupies x ≥ 90 mm.
Stationary fill occupies x < 90 mm at 101325 Pa. The mixture has 28% air by
mass and a density of 0.182 times ambient air density. Pure helium uses a
sound speed of 1010 m/s, giving 0.1655475 kg/m³ at γ = 5/3. The ambient air
sound speed is 344 m/s at γ = 1.4. The speeds and the cylinder-based
contamination estimate come from [Haas and Sturtevant (1987), §6.1 and
Tables 2–3](https://doi.org/10.1017/S0022112087002003).

The [independent Riemann solution](../../solver/tests/riemann_reference.py)
uses the frozen volume fraction equation of state on each side and matches
pressure and normal velocity across the contact. The waves from left to
right are a shock in the fill, the contact and a rarefaction in air. Speeds
in the table are positive towards decreasing x. The pure 430 m/s row
reproduces the rounded 184 and 1140 m/s of Table 3.

| Incident m/s | Fill | Contact m/s | Refracted shock m/s | Common pressure Pa |
| ---: | --- | ---: | ---: | ---: |
| 430 | Mixture | 176.676 | 998.586 | 139816.22 |
| 420 | Mixture | 157.779 | 984.523 | 135215.12 |
| 430 | Pure | 183.782 | 1139.926 | 136006.84 |
| 420 | Pure | 164.129 | 1125.329 | 131901.48 |

Use a 120 mm Cartesian tube with 160, 320 and 640 axial cells, one cell in
each transverse direction and two equal blocks. The starting spacing matches
the finest sphere mesh at 0.75 mm. The refracted shock crosses the block
join. Both axial ends extrapolate. By 60 µs the fastest shock travels 68.4 mm
and the rarefaction head travels less than 16 mm. Use second-order HLLC,
CFL 0.4, every-step histories and seven binary32 fields at 10 µs intervals
including time zero on both backends.

## Acceptance criteria specified before running

* In every field after impact, linearly interpolate the unique descending
  crossing of half the initial fill helium volume fraction and the unique
  rising crossing of the midpoint between fill and exact star pressure.
  Require the shock to lie left of the contact and each position within
  1.5 cells of its exact location, following the [3D planar test](18-shock-3d.md).
  Fit each trajectory by ordinary least squares with a free intercept over
  all six times from 10 to 60 µs. On the finest grid require relative speed
  errors ≤ 2% for the contact and ≤ 0.5% for the shock. Over the fit interval
  these tolerances correspond to roughly one and one and a half fine cells.
* At 60 µs take the central half of each exact uniform region beside the
  contact, from shock to contact and from contact to rarefaction tail.
  Report both mean pressures. Require the mean absolute pressure error in
  each region ≤ 1% of exact star pressure on every mesh. This tests both
  sides away from the spread of each wave and avoids cancellation.
* Recover pressure, density, velocity and fraction from exact conservative
  cell averages and averaged fraction at 60 µs. On the finest grid require
  relative L¹ errors ≤ 0.005, 0.015 and 0.02 for pressure, density and velocity
  respectively, and mean absolute fraction error ≤ 0.008. These allow
  localized smearing over several cells. Each error must also fall to at
  most 60% of its coarse value for the same gas states and device. This
  requires appreciable improvement over two refinements without assuming
  second-order convergence at a discontinuity.
* Check the two partial masses, normal momentum and energy at each step,
  both against the recorded boundary transfers and against the exact
  far-field flux difference times area and elapsed time. Normalize by the
  larger magnitude of the exact initial total and final net transfer.
  Use the [3D planar test](18-shock-3d.md) limits of 10⁻⁹ for recorded
  balances and 10⁻⁵ for exact totals on CPU, 10⁻⁴ for both on Metal.
  Require zero transverse momentum, positive pressure and sound speed squared,
  nonnegative partial densities, fractions in [0, 1], peak CFL ≤ 0.400001
  and no pressure repair or first-order fallback. Report retries.

## Measurements

All [24 calculations](../results/planar_impact.csv) met the preselected limits. Across both backends and all four initial states the largest instantaneous position errors were 0.193 cell for the contact and 0.369 cell for the refracted shock. The worst mean absolute deviation of either pressure plateau was 0.024% of the exact star pressure.

| Error on 640 cells | Maximum across the eight finest calculations |
|---|---:|
| Contact speed | 0.307% |
| Refracted shock speed | 0.0107% |
| Pressure, relative L¹ | 0.0711% |
| Density, relative L¹ | 0.502% |
| Velocity, relative L¹ | 0.295% |
| Volume fraction, mean absolute | 0.00234 |

There were six time-step retries per calculation, on steps 1–4, 7 and 8. The [stepper](../../solver/compressible/shock.cpp) accepts both stages only within its updated CFL bound. No first-order fallbacks or pressure repairs were used. The maximum relative budget discrepancy was 1.25 × 10⁻¹⁵ on CPU double and 2.00 × 10⁻⁷ on Metal single.

The exact planar contact for the 430 m/s contaminated-helium case moves at 176.68 m/s. The calculation confirms the initial one-dimensional interaction. In the [spherical experiment](20-shock-sphere.md) the gas accelerates and pressure also varies in the transverse directions. The planar result cannot settle the discrepancy observed later in that comparison.
