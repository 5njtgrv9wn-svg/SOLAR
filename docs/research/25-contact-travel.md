# A water–air contact over 100 mm

## Why extend the equilibrium check?

In the [earlier tube study](14-shocks.md), the second-order density error increased across the 100, 200 and 400 cell grids after 250 μs. The exact displacement of 2.5 mm is just ¼, ½ and 1 cell on those grids. Refinement changes both the number of cells traversed and the location of the exact discontinuity within the last cell. The [original scores](../results/tubes.csv) remain unchanged.

This separate diagnostic holds the physical displacement fixed at each observation. After 10 ms the interface has moved 0.1 m, or 10, 20, 40, 80 and 160 cells on the five grids. It then lies on a face for **every** grid. The final comparison removes the partial-cell effect from the reference and tests transport over many cells.

## Fixed test and reproduction

Use the [contact case](../../cases/contact.json) with its explicit stiffened-water and ideal-air parameters. The initial water density is 1000 kg/m³ on the left and the air density is 1.204 kg/m³ on the right. Both have velocity +10 m/s and absolute pressure 101325 Pa. The 1 m tube has one cell in each transverse direction and two equal blocks meeting at the initial interface x = 0.5 m. The left boundary is OPEN and the right boundary is OUTFLOW. Both extrapolate the interior state. Use uniform cubes of side h = 1/N m and CFL 0.4.

Use CPU double at N = 100, 200, 400, 800 and 1600, each with first- and second-order settings. Save history on every accepted step and 41 full fields at intervals of 250 μs, including both endpoints. Compare times such as 0, 0.25, 1, 2.5, 5, 7.5 and 10 ms at identical physical locations of the exact contact. The earlier study had an output interval of 62.5 μs. Shortened steps at output times can change the discrete trajectory slightly.

From the SOLAR root, use the built mesh tools and solver only for the middle command. Choose fresh destinations.

```sh
python3 solver/tests/test_contact_travel.py
python3 solver/tools/contact_travel.py --out runs/contact_travel
python3 solver/tools/contact_travel.py --read runs/contact_travel --results runs/contact_travel_review
```

The [scorer](../../solver/tools/contact_travel.py) writes `contact_travel.csv` with one row per run and `contact_travel_frames.csv` with all saved times from completed runs. It checks the case, ordered phases, EOS, precision, dimensions, join and exterior map, history cadence, field schema and budgets. Missing or inconsistent archive data stop rescoring. Numerical failures remain in the tables and produce a nonzero study exit status. An unsuccessful solve retains its log and a failure row. The study runs independently of the main validation suite.

## Two L¹ comparisons

At frame k the exact contact is at X = 0.5 + 10 t = (200 + k)/400 m. Integer division of N(200 + k) by 400 gives the number of full water cells. The remainder divided by 400 gives the water fraction θ in the cut cell. This avoids creating a spurious partial cell from a floating-point coordinate. For cell i let cᵢ be its exact water fraction. The exact conservative partial densities are 1000 cᵢ and 1.204 (1 − cᵢ). The exact density is their sum.

For numerical cell averages qᵢ and pure values L and R, compute

```
cell-average L1 = h Σ |qᵢ − [cᵢ L + (1 − cᵢ) R]|
sharp-jump L1  = h Σ [cᵢ |qᵢ − L| + (1 − cᵢ) |qᵢ − R|]
projection L1  = 2 h θ (1 − θ) |L − R|
```

The first compares two finite-volume fields. The second integrates the absolute difference between the **piecewise-constant** numerical field and the exact continuum step. It makes no assumption about any higher-order reconstruction inside a numerical cell. The third is the sharp-jump error of the exact cell averages themselves. Both error measures coincide at face alignment.

Use L = 1, R = 0 for water fraction and report the absolute integral in metres. For density divide all three integrals by D = 1000 X + 1.204 (1 − X) kg/m², the exact density integrated along the tube. These conventions match the original normalization on a unit-length tube. The total density and signed integral error can be accurate even if the interface is spread over many cells.

### What the original density errors imply

The original table alone determines the **direction** of the sharp-jump trend. Taking an absolute value after averaging within a cell cannot increase the answer, so E_cell ≤ E_sharp. Apply the triangle inequality to the numerical field, the projected exact field and the sharp step. This gives both E_sharp ≤ E_cell + E_projection and E_projection ≤ E_sharp + E_cell. Combining the bounds gives

```
max(E_cell, E_projection − E_cell) ≤ E_sharp ≤ E_projection + E_cell
```

At 250 μs the exact density integral is 503.09899 kg/m². The [original second-order cell-average errors](../results/tubes.csv) and the known projection errors yield these relative density bounds. Interval endpoints are rounded outwards.

| N | Cells travelled | Cell-average error | Projection error | Sharp-jump error |
|---:|---:|---:|---:|---:|
| 100 | 0.25 | 0.03232% | 0.74448% | 0.712% to 0.777% |
| 200 | 0.50 | 0.07846% | 0.49632% | 0.417% to 0.575% |
| 400 | 1.00 | 0.23989% | 0 | 0.23989% |

The intervals do not overlap. Thus the piecewise-constant error against the sharp jump **decreased** across these meshes while the error against exact cell averages increased. The intervals bound the original results, independently of the new output schedule. Subtracting the projection error from a measured sharp-jump error would generally give the wrong cell-average error.

### What a short translation can hide

At 250 μs the exact projected field on the 100-cell grid contains one quarter-filled cell. Its cell-average error is zero by construction, while its sharp-jump fraction error is 0.00375 m. At 200 cells the corresponding value is 0.0025 m. At 400 cells it vanishes. The short-time cell-average comparison can favour a coarse scheme that simply deposits most incoming water into the first receiving cell. At exact face alignment, spreading onto either side counts fully.

A separate first-order check quantifies this effect. For constant positive velocity the upwind update transports a fraction λⱼ = 10 Δtⱼ / h of a cell in step j. Starting with a face-aligned jump, the first initially dry cell reaches a = 1 − Π(1 − λⱼ). Until the exact displacement d = 10 t / h reaches one cell, the exact fraction there is d. In a conservative translated profile with negligible tail loss through the far end, the deficit d − a also appears as excess water farther downstream. The predicted cell-average fraction L¹ is therefore 2h(d − a). For many small steps a approaches 1 − exp(−d), giving a leading error h d² at small d. At fixed short physical travel this term can **grow** under refinement. The table gives this diagnostic for first order and d ≤ 1 using actual accepted time steps. Second-order reconstruction changes the spreading mechanism.

## Precision, position and conservation

The 41 snapshots contain binary32 values even for CPU double. The frame table uses the directly stored pressure, velocity, fraction and density. Initial air density 1.204 need not round exactly. Reconstructing water pressure from rounded total energy would lose digits when subtracting the stiffening term. The final run table instead uses the 17-digit `solution.csv` and independently recovers density, velocity and pressure from partial masses, momentum, total energy and fraction using the [mixture closure](03-compressible.md). Check that the last field matches rounding of the corresponding double values. Report the final L¹ changes due to snapshot rounding.

The unsuffixed `L1_rho` and `L1_alpha` columns use cell averages. The suffixes `_sharp` and `_projection` give the other two integrals above. Each `rounding_delta_` value is the last frame's error minus its double-precision counterpart. `signed_density_error` is the numerical line integral divided by D, minus one. The reported independent upwind estimate is `upwind_subcell_L1_alpha` in metres.

Locate the contact by linear interpolation of the descending 0.5 crossing between cell centres. The 90%–10% width is the distance between the interpolated 0.9 and 0.1 crossings. A perfect face-aligned step has apparent width 0.8h under this definition. Even the exact cell averages can have a biased interpolated midpoint at fractional alignment. Report the position of that projected midpoint alongside the measured one. The integral of α supplies a separate estimate of contact position for a conserved single jump.

For each conserved quantity use the left and right pure states Qₗ and Qᵣ, including kinetic energy. The initial inventory is h² (Qₗ + Qᵣ)/2. Net transfer through time t is h² (10 t)(Qₗ − Qᵣ) because the equal end pressures cancel in the momentum and energy flux differences. The physical cross section h² varies with resolution. The line integral D avoids conflating that geometric factor with density error. Recompute every history balance and compare with both the reported boundary transfer and this independent analytic result. Integrate the final double conservative state directly with cell volume h³.

## Criteria fixed before the longer series

- Require positive pressure and squared sound speed, fractions in [0,1] to 10⁻⁹, partial densities at least −10⁻⁹ kg/m³ and peak CFL at most 0.4000001. Require zero retries and repair patches. Count all steps as first order on the first-order setting and none on the second.
- For each partial mass, axial momentum and energy require peak balance, analytic transfer error and analytic inventory error below 10⁻⁹ relative to the larger of the exact initial inventory magnitude and total exact transfer magnitude. Require zero transverse momentum. Apply the same 10⁻⁹ limit to final independently integrated balances and relative density integral error.
- Require the final maximum relative pressure and velocity errors below 10⁻⁸. At saved times require the directly stored pressure and velocity within 10⁻⁷ relative, unique level crossings and a midpoint within one cell of X. The snapshot limit accounts for binary32 storage.
- At 10 ms require both cell-average density and fraction errors on 1600 cells to be smaller than on 100 cells, separately for each order. Report adjacent-grid rates log₂(error at N / error at 2N) when both are positive. There is no early-time monotonicity requirement, minimum rate or required advantage of one scheme over the other.

This tests advection and pressure equilibrium of a translating material discontinuity. It cannot establish formal smooth-solution order or shock accuracy. The pressure equilibrium is exact in the continuum. Numerical sound waves can cross the open boundaries during the longer interval.

## Measured behavior over 100 mm

All ten integrations passed on CPU double. There were 228,640 accepted steps with no rejected steps or repair patches. Peak relative transfer and inventory errors stayed below 5.18 × 10⁻¹³. Across the ten final fields the maximum relative pressure and speed errors were 1.25 × 10⁻¹¹ and 1.67 × 10⁻¹² or less, respectively.

![Short and long transport distances give different density error trends](../results/contact-travel.svg)

| Cells | First-order density L¹ | Second-order density L¹ | First-order width, mm | Second-order width, mm |
|---:|---:|---:|---:|---:|
| 100 | 4.156% | 1.749% | 81.501 | 35.763 |
| 200 | 2.951% | 1.057% | 57.321 | 21.319 |
| 400 | 2.091% | 0.636% | 40.537 | 12.310 |
| 800 | 1.480% | 0.383% | 28.616 | 7.500 |
| 1600 | 1.047% | 0.233% | 20.242 | 4.511 |

The measured density rates between consecutive levels were 0.49–0.50 for first order and 0.72–0.74 for the second-order setting. The interface gets thinner in physical units but occupies more cells. The second-order midpoint error increased from 0.086 to 0.378 cell while its physical magnitude decreased from 0.858 to 0.236 mm. On 1600 cells, first order gave a smaller midpoint error of 0.166 cell despite its wider transition.

The [run table](../results/contact_travel.csv) uses the final double-precision profiles. The [time series](../results/contact_travel_frames.csv) includes all 410 snapshots at the precision written to disk. The [short-tube study](14-shocks.md#results) computes the sharp error directly and obtains a value inside each of the intervals above. Recreate the plot from the two supplied tables with

```sh
python3 solver/tools/contact_plot.py --tubes docs/results/tubes.csv \
  --travel docs/results/contact_travel.csv --out contact-travel.svg
```
