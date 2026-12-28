# Static capillary balance for every catalog pair

## Protocol fixed before the series

The [selector](../../fluids/tools/catalog.py) builds a still sphere using only bundled properties. The [study](../../solver/tools/pair_drop.py) enumerates the 11 surface-tension records in sorted order and tests each with both choices of interior fluid. Phase 1 always occupies the sphere. Reversing the order changes the physical configuration, including which fluid surrounds the sphere. Both orders have the same positive equilibrium pressure jump. Their transient velocities and solver histories can differ.

Use 298.15 K for the air and glycerol solution pairs and 293.15 K for the two Roth oil–water pairs. All use 101325 Pa absolute pressure for bulk properties. The air model supplies a fixed density at that state throughout this low-speed calculation. There are no overrides of density, dynamic viscosity or surface tension.

The domain is an axisymmetric cylinder of radius 4 mm and height 8 mm with a symmetry axis and three slip sides in the meridional section. Use the uniform `oil_drop` coarse grid with 32 radial and 64 axial cells in four equal blocks. The sphere has radius R = 1 mm, or eight cell widths, and is centred on the axis at z = 4 mm. Initialize gravity, velocity and gauge pressure to zero. The pressure jump must develop during projection. Evolve to 5 ms with CFL 0.35 and the capillary time step limit

```
Δt ≤ 0.4 √[(ρ₁ + ρ₂) h³ / (4πσ)]     h = 0.125 mm
```

Write fields at 1 ms intervals. Score every step of the volume-of-fluid history. The 22 CPU runs use double precision. The optional Metal series repeats all 22 in single precision on the same grid.

## Pressure and velocity

Apply the spherical Young–Laplace balance from the [oil–water benchmark](16-oil-water.md). Each principal curvature contributes 1/R. The reference is J = 2σ(T)/R in Pa using the bundled pair record. For example, the two Roth grades give 82.2 and 75.2 Pa in either order. The phase pressures are the gauge pressure averages weighted by **cell volume** over cells with phase-1 fraction above 0.99 or below 0.01, respectively. Use the difference inside minus outside. This sign is unchanged when a gas occupies the sphere.

For every positive step i let qᵢ be this difference at the end of the step and wᵢ = Δtᵢ / (5 ms). The zero-pressure initial state has zero weight. Include the first solve, all startup transients and shortened steps at output times.

```
jump_Pa        = Σ wᵢ qᵢ
relative_error = |jump_Pa / J − 1|
relative_mae   = Σ wᵢ |qᵢ / J − 1|
relative_rms   = √[Σ wᵢ (qᵢ / J − 1)²]
Uσ             = √[σ / (max(ρ₁,ρ₂) R)]
```

The mean error can hide changes of sign. RMS tests the time history, and the mean absolute error is an additional diagnostic. The spurious speed is the largest cell-centred velocity magnitude at any saved step, divided by Uσ. Each velocity component averages the two adjacent face values.

## Acceptance criteria

These engineering limits extend the coarse-grid oil–water checks to the entire catalog. Here **any missed linear-solver tolerance fails a run**. The thresholds were chosen before running this series.

| Quantity | Requirement for each ordered pair |
|---|---|
| Relative error in the mean pressure jump | < 0.05 |
| Relative RMS pressure error | < 0.06 |
| Peak speed / Uσ | < 0.05 |
| Initial phase-1 volume relative error against 4πR³/3 | < 10⁻⁸ |
| Maximum phase-1 volume drift and budget residual, each divided by initial phase-1 volume | < 10⁻⁶ CPU or < 10⁻⁴ Metal |
| Net phase-1 boundary transfer | Zero at every step |
| Phase-1 fraction | Within [−10⁻⁶, 1 + 10⁻⁶] |
| Pressure and viscous tolerance misses | Zero for each solver |
| Fluid database warnings | Zero |
| Metal minus matched CPU mean jump, absolute difference divided by J | < 0.0025 |

The budget residual subtracts cumulative signed boundary transfer from volume change. Drift and residual should coincide in this closed box. Check that the two phase volumes sum to the cylinder volume to 10⁻¹⁰ relative. Compare the final pressure and viscous residuals of each step with the driver tolerances of 10⁻⁹ on CPU and 2 × 10⁻⁵ on Metal. An initial pressure solve followed by successful refinement counts as meeting tolerance. The backend comparison uses the same inside and outside IDs. There is no device comparison for a CPU-only series.

## Reproduction and scope

From the SOLAR root, use the built mesh tools and solver for the second command. Choose fresh output directories.

```sh
python3 solver/tests/test_pair_drop.py
python3 solver/tools/pair_drop.py --out runs/pair_drop --metal
python3 solver/tools/pair_drop.py --read runs/pair_drop --results runs/pair_drop_review
```

Omit `--metal` to run CPU only. The reader detects the Metal series automatically and recomputes `pair_drop.csv` from the archive. It checks the supplied cases, ordered fluids, resolved SI properties, mesh, boundary map, precision, complete histories and solver counters. Invalid or missing archive data stop rescoring. Individual solver failures and missed acceptance criteria remain visible in the CSV and give a nonzero study exit code. A missing CPU result prevents its Metal repeat from passing the device check.

The CSV has one row per configuration and device. Densities are in kg/m³, dynamic viscosities in Pa·s and surface tension in N/m. Relative errors and `cpu_jump_difference` are dimensionless fractions. Blank measurements indicate unavailable data or an inapplicable comparison. The `issues` column names failed checks. For a solver exit, consult the matching log in `cpu/` or `metal/`.

This is a verification of case generation, database lookup and numerical balance on one mesh over 5 ms. The reference uses the same interfacial property as the solver. Agreement cannot validate the property measurements themselves. A short static test also leaves long-time relaxation, spatial convergence, gas compressibility, dynamic wetting and moving interfaces untested. The two-order comparison exercises material contrasts in both directions. The CPU–Metal comparison changes precision and backend together.
## Results on Apple M6

All 44 final runs passed on the original 32 × 64 grid. Each row below uses the same 22 ordered configurations and two backends. A percentage error refers to the exact pressure jump. Umax/Uσ is dimensionless.

| Build tested | Passed | Largest mean error | Largest RMS error | Largest Umax/Uσ |
|---|---:|---:|---:|---:|
| [Original step and height functions](../results/pair_drop_initial.csv) | 34/44 | 35.484% | 39.455% | 0.05961 |
| [Startup projection added](../results/pair_drop_projected.csv) | 42/44 | 0.514% | 0.519% | 0.05964 |
| [Startup projection and improved axisymmetric curvature](../results/pair_drop.csv) | 44/44 | 0.133% | 0.135% | 0.01193 |

The largest final CPU to Metal mean-pressure difference divided by 2σ/R was 4.89 × 10⁻⁶. Relative volume drift stayed below 4.41 × 10⁻⁷. All final pressure and viscosity solves met tolerance. The earlier tables preserve development measurements. The commands above reproduce the last row.

### Separating the two errors

For air inside the most viscous (97.7 Pa s) oil the target jump is 43 Pa. The initial CPU implementation produced 1.899 Pa on the first step, 34.977 Pa at 5 ms and a time mean of 27.762 Pa. Reversing the two materials gave a mean of 35.922 Pa. The initial pressure field is uniform. Large implicit viscous resistance attenuated the surface impulse before the pressure projection. The general problem of pressure splitting in very viscous flows is discussed by [Sousa, Oishi and Buscaglia](https://doi.org/10.1016/j.cma.2014.11.039).

On the first coupled step with both viscosity and surface tension SOLAR projects the velocity **after the explicit forces and before the implicit stress solve**. It retains that pressure correction. It then applies the viscous solve and the usual projection. Both pressure solves use the current face densities and boundary conditions. This adds one pressure solve per initial value problem. The method does not use an exact sphere, known radius or prescribed capillary pressure. The correction brought the two means to 43.151 and 43.155 Pa. With the final geometry treatment they were 42.962 and 42.961 Pa.

For air in water the peak speed still exceeded its limit on both devices even when the pressure agreed well. On a separate 64 × 128 grid the CPU peak fell to 0.01528 Uσ. The remaining imbalance was sensitive to spatial discretization. The [curvature correction](06-surface-tension.md#refining-axisymmetric-curvature) reduces the variation of reconstructed curvature at fixed resolution. It lowered the original 32 × 64 peak to 0.01193 Uσ, and the Metal result to 0.01191 Uσ.

The changes were developed using this study. The unchanged limits ensure the comparison remains meaningful as a regression. Separate prolate and oblate shape tests, translation, capillary waves and moving drops address other aspects of accuracy.
