# A planar air shock striking a spherical helium bubble

This is an early-time experimental comparison for the 3D compressible driver. A Mach 1.25 shock travels towards decreasing x and strikes a 45 mm diameter sphere. Both transverse derivatives matter. The earlier [planar Riemann study](18-shock-3d.md) tests a different property of the driver, invariance in directions tangent to a planar wave.

## Experiment and prespecified comparisons

Haas and Sturtevant photographed a helium soap bubble on a small support in an 89 mm square, 1.2 m long test section. One shadowgraph came from each shot. They varied the delay and inferred velocities from lines fitted through successive positions. They report about ±7% repeatability in spherical bubble diameter and timing. Their velocity errors below are separate estimates without a stated confidence level. [Experimental apparatus and procedure, §§3.1–3.3](https://authors.library.caltech.edu/records/t7qth-xcj88) [Spherical bubbles, p. 51](https://authors.library.caltech.edu/records/t7qth-xcj88/files/HAAjfm87.pdf?download=1#page=11)

The [reference CSV](../../data/shock_sphere.csv) uses the **sphere** row of Table 2. Speeds are positive for motion towards decreasing x. The estimated error for each selected speed is 10%. The last column gives the SOLAR windows, fixed before scoring. The authors published trajectories without exact regression endpoints. [Haas and Sturtevant, J. Fluid Mech. 181 (1987), Table 2 and Fig. 19, p. 64](https://authors.library.caltech.edu/records/t7qth-xcj88/files/HAAjfm87.pdf?download=1#page=24)

| Feature | Measurement in SOLAR | Experimental m/s | Fit window in μs from first impact |
|---|---|---:|---:|
| Incident shock | Pressure rise outside the acoustic shadow | 420 ± 42 | −30 to −5 |
| Refracted wave | Leading compression inside the bubble | 960 ± 96 | 8 to 36 |
| Initial upstream interface | Rightmost edge of the connected helium interval | 190 ± 19 | 8 to 70 |
| Transmitted wave | Leading compression in air beyond the left edge | 365 ± 36.5 | 78 to 128 |

The incident speed checks the prescribed shock. The three interaction speeds are the experimental tests. The expected crossing time is about 47 μs, hence the separation of the refraction and transmission windows. A second front trails the leading transmitted wave at 82 μs and the fronts later merge. Even a successful pressure fit cannot establish that the leading wave remained optically separable throughout the window. Check the saved axial traces for merged fronts when interpreting transmission. The initial downstream speed in Table 2 combines two slopes across jet formation. This study excludes that speed, the jet head and the late vortex. [Shadowgraphs and discussion, Fig. 8 and §4.1.2](https://authors.library.caltech.edu/records/t7qth-xcj88/files/HAAjfm87.pdf?download=1#page=13) [Table 2 and footnotes](https://authors.library.caltech.edu/records/t7qth-xcj88/files/HAAjfm87.pdf?download=1#page=24)

## Model and initial data

The [case](../../cases/shock_sphere.json) uses helium as phase 1 and air as phase 2 from the bundled database, with γ = 5/3 and 1.4 respectively and zero pressure offsets. The assumed ambient pressure is 101325 Pa. Using the paper's ambient sound speed 344 m/s gives ρ₀ = 1.4 p₀ / 344² and an incident speed of 430 m/s at the nominal Mach number. The shocked state follows the ideal normal-shock jump relations. The primary case uses 430 m/s. A separate sensitivity study uses the experimental 420 m/s.

The paper estimates 28% air by mass and about 872 m/s sound speed from **cylindrical** bubble data, then uses a contaminated-helium to air density ratio of 0.182 for both geometries. Applying those estimates to this sphere is a modeling assumption. Individual sphere compositions were not measured for this comparison. [§6.1, pp. 63–65](https://authors.library.caltech.edu/records/t7qth-xcj88/files/HAAjfm87.pdf?download=1#page=23) [Table 9, p. 70](https://authors.library.caltech.edu/records/t7qth-xcj88/files/HAAjfm87.pdf?download=1#page=30)

Set ρᵦ = 0.182 ρ₀ and the partial densities m₁ = 0.72 ρᵦ and m₂ = 0.28 ρᵦ. Assuming ambient intrinsic air density inside the mixture gives helium volume fraction α₁ = 1 − m₂/ρ₀. SOLAR's frozen volume fraction closure gives γₘᵢₓ ≈ 1.64476 and sound speed ≈ 874 m/s. The initial Atwood number (ρᵦ − ρ₀)/(ρᵦ + ρ₀) is −0.692.

| Region | m₁ kg/m³ | m₂ kg/m³ | α₁ | uₓ m/s | p Pa |
|---|---:|---:|---:|---:|---:|
| Ambient | 0 | 1.198747634 | 0 | 0 | 101325 |
| Sphere | 0.157083890 | 0.061088179 | 0.94904 | 0 | 101325 |
| Shocked air | 0 | 1.712496620 | 0 | −129 | 167819.53125 |

Both transverse velocities start at zero. The sphere is centred at the origin. The shocked air occupies x ≥ 37.5 mm, giving 15 mm of approach to the upstream pole at x = 22.5 mm. The nominal impact time is 34.884 μs. End time is 180 μs elapsed, about 145 μs after impact.

The computational domain is −105 to +135 mm in x and 0 to 44.5 mm in y and z. Symmetry planes at y = z = 0 retain one quarter of the sphere. Slip walls at the outer transverse faces retain reflections from the square tube. The compressible driver extrapolates at both axial ends, labelled OUTFLOW at xmin and OPEN at xmax. The end-state checks below test the chosen axial truncation. The simulation omits the membrane, its rupture and debris, the support, viscosity, species diffusion, asymmetric perturbations and turbulence. A row near the axis represents a local gas state. A shadowgraph integrates optical effects along its line of sight.

## Reproduction

From the SOLAR root, with the solver and mesh tools built, use new directories for the calculation and the optional read-only rescore.

```sh
python3 solver/tests/test_shock_sphere.py
python3 solver/tools/shock_sphere.py --out runs/sphere --metal
python3 solver/tools/shock_sphere.py --read runs/sphere --results runs/sphere_review
```

The first command runs only synthetic and case-definition tests. The two comparisons currently exit with status 1 because the upstream speed falls outside the band. Omit `--metal` when solving to use CPU double throughout. The Metal series keeps the CPU double baseline, repeats it in Metal single and uses Metal single for both finer meshes. Rescoring detects the saved Metal repeat. The scorer verifies archived inputs, database EOS, mesh recipe, neutral-map joins and boundaries, grid coordinates, backend, precision, history and snapshot consistency. A missing or inconsistent archive stops rescoring. A failed numerical or experimental test leaves both result CSVs and returns a nonzero status.

| Grid | Cells | Δx mm | Δy = Δz mm | Axial cells per diameter |
|---|---:|---:|---:|---:|
| 160 × 30 × 30 | 144000 | 1.50000 | 1.48333 | 30 |
| 224 × 42 × 42 | 395136 | 1.07143 | 1.05952 | 42 |
| 320 × 60 × 60 | 1152000 | 0.75000 | 0.74167 | 60 |

Each grid has eight aligned blocks in a 2 × 2 × 2 arrangement. All three x locations of the initial poles and shock lie on faces. Spacing is uniform in each direction. The mesh tool labels the unequal axis spacings as stretched. The script passes each resolution explicitly at the mesh tool's coarse level to avoid automatic doubling. Each run uses second-order HLLC and CFL 0.4. The driver saves a full field every 30 μs, a near-axis pressure and fraction row every 2 μs and budgets and probes every eight steps plus each frame. The saved times and step numbers determine the fits and checks.

## Speed extraction and decisions

1. Eighteen probes run along x at y = 35 mm and z = 0. Use the centres of the containing cells. Locate the 25%, 50% and 75% crossings of the prescribed pressure jump. Fit x against elapsed time for the half-rise over 0–28 μs and extrapolate to the initial upstream pole. Require at least eight samples, no gap over 4 μs, coverage through at least 24 μs and positions at least 2 mm upstream. Limit the maximum position residual to 1.5 mm and the absolute difference from nominal impact to 4 μs. Apply this one time origin to every feature.
2. Use the nearest row at j = k = 0, half a transverse cell from each symmetry plane. Scan from xmin for the first two consecutive pressures exceeding 1.002 p₀, with undisturbed left end to within 0.002 p₀. Follow that rise while increasing for up to five more cells. Require a rise of at least 0.01 p₀. Interpolate the three fractional crossings relative to this local rise. A stronger subsequent pulse does not replace a weak detected rise. A front below the initial detection threshold could still escape detection.
3. Interpolate the two material edges at 25%, 50% and 75% of the initial core fraction. Each threshold must give a single resolved interval of at least two cells for the upstream fit. For refraction the pressure half-rise must be inside the half-core interval. For transmission it must be to the left. An unresolved or misplaced feature invalidates its fit.
4. Use the [shared trajectory scorer](../../solver/tools/shock_tracker.py). Fit every in-window sample by least squares and report minus the slope. Require at least eight samples with gaps including window edges no larger than 4 μs. Require **all three slopes** within the experimental band and the largest position residual no greater than the tabulated speed error times the actual sampled duration. This residual criterion is a SOLAR linearity check. Threshold dependence is an extraction sensitivity, separate from experimental uncertainty.
5. `shock_sphere.csv` reports all three slopes, the half-rise endpoint secant, largest residual, sample count, coverage, and signed change in nominal speed from the preceding series. The Metal repeat compares against CPU. The two subsequent changes compare grids on the same backend. These differences diagnose refinement. They do not establish an asymptotic convergence rate. A blank speed accompanied by an issue is an unresolved measurement.

## Numerical checks

`shock_sphere_runs.csv` separates numerical issues from the feature issues in the speed file. A run passes only if both sets are clear.

- Require positive absolute pressure and squared sound speed, nonnegative partial densities, fractions in [0,1] and peak CFL at most 0.400001. Count retries and require zero pressure repairs and zero accepted first-order fallback steps. Check finite full fields, active cells, positive energy and density and agreement of both density and fraction sums within 10⁻⁶ relative to density and unity respectively.
- Check each of the six conserved quantities against its initial total plus cumulative net influx, including pressure forces on reflecting faces. Report the maximum absolute residual over saved histories divided by the absolute initial total. For transverse momentum the initial value vanishes, so use ρ₀ times domain volume times 344 m/s. Require at most 10⁻⁹ on CPU and 10⁻⁴ on Metal. Apply the same tolerances to relative helium mass drift. Initial helium mass must agree with m₁ π R³/3 = 1.87373349 × 10⁻⁶ kg to 10⁻⁵ relative. Compressible bubble volume can change.
- Check both axial end planes in all seven full fields against the original states. Scale pressure differences by p₀, velocity by 344 m/s, density by ρ₀ and fraction by unity. Include end pressures at each near-axis sample. Limit the largest scaled change to 10⁻³.
- In each full field transpose y and z, exchanging v and w. For pressure, velocity components, densities, energy density and both fractions, take the volume mean absolute difference with the same scales as above, using p₀ for energy density. Limit the maximum over variables and times to 10⁻⁷ on CPU and 10⁻⁴ on Metal. Both backends save full fields in binary32.
- For the coarse CPU and Metal pair limit final pressure and helium fraction relative L¹ differences to 2% each, normalized by the CPU field. Also limit the maximum difference between nominal speeds to 2% of the corresponding experimental speed. Missing speeds preclude a parity pass.

These limits and fit windows are protocol choices fixed ahead of the simulation. Agreement on four fitted speeds alone would leave the detailed three-dimensional flow, late mixing and unmodeled experimental effects untested.
## Effect of the numerical tube length

The first calculations ended at x = +75 mm. The [short-tube run checks](../results/shock_sphere_short_runs.csv) record scaled end changes of 0.00220–0.00257, above the 0.001 limit. The fine axial pressure at xmax first differs by more than 10 Pa at 140 μs elapsed. The upstream fit has already ended by 105 μs. The [short-tube speeds](../results/shock_sphere_short.csv) retain these runs as diagnostics. Increase the right extent by 60 mm with exactly the same spacings, simulation time, initial shock, gas states, fit windows, and numerical tolerances. This change to the domain followed the initial boundary failure.

```sh
python3 solver/tools/shock_sphere.py --short --out runs/sphere_short --metal
python3 solver/tools/shock_sphere_plot.py --read runs/sphere --out runs/sphere.svg
```

The first command is expected to report both the end-state and the interface-speed failures. Rescoring infers the length from the archived mesh shape. The plot reads the extended case created earlier. It displays a near-axis half-section reflected about the symmetry plane.

## Interpreting the upstream miss

The spherical interface accelerates. On the short fine grid, least squares over 0–20, 0–40, 40–70 and 70–100 μs give 196.32, 213.43, 258.71 and 278.18 m/s. The primary 8–70 μs estimate is 239.52 m/s. Its endpoint secant is 238.92 m/s. The three fraction thresholds span 229.47–246.81 m/s. The initial speed falls inside 190 ± 19 m/s for the shortest window. The published score continues to use the original interval.

The early images in [Haas (1984), Fig. 13.1](https://thesis.caltech.edu/2701/3/Haas_jfl_1984.pdf#page=154) occur at 10, 20, 30, 42, 50, 61 and 82 μs. Linearly interpolating the **simulated** half-core positions at these delays and refitting yields 244.61 m/s. This tests temporal sampling. The paper's raw position measurements and regression endpoints are unavailable here. The [discussion of film breakup and jet formation](https://thesis.caltech.edu/2701/3/Haas_jfl_1984.pdf#page=156) makes the interpretation of an optical edge another uncertainty.

### Separate input sensitivity

The [four-case study](../../solver/tools/shock_sphere_sensitivity.py) was specified after the primary discrepancy. It holds the grid at 224 × 42 × 42, the extended domain and the fit windows fixed. The speed input is either Mach 1.25 times 344 m/s or the measured incident speed. Recompute all shocked-air variables from the normal shock relations. The fill uses either the assumed mixture or pure helium at the paper's 1010 m/s sound speed, ρ = (5/3) p₀ / 1010² = 0.16555 kg/m³. Each threshold is relative to the matching initial fraction. [Haas and Sturtevant, §6.1 and Table 3](https://authors.library.caltech.edu/records/t7qth-xcj88/files/HAAjfm87.pdf?download=1#page=24)

| Prescribed m/s | Fill | Refracted m/s | Upstream m/s | Upstream threshold span m/s | Transmitted m/s |
|---:|---|---:|---:|---:|---:|
| 430 | Mixture | 921.28 | 237.10 | 225.00–246.37 | 381.40 |
| 420 | Mixture | 915.66 | 211.78 | 200.10–220.65 | 376.62 |
| 430 | Pure helium | 1051.54 | 252.98 | 239.99–262.84 | 374.85 |
| 420 | Pure helium | 1040.64 | 226.22 | 213.51–235.67 | 371.39 |

Lowering the incident speed reduces the upstream speed by about 25–27 m/s. Removing the air raises it by about 14–16 m/s. **None passes the upstream comparison.** The closest nominal estimate exceeds the upper limit by 2.78 m/s. Choosing a different contour can move that case across the limit. The three-threshold rule avoids selecting a contour for its agreement. The separate [planar impact tests](22-planar-impact.md) check the initial normal interaction for all four states.

```sh
python3 solver/tools/shock_sphere_sensitivity.py --out runs/sphere_inputs --metal
python3 solver/tools/shock_sphere_sensitivity.py --read runs/sphere_inputs --results runs/sphere_inputs_review
```

The [diagnostic run table](../results/shock_sphere_sensitivity_runs.csv) retains all numerical checks, short-window estimates and exact planar speeds. The [feature table](../results/shock_sphere_sensitivity.csv) retains each experimental miss. This diagnostic returns failure for numerical issues or unresolved measurements. Its return code alone conveys no experimental verdict.

## Extended-domain result

All four integrations completed. The [run diagnostics](../results/shock_sphere_runs.csv) show no first-order fallback or pressure repair. The largest normalized axial end-state change was 1.55 × 10⁻⁸ or less. The earlier boundary failure was removed. The [speed comparison](../results/shock_sphere.csv) still **fails on every grid** for the initial upstream edge. Twelve of the sixteen feature fits met their criteria. The four misses are measurements of the same feature, including the repeated coarse resolution on both devices.

| Feature | 320 × 60 × 60, half level (m/s) | Range across levels (m/s) | Experiment (m/s) |
|---|---:|---:|---:|
| Incident | 431.24 | 430.40–431.24 | 420 ± 42 |
| Refracted | 927.11 | 926.79–927.69 | 960 ± 96 |
| Upstream | 239.52 | 229.47–246.81 | 190 ± 19 |
| Transmitted | 377.23 | 372.51–381.03 | 365 ± 36.5 |

![Helium volume fraction, pressure and all 16 feature comparisons](../results/shock_sphere.svg)

### Is the interface accelerating?

[Haas's thesis](https://thesis.caltech.edu/2701/3/Haas_jfl_1984.pdf#page=156) distinguishes the early flattening of the bubble from the later formation of the jet. As a diagnostic after observing the miss, compare the leftward local gas velocity with the centered secant of the tracked interface over t ± 4 μs. Evaluate velocity by interpolation at the half-core helium fraction. Also find the furthest upstream crossing over transverse rows at j = 0. Exclude rows with no unique resolved gas interval. This last comparison describes the projected geometry. It does not simulate shadowgraph optics.

| Time since fitted impact | −u at the interface | Tracked secant | Upstream shift of projected edge |
|---:|---:|---:|---:|
| 25.36 μs | 220.75 m/s | 220.64 m/s | 0.000 mm |
| 55.36 μs | 259.20 m/s | 259.79 m/s | 0.000 mm |
| 85.36 μs | 280.16 m/s | 278.94 m/s | 0.014 mm |
| 115.36 μs | 316.60 m/s | 315.09 m/s | 2.355 mm |

On the finest mesh the two snapshots inside the fit window show fast local motion. The axial and projected upstream edges coincide at these two times for all three levels. Their later difference matters for interpreting a deformed bubble. In the [sample table](../results/pole_motion.csv), (∂p/∂x)/ρ is positive for leftward acceleration. This centered axial estimate omits transverse contributions to the change along the sampled trajectory. The data support genuine acceleration of the simulated gas. They cannot identify the physical origin of its difference from the measured edge.

```sh
python3 solver/tools/pole_motion.py --read runs/extra3d/shock_sphere --out runs/pole_motion.csv
```

Other numerical models give a range of speeds. [Picone and Boris, Table 1](https://doi.org/10.1017/S0022112088000904) reported 213 ± 30 m/s for the upstream edge of the sphere. [Onwuegbu and Yang, Table II](https://doi.org/10.1063/5.0084349) reported 184.7 m/s in 3D with a different flow model and averaging procedure. Their extraction procedures do not define the same three-threshold fit. The observed sensitivity to initial conditions, the omitted soap film and the difference between a gas fraction and a photographic edge remain separate uncertainties. Neither comparison changes the prespecified result.

The [grid and time step sensitivity check](27-sphere-refinement.md#results) uses both speeds at fixed mixture up to 3,888,000 cells. The 50% contour speed increased with refinement to 241.50 m/s at the nominal input and 215.48 m/s at the measured input. Both are outside the original band. The 320-cell time-step test changed each speed by less than 0.004 m/s.
