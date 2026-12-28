# Spherical gas interface under shock loading

## Reason for the additional runs

The [primary study](20-shock-sphere.md) found an early upstream gas speed of 239.5 m/s on 320 × 60 × 60 cells. The experimental range is 190 ± 19 m/s. On the middle grid the [input study](../results/shock_sphere_sensitivity.csv) found a lower half-fraction speed, 211.8 m/s, when the incident wave was prescribed at its measured 420 m/s instead of the nominal 430 m/s. At the lower input speed the 25%, 50% and 75% crossings fell on different sides of the upper limit. The nominal study also showed a change with refinement.

The independent question here is whether that apparent improvement at 420 m/s persists at greater resolution and with a shorter time step. We retain the original observations and measurements. This is a sensitivity check on the same experiment. It adds no experimental data.

## Protocol set before the additional solves

Keep the 45 mm sphere, 240 mm long domain, 44.5 × 44.5 mm transverse quadrant, mixture with 28% air by mass, eight blocks, solver, boundary conditions and extraction procedure from the primary study. Use both prescribed incident speeds on every row. Recompute the shocked air from the incident speed via the [normal shock state](../../solver/tools/shock_sphere_sensitivity.py). Hold the pressure, density and composition of the ambient gas and initial bubble fixed. Use the same device and precision throughout. The recorded design uses Metal single.

| Mesh | Cells | Δx (mm) | CFL limit | Comparison |
|---|---:|---:|---:|---|
| 224 × 42 × 42 | 395,136 | 1.07143 | 0.4 | Repeat the middle grid |
| 320 × 60 × 60 | 1,152,000 | 0.75000 | 0.4 | Repeat the primary fine mesh for both speeds |
| 320 × 60 × 60 | 1,152,000 | 0.75000 | 0.2 | Time sensitivity on the same mesh |
| 480 × 90 × 90 | 3,888,000 | 0.50000 | 0.4 | 90 axial cells per diameter |

The mesh puts the two initial poles and the initial shock on cell faces in every case. The [memory estimator](15-memory.md) gives 1.328 GiB for peak array payload on the largest grid, with additional driver and system costs. The eight solutions store approximately 4.1 GB of field samples before mesh and history files. Use a new directory.

Apply the same [quantitative checks and extraction windows](20-shock-sphere.md#speed-extraction-and-decisions) to all cases, including the 8–70 μs window after fitted impact for the upstream edge and the three thresholds based on the initial core fraction. The maximum recorded CFL must also respect the selected limit within 10⁻⁶. Keep all failed feature comparisons explicit. The diagnostic command returns nonzero on an invalid calculation or unresolved track. Its exit status alone does not score agreement with the data.

For each incident speed, measure the changes of the half-fraction interface speed between meshes at CFL 0.4 and from CFL 0.4 to 0.2 on the 320-cell axial mesh. Compare the two input speeds on the same mesh and time rule. Also report the width of the interval of fitted speeds from the three thresholds. This width tracks sensitivity to the extracted contour. It supplies no experimental confidence interval.

```sh
python3 solver/tools/shock_sphere_sensitivity.py --refine --metal --out runs/sphere-refine
python3 solver/tools/shock_sphere_sensitivity.py --refine --read runs/sphere-refine --results runs/sphere-review
```

## Results

**All eight calculations missed the early upstream speed.** At the measured incident speed of 420 m/s, the 50% contour moved at 211.78, 213.72 and 215.48 m/s on the three successive grids. The experimental upper bound was 209 m/s. The discrepancy persisted as the grid was refined. All three pressure-based wave measurements passed in each run.

The table gives upstream speeds in m/s from the same 8–70 μs fit at three fractions of the initial core concentration. For each input speed the two 320-cell runs use the same spatial grid.

| Input (m/s) | Axial cells | CFL limit | 25% | 50% | 75% | Full span |
|---:|---:|---:|---:|---:|---:|---:|
| 430 | 224 | 0.4 | 225.00 | 237.10 | 246.37 | 21.38 |
| 430 | 320 | 0.4 | 229.47 | 239.52 | 246.81 | 17.34 |
| 430 | 320 | 0.2 | 229.47 | 239.51 | 246.81 | 17.34 |
| 430 | 480 | 0.4 | 233.69 | 241.50 | 247.09 | 13.40 |
| 420 | 224 | 0.4 | 200.10 | 211.78 | 220.65 | 20.55 |
| 420 | 320 | 0.4 | 204.14 | 213.72 | 221.01 | 16.87 |
| 420 | 320 | 0.2 | 204.14 | 213.72 | 221.01 | 16.87 |
| 420 | 480 | 0.4 | 207.89 | 215.48 | 221.08 | 13.19 |

The [signed changes](../results/shock_sphere_refinement_changes.csv) separate three effects for the 50% contour.

- Reducing the input by 10 m/s reduced the fitted interface speed by 25.32 to 26.02 m/s at fixed mesh and CFL limit.
- Refining from 320 to 480 axial cells increased it by 1.98 m/s at the nominal input and 1.75 m/s at the measured input. This change includes the smaller steps required by the finer grid.
- Halving the CFL limit on the 320-cell grid changed the fitted values by −0.00303 and −0.00168 m/s respectively. The time-step effect on this observable was small at this resolution.

The speed spread across the three thresholds narrowed on each refinement. At the lower input the 25% value still lies within the experimental range and the other two remain above it. Choosing just one contour would hide that distinction. The movement with grid spacing precludes a claim of a converged speed. It also leaves the difference between a volume-fraction contour and a photographic feature unresolved.

### Additional checks

The [32 feature fits](../results/shock_sphere_refinement.csv) include the raw time limits, sample counts, speeds and residuals. Each interface fit used 31 points. An independent calculation from the 18 pressure probes and axial fractions recovered the eight timing windows and all 24 interface slopes to the precision of the table. In the 480-cell cases, fitting the seven early photographic delays instead gave 246.92 and 221.68 m/s. This diagnostic uses the [original list of delays](20-shock-sphere.md) and leaves the 8–70 μs decision unchanged.

The [eight numerical records](../results/shock_sphere_refinement_runs.csv) span 19,797 accepted steps on Metal single. The largest scaled conservation error was 9.06 × 10⁻⁷. No time-step retries, pressure repairs or first-order fallbacks were needed. Rescoring the archived output reproduced all three tables byte for byte. The repeated 430 m/s middle and fine runs and the repeated 420 m/s middle run also reproduced the saved fields and histories from the earlier studies.
