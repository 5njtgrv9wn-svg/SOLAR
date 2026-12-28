# A drop falling through viscous silicone oil

## The experiment

[Hosokawa, Masukura, Hayashi and Tomiyama (2017)](https://doi.org/10.1016/j.ijmultiphaseflow.2017.08.007) tracked flow around single drops in silicone oil. We use [Case 1 in Table 1](https://da.lib.kobe-u.ac.jp/da/kernel/90004649/90004649.pdf#page=23). An 8.3 mm drop of 53.5 wt% glycerol in water settled at 27.5 mm/s with zero added Triton X-100. The stated <5% uncertainty concerns the velocity-field measurement. We found no separate interval for the tabulated terminal speed. The authors discuss possible residual contamination. The calculation assumes constant clean-interface tension and omits surfactant transport.

| Parameter at 298.15 K | Dispersed aqueous drop | Continuous KF-96-300cs |
|---|---:|---:|
| Density (kg/m³) | 1132 | 967 |
| Dynamic viscosity (Pa s) | 0.00613 | 0.299 |

The [bulk measurements in §3](https://da.lib.kobe-u.ac.jp/da/kernel/90004649/90004649.pdf#page=9) and [equilibrium tension of 0.0343 N/m in §4.2](https://da.lib.kobe-u.ac.jp/da/kernel/90004649/90004649.pdf#page=12) are read from the database. No parameters are tuned to the measured speed. Gravity is 9.81 m/s². The measured speed and printed properties give external Re = 0.738, Eötvös number 3.25 and viscosity ratio μₒᵢₗ/μdrop = 48.8.

## Model and tests specified before running

The vessel was 170 mm square and 500 mm tall. To use axisymmetry we place a no-slip wall at the closest side distance, 85 mm, a no-slip floor at zero and a slip lid at 500 mm. The equal-area variant uses radius 170/√π mm. The exact liquid fill level is uncertain. The calculation starts with a resting sphere and omits the nozzle, the one-second release and the free surface. The experiment reported nearly steady motion by 150 mm and measured near 250 ± 10 mm of travel. The short runs estimate a plateau. Only the long run can test whether this is consistent with later motion.

Use eight aligned blocks, stretching outer cells with a target growth factor of 1.07 (1.056 for the fine test). The mesh generator controls the slope of the target size, so actual adjacent ratios can be slightly larger. Record the largest ratio from the coordinate lines. The central path has uniform square cells within radius 16.6 mm. The initial centre is at z = 325 mm and the axial band is 215–345 mm. For long travel start at z = 450 mm with a band from 140 to 470 mm. Save all time steps in the history and fields at 0.1 s intervals. Use CPU double.

| Variant | Radial × axial | Inner spacing | Time | Change from baseline |
|---|---:|---:|---:|---|
| base | 128 × 512 | 0.415 mm | 3.2 s | CFL 0.35, capillary factor 0.5 |
| fine | 160 × 640 | 0.332 mm | 3.2 s | 12.5 cells per radius |
| half | 128 × 512 | 0.415 mm | 3.2 s | capillary factor 0.25 |
| wide | 128 × 512 | 0.415 mm | 3.2 s | equal-area cylinder |
| long | 128 × 1024 | 0.415 mm | 10 s | traverse the experimental sampling distance |

Engineering criteria are independent of the authors' measurement uncertainty. Use the slope of the volume centroid over the final 0.8 s, positive down, estimated by least squares against physical time. Require consecutive 0.4 s slopes to agree within 1% of the measured speed. Require the time-weighted mean phase velocity over the full window to agree with the slope to the same tolerance. Compare the late speed with the [tabulated value](../../data/settling.csv) to within 8%. The long run must reach 260 mm of travel and pass the same 8% test in a 240–260 mm window. Measure travel from the first sampled centroid. Interpolate crossing times at the two endpoints and include the intervening time steps in the slope fit. Check that the drop remains inside the refined band and is a single connected body at α ≥ 0.5, with vertical-to-horizontal diameter ratio 0.90–1.10 in the final window. Determine extents by interpolating through α = 0.5 and double the maximum radius.

Normalize run-to-run differences by the measured speed. Limit the fine, half, wide and long changes from base to 3%, 1%, 2% and 2%, respectively. For every run require bounded phase fractions within 10⁻⁶, initial and peak relative volume errors below 10⁻⁶, no property range warnings, no linear-solve misses and max(Δt |div u|) < 10⁻³. Flag incomplete sensitivity checks separately. Drop formation, nozzle dynamics and surfactant-driven slowing are outside the scope of this comparison.

## Reading the diagnostics

The [scorer](../../solver/tools/settling.py) reports the minimum, maximum and RMS deviation from the time-weighted mean of the downward phase velocity over the final 0.8 s. It linearly interpolates between time steps and integrates the squared deviation over each interval. These diagnostics leave the criteria above unchanged. Equal slopes and agreement with the mean can hide oscillation. For example, the [scoring test](../../solver/tests/test_settling.py) uses a synthetic speed that oscillates between 22 and 33 mm/s with a period of 0.2 s. Both half-window slopes and the mean are 27.5 mm/s. The shape and connectivity checks sample only the α = 0.5 contour in fields saved every 0.1 s. They can miss shorter events or material below that threshold. The refined-band check uses the requested limits, which can cut through transition cells.

The CSV field `station_status` distinguishes the long run's coverage and speed checks. Reaching 260 mm in 10 s requires an average of 26 mm/s from release. Even a constant 25.3 mm/s, the lower edge of the speed tolerance, covers only 253 mm. In that situation `insufficient_travel` fails the coverage criterion and leaves the station speed blank. With full coverage the fit gives `pass` or `outside_tolerance`. The short variants report `not_required`.

Rescoring checks the archived grid recipe and coordinate lines, each named boundary type and face extent in `grid.nmf`, and all ten joins in the 2 × 4 block layout. This checks the map supplied with the archive. Keep the original grid with the run. The scorer also checks each history step against the [driver's capillary limit](../../solver/driver/main.cpp) and reports the largest observed step in `max_dt_s`. The half variant reduces the cap. Other step limits and synchronization at output times can shorten individual steps.

## Numerical limits

The [radial momentum update](../../solver/lowspeed/flow.h) uses two approximations to the mass around a radial velocity face. Advection averages the integrated masses of the two adjacent cells, each weighted by its centre radius. The viscous solve multiplies the face radius by the width-weighted mean density and the staggered volume's remaining dimensions. The weights agree for uniform radial spacing and equal densities. They can differ across the density jump or on stretched cells. The size of that local difference alone cannot determine the error in drop speed. Compare the fine and baseline trajectories alongside the volume budget.

The initial gauge pressure is spatially constant. On the [first step](../../solver/lowspeed/stepper.cpp) the solver projects the velocity after gravity and capillary forcing, before the first viscous solve. This establishes the hydrostatic and interface pressure gradients before the no-slip sidewall damps the velocity. The usual projection still follows the viscous solve. Separate [hydrostatic checks](02-pressure.md#hydrostatic-balance-at-a-no-slip-wall) cover inviscid layers with slip sides and viscous layers with no-slip walls. Compare the experiment with the late-window and station speeds, since starting from rest omits the physical release.

## Short cross-check on the stretched grid

[Measured] With the base grid and unchanged material inputs, set `t_end` to 0.1 s and `output.every` to 0.025 s in [the case file](../../cases/settling.json). Both backends completed 340 steps. The instantaneous downward phase speeds were 21.9172 mm/s on CPU double and 21.9183 mm/s on Metal single. The two vertical centroids differed by 0.029 μm. Neither backend missed a pressure or viscous tolerance. Metal used [one pressure refinement](02-pressure.md#small-pressure-increments-in-single-precision). This checks the startup calculation on a common grid. The drop was still accelerating.

## Results at the measurement station

The long run predicted **28.265 mm/s**, 2.78% above the measured 27.5 mm/s. The centroid crossed 240 mm at 8.593535 s and 260 mm at 9.301122 s. The least-squares fit through the two interpolated endpoints and 2,406 intervening samples gave 28.26492 mm/s. Dividing 20 mm by the crossing time difference gave 28.26507 mm/s. Both use the same trajectory.

![Acceleration, five speed comparisons, station crossings and drop shapes](../results/settling.svg)

The calculation took 34,000 steps. The centroid travelled 279.754 mm in 10 s. The final 0.8 s gave 28.26512 mm/s, within 0.00021 mm/s of the station result. The late mean phase velocity was 28.20767 mm/s. The [displacement check](26-trajectory.md#results-for-the-settling-drop) explains this distinction. Peak relative volume drift was 2.76 × 10⁻¹² or less. Every saved half-fraction contour remained connected and within the fine band. Its height-to-width ratio ranged from 0.972 to 0.988 in the final window.

All five runs and the four sensitivity limits passed. The [result table](../results/settling.csv) includes the station flag, shape, pressure and divergence checks. The [sensitivity table](../results/settling_checks.csv) includes a 0.0435% change between base and long late speeds. The longer run also changes the starting height and the limits of the refined band. The comparison does not isolate travel distance alone.

A same-build [restart](../run.md) from the 9.1 s checkpoint repeated the final 3,060 steps. It reproduced the uninterrupted history and all 101 field snapshots, including the nine new snapshots after restart. The numerical state on completion matched. The checkpoint records elapsed time and includes it in the checksum, so these two entries differed.

## Results over 3.2 seconds

Each short run passed its speed, motion, shape, volume and solver checks. The interval 2.4–3.2 s samples an apparent plateau after about 87 mm of travel. The measurement is farther down the column. Changes in the last column use the absolute difference from the baseline centroid speed divided by 27.5 mm/s.

| Run | Steps | Travel (mm) | Centroid fit (mm/s) | Phase mean (mm/s) | Error vs experiment | Change |
|---|---:|---:|---:|---:|---:|---:|
| Base | 10,880 | 87.559 | 28.253 | 28.195 | +2.74% | — |
| Finer grid | 15,168 | 87.101 | 28.107 | 28.069 | +2.21% | 0.530% |
| Half time step | 21,728 | 87.352 | 28.186 | 28.127 | +2.49% | 0.245% |
| Equal-area cylinder | 10,880 | 87.811 | 28.379 | 28.320 | +3.20% | 0.457% |

Grid refinement reduced the speed by 0.146 mm/s. It also reduced the largest time step from 295 to 211 μs. Halving the cap alone reduced the speed by 0.067 mm/s, with the same grid as the base case. The two spatial resolutions and the separate step test give no independent estimate of the continuum speed. Moving the side wall from 85.0 to 95.9 mm increased the speed by 0.126 mm/s. Both cylinders lack the corners of the tank.

## Earlier calculation for comparison

The [initial run table](../results/settling_initial.csv) and [sensitivity checks](../results/settling_initial_checks.csv) record the calculation before the first-step pressure treatment and the annular curvature correction described above. This baseline used the same inputs and has been rescored with the same window definitions. All five variants met the criteria. The 10 s trajectory covered 279.18 mm. Its centroid crossed 240 and 260 mm at 8.6110 and 9.3200 s. The fit through both crossings and the intervening time steps gave 28.2075 mm/s, 2.57% above the measured value. Dividing the distance by elapsed time gives 28.2076 mm/s. The two values share the same trajectory.

The baseline sensitivity to refining the grid was 0.440% of the measured speed. Halving the time cap changed it by 0.249%, changing the cylinder diameter by 0.457% and extending the distance by 0.045%. None of these comparisons estimates the effect of the omitted physics or removes the difference between a square column and an axisymmetric vessel.

## Compare the five trajectories

The [field explorer](../run.md) opens the positive-radius side of the column and follows the falling drop. In Bash or zsh, after the [extended run](../reproduce.md#repeat-all-17-studies), build it with

```sh
python3 solver/tools/viewer.py runs/all/settling/{long,fine,base,half,wide} \
  --label "10 s column" --label "Finer grid" --label Baseline \
  --label "Half time step" --label "Wider vessel" \
  --stride 4 --out runs/settling.html
open runs/settling.html
```

Use **Drop travel** to locate the measurement region in the 10 s calculation. **Drop velocity ↓** shows the instantaneous downward phase velocity in mm/s. The colour scale for **Speed** shows the local velocity magnitude in m/s, including motion inside the drop. Select **Vertical velocity** to see the sign, with positive values pointing up. The [trajectory check](26-trajectory.md) measures how closely the time integral of the phase velocity matches the centroid displacement. The viewer thins the snapshots to 0.4 s intervals. The reported fits use every solver step, including the steps between saved fields.
