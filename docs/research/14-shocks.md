# Compressible validation protocol

The [model and reference note](03-compressible.md) identifies the primary sources, mixture law and analytic solution. Apply the tests below to the integrated executable, including its mesh and case readers, energy closure, output and boundary accounting. These engineering checks were set before the full integrated series, after preliminary kernel trials and an integrated contact smoke test. In the preliminary trials, unmodified HLLC produced negative absolute pressures in some mixed cells for highly compressed liquid. A stable wave speed alone is insufficient for these cases. Track correction passes and retries separately.

## One-dimensional tests

Use Cartesian tubes split into two blocks with transmissive ends, CFL 0.4, CPU double. End the two liquid release tests at 240 μs so the comparison is uncontaminated by exit of the leading rarefaction. For Wong this is earlier than the paper's 300 μs. The interface is on a cell face on all these meshes. The pressure and velocity targets are recovered from exact cell-averaged conservative states. Locate the contact by interpolating α = 0.5. For the shock interpolate half the jump from right star pressure to undisturbed pressure on the right-going front. Score the finest second-order integrations, retain coarser results, and compare with the first-order scheme.

| Case | Cell counts | Test |
|---|---|---|
| Contact at 10 m/s, 250 μs | 100, 200, 400 | Maximum relative pressure and speed deviation < 10⁻⁸, contact within one cell. |
| Guisset | 250, 500, 1000 | Each front within 0.005 m, L¹ pressure, density and velocity errors each below 4% of the exact L¹ norm. Fraction L¹ error below 0.008 times domain length. |
| Wong | 300, 600, 1200 | Same as Guisset. Include residual phase masses as specified in the paper. |

For both liquid release tubes, report the two front errors at every resolution and require a decrease in pressure and density L¹ errors from the coarsest to finest grid. The moving contact is scored on pressure and speed equilibrium and position only. For every accepted step require α in [0,1] within 10⁻⁹, nonnegative partial masses within 10⁻⁹ kg/m³, positive absolute pressure and positive squared sound speed. For each mass, energy and x-momentum require the maximum sampled budget residual below 10⁻⁹ relative to the larger of the initial magnitude, net transferred magnitude and 10⁻²⁰ in SI units. Record the physical time and fallback counts. A positive numerical pressure is not a cavitation model.

## Shock and helium cylinder

Use the reported gas mixture and M = 1.22 incident shock in [the source note](03-compressible.md). The radius is 25 mm. The upstream edge lies at +25 mm, the shock starts at +52 mm and travels left. This gives enough time before impact to measure the full incident window. Use a 325 mm × 44.5 mm half-domain with x beginning at −175 mm, mirrors at z = 0 and 44.5 mm and extrapolation at both ends. Sample the first cell row every 2 μs through 304 μs, relative to the initial condition. Record full snapshots every 19 μs.

Compare 650 × 89 and 1300 × 178 cells with two or more aligned blocks. Repeat the coarse run on the second device. Use the preselected [six speed bands](../../data/shock_bubble.csv), fit windows, resolution checks and 25%, 50% and 75% level stability criteria implemented by [the tracker](../../solver/tools/shock_tracker.py). Report missing or ambiguous features explicitly. For the two backends at identical resolution also compare the nominal speeds within 2% of the experimental speed and the pressure and fraction fields at final time. Require positive pressures, bounded fractions within 10⁻⁶, nonnegative masses within 10⁻⁶ kg/m³ and global relative mass and energy budget errors below 10⁻⁴ in single or 10⁻⁹ in double. Assess experimental agreement separately from the 1D verification.
## Results

The [tube table](../results/tubes.csv) reports every resolution, including the first-order comparison. In the moving contact the position error fell from 0.905 to 0.0446 mm, with relative pressure and velocity errors below 4 × 10⁻¹³. Relative density L¹ **increased** from 0.0323% to 0.2399% across these three meshes. The displacement is only 2.5 mm, one cell even on the finest grid. The score concerns pressure and velocity equilibrium. Keep the exact-volume-average density error for consistency with the release-wave comparisons.

A second diagnostic, `L1_rho_sharp`, integrates the absolute error of the computed piecewise-constant density against the two **unaveraged** constant states. In the cell containing the exact jump, take the weighted sum of the absolute errors on its two sides. The original metric takes an absolute value after averaging the reference over that cell. Absolute values and averaging need not commute. Divide both integrals by the exact mass per unit cross-sectional area.

| Cells | Travel in cells | Density L¹ vs exact cell averages | Density L¹ vs sharp step |
|---:|---:|---:|---:|
| 100 | 0.25 | 0.0323% | 0.7526% |
| 200 | 0.50 | 0.0785% | 0.5356% |
| 400 | 1.00 | 0.2399% | 0.2399% |

The two measures agree when the discontinuity falls on a face. The [100 mm contact study](25-contact-travel.md) places the final discontinuity on a face at all five resolutions and compares both spatial orders. It also derives bounds on these sharp-step errors from the original scores alone.

| Finest second-order result | Guisset | Wong |
|---|---:|---:|
| Relative pressure L¹ | 0.255% | 0.190% |
| Relative density L¹ | 0.250% | 0.217% |
| Relative speed L¹ | 0.614% | 0.570% |
| Absolute contact error | 0.431 mm | 0.392 mm |
| Absolute shock error | 3.102 mm | 2.915 mm |
| Repair patches | 72 | 3 |
| Retried steps or attempts | 0 | 1 |

![Pressure and phase fraction in the two water–air tubes](../results/shock-tubes.svg)

The lowest accepted pressure in fine second-order Guisset was 678 Pa. First-order Guisset needed 4,193 repair patches and reached roughly 0.002 Pa. First-order shock errors in both liquid releases exceeded 11 mm. Use the pressure histories and the [repair description](12-hllc.md) when interpreting these results.

| Feature | Experimental band, m/s | 650 × 89 CPU, m/s | 1300 × 178 Metal, m/s |
|---|---:|---:|---:|
| Incident shock | 410 ± 41 | 419.70 | 418.93 |
| Refracted shock | 900 ± 90 | 945.02 | 950.42 |
| Transmitted shock | 393 ± 39 | 379.54 | 378.82 |
| Upstream interface | 170 ± 17 | 181.88 | 182.26 |
| Downstream interface | 145 ± 15 | 149.32 | 149.05 |
| Jet | 230 ± 23 | 219.85 | 224.14 |

All [six tracks](../results/shock_bubble.csv) satisfied their bands on all three runs at all three thresholds. The table uses the 50% level. The [run diagnostics](../results/shock_bubble_runs.csv) show no retries or fallback steps, and maximum relative mass and energy errors of 4.06 × 10⁻⁶. The largest CPU–Metal speed difference on the common 650 × 89 grid was 5.12 × 10⁻⁶ times the corresponding experimental value. These short axial tracks test the wave speeds and interface motion through 304 μs. Vorticity and late breakup are outside the comparison.

![Computed pressure and composition, with speed comparisons](../results/shock-bubble.svg)
