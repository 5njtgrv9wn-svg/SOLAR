# Rising bubble validation protocol

## Evidence

[Hysing et al., 2007 preprint, §2–4 and Tables 5 and 12](https://www.mathematik.tu-dortmund.de/lsiii/cms/papers/HysingTurekKuzminParoliniBurmanGanesanTobiska2007.pdf)
and the [journal article](https://doi.org/10.1002/fld.1934) describe two numerical benchmarks. Use the finest TP2D row of preprint Table 5 for the case 1 comparison. The inputs describe idealized fluids. The names in the cases only identify phases with prescribed properties. The experiment compares implementations of a mathematical model. It cannot establish the accuracy of a real oil or air property model.

## Setup

Use four aligned blocks in a 1 m × 2 m tank with 32 × 64, 64 × 128 and 128 × 256 square cells, h the cell width. Gravity points down with magnitude 0.98 m/s². The lower and upper boundaries are no-slip and the side walls have free slip. At rest a circular bubble of radius 0.25 m is centered 0.5 m above the base and midway across the tank. The exterior has density 1000 kg/m³ and dynamic viscosity 10 Pa s. For case 1, bubble density, dynamic viscosity and interfacial tension are 100 kg/m³, 1 Pa s and 24.5 N/m. Case 2 uses 1 kg/m³, 0.1 Pa s and 1.96 N/m. Advance to 3 s. Use Δt ≤ 0.1 h in SI numerical values with CFL ≤ 0.35 and capillary bound 0.5√[(ρ₁+ρ₂)h³/(4πσ)]. Repeat the 64 × 128 run with Δt halved and compare CPU double with Metal single on the same grid and nominal time step. Record the phase volume budget and fraction extrema.

## Measures and limits selected before the integrated runs

Track the phase-one area, area-weighted vertical position and mean vertical velocity using the finite-volume fractions and face velocities. Compute the circularity 2√(πA)/P with A from the unsmoothed area, and P from marching squares on the 0.5 contour of a single 3 × 3 binomial average of the fractions. This suppresses a grid-scale corrugation of cell averages. Measure on every time step. A closed contour is required. Report the minimum circularity and maximum mean rise speed and their times. Use extrema of the samples without fitting or phase alignment.

| Case 1 quantity | Preprint reference | SOLAR engineering limit on the fine grid |
|---|---:|---:|
| Minimum circularity | 0.9013 | relative error ≤ 1% |
| Time of minimum | 1.9041 s | absolute error ≤ 0.15 s |
| Maximum rise speed | 0.2417 m/s | relative error ≤ 1% |
| Time of maximum | 0.9213 s | absolute error ≤ 0.08 s |
| Final vertical position | 1.0813 m | relative error ≤ 1% |

Require relative phase-volume error at every sample ≤ 10⁻⁵ on CPU double and ≤ 10⁻⁴ on Metal single, and fractions in [0,1] within 10⁻⁶. Report all mesh changes. Require deviations of the three scalar values (excluding event times) from the standard medium CPU run of at most 0.5% for each of the time-step and Metal comparisons. These tolerances are project choices.

Case 2 is a high-contrast stress test. Published groups diverge at breakup. Report the case 2 histories and morphology separately without declaring a unique post-breakup answer or scoring it against case 1.

## Results

[Case 1](../results/hysing1.csv) met all five fine-grid limits. At 128 × 256 the minimum circularity was 0.901516 at 1.88901 s, the peak rise speed was 0.241890 m/s at 0.923598 s and the final centroid was 1.081969 m. The largest relative error in the three scalar values was 0.0785%. The 32 × 64 minimum occurred at 2.18125 s. Its timing error exceeds the fine-grid criterion. Halving the medium step and switching the medium run to Metal changed the three scalar values by at most 0.0212% and 0.038%, respectively. The largest relative volume discrepancy on Metal was 2.44 × 10⁻⁸.

[Case 2](../results/hysing2.csv) retained phase volume to within 1.31 × 10⁻¹³. The minimum circularity fell from 0.73920 to 0.70288 to 0.63037. The final centroid rose from 1.11791 m to 1.12915 m to 1.13296 m. The [overlaid contours](../results/bubble-shapes.svg) show the thin trailing structures responsible for much of the change. Even the two finer meshes disagree on their extent.
