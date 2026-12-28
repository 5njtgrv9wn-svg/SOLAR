# What SOLAR has been tested against

The standard series completed **73 runs** on an Apple M6 with 16 GiB of unified memory. The 51 CPU double and 22 Metal single runs advanced 54,570 time steps. All nine study scripts passed their stated checks. No pressure or viscosity solve missed its residual tolerance. Those statements cover the selected tests and resolutions. They do not imply that every mesh resolves every feature.

Including the optional studies, **16 of 17 studies passed**. All [164 integrations](results/runs.csv) completed, with 94 CPU and 70 Metal runs, 190,065 steps and 1,317 saved fields. All 109 low-speed and 55 compressible calculations reached their target time. The [helium sphere](research/20-shock-sphere.md) missed one experimental speed on every grid. The extended series reports a failure for that reason.

See [how to reproduce the runs](reproduce.md). The protocol links give the inputs, measured or calculated reference, scoring method and limitations. The CSV links give individual results. Engineering limits express the intended use of a particular comparison. They are separate from experimental uncertainty.

## Low-speed motion

| Study | Runs | Main result | Scope |
|---|---:|---|---|
| [Hysing 1](research/09-bubble.md) · [CSV](results/hysing1.csv) | 5 | On 128 × 256 cells the minimum circularity, peak rise speed and final centroid were within 0.08% of the reference. | Numerical benchmark. Includes an independent time-step change and a same-grid backend check. |
| [Hysing 2](research/13-interface-figures.md) · [CSV](results/hysing2.csv) | 3 | Relative volume drift below 1.31 × 10⁻¹³ at density ratio 1000. | Stress test. Breakup and the minimum circularity remain resolution dependent. |
| [Dam break](research/10-free-surface.md) · [CSV](results/dambreak_summary.csv) | 3 | The finer-grid RMS travel-time error was 4.51% of the measured travel time to the last station. | Experiment. The front reached that station **12.81 ms early**, outside the observed repeat spread. |
| [Viscous pipe flow](research/07-rheology.md) · [CSV](results/rheology.csv) | 12 | Relative profile L² errors of 0.114% in 97.7 Pa s oil startup and 0.0498% in a xanthan core with an oil annulus. | Analytical flow tests. The core flow exercises a limited shear-rate range. |
| [Silicone oil in water](research/16-oil-water.md) · [CSV](results/oil_drop.csv) | 6 | Mean pressure jumps of 82.196 and 75.197 Pa against 82.2 and 75.2 Pa on 64 × 128 CPU meshes. | Young–Laplace balance with measured material properties. |
| [Translating sphere](research/11-spatial.md) · [CSV](results/spatial.csv) | 17 | Relative pressure-jump errors of 0.556% in 3D and 0.093% in axisymmetry on the finer CPU grid. | Shape, speed, conservation and symmetry. A [one- versus eight-block check](results/spatial_checks.csv) gave identical final field bytes. |

![Computed dam front and measured arrival times](results/dam-front.svg)

The optional [large sphere](results/large_drop.csv) advanced 2,097,152 cells across 64 blocks on Metal. Its mean pressure jump differed by 0.125% from the analytical value. Peak relative volume drift was 7.89 × 10⁻⁹. See the [measured footprint](research/15-memory.md). The [4,096,000-cell study](research/24-block-scale.md) isolated input partitioning. On Metal all five fields and the history matched byte for byte between one and 1,000 blocks.

### Additional low-speed studies

| Study | Runs | Result and limitation |
|---|---:|---|
| [All supported pairs](research/23-pair-drop.md) · [CSV](results/pair_drop.csv) | 44 | All 11 pairs in both phase orders on CPU and Metal. The largest mean pressure jump error was 0.133%. Static balance only, one mesh and a 5 ms interval. |
| [Settling drop in oil](research/17-settling.md) · [CSV](results/settling.csv) | 5 | At 240–260 mm of travel the speed was 28.265 mm/s, 2.78% above the measured 27.5 mm/s. The short grid, time and vessel tests each changed speed by less than 0.54% of the measurement. The cylinder approximates a square tank. |
| [3D bubble rise](research/19-bubble-3d.md) · [CSV](results/bubble_3d.csv) | 5 | At 64 × 64 × 128 the two fixed-time velocities were within 0.65% of numerical reference values. The final height was 9.1 mm above the selected reference. |
| [3D flow reversal](research/21-deformation.md) · [CSV](results/deformation.csv) | 5 | On 128³ cells the returned shape differed by 3.61% of initial volume. The motion is prescribed. Thin sheets and connectivity depend on resolution. |

![Projected water thickness during reversible transport and return](results/water-depth.svg)

### Supplementary viscous wave

The [standing-wave test](research/28-viscous-wave.md) compares a moving interface with an analytical solution at equal kinematic viscosity. It adds eight CPU runs and four Metal runs outside the 17 studies. All [12 runs](results/viscous_wave.csv) and [12 comparisons](results/viscous_wave_checks.csv) passed. At 96 cells per wavelength, the RMS errors in signed amplitude were 0.222% and 0.560% on CPU and 0.245% and 0.572% on Metal for density ratios of 1 and 10. Errors are relative to the initial amplitude. The analytical model assumes small amplitude and infinite depth.

![Signed amplitudes on Metal and changes in CPU error across three grids at two density ratios](results/viscous_wave.svg)

## Compressible motion

| Study | Runs | Main result | Scope |
|---|---:|---|---|
| [Water–air tubes](research/14-shocks.md) · [CSV](results/tubes.csv) | 12 | Fine second-order pressure L¹ errors of 0.255% and 0.190%. Both shock positions were within 3.11 mm. | Exact Riemann solutions and a translating contact. The liquid runs required pressure repair. |
| [Mach 1.22 shock through a helium cylinder](research/14-shocks.md) · [CSV](results/shock_bubble.csv) | 3 | All six fitted speeds were inside the experimental bands at the three extraction thresholds. | Short-time centerline tracks to 304 μs. The finest grid used Metal. |
| [3D contact and shock](research/18-shock-3d.md) · [CSV](results/shock_3d.csv) | 12 | Largest front position error of 0.1851 cells. All saved transverse planes were uniform. | Plane waves in three directions on eight blocks. See the separate [curved interface comparison](research/20-shock-sphere.md). |

![Computed pressure release in water and air compared with exact cell averages](results/shock-tubes.svg)

Read the [HLLC design and pressure repair](research/12-hllc.md) alongside the numbers. The fine Guisset run needed 72 repair patches and reached 678 Pa. First-order Guisset approached zero pressure. A positive pressure cannot establish physical accuracy in a liquid near vaporization. The translating contact retained its pressure and velocity. The error against exact cell averages grew over the first three meshes. Its [error against the sharp step](research/14-shocks.md#results) decreased from 0.753% to 0.240%. In a separate [ten-run comparison](research/25-contact-travel.md) after 100 mm of travel both error measures agreed. The second-order density error decreased from 1.749% to 0.233%.

### Additional shock studies

| Study | Runs | Result and limitation |
|---|---:|---|
| [Planar impact](research/22-planar-impact.md) · [CSV](results/planar_impact.csv) | 24 | At 640 cells the worst contact and refracted shock speed errors were below 0.307% and 0.011%, respectively. Exact planar solutions apply to the initial gas interaction only. |
| [Shock through a helium sphere](research/20-shock-sphere.md) · [CSV](results/shock_sphere.csv) | 4 | **Failed experimental comparison.** All four integrations met numerical checks. The incident, refracted and transmitted wave speeds agreed with the experiment. The initial upstream gas boundary moved too fast on all grids. |

The 1,152,000-cell spherical run gave 239.5 m/s against 190 ± 19 m/s for the initial upstream motion. The [local velocity check](results/pole_motion.csv) confirms acceleration of the gas near the measured point. [Four further input combinations](results/shock_sphere_sensitivity.csv) failed the same comparison. In [eight follow-up runs](research/27-sphere-refinement.md#results) the 3,888,000-cell fits reached 241.5 m/s with the nominal shock and 215.5 m/s with its measured speed. Both exceed the upper limit. These additional diagnostics are outside the 164-run table.

![Pressure fields, helium and experimental discrepancies for a shocked sphere](results/shock_sphere.svg)

## Numerical and property checks

- The [interface](research/01-interface.md), [pressure projection and hydrostatic balance at a no-slip wall](research/02-pressure.md#hydrostatic-balance-at-a-no-slip-wall), [staggered momentum and stresses](research/04-discretization.md) and [surface forces](research/06-surface-tension.md) have component tests. [Capillary results](research/08-capillary.md) include stationary balance and the period and damping of a standing wave.
- [Compressible equations and reference construction](research/03-compressible.md) describe the independent Riemann calculation and feature tracker. The code checks conservation against boundary transfer for both partial masses, three components of momentum and total energy. Volume fraction follows a separate nonconservative equation.
- [Material checks](research/05-viscosity.md) compare formulas with reference values and compare Python, C++ and Metal implementations. The maximum difference over 122,880 Metal viscosity lookups was 0.0948% against the double formulas. This bounds the sampled lookup error only. Use the [record ranges and source notes](../fluids/FORMAT.md) when selecting physical inputs.
- [Centroid displacement and velocity](research/26-trajectory.md) give two estimates of how far phase one travels in a closed tank. The largest mismatch through 3 s fell from 3.56 mm to 0.50 mm across the three 3D bubble meshes.
- A [restart comparison](../solver/tests/test_restart.py) covers the planar bubble, 3D sphere, 2D gas shock and 1D liquid release. A resumed run on the same backend and precision must reproduce all scientific output files byte for byte. Wall time is excluded.

There is no validation here for an arbitrary mixture, turbulence, boiling, phase change, surfactant transport, structural deformation or heat transfer. The two flow models solve different equations. Both use common orthogonal grid lines across block joins.
