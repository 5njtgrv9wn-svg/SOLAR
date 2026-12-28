# Rise of a deformable bubble in a no-slip box

This benchmark tests gravity, capillarity, viscous stress, pressure projection and interface advection together. The targets come from independent discretizations of an idealized initial value problem. They are numerical comparisons, with no experimental error bars.

## Set-up and reference values

Use [Adelsberger et al., case 1, §3, Fig. 1 and Table 2](https://www.ins.uni-bonn.de/media/public/publication-media/INS_Preprint_BubbleBenchmark.pdf?pk=1281#page=5), with the vertical coordinate renamed z. The full box is 1 × 1 × 2 with six no-slip walls. The liquid initially surrounds a sphere of radius 0.25 at (0.5,0.5,0.5). Both phases start at rest. SOLAR assigns the light phase to fraction 1. The input uses SI units and overrides the nominal fluid records. The bubble has density 100 and dynamic viscosity 1. The outer liquid has density 1000 and viscosity 10. Gravity acts downwards at 0.98 and surface tension is 24.5. These give Re = 35 and Eo = 10 using the outer density and the initial diameter D = 0.5. The flow is three-dimensional throughout. No quarter-domain symmetry, axisymmetric reduction or lateral slip is imposed.

[The case](../../cases/bubble_3d.json) sets the N = 32 time cap. The [study](../../solver/tools/bubble_3d.py) writes each derived case and mesh recipe in its own batch. Every mesh has N × N × 2N cubic cells across 2 × 2 × 2 blocks. Here N takes the values 32, 48 and 64. The box generator's level is always `coarse` because the requested counts are explicit. The checker verifies the 24 exterior patches and 12 internal joins. Advance to 3 s at CFL 0.35 with capillary factor 0.5 and step cap 0.1/N. Repeat N = 48 with 0.05/N. The Metal study also includes N = 32 CPU double for direct comparison with Metal single.

[Reference data](../../data/bubble_3d.csv) retain two distinct definitions of the observations.

- [Turek, Mierka and Bäumler, report 580, §2.2 and Table 2](https://d-nb.info/1149366818/34#page=6) select the L3 results at Δt = 10⁻³/64. At t = 1 and 3, the phase-mean vertical velocities are 0.35709 and 0.34876. For diagnostics use the corresponding initial-to-current area ratios 0.97418 and 0.95925, normalized vertical spans 0.78708 and 0.73368, and horizontal spans 1.10608 and 1.15776. This table's vertical positions appear to be relative to the starting height. We do not use them in the height check.
- [Garcke, Nürnberg and Zhao, Example 7 and Table 7](https://arxiv.org/pdf/2212.08398#page=26) give the absolute centroid height. Their ALEₙ-SP calculation peaks at 0.3603 at 0.8800 s, reaching a height of 1.4680 at 3 s. Their Eulerian-SP calculation peaks at 0.3519 at 0.7760 s and reaches 1.4607. Both rows are saved separately. The comparison uses ALEₙ-SP, and the other row shows the spread between two published methods. The free-slip example and visually estimated work of others in the same paper are excluded.

## Measurements and acceptance criteria

The phase velocity is the volume-fraction weighted average of vertical velocity. The centroid uses the same weights and cell centres. Record the peak over **all** steps. At each of 25 snapshots including the endpoints, independently integrate volume, height and velocity from the float32 fields and check them against the step history. This guards against changes in the field order or an incorrect phase. The maximum absolute snapshot discrepancy must be below 10⁻⁶ in height and speed, and the relative volume difference below 10⁻⁶.

The following are preselected engineering tolerances.

- On N = 64, require both fixed-time velocities within 2%, final height within 0.020 and peak speed within 3% of their respective targets. Flag a peak-time discrepancy above 0.15 s for review. The peak is shallow and its reported time varies appreciably between methods.
- For each fixed-time velocity and the total rise from the initial centroid, require a change ≤ 1% from N = 48 to 64, ≤ 0.5% when halving the step cap at 48, and ≤ 0.5% between devices at 32 when using `--metal`. Each change is the first value divided by the second, minus one. Also show the 32-to-48 difference.
- Every run must reach its endpoint with zero linear tolerance misses, a closed tank, no warnings, fraction extrema within [−10⁻⁶, 1 + 10⁻⁶], maximum Δt‖div u‖∞ below 10⁻³ and relative initial volume error at most 10⁻⁶. Bound the maximum relative volume drift by 10⁻⁵ in double and 10⁻⁴ in single.

### What the reconstructed surface measures

[The shape diagnostic](../../solver/tools/bubble_shape.py) filters the fraction once with separable weights (1,4,1)/6. It cuts the 0.5 isosurface using a symmetric subdivision of each cube of eight cell centres into 24 tetrahedra. The filter affects this postprocessing only. The area includes every resolved component. Spans use extrema of triangle vertices, with separate x and y values to expose asymmetry. A contour too close to a wall is rejected. The published area ratio uses πD²/A. For comparison, sphericity uses (36πV²)^(1/3)/A with V integrated from the raw fractions.

On synthetic centred spheres, [the tests](../../solver/tests/test_bubble_shape.py) give sphericities of 1.01241, 1.00279 and 0.99946 for N = 32, 48 and 64. Values above one are left visible. Filter bias, the finite spacing of cell centres and imperfectly resolved tails can all affect these measurements. Shape estimates are diagnostics and do not determine acceptance. See [the validation record](../validation.md) for results.

## Results on the three meshes

The [five runs](../results/bubble_3d.csv) met the prescribed reference, time-step, mesh and device limits. The 64 × 64 × 128 calculation used 1,920 Metal single steps.

| Quantity | Reference | Finest solution | Difference |
|---|---:|---:|---:|
| Mean velocity at 1 s, m/s | 0.35709 | 0.35938 | +0.641% |
| Mean velocity at 3 s, m/s | 0.34876 | 0.35046 | +0.486% |
| Peak velocity, m/s | 0.3603 | 0.36048 | +0.049% |
| Time of peak, s | 0.8800 | 0.89219 | +0.01219 s |
| Final centroid, m | 1.4680 | 1.47707 | +0.00907 m |

The [largest changes](../results/bubble_3d_changes.csv) across the two fixed-time velocities and total rise were 0.0971% for N = 48 versus 64, 0.0881% for the step change and 0.0275% between CPU double and Metal single at N = 32. The finest peak volume drift was 1.03 × 10⁻⁷ or less. At 3 s the normalized vertical span was 0.73% below the reference. The [shape table](../results/bubble_3d_frames.csv) gives the reconstructed area and spans at all 25 times for each run.

![Three-dimensional no-slip bubble rise compared with published velocities, height and shape](../results/bubble_3d.svg)
