# Reversible deformation of a sphere in three dimensions

This tests geometric volume-of-fluid advection with a prescribed solenoidal velocity. There is no momentum solve, pressure projection, gravity, diffusion or capillary force. The velocity initially stretches the water phase into a thin sheet and then reverses. At the return time every exact trajectory reaches its starting point. A conservative method can still put the fluid in the wrong cells, so the primary metric is the integrated absolute error of the final fractions.

## Reference problem

Use the LeVeque field and the spherical test described by Enright. The unit cube contains a sphere of radius 0.15 centred at (0.35, 0.35, 0.35). All coordinates in the equations below are in units of 1 m. The velocity scale is 1 m/s. Let T = 3 s be the **return time**. The cosine itself has period 2T. [Enright, thesis, §3.5, p. 38](https://web.stanford.edu/group/fpc/Publications/Enright%20Thesis.pdf#page=50) [Cifani et al., Computers & Fluids 136 (2016), §4.3](https://pure.rug.nl/ws/portalfiles/portal/98712405/1_s2.0_S0045793016302110_main.pdf#page=8)

```
u =  2 sin²(πx) sin(2πy) sin(2πz) cos(πt/T)
v =   −sin(2πx) sin²(πy) sin(2πz) cos(πt/T)
w =   −sin(2πx) sin(2πy) sin²(πz) cos(πt/T)
```

The spatial divergence vanishes because the three derivatives share a factor and their coefficients sum to zero. The normal velocity vanishes at each exterior face. The time-dependent multiplier can be integrated separately. The trajectory at time t equals that of the steady spatial field at parameter (T/π) sin(πt/T). This parameter is equal at t and T−t, reaches its maximum at 1.5 s and vanishes at 3 s. Thus the two times have identical exact material locations and opposite velocities.

## Reproduce

Use the SOLAR root with the mesh tools and solver built. Give each command a fresh destination.

```sh
python3 solver/tests/test_deformation.py
python3 solver/tools/deformation.py --out runs/deformation --metal
python3 solver/tools/deformation.py --read runs/deformation --results runs/deformation_review
```

The first command is an offline synthetic check. With `--metal`, the second runs CPU double at 32³, then Metal single at 32³, 64³, 96³ and 128³. Without that flag it runs CPU double at 32³, 64³ and 96³. The last command reads the saved batch, automatically detecting the Metal series. The summaries are `deformation.csv` and `deformation_frames.csv`. A failed numerical criterion returns a nonzero exit status and retains both summaries. Inconsistent inputs, history, mesh or field metadata stop the rescore.

The [case](../../cases/deformation.json) gives the 32³ settings. The driver reads database densities for water and air at 293.15 K. Water is phase 1. Its initial fraction C is the integrated volume of the sphere in each cell divided by cell volume. The initial velocity entry is a placeholder for prescribed transport. The case key `T` denotes temperature in K. The return time in seconds is `vortex_period`.

For each N, use a uniform N³ grid in eight equal aligned blocks, slip walls on all six sides, h = 1/N, `dt_max` = 1/(8N) s and `cfl` = 0.5. Each mesh is generated directly at the box tool's coarse level. The time step cap gives 24N steps. Along a coordinate column, both normal faces have the same sign or vanish. The sum of the three outgoing swept-volume ratios is therefore bounded by (2+1+1) Δt/h = 0.5. This bound is specific to the prescribed field.

The driver prescribes exact face averages at each step midpoint. With Xᵢ = sin²(π i h) and Dᵢ = (Xᵢ₊₁−Xᵢ)/(πh), the face values without the cosine are 2XᵢDⱼDₖ, −DᵢXⱼDₖ and −DᵢDⱼXₖ. Discrete divergence cancels in exact arithmetic. The [split interface method](01-interface.md) cycles the six sweep orders xyz, zyx, yzx, xzy, zxy and yxz. A finite-step split need not preserve exact y–z symmetry.

The nine full fields are saved every 0.375 s. Each saved velocity component averages two opposing face values at the **frame time**. The scorer independently computes these cell values with trigonometric identities and checks all cells. The driver regenerates these velocities analytically for output. Direct inspection of stored velocities checks the prescribed field and timing only. The transported fractions and reported divergence exercise the actual midstep velocities used by the device. History samples are N/4 steps apart, every 0.03125 s including both endpoints.

## Quantities and published comparisons

At t = T use the following definitions. Here V₀ = h³ Σ Cᵢ(0) and sums run over every cell. The [scorer](../../solver/tools/deformation.py) reads binary32 fractions for both initial and final fields on both devices. [Cifani et al., equations 33–36, p. 426](https://pure.rug.nl/ws/portalfiles/portal/98712405/1_s2.0_S0045793016302110_main.pdf#page=7)

```
E1 = h³ Σ |Cᵢ(T) − Cᵢ(0)|               [m³]
E2 = E1 / V₀
E3 = h³ Σ (Cᵢ(T) − Cᵢ(0)) / V₀
order = log(E1_coarse / E1_fine) / log(N_fine / N_coarse)
```

E2 normalizes a two-sided shape discrepancy by the starting volume. It can exceed one. E3 measures signed net change of the saved field and can be close to zero at high E2. The separate volume-budget checks use solver histories at working precision. The rate formula accounts for the non-doubling refinements. Report rates only between grids on the same backend.

Published E1 values provide scale. Cifani et al. reported gVoFoam at CFL 0.5. Owkes and Desjardins used an unsplit geometric flux. The algorithms, reconstructions and stepping differ from SOLAR's. Their numbers illustrate resolution effects and do not specify exact target errors. [Cifani et al., Table 4](https://pure.rug.nl/ws/portalfiles/portal/98712405/1_s2.0_S0045793016302110_main.pdf#page=8) [Owkes and Desjardins, JCP 270 (2014), equation 32 and Table 4](https://ctflab.mae.cornell.edu/papers/Owkes%2C%20Desjardins.%202014.%20A%20computational%20framework%20for%20conservative%2C%20three-dimensional%2C%20unsplit%2C%20geometric%20transport%20with%20application%20to%20the%20volume-of-fluid%20%28VOF%29%20method.pdf#page=22)

| N | gVoFoam | Owkes and Desjardins |
|---:|---:|---:|
| 32 | 0.00918 | 0.006978 |
| 64 | 0.00311 | 0.002096 |
| 128 | 0.000906 | 0.0005625 |

## Prespecified SOLAR checks

These are engineering limits set before the SOLAR series. They are independent of the published papers' acceptance criteria.

- Require E1 ≤ 0.018 (32/N)^1.25 m³. This allows about twice the published gVoFoam error at 32³ and a slower reduction on refinement. Require E1 to decrease at each refinement and the overall rate from 32³ to the finest same-device grid to be at least 0.8. Three or four meshes do not establish asymptotic order.
- Require the initial volume within 10⁻⁶ relative of 4π(0.15)³/3 and each initial centroid coordinate within a quarter cell of 0.35 m. At T/2 require the absolute difference from the initial fractions, integrated and divided by V₀, to be at least one. This guards against a stationary sphere passing a return test.
- Require zero net exterior transfer and maximum relative volume drift and budget residual at most 10⁻¹⁰ on CPU or 2 × 10⁻⁵ on Metal. Both maxima are over **97 saved history samples**. The budget subtracts cumulative signed transfer computed on every step. Fractions must remain in [0,1] to 10⁻⁶. Maximum reported divergence times Δt must be at most 10⁻¹¹ on CPU or 10⁻⁶ on Metal.
- Require every saved velocity component within 10⁻⁶ m/s of the analytical cell value. At every history sample require maximum speed normalized by its initial value to match |cos(πt/T)| within 10⁻⁶. Verify the expected step counts and times, fully active box, complementary fractions, zero pressure field and zero pressure and viscosity iterations.
- At the shared 32³ grid require h³ Σ |C_CPU − C_Metal| divided by analytical sphere volume ≤ 0.1 at both T/2 and T. Compare all refinements on their own backend.

## Intermediate diagnostics and thin sheets

For each frame report volume, cell-centre centroid, distance from the initial field, and the y–z exchange defect. On the return branch also compare t with T−t. All three field differences are integrated absolute differences divided by V₀. The peak interior reversal excludes the endpoint pair, which supplies E2. A separate consistency check tracks the water-weighted mean of sin²(πx) sin²(πy) sin²(πz). Its material derivative vanishes for the given field. The numerical quadrature uses cell centres. Report the largest absolute change from the initial mean.

At T/2 the thinnest sheet may lie below grid resolution. For thresholds 0.2 and 0.5 report the fraction of the water volume in cells below threshold and the number of face-connected components of the remaining cell mask. A change between masks flags dependence on the visualization threshold. Partial cells also occur at ordinary resolved boundaries. These measurements cannot alone establish physical fragmentation, sheet thickness or the topology of a reconstructed PLIC surface. Cifani et al. describe a gap in the 0.5 isosurface that disappears at 0.2 on their 128³ grid. [Cifani et al., §4.3 and Figs. 8–9](https://pure.rug.nl/ws/portalfiles/portal/98712405/1_s2.0_S0045793016302110_main.pdf#page=8)

The threshold diagnostics, exchange, intermediate reversal and invariant change are reported without pass limits. No shape or conservation result from this prescribed transport test establishes accuracy of the coupled momentum or interfacial-force calculations.

## Measured return and deformation

The [five runs](../results/deformation.csv) passed the prespecified numerical checks. At reversal the plane y = z cuts through only a narrow part of the stretched sheet. To see the whole distribution, the first figure integrates the cell-averaged water fraction along z. For an axial column the thickness in metres is h Σₖ Cᵢⱼₖ. Its integral over the x–y plane recovers the computed water volume. Multiple disconnected layers can contribute to one pixel.

![Water thickness at all nine output times on 128 cubed cells](../results/water-depth.svg)

| Backend | N | E1 (m³) | E2 | Components at C ≥ 0.2 / 0.5 at reversal |
|---|---:|---:|---:|---:|
| CPU double | 32 | 0.007267 | 51.41% | 10 / 6 |
| Metal single | 32 | 0.007318 | 51.77% | 9 / 6 |
| Metal single | 64 | 0.002477 | 17.52% | 1 / 28 |
| Metal single | 96 | 0.001001 | 7.08% | 1 / 11 |
| Metal single | 128 | 0.000510 | 3.61% | 1 / 1 |

The overall Metal return-error rate between 32³ and 128³ was 1.92. At 128³ the peak relative budget residual was 1.95 × 10⁻⁸ or less. The water still had a 3.61% normalized shape discrepancy after reversal. At the midpoint, 7.76% of the water volume occupied cells with C < 0.5. Threshold sensitivity on the intermediate meshes is particularly large. [All saved times](../results/deformation_frames.csv) retain centroid, volume and reversal diagnostics.

![Diagonal sections of water fraction and return error alongside whole-volume error norms](../results/deformation.svg)

For both figures, provide the completed batch and two new SVG paths.

```sh
python3 solver/tools/deformation_plot.py --read runs/reversal/deformation \
  --out runs/reversal-checks.svg --projection runs/reversal-water.svg
```
