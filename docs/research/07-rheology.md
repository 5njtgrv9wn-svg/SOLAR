# Axisymmetric pipe tests with database fluids

## Acceptance criteria fixed before running the cases

Both cases use the production command-line solver with the database material identifiers, no density or viscosity overrides, and a 10 mm radius. The x–z mesh represents radius and axial distance, with no slip at the outer wall, an axis at zero radius and axial periodicity. The length is 2.5 mm. Use square cells with 16, 32 and 64 radial intervals. The imposed axial acceleration is 0.2 m/s². The reported discrepancy E is the relative volume-weighted L2 error in the axial speed at cell centres. Phase volume is measured using revolved cells. [estimate]

| Study | Runs | Required result |
|---|---|---|
| Oil startup, CPU double | 16, 32, 64 radial cells, respectively 16, 64, 256 steps to 0.0002 s | E falls at both refinements, observed combined order at least 1.6 each time, finest E below 0.3% |
| Oil time refinement, CPU double | 64 cells in radius, 8, 16, 32 steps to the same time | E falls, order at least 0.8 on each halving and final E below 2% |
| Xanthan core and oil annulus, CPU double | 16, 32, 64 radial cells, 200 steps to 0.1 s | E falls, finest E below 4%, finite peak shear in the tabulated interior and final 10-step change in peak speed below 0.1% |
| Core time check, CPU double | Repeat finest with 400 steps | Relative L2 difference from the 200-step velocity below 0.3% |
| Metal single | Both finest base studies, 256 and 200 steps respectively | Difference from corresponding CPU velocity below 0.5% in relative L2, E below 0.5% for startup and 4% for the core |

Require bounded phase fractions, relative first-fluid volume error below 1e−6, and maximum divergence below 1e−5/s for all runs. Report solver tolerance misses separately. These are numerical acceptance limits for the prescribed model parameters. [estimate]

## Reproduction

From the SOLAR root, build the box mesher and solver, then run the study with a fresh output directory. Omit `--metal` for the CPU cases alone. The script creates the three `rheology_pipe` grids if absent. It varies only the time step in the two case files, uses the CLI for every job and reads axial velocity from the float32 field files. It returns a nonzero exit code on a failed criterion.

```sh
make -C mesh
make -C solver
python3 solver/tools/rheology.py --metal --out runs/rheology_check
```

The [run table](../results/rheology.csv) includes test outcomes, solver diagnostics and errors. The [radial profiles](../results/rheology_profiles.csv) give the analytical velocity and the axial mean in m/s against radius in m. Relative L2 norms use every axial cell. No plots or result files are needed as input.

## Transient oil reference

**[opened: Clearco, PSF-100,000 cSt](https://www.clearcoproducts.com/wp-content/uploads/2025/08/TDS-PSF-100000cSt-Silicone-Fluid.pdf)** At 25°C the nominal grade has kinematic viscosity 0.1 m²/s and specific gravity 0.977. **[estimate]** The database uses 977 kg/m³ and 97.7 Pa s. In `rheology_oil.json` oil fills the pipe and air occupies zero volume. This isolates implicit radial diffusion during acceleration from rest. The applied acceleration G is equivalent to a pressure gradient −ρG in this fully developed flow.

**[opened: Szymański, §3](https://www.numdam.org/item/JMPA_1932_9_11__67_0.pdf)** The starting flow in a cylindrical pipe has a Fourier–Bessel expansion. **[estimate]** In present notation, let R be the pipe radius, ν the kinematic viscosity, x = r/R and q the positive zeros of J₀. The no-slip solution is

```
w(r,t) = G R²/(4ν) [1 − x² − 8 Σ exp(−q²νt/R²) J₀(qx)/(q³ J₁(q))].
```

The reference uses four modes at νt/R² = 0.2. The fifth exponential is below 5e−20. The script finds the roots by bisection and evaluates J₀ and J₁ by their power series. The joint refinement scales Δt with Δr². A separate time study holds the spatial mesh fixed.

## Two-fluid shear reference

**[opened: Chun et al., §III.C and Figure 2](https://arxiv.org/pdf/2401.05513v2#page=4)** The 0.3 wt% xanthan solution uses a Carreau fit to rheometry at 25°C. The script independently uses the printed viscosities and exponent. The figure's printed viscosity ratio disagrees with their quotient. **[opened: Langley and Thoroddsen, Table 1](https://doi.org/10.1017/jfm.2019.682)** The oil properties are nominal supplier data. **[estimate]** The `rheology_core.json` setup uses a stationary cylindrical interface at radius A = 5 mm. The core density ρc is approximated as 1000 kg/m³. Oil outside has density ρo = 975 kg/m³ and viscosity μo = 9.75 Pa s. Both cases set surface tension to zero to isolate viscous transport. This is an idealized verification problem, with no claim about the physical oil–solution pair or its stability.

**[estimate]** Integrate the steady axial momentum equation with zero centreline shear, continuity of traction at A and zero speed at R. The positive shear stress magnitude τ and the annulus velocity are

```
τ(r) = G ρc r / 2                                            for r ≤ A
τ(r) = G [ρo r² + (ρc−ρo) A²] / (2r)                        for A ≤ r ≤ R
wo(r) = G [ρo (R²−r²)/2 + (ρc−ρo) A² ln(R/r)] / (2 μo).
```

For stress in Pa and shear rate γ in 1/s, solve `τ = γ μ(γ)` by bisection. Evaluate the continuous law directly, independently of the solver's log table,

```
μ(γ) = μ∞ + (μ₀−μ∞) [1+(λ γ)²]^((n−1)/2)
μ₀ = 4.5 Pa s,  μ∞ = 0.0002 Pa s,  λ = 18 s,  n = 0.36.
```

Follow the database's constant endpoint extension below 0.01/s, including at the centreline. With K = Gρc/2, the core velocity is `wc(r) = wo(A) + [I(KA) − I(Kr)]/K`, where `I(τ) = γ τ − ∫₀^γ s μ(s) ds`. Above the lower endpoint the integral has primitive

```
μ∞ γ²/2 + (μ₀−μ∞) [(1+λ² γ²)^((n+1)/2) − 1] / [λ² (n+1)].
```

The script joins the primitive continuously to the low-rate quadratic integral. This check includes density and viscosity selection, phase geometry, axisymmetric metric terms, shear evaluation, tabulation, velocity continuity and time integration. The constitutive model omits elasticity.

## Results

![Analytical profiles, pipe velocities, inferred viscosity and grid errors](../results/rheology.svg)

**[measured]** All twelve jobs passed. The CPU double studies gave the following relative errors.

| Series | First | Second | Third | Successive orders |
|---|---:|---:|---:|---:|
| Oil, joint refinement | 1.777% | 0.454% | 0.114% | 1.970, 1.992 |
| Oil, time refinement | 3.608% | 1.848% | 0.934% | 0.965, 0.985 |
| Core and annulus, grid refinement | 0.582% | 0.129% | 0.0498% | 2.176, 1.370 |

**[measured]** On the finest core mesh, halving Δt changed the velocity by 2.56e−7 in relative L2. The final ten-step speed change was 4.99e−7 for the base CPU calculation. The largest sampled shear rate was 0.3707/s and the table's reported maximum relative interpolation error was 0.0323%. The error still changes with the grid.

**[measured]** Metal single gave errors of 0.0955% for oil startup and 0.0495% for the core. Relative to CPU double, the differences were 0.0187% and 0.000333% respectively. All pressure and viscous residual checks met their tolerances. The maximum divergence was below 4e−7/s and relative phase volume discrepancy below 7e−10.

## A local check at a viscosity jump

A velocity norm can hide a bad estimate of local shear. In the first 64-cell core calculation with refreshed periodic images, centred differencing across the sharp material jump gave a gradient of about 0.233 s⁻¹ at the last core centre versus 0.372 s⁻¹ from the analytical stress. The inferred apparent viscosity there was about one third too high. For the momentum jump conditions see [Cho and Kang, §3.1](https://arxiv.org/pdf/2005.13724#page=4). SOLAR uses its own approximation for estimating the shear-dependent coefficient and retains its existing conservative stress operator.

Test the coefficient separately with a unit gap. The lower half translates under shear at 1.5 s⁻¹, the upper at 0.5 s⁻¹. Let the faster-shearing liquid follow μ = √(1.5/g) Pa s for g in [0.375, 6] s⁻¹ and set the other viscosity to 3 Pa s. Both have shear stress 1.5 Pa. Interchange the two layers, place the interface on a cell face and require the exact continuous piecewise-linear speed profile to be stationary through six steps to within 10⁻¹¹ m/s on CPU double and 10⁻⁵ m/s in single precision. For an improvement over centred differences in the pipe, require the 64-cell error in inferred interfacial-cell viscosity to fall below half the initial error, with decreasing velocity error and all existing criteria unchanged. This last check was added after seeing the original discrepancy.
### Stencil and results

The shear-rate calculation refreshes the periodic images of the advected face velocities and phase fraction first. For an off-diagonal derivative at a pure cell, compare the phases of the two adjacent fluid cells along that derivative's axis. A pure cell has a fraction within 10⁻⁶ of zero or one. If exactly one neighbour contains the same pure material, compute the derivative from that side. For consecutive slopes g₁ and g₂ oriented towards increasing coordinate, with centre spacings h₁ and h₂ measured outward, use

```
g = g₁ + (g₁ − g₂) h₁ / (h₁ + h₂)
```

Clip to the segment joining zero and 2g₁. Use g₁ alone when the second cell on that side is unavailable or contains different material. Other cells retain the two-sided estimate including wall terms. The diagonal strains and the harmonic shear stress coefficients are unchanged. The approximation affects the lagged viscosity and shear diagnostic. A mixed cell still has just one strain rate. The 10⁻⁶ classification is sensitive to rounding very close to the cutoff. Limiting can suppress a slope near an unresolved velocity extremum. In that case the componentwise derivative approximation need not preserve cancellation of rigid rotation in the symmetric strain. The implementation differences velocities at each face before averaging to reduce loss of small gradients under translation.

For the six-step Couette test the original centred estimate produced a 0.00501 m/s peak velocity error. The new stencil returned zero measured error for both layer orders on the 2D and 3D test grids, in CPU double, CPU single and Metal single. Separate periodic 2D and 3D translations registered zero shear. Run `make -C solver flow-test flow-metal-test` to repeat these checks.

For the pipe, infer the last core cell's rate from the final axially averaged velocity. With a steady fully developed velocity, only the radial derivative of axial speed contributes. Compare the inferred viscosity from the analytical material formula with the viscosity obtained by solving μ(g)g = Gρc r/2 at that cell's centre. This is a diagnostic reconstructed from binary32 velocities. The solver itself evaluates the coefficient before the implicit step.

| Radial cells | Exact rate s⁻¹ | Reconstructed s⁻¹ | Inferred μ error | Earlier centred μ error |
|---:|---:|---:|---:|---:|
| 16 | 0.32656 | 0.31161 | +2.95% | +41.21% |
| 32 | 0.35626 | 0.35200 | +0.75% | +36.16% |
| 64 | 0.37181 | 0.37069 | +0.19% | +33.31% |

The earlier column records a separate calculation with the previous coefficient stencil. Its corresponding profile errors were 7.43%, 4.09% and 2.14%. These comparisons use a stationary, grid-aligned interface. A curved, unresolved or moving interface can cut cells and carry tangential as well as normal gradients. The [mixed-cell Couette tests](05-viscosity.md) show a separate source of error.
