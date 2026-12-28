# Mass, momentum and viscous stress on staggered control volumes

## Recommendation

**[estimate]** Use cell-centred fraction, density and pressure with normal face velocities. Share one geometric phase flux between fraction and momentum. Average paired **integrated masses** onto staggered volumes, use a limited donor velocity for momentum, then solve the symmetric viscous stress implicitly. For a difficult shear jump, refine and compare the stress against an exact layered solution before adopting a sharper interface stress reconstruction. Large time steps or steep shear laws may instead call for nonlinear iterations.

## Options and evidence

**[estimate]** Engineering comparison for a two-fluid MAC grid. All rows still require the [pressure projection](02-pressure.md).

| Approach | Accuracy and conservation | Density or viscosity contrast | GPU work, precision and effort |
|---|---|---|---|
| Paired integrated mass fluxes | Telescoping momentum fluxes in the interior. Constant velocity preserved exactly by the update formula | Density fronts use the same face flux as volume fraction. Limiter reduces order near extrema | Reuse the VOF flux, little extra memory traffic. Stable velocity-difference form for float |
| Reconstruct a separate staggered interface | Sharper representation of subcell mass, possible mismatch when remapping | Explicit treatment of staggered jumps | More geometry and branches per direction, additional conservation checks |
| Independent velocity advection | Straightforward in smooth single-fluid flow | Mass and momentum fronts may separate | Cheapest, but density errors amplify in the light phase, including in double |
| Explicit stress | Simple and conservative in flux form | Oil can impose a short diffusion time scale | One stencil, no reductions, many time steps |
| Implicit frozen-viscosity stress | First-order time integration, shared tractions | No explicit parabolic limit for fixed positive viscosity. Large contrasts can increase iteration count | Coupled matrix application and reductions. Check residual and time refinement |

**[opened: Arrufat et al., §§3.3–3.5 and uniform-drop test](https://arxiv.org/pdf/1811.12327)** The paper uses split VOF, a matching momentum compression term and separate interface reconstruction for staggered mass. It discusses loss of conservation on resetting staggered densities, uses a simpler density average in the projection and treats diffusion explicitly. Solar's paired-mass construction and implicit stress are implementation choices.

**[opened: El Ouafa et al., equations 7–9 and discretization](https://www.mdpi.com/2311-5521/6/1/23)** This study distinguishes elongational and shear viscosities on a staggered grid, using linear and harmonic combinations respectively. It uses a smoothed indicator and a monolithic solve. Solar uses the transported fraction and an incremental projection.

**[opened: alternative staggered-grid viscous discretization, pp. 93 and following](https://escholarship.org/content/qt0dh7s71p/qt0dh7s71p.pdf?t=sfmwjm#page=93)** The author discusses both arithmetic and harmonic interpolation, with arithmetic preferred in that section for interpolation accuracy. **[estimate]** A grid-aligned shear discontinuity motivates our harmonic edge choice through the exact resistance of two adjacent half-layers. This argument does not establish accuracy for a curved cut cell.

## Implemented update

**[estimate]** The kernels are in `solver/lowspeed/{vof.h,flow.h,properties.h}`. Let C denote the volume fraction of fluid 1. Inputs are SI. The one-field equations conserve each immiscible volume, impose zero velocity divergence, and use stress `−p I + μ(∇u + ∇uᵀ)`, gravity and capillary force. Velocity is in m/s, density in kg/m³ and dynamic viscosity in Pa s.

### Directional mass and momentum

**[estimate]** Freeze the advecting face velocities and `H = 1 if C_start ≥ 1/2, else 0` across all sweeps. Rotate the leading direction each time step. In direction e, let `Q = area × u_e × Δt` be the signed total volume and F the geometric fluid-1 volume, both in m³. With volume V and cell mass m in kg,

```
ρ(C) = C ρ1 + (1−C) ρ2
M = ρ1 F + ρ2 (Q−F)
C' = C + [F_lo − F_hi + H (Q_hi − Q_lo)] / V
m' = m + M_lo − M_hi + D
D = ρ(H) (Q_hi − Q_lo)
```

The kernel evaluates M as Q times the swept mixture density and reconstructs m' from C'. The two mass expressions agree up to rounding and boundedness corrections. Summing the D terms gives zero for a discretely divergence-free advecting velocity. A transport-only step holds velocity fixed and skips pressure, stress and forces.

**[estimate]** For velocity component d at the low face of cell i, put a bar over any of m, M or D to denote the arithmetic mean of the two values at i and its low neighbour in d. Apply this rule to every low and high mass transfer, including e = d. For the receiving staggered volume with current velocity u and frozen starting velocity u⁰,

```
u' = u + [ M̄_lo (U_lo−u) − M̄_hi (U_hi−u) + D̄ (u⁰−u) ] / m̄'
```

Expanding with the mass identity recovers the conservative momentum equation. All differences vanish for uniform velocity. The same face must use a common **donor** mass in both updates. Choosing each receiver's mass to compute the face Courant number loses conservation at a density jump.

**[estimate]** In the flow direction let a and b be the upstream and downstream first differences around donor velocity v. For `ab ≤ 0` use U = v. Otherwise use the van Leer harmonic slope in the form `U = v + (1−ν) ab/(a+b)`, with `ν = min(1, |M̄|/m̄_donor)`. This is a bounded uniform-grid reconstruction. Its slope uses index-space differences on stretched grids too. Prescribed inflow has its patch velocity. At other exterior faces use the boundary velocity or extrapolation. The normal velocity at an open face is subsequently updated by its pressure force and projection.

### Properties and viscosity

**[estimate]** Freeze one apparent viscosity for each step. Cell-centred normal rates are face differences divided by width. For an off-diagonal derivative, difference the cell-averaged velocities on either side and average the two one-sided derivatives. Use half-width wall derivatives for specified tangential velocity. Compute

```
g² = 2 Σ_i (∂i ui)² + Σ_{i<j} (∂i uj + ∂j ui)²
```

in 1/s², including `2 (ur/r)²` for no-swirl axisymmetry. The rate uses the velocity after transport and before forces. Interpolate log μ linearly in log g for each tabulated phase, clamping table endpoints and flooring g at 1e−20/s for the logarithm. A missing table selects the fixed viscosity. The table generation and validity limits belong to the fluid database. The step reports the largest sampled shear rate.

**[estimate]** In the cell use `μ = C μ1 + (1−C) μ2`. The normal stress at a centre is `2 μ ∂d ud`. For edge shear use `μ_edge (∂d ue + ∂e ud)`. Average the four incident cell viscosities harmonically with the corresponding products of cell widths as weights. If any contributing viscosity vanishes, take the limiting zero harmonic mean. A wall contributes shear over the appropriate distance to its prescribed tangential speed. A slip face contributes no tangential traction. Axisymmetry also contributes radial hoop stress `−2 μ ur/r²` per volume.

**[estimate]** Let u* include explicit pressure, capillarity and gravity. On the first viscous step with gravity or surface tension, [project u* and retain its pressure correction](02-pressure.md#hydrostatic-balance-at-a-no-slip-wall) before solving for stress. For each active staggered cell solve the coupled velocity system

```
(m_f / Δt) u** − Σ_faces (τ(u**) · n) area = (m_f / Δt) u*
```

using diagonal-preconditioned CG. Here `m_f` uses the face volume and width-weighted density from the projection. At open faces the normal velocity is kept fixed during the stress solve. Relative residual uses the larger of the initial residual norm and the inertial RHS norm. The pressure and stress solves share precision thresholds and two restart opportunities. The stress limit is 400 iterations. The final pressure correction enforces volume continuity.

### Limits and traps

**[opened: Arrufat et al., §3.5](https://arxiv.org/pdf/1811.12327)** The explicit diffusion and capillary time scales vary as `ρ h²/μ` and `sqrt(ρ h³/σ)` respectively. **[estimate]** Keep the total outgoing volume per cell at most half its volume per step, and retain the driver's separate capillary restriction when σ is positive. Use the smallest resolved spacing for capillarity. Resolve transient viscous and shear-law changes even with implicit stress. The complete split method is first-order in time. Clipping, nonzero divergence, off-grid corners, very thin structures and strongly stretched radial grids merit explicit budget checks.

## Checks

**[measured]** Run `make flow-test` and `bin/flow-test float` in `Solar/solver`. For Metal use `bin/flow-test gpu`. Tests include uniform 2D and 3D drop transport, a nonuniform 21×21 periodic shear carrying a density jump of 1000:1, a prescribed inflow, two-layer Couette flow, a shear lookup and a decaying shear eigenmode. The periodic shear's relative integral momentum change after four steps was 5.6e−15 in double and 1.6e−8 on Metal. The integrated inflow and the measured fluid-1 inventory were both 0.0046875 m³.

**[estimate]** For a slip-bounded unit-height shear mode `cos(πz)` at N centres, one backward Euler step has amplitude `1 / [1 + 4 (μ/ρ) Δt N² sin²(π/(2N))]`. **[measured]** With N = 24, μ/ρ = 10 m²/s and Δt = 0.1 s, the maximum velocity error against the discrete solution was 1.4e−16 m/s in double and 3.3e−8 m/s on Metal.

**[opened: Hysing et al., case 1 and Table XII](https://www.karlin.mff.cuni.cz/~hron/NMMO403/1934_ftp.pdf)** The reported peak rise speeds are 0.2417–0.2421 m/s. **[measured]** The short integration `bin/flow-test double 48 500` uses 48×96 cells, 8×8 subcell initial area samples and Δt = 0.002 s. At t = 1 s its rise speed was 0.24113 m/s and centroid 0.66919 m. The Metal result was 0.24116 m/s and 0.66922 m. This snapshot tests coupling. Measuring a peak, circularity and convergence requires the full benchmark history.

## Steady channel convergence

**[estimate]** Run `make flow-profiles` for the CPU double study in `solver/tests/flow.cpp`. Use a unit-height channel, four periodic cells along the 1 m length and N across the gap. Start at rest, use 48 implicit steps of 25 s each, and compare face velocity at the cell-centre heights to the exact profile. The relative L2 error is `||u−u_exact||₂ / ||u_exact||₂`. Require unchanged layer fractions to 1e−12, a peak Courant number below 0.5, and a final step change below 1e−6 relative to the same exact norm. These synthetic materials use SI values chosen to test the discretization.

**[estimate]** For the layered cases let the lower and upper densities be 1000 and 1 kg/m³, viscosities 10 and 0.1 Pa s, and interface height H. With `b_i = ρ_i g_x`, lid speed U and `R = H/μ1 + (1−H)/μ2`, integrate `d(μ du/dz)/dz = −b` subject to continuous speed and shear traction. For `y = min(z,H)` and `t = max(z−H,0)`,

```
τ0 = [U + b1 H²/(2 μ1) + (b1 H (1−H) + b2 (1−H)²/2)/μ2] / R
u(z) = (τ0 − b1 y/2) y/μ1 + (τ0 − b1 H − b2 t/2) t/μ2
```

Poiseuille flow has H = 0.5 m, U = 0 and horizontal acceleration 1e−4 m/s². Couette flow has H = 0.375 m, U = 0.001 m/s and no acceleration. Each Couette mesh places the jump halfway through a cell. This probes the mixed cell's constitutive approximation, separate from the exact aligned-layer check.

**[estimate]** The nonlinear case uses one fluid of density 1000 kg/m³, zero lid speed and horizontal acceleration 1e−4 m/s². Set `μ = K g^(n−1)` with K = 2 Pa sⁿ and n = 0.8. A two-point log table spans 1e−8 to 0.1/s and represents this power law exactly in range. The initial zero rate clamps to the lower endpoint. With `p = 1+1/n`, the steady profile is `(ρ g_x/K)^(1/n) [0.5^p − |z−0.5|^p]/p`.

**[estimate]** Acceptance limits fixed before the runs apply at both refinement pairs. Require order at least 1.8 and finest error below 0.002 for layered Poiseuille, order at least 0.75 and finest error below 0.02 for off-grid Couette, and decreasing error with finest error below 0.02 for the power-law channel. Order is the log error ratio divided by the log grid-size ratio.

**[measured]** All limits passed. The peak Courant number over these runs was 0.221. The largest final relative step change was 5.6e−10.

| Case | N | Relative L2 errors | Observed orders |
|---|---|---|---|
| Layered Poiseuille | 16, 32, 64 | 0.004211, 0.001052, 0.000263 | 2.001, 2.000 |
| Off-grid Couette | 12, 28, 60 | 0.061400, 0.026893, 0.012655 | 0.974, 0.989 |
| Power-law Poiseuille | 16, 32, 64 | 0.002701, 0.000665, 0.000165 | 2.021, 2.010 |

**[estimate]** These are steady **spatial** errors. They provide no transient order claim. The slower convergence of the off-grid Couette case matters when predicting shear across a poorly resolved interface.
