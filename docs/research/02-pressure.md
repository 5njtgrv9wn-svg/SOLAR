# Pressure projection on an orthogonal MAC grid

## Recommendation

**[estimate]** Use the same face density and centre distance in the predictor, pressure matrix and velocity correction. Solve for a pressure increment with multigrid-preconditioned conjugate gradients (MGPCG). Keep individual fluxes, pressure, velocity and matrix coefficients on the selected CPU or Metal device. Use CPU double as the reference if the single-precision residual or physical divergence stops improving. A constant-coefficient pressure split merits a separate validation if pressure dominates on large rectangular grids.

## Options

**[estimate]** Engineering comparison for this discretization. The pressure solve enforces the volume balance. Conservation of the transported phase also depends on the interface scheme.

| Method | Accuracy and conservation | Jumps and precision | GPU cost and implementation |
|---|---|---|---|
| Variable-coefficient MGPCG | Pressure residual directly controls integrated divergence | Retains face density jumps. Krylov updates still reach a rounding floor | Local stencils plus two dot-product synchronization points per iteration. Implemented |
| Standalone geometric multigrid | Same converged equation | A coarse hierarchy can poorly represent a thin light-fluid path | Fewer reductions, more risk of stagnation. Small change |
| Constant-coefficient split | Different approximation to pressure at each time step | Extrapolating a moving pressure jump needs testing | Possible transform solver on complete boxes. Masked domains and general boundary types complicate it |
| CPU double reference | Same equations and stopping test | More headroom when a large hydrostatic pressure hides gas-side gradients | Twice the bytes per scalar. Available from the same kernels |

**[opened: Duffy, Kuhnle and Sussman, §§1–2](https://www.math.fsu.edu/~sussman/MGAMR.pdf)** Their discontinuous-coefficient example illustrates deteriorating conditioning with density ratio. They combine conjugate gradients with a symmetric multigrid preconditioner and transpose transfer operators. Their hierarchy is adaptive. Solar uses a single structured box, optionally masked, and different smoothers.

**[opened: Guermond and Salgado, §3.1](https://people.tamu.edu/~guermond/PUBLICATIONS/guermond_salgado_jcp_2009.pdf)** Equations 3.1–3.3 describe the incremental pressure update for constant density. Their variable-density development proceeds to a different, constant-coefficient Poisson equation. Solar retains a variable coefficient in the projection.

**[extract: Dodd and Ferrante](https://www.sciencedirect.com/science/article/pii/S0021999114003702)** Their two-fluid pressure correction also targets a constant-coefficient solve. The publisher page was inaccessible on direct open. No timing or convergence claim here relies on it.

## Discrete equations

**[estimate]** The implementation below is in `solver/lowspeed/{flow.h,stepper.cpp}` and `solver/base/linear.h`. All dimensional inputs are SI. On a face between cells L and R define

- `l = (hL+hR)/2` in m, with h measured normal to the face
- `rho_f = (hL rhoL + hR rhoR)/(hL+hR)` in kg/m³
- `a_f = area/(rho_f l)` in m⁴/kg

A planar box keeps its actual y thickness. For axisymmetry multiply each area by the radius at the face and volume by the cell-centre radius. The uniform factor `2π/Δy` cancels from the linear equations. A radial face at the axis has zero area.

**[estimate]** For a time step Δt in s, first transport phase and momentum, then apply the old pressure gradient, gravity, surface tension and implicit viscosity. Call the result u*. The pressure and surface forces share the face expression

```
u += Δt [g - (pR - pL - σ κf (CR - CL))/(rho_f l)]
```

with p in Pa, g in m/s², σ in N/m and curvature in 1/m. For a stationary interface of constant curvature, `p = σ κ C + constant` cancels this term for zero gravity. Errors in the computed curvature affect that balance.

**[estimate]** Solve for q in Pa with each cell's integral equation

```
b_i = -sum_f (area_f u*_out,f) / Δt
(Aq)_i = sum_f a_f (q_i - q_neighbour)
A q = b
u_f = u*_f - Δt (qR - qL)/(rho_f l)
p_new = p_old + q
```

A velocity boundary has zero pressure correction flux. Periodic faces wrap to the opposite cell. At an atmospheric or specified-pressure face the predictor uses the prescribed pressure, the internal density and the centre-to-boundary half-width. The exterior increment is zero. The normal velocity on that face is corrected too. Masked wall faces have zero conductance.

**[estimate]** A connected box with no prescribed pressure has an additive pressure nullspace. Subtract the arithmetic mean of b on fluid cells to remove compatibility roundoff. Impose a diagonal-weighted zero mean on the **pressure history** after adding q. Use unshifted q for the face correction. This keeps the gauge closer to typical light-fluid pressures when the density contrast is large. An unbalanced imposed inflow cannot be repaired by a mean subtraction. Monitor physical divergence and provide an outlet. Disconnected, independently sealed cavities would need separate compatibility checks.

## Solver and stopping criterion

**[estimate]** Start CG at q = 0. The matrix is applied through weighted neighbour differences. With r = b − Aq and z = V-cycle(r), set the first direction d = z. Subsequent directions use `d ← z + [(r·z)/(r·z)_previous] d`. Advance by `α = (r·z)/(d·Ad)`, adding αd to q and subtracting αAd from r. Row dot products use compensated summation in kernel precision. The host sums rows in double.

**[estimate]** Halve each even extent greater than three independently. The coarse face coefficient is the sum of matching fine face coefficients divided by the normal coarsening factor. Residual restriction sums children. Prolongation adds the parent correction uniformly. At each non-bottom level apply one red/black sweep before restriction and the reverse order afterward. On an odd periodic extent, two weighted Jacobi passes with weight 2/3 replace each two-colour sweep, avoiding simultaneous updates to periodic neighbours of the same colour. Use four sweeps per order at the bottom. These counts are implementation choices. Thin channels, abrupt stretching and large odd grid sizes can slow convergence.

**[estimate]** Test the dimensionless norm `||b−Aq||₂ / ||b||₂`, assigning zero for an identically zero RHS. Default thresholds are 1e−9 in double and 2e−5 in single. Recompute the true residual after apparent convergence and allow two restarts. The limit is 150 CG iterations. The reported residual is recomputed even on an early breakdown. Check the reported value against the requested target. Exceeding it does not imply that a smaller time step will improve conditioning.

**[estimate]** For compatible data the final volume-specific divergence before rounding has magnitude `Δt |b−Aq| / V` in 1/s per cell. Small cells can therefore violate a pointwise divergence criterion despite a small relative norm. Monitor both. The pressure step has no independent advective time-step restriction. See [momentum and time integration](04-discretization.md) for the other terms.

## Reproducible checks

**[measured]** From `Solar/solver`, run `make flow-test`, `bin/flow-test float` and, on Apple hardware, `bin/flow-test gpu`. Hydrostatic cases start at rest with zero pressure, a horizontal density change from 1000 to 1 kg/m³ at the middle grid line, gravity −9.81 m/s² and Δt = 0.002 s. The exact pressure is the column weight per area plus an arbitrary constant in closed cases.

| Grid | Double max speed (m/s) | Metal max speed (m/s) | Double / Metal relative residual |
|---|---:|---:|---:|
| 32×32, top pressure fixed | 1.95e−12 | 4.28e−8 | 1.79e−10 / 7.06e−6 |
| 32×32, stretched, axisymmetric, closed | 6.59e−12 | 1.47e−7 | 3.91e−10 / 8.04e−6 |
| 32×8×32, closed | 3.01e−11 | 3.36e−7 | 9.08e−10 / 1.44e−5 |

**[measured]** The separate odd-periodic 21×21 variable-density shear test exercises the Jacobi route with moving material. After four steps its peak divergence was 1.79e−11/s in CPU double and 6.26e−7/s on Metal. These checks cover discrete balance and backend agreement. Stronger anisotropy, open backflow, unaligned internal boundaries and long-time pressure accuracy require additional cases.

## Small pressure increments in single precision

A tall column can make the absolute pressure increment much larger than its cell-to-cell differences. With a zero initial gauge pressure, the first projection must establish essentially the full hydrostatic profile. Accumulating further corrections into the same float can leave the recomputed residual above tolerance.

[The stepper](../../solver/lowspeed/stepper.cpp) makes one extra correction attempt only if the normal single-precision projection misses its target. The host reads the shared fine-grid coefficients and computes `r = b − A q` in double, including periodic wraps, prescribed-pressure half cells and the solid mask. The existing solver on the selected backend then solves `A e = r` with compatible mean on an unanchored domain. A relative inner limit of min(0.001, 0.1 × target / initial error) sets the requested accuracy of this smaller solve. It uses two existing advection buffers. The host checks `‖b − A(q + e)‖₂ / ‖b‖₂` in double against the original target. Only an improvement is accepted. Two correction kernels apply the gradients of q and e separately. Each stores the updated face velocity in single precision, so both updates round. Precision of the stored pressure is unchanged.

In the [short 128 × 512 settling comparison](17-settling.md#short-cross-check-on-the-stretched-grid), Metal refined the pressure on one of 340 steps. The first step includes the initial capillary projection before viscosity and the usual projection afterwards. The largest relative residual across these two solves fell from 3.90144 × 10⁻⁴ before refinement to 1.93474 × 10⁻⁵ after refinement. The target was 2 × 10⁻⁵. The peak absolute divergence over 0.1 s was 1.44 × 10⁻⁵ s⁻¹ on Metal and 4.11 × 10⁻¹⁰ s⁻¹ on CPU double.

The [regression](../../solver/tests/test_settling.py) exercises the stretched grid on both single-precision backends. The history stores the maximum `first_pressure_residual` before correction and maximum `pressure_residual` after correction across the step's projections. They may come from different projections. The iteration count includes both solves and any refinement. A step with either projection refined increments `pressure_refinements` once and records `pressure_refined = 1`. A remaining miss still counts in `pressure_misses`. The divergence diagnostic checks the actual rounded velocity field.

## Hydrostatic balance at a no-slip wall

With the initial pressure set to zero, gravity accelerates the fluid during the tentative update. A no-slip wall and the implicit stress solve damp that velocity unevenly. A subsequent scalar pressure correction can remove its gradient component but can leave a circulation. A small linear residual only indicates that the linear system was solved accurately.

[The stepper](../../solver/lowspeed/stepper.cpp) now projects the tentative velocity **before** the first viscous solve if gravity or surface tension is active. It retains the pressure and still projects after viscosity. Subsequent steps use the existing pressure estimate. Restarts from an advanced state skip the extra projection. The same mechanism [balances the initial pressure in a viscous drop](23-pair-drop.md).

### Closed column test

[The test](../../solver/tests/flow.cpp) uses a planar box and an axisymmetric cylinder, both with 32 × 64 cells at 0.8 mm spacing. All physical walls are no-slip. Initialize a single oil or equal depths of two layers at rest with the heavier fluid below. Use densities of 1132 and 967 kg/m³ and dynamic viscosities of 0.00613 and 0.299 Pa s, the values in the [settling comparison](17-settling.md). Set surface tension to zero. With downward gravity g = 9.81 m/s² the exact solution has zero velocity and pressure equal to the weight per area of fluid above the sample, up to a constant.

Over four steps of 0.295 ms, limit the largest absolute face-velocity component divided by g Δt and the pressure error divided by 967 g H to 10⁻⁷ in double and 2 × 10⁻⁴ in single precision. H is the full height. Compare pressure differences from a common cell on the top row. Limit the absolute fraction change to 10⁻¹⁰ and 10⁻⁵, respectively. Require both linear solves to meet their default tolerances.

| Column | Contents | Peak component before, CPU double (m/s) | After, CPU double (m/s) | After, Metal single (m/s) |
|---|---|---:|---:|---:|
| Planar | Oil | 5.43 × 10⁻⁴ | 1.05 × 10⁻¹⁴ | 3.12 × 10⁻¹⁰ |
| Planar | Two layers | 5.38 × 10⁻⁴ | 2.19 × 10⁻¹⁴ | 3.50 × 10⁻¹⁰ |
| Axisymmetric | Oil | 5.50 × 10⁻⁴ | 1.27 × 10⁻¹⁴ | 5.24 × 10⁻¹⁰ |
| Axisymmetric | Two layers | 5.40 × 10⁻⁴ | 7.17 × 10⁻¹⁴ | 2.95 × 10⁻¹⁰ |

Before the change, the extra projection ran only with positive surface tension. Both linear solvers met their tolerances even in that calculation. After the change, all four cases passed on CPU double, CPU single and Metal single. The 12 [pipe runs](07-rheology.md) also have zero surface tension and a body force. Their histories, probes and saved fields matched the prior results byte for byte. These tests concern a cold start and flat layers. They do not bound errors near a moving contact line.
