# Two-phase volume transport

## Recommendation

Use piecewise-linear interface construction (PLIC) with directional
Weymouth–Yue sweeps, rotating the first direction every time step.
In three dimensions the order is xyz, zyx, yzx, xzy, zxy, yxz.
Each pair of directions now occurs equally often in either order.
This balances the ordering over six equal steps. A single step still
depends on the order, and unequal time steps can affect the balance.
In a plane the order alternates between xz and zx. Restart derives the
next permutation from the number of accepted steps.
Share each signed phase flux with staggered momentum. Use a smoothed
gradient if the height-function normal is unavailable. Consider an unsplit
scheme if rotational bias dominates on refinement or cells cease to be
rectangular. This implementation transports one independent fraction.
[opened: A, sections 3.3–3.4] [estimate]

## Evidence and alternatives

| Method | Accuracy and conservation | Contrasts and failure modes | Work and precision |
|---|---|---|---|
| Split PLIC, frozen dilatation indicator | Second-order-like translation here, exact cancellation for discretely divergence-free advection in exact arithmetic | Can share a face mass flux even at 1000:1. A thin film may disappear when both surfaces lie in one cell | Compact stencils. Direct planar cuts, iterative 3D and radial cuts. Double reference and Metal tests below |
| Split Lagrangian remap (CIAM) | Uses directional stretching, compression corrections need not sum to zero | Consistent momentum is still possible. Compression bookkeeping differs | Additional mapping, comparable stencil. No SOLAR single-precision measurements |
| Upwind donor fraction | Conservative, first-order and diffusive | Smears the density and viscosity jumps even if the mass flux is shared | Simple, few operations, insensitive to nearly parallel planes |

Table assessments are engineering comparisons [estimate] based on the
directional methods in [A, sections 3.3–3.4](https://arxiv.org/pdf/1811.12327)
and the local tests [measured]. Neither transport scheme removes the
velocity solver's viscous conditioning or capillary restrictions.

## Discrete transport

For a cell of volume V (m³), let C be the fraction of fluid 1. For a low
face in direction d, Q = u A Δt (m³) is positive toward increasing d.
Use the **projected velocity frozen over the whole step**. Hold
χ = 1 if C at the beginning of the whole step is at least 1/2, else 0.
On every directional sweep recompute the geometry using the latest C.
For a signed phase-1 volume F = Q f define [opened: A, equations 26–27,
37, 41–42] [estimate]

    C' = C + [(F_lo − χ Q_lo) − (F_hi − χ Q_hi)] / V
    M  = Q [ρ₁ f + ρ₂ (1−f)]
    D  = [χ ρ₁ + (1−χ) ρ₂] (Q_hi − Q_lo)
    m' − m = M_lo − M_hi + D
    m  = V [ρ₁ C + ρ₂ (1−C)].

Here m, M, D are in kg and densities in kg/m³. The sum of D over all
sweeps vanishes to the accuracy of the projection. Changing χ between
directions breaks that identity. Adjacent half-cell masses, fluxes and
sources are averaged for the staggered control volume in `flow.h`.
A instead reconstructs density on a shifted mesh. SOLAR's averaging is
an engineering choice and leaves a constant velocity exactly unchanged
in the velocity-increment form. [opened: A, section 3.4.6] [estimate]

Use Δt such that the **sum of outgoing swept volumes** divided by V
does not exceed 0.5 in each cell. This conservative implementation
limit also bounds total incoming volume for a solenoidal field. The minority
chosen at step start can gain at most 0.5 cell volumes across the sweeps.
One donor's two outgoing slabs in a sweep must be disjoint. Clamp the
fraction to [0,1] for roundoff, without an extra small-fraction cutoff.
A projection error or excessive step can therefore cause volume loss,
which is why the volume budget must be checked separately. A reports
wisps and uses additional clipping. [estimate] [opened: A, section 3.3.5]

At an entering open or inflow face use the specified phase fraction.
An entering outflow face takes the adjacent interior value. Impermeable
faces carry zero. Periodic donors wrap to their interior cells.
Refreshing the periodic halo after each sweep is necessary. [estimate]

## Cut geometry in `solver/lowspeed/vof.h`

Take the outward normal from the height graph described in
[06-surface-tension.md](06-surface-tension.md). Multiply components by
their cell widths, divide by the sum of their absolute values, and reflect
negative axes. In the resulting unit box the filled region is
a x + b y + c z ≤ p with nonnegative coefficients. This symmetry is
standard [opened: L, equations 5–8]. The integral forms below are our
derivations [estimate].

For a square with coefficients x and z, put a = min(x,z), b = max(x,z).
The filled area S(t) is zero below 0 and one above a+b. For
0 < t ≤ (a+b)/2 use t²/(2ab) when t < a, otherwise (t−a/2)/b.
Above the midpoint use S(t) = 1−S(a+b−t). This gives a direct inverse
for p in Cartesian 2D. In 3D sort the coefficients as a ≤ b ≤ c and
integrate along c. With H the integral of S from −∞,

    H(t) = 0                                      if t ≤ 0
         = t³/(6ab)                               if 0 < t < a
         = [t(t−a)/2 + a²/6]/b                   if a ≤ t ≤ (a+b)/2
         = t − (a+b)/2 + H(a+b−t)                above the midpoint
    cut3(p) = [H(p) − H(p−c)]/c.

Use the complementary cut for the upper half. A vanishing component reduces
the dimension directly. Invert the monotone cut by bisection until the
midpoint equals an endpoint or after 28 steps (float), 57 (double).
These caps exceed the significand widths. For the swept slab of normalized
width f along d, replace n_d by f n_d and subtract (1−f)n_d from the
intercept if it abuts the reflected high side. The cut is the slab's
phase fraction. Limit its exported phase volumes to donor inventories.
Here f is a width, whereas the f used in the mass equations is the cut
fraction. [estimate]

### Radius weighting

C is a **volume fraction** obtained by weighting the meridional cut with radius. For x = radius use the
signed weight 1 + β(x−1/2) on the unit square. Before reflection
β = Δr/r_c, and reflecting x reverses its sign. The weighted cut equals
S + β times the first moment about x = 1/2. For coefficients a on x and
b on z and the smaller cut of intercept t, the moment is [estimate]

    S (t/(3a) − 1/2)                   for t < min(a,b)
    −a/(12b)                           for b ≥ a in the trapezoid
    [S(S−1) + (b/a)²/12]/2            otherwise.

The moment is the same for the complementary reflected cut. The radial
swept width f satisfies |Q|/V = f + s β f(1−f)/2 with s = +1 for export
on the outer side, −1 on the inner. Use the rationalized quadratic root,
then recompute β on that slab. This enforces the cylindrical flux balance
described by [M, section 3](https://arxiv.org/pdf/2102.00640). The
stepper omits the common factor 2π/Δy from both V and Q and restores it
in the reported budget. [opened: M, equation 20] [estimate]

## Executable evidence

Run `make -C solver vof-test` for CPU double and float, and
`make -C solver vof-metal-test` for double and Metal. The unit square has
a disk of radius 0.15. Translation at (1,−1) m/s lasts 1 s with periodic
edges. The reversal field uses the discrete curl of
sin²(πx) sin²(πz) cos(πt/2)/π for 2 s and closed walls. Both return to
their initial continuum shape. The reported L1 is Σ|C_final−C_initial|
divided by the cell count. [estimate]

| Resolution | Translation L1 | Reversal L1 |
|---|---:|---:|
| 32 | 0.00247916 | 0.00234361 |
| 64 | 0.000600383 | 0.000523114 |
| 128 | 0.000149012 | 0.000128302 |

[measured] CPU double. Relative volume error was below 2×10⁻¹⁵.
Metal at 64 gave 0.000600384 and 0.000522705 with relative volume
errors below 3×10⁻⁸. At 20³ the three-direction periodic sphere
translation gave L1 = 0.00325412 in double and 0.00326104 on Metal. On a stretched radial grid
a closed cylindrical circulation changed volume by 3.3×10⁻¹⁶ in double
and 1.4×10⁻⁸ on Metal. Independent integration of cuts and partition
of complementary swept slabs gave maximum error 2.45×10⁻¹⁵. These
controlled tests do not bound errors during breakup or reconnection.

## Sources

- [A, Arrufat et al., mass and momentum on staggered grids](https://arxiv.org/pdf/1811.12327) [opened: sections 3.3–3.4].
- [Weymouth and Yue, original split method](https://www.sciencedirect.com/science/article/pii/S0021999109006974) [extract: abstract only]. Equations checked in A.
- [L, Lehmann and Gekle, plane–cube intersection](https://arxiv.org/pdf/2006.12838) [opened: symmetry reduction].
- [M, Mohan and Tomar, axisymmetric VOF](https://arxiv.org/pdf/2102.00640) [opened: section 3].
