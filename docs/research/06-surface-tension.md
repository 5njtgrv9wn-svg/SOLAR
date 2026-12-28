# Curvature, capillary pressure and wall angles

## Recommendation

Use a compatible pressure and capillary gradient on the staggered faces.
Compute curvature from oriented height functions. Where columns cannot
close, try other directions, nearby heights, then the divergence of a
smoothed normal. Switch to a local surface fit if poorly resolved drops
dominate the pressure error. Prescribe one static contact angle measured
through fluid 1 at each impermeable patch. [opened: P, sections 4–5] [estimate]

## Options

| Approach | Accuracy and robustness | Conservation and cost |
|---|---|---|
| Height functions with matched pressure differences | Second-order asymptotic curvature on smooth resolved Cartesian interfaces. A constant curvature admits exact discrete balance | Leaves C unchanged. Extra column reads in mixed cells, cancellation sensitive to float precision |
| Divergence of normalized smoothed gradient | More forgiving of topological changes. Grid-scale bias can drive parasitic flow | Local stencils and fewer branches. Used only after height estimates fail |
| Mixed-height paraboloid fit | Can recover curvature on steep, marginally resolved cuts | Extra samples, local solve, conditioning checks needed in float. Possible future fallback |

[opened: P, sections 4–6] [estimate] All three choices share the same
geometric volume transport. None guarantees exact momentum conservation of
the capillary term on an arbitrary discrete closed interface. Density
contrast magnifies a force imbalance in the light phase. High viscosity
changes the decay of initial transients. [estimate]

## Sign convention and force

C denotes the first-fluid fraction. Use the outward normal
n = −∇C/|∇C| and κ = div n (m⁻¹). A circular first-fluid drop has
κ = +1/R, a sphere +2/R, and exchanging the two phases changes the sign.
For surface tension σ (N/m), face velocity u and face density ρ_f (kg/m³),
the pressure and capillary increment is [opened: P, equations 16–17] [estimate]

    Δu = −Δt [ p_R − p_L − σ κ_f (C_R − C_L) ] / (ρ_f δ_f).

δ_f is the centre separation in metres. Use the same density and distance
in the pressure correction. Where only one cell is mixed, take its κ.
If both are mixed, linearly interpolate to the face. At a pure 1-to-0
jump, try the heights in both adjoining cells. At equal C the capillary
force vanishes. For uniform κ the discrete field p = σ κ C + constant
exactly balances that force up to rounding. Arbitrary spatial smoothing of
the fraction gradient would break the cancellation. [opened: P, section 4]
[estimate]

For equal densities, P's explicit capillary bound is
Δt ≤ √(ρ h³/(πσ)) with h the grid spacing. For variable density use
ρ = (ρ₁+ρ₂)/2 and h the minimum active width as an engineering estimate
and apply a safety factor. The dynamic test in [08-capillary.md](08-capillary.md)
uses roughly 0.4 of that estimate. Take the smaller of the capillary and
advection limits. There is no capillary restriction when σ = 0.
[opened: P, equation 18] [estimate]

## Height functions

The solver first estimates −∇C from centred differences with transverse
weights [1,2,1] in each other direction. Exclude blocked pairs.
Try each nonzero component d in descending absolute order. Define
s = sign(n_d) and a local graph with physical d-coordinate sH relative to
the centre of the current cell. The positive side of H always corresponds
to more fluid 1. For a central cell indexed 0 the oriented height is
[opened: P, algorithms 4–5] [estimate]

    H = (C₀ − 1/2) Δ₀ + Σ_{l≠0} [C_l − 1(s l < 0)] Δ_l.

Sum in both directions, terminating at the expected pure state within
eight machine epsilons. The implementation searches up to five cells per
side, bounded by the available physical and ghost cells. Each transverse
neighbour contributes a separate height. Failure to reach both pure ends
invalidates that column. This bounded search can miss a complete but distant
height. Multiple sheets within a column can also corrupt a cut. [estimate]

For transverse coordinates e and f, set a = H_e, b = H_f, W² = 1+a²+b².
The unnormalized outward normal has components (s,−a,−b) in d,e,f order.

    κ = −[(1+b²) H_ee + (1+a²) H_ff − 2ab H_ef] / W³.

In 2D set all f-derivatives to zero. The transverse derivatives fit
H = A + Bx + Dx² to three column averages using their actual cell widths.
For a cell centred at x with width w the moments are x and x²+w²/12.
The slope at x=0 is B and the second derivative 2D. In axisymmetric
radial columns add w²/(12r) to the first moment and 2x w²/(12r) to
the second, where r is the column centre radius. [estimate]

In 3D a complete 3×3 set gives a centred mixed derivative. Smooth each
pure second derivative across the other coordinate with weights
[1/8, 3/4, 1/8]. If one diagonal is missing, average the two quadrant
differences on the remaining diagonal. Near walls the mixed derivative
is set to zero. Reject a graph with slope magnitude above 3 in either
coordinate. For a failed graph use C(1−C)-weighted curvature from adjacent
mixed cells with a compatible orientation and a valid leading graph. The last
fallback is div n using the smoothed gradient. Bound |κ| by 1/h in planar
flow and 2/h in 3D or axisymmetric flow. All these constants are SOLAR
regularization choices [estimate]. P instead fits a parabola or paraboloid
for unresolved cuts [opened: P, section 5.2].

### Axisymmetric correction

For a radial height direction multiply each off-centre term by r_l/r₀,
and add s Δ₀²/(8r₀) to the central term. The result B is an oriented
volume per centre-radius measure. Invert
B = H + sH²/(2r₀) by the rationalized quadratic formula. Add
n_r / r_interface to the meridional curvature using the **unit** normal.
For a radial height r_interface = r₀+sH, otherwise use the centre radius.
A radius floor of Δr/4 protects poorly resolved cuts. The first radial
column uses a mirrored height across the axis. [estimate]

## Wall geometry

Let b point from the wall into the domain and let θ be the angle inside
fluid 1. Impose n·b = cos θ. For the plane used in advection, preserve the
tangential direction and replace the inward component with |n_t| cot θ.
For a graph parallel to the wall with transverse wall-normal coordinate e,
populate the missing height by [opened: B, equation 18] [estimate]

    H_ghost = H_adjacent + Δe cot θ √(1 + H_f²).

The sign is independent of wall side because H is oriented. A 90° angle
therefore mirrors H. Use the patch cosine, guarding sin² θ by 10⁻⁸.
The axis is a mirror, with no contact-angle rotation of the plane.
At a cylindrical wall reflect the radial integration measure with the
adjacent column. For k = −1 at the inner wall and +1 at the outer wall,
replace Δe with the separation of the two weighted centroids,
Δr − k Δr²/(6r). This avoids dividing by a fictitious ghost radius,
which can vanish for an annulus whose inner radius is Δr/2. [estimate]

A single static angle cannot describe hysteresis, molecular slip or
contact-line friction. At very acute angles a tangent graph can fail, and
a near-wall film or a corner touching two walls may require more resolution.
The measured 3D plane checks involve zero mixed derivative. They do not
establish accuracy on a curved moving contact line. [estimate]

## Tests

[measured] `make -C solver vof-test` and `vof-metal-test` exercise the
actual production kernels. The RMS error below is relative to the exact
curvature, over cells with 10⁻⁷ < C < 1−10⁻⁷. The coarse case is a drop,
the fine one its phase-reversed bubble at twice the resolution. [estimate]

| Shape | N | CPU double relative RMS | N | CPU double relative RMS |
|---|---:|---:|---:|---:|
| Circle | 48 | 0.002997 | 96 | 0.000737 |
| Revolved sphere | 48 | 0.003629 | 96 | 0.000888 |
| Cartesian sphere | 20 | 0.04089 | 40 | 0.007484 |

[measured] A radius of 5.42 cells gave a local 3D error up to 28.5%.
At 10.84 cells the maximum was 1.17%. Metal reproduced the fine RMS
values within 10⁻⁵ absolute. Planes at 45°, 60°, 90°, 120° and 135° in
2D and at 60° and 120° in 3D gave max |κh| below 2×10⁻⁷ on Metal.
For a cone of slope −1/2 meeting both walls of an annulus with inner
radius h/2, the error in κh relative to the target h/(√5 r) was at most
7×10⁻¹⁷ in double and 10⁻⁷ in single precision (absolute differences).
The 1000:1 test with prescribed binary-exact κ = 8 m⁻¹ and p = 8C Pa
gave zero face acceleration. After four steps starting from p = 0 with
computed curvature, the pressure errors in 2D, axisymmetry and 3D were
0.289%, 0.199% and 1.11%. See [08-capillary.md](08-capillary.md) for
time-evolving validation.

## Sources

- [P, S. Popinet, An accurate adaptive solver for surface-tension driven interfacial flows](https://www.ljll.fr/~frey/papers/interfaces-free_surfaces/Popinet%20S.%2C%20An%20accurate%20adaptive%20solver%20for%20surface-tension%20driven%20interfacial%20flows.pdf) [opened: sections 4–6].
- [B, S. Afkhami and M. Bussmann, Height functions for applying contact angles to 3D VOF simulations](https://web.njit.edu/~shahriar/Publication/IJNMF2.pdf) [opened: sections 2.5.2–2.5.3].
## Refining axisymmetric curvature

The three-column fit above supplies the normal used in geometric advection. For well-resolved meridional graphs we apply the following extra calculation only when evaluating curvature. The formulas below describe the SOLAR implementation of [`vof_axis_graph`](../../solver/lowspeed/vof.h). They are derived from the volume measure of annular cells and the local curvature of a plane curve. They use no prescribed radius or centre of the object.

**Radial heights.** Each axial column already gives the root mean square radius Rⱼ from its volume. For local centre radius r₀, use Uⱼ = (Rⱼ² − r₀²) / (2r₀). Evaluate this as s Hⱼ + Hⱼ²/(2r₀) for the oriented height Hⱼ. Fit the three **averages** of U with the existing nonuniform quadratic fit. At the centre of the middle column, subtract U″ Δz²/24 from its mean to obtain U. Recover

```
R = √(r₀² + 2r₀ U)
R′ = r₀ U′ / R
R″ = (r₀ U″ − R′²) / R
κ = s [1/(R √(1+R′²)) − R″/(1+R′²)^(3/2)].
```

This is exact in real arithmetic when R² is quadratic in z and all three columns are valid. A radius smaller than one local radial interval reverts to the earlier estimate.

**Axial heights.** Write a and b for the slope and second derivative of the oriented height from the quadratic fit. Set t = a/√(1+a²) and k = b/(1+a²)^(3/2). On an arc of constant meridional curvature the corresponding normalized tangent component at radial displacement x is tₓ = t + kx. Integration gives the arc height relative to the tangent point,

```
y(x) − y(0) = x(t + tₓ) / [√(1−t²) + √(1−tₓ²)].
```

Compute the annular mean of this local arc over each of the three columns by three-point Gauss–Legendre integration weighted by r dr. Apply the original quadratic estimator to these three means, obtaining ã and b̃. One correction for its local error gives a* = 2a − ã and b* = 2b − b̃. The resulting curvature is −b*/(1+a*²)^(3/2) − a*/(r₀ √(1+a*²)). The arc approximates curvature only locally. If |tₓ| ≥ 0.95 at a quadrature node the original estimator applies. The symmetry axis uses a mirrored column. Physical walls retain the contact-angle treatment. All branches keep the existing curvature limit.

### Independent shape checks

[The cell and face tests](../../solver/tests/vof.cpp) fill annular cells from exact integrals of clipped spheroids, with horizontal and vertical semiaxes 0.245 and 0.325 m and vice versa. The axial centre is 0.517 m. Test both signs by swapping fluids on 32², 64² and 128² meshes. Compare cell curvature to the exact curvature at the chosen column centre and interpolated face curvature to the exact intersection of the segment joining the adjacent centres. The intersection and column-centre locations generally differ.

Require correct signs and decreasing face and cell RMS errors with refinement. Cell RMS must fall by more than a factor of two at each refinement. On the finest grid require RMS below 1% and maximum error below 5% in the cell test, and 3% and 10% respectively at faces. All 36 combinations of grid, shape, sign and backend (CPU double, CPU single, Metal single) passed. Run `make -C solver vof-test vof-metal-test` for the full table and diagnostics.

| Shape · CPU double | N | Original cell RMS | Corrected cell RMS | Corrected face RMS |
|---|---:|---:|---:|---:|
| Prolate | 32 | 0.626% | 0.658% | 0.977% |
| Prolate | 64 | 0.151% | 0.126% | 0.594% |
| Prolate | 128 | 0.0378% | 0.0304% | 0.259% |
| Oblate | 32 | 1.337% | 0.365% | 1.306% |
| Oblate | 64 | 0.273% | 0.114% | 0.695% |
| Oblate | 128 | 0.0654% | 0.0283% | 0.302% |

The coarsest prolate case had slightly higher cell error after correction. Face errors decay less regularly than cell errors across graph switches. For equilibrium currents across material contrasts see the [11-pair study](23-pair-drop.md).
