# Two-material HLLC solver

## Recommendation

**[estimate]** Use order two at CFL 0.4 for shocks on a uniform Cartesian box.
Use CPU double for liquids. Both ideal gases can run on CPU or Metal in single precision.
Keep first order for debugging and as the fallback on a rejected stage.
For water–air shocks check pressure minima and the number of corrections along with wave locations.
In particular, the Guisset test retains a substantial pressure undershoot even after enforcing positivity.
An application sensitive to tensile pressure or cavitation needs different physics and validation.

The reported minimum pressure covers accepted cell and intermediate states after repairs. The HLLC momentum flux uses an auxiliary pressure. It can differ from the equation-of-state pressure of the approximate star state, even in sign. For example, two identical gases with symmetric velocities directed apart by ±q give a stationary contact and an auxiliary pressure p − ρcq for the outer wave estimates ±(c + q), with c the sound speed. At γ = 1.4, ρ = 1.2 kg/m³, p = 101325 Pa and q = 300 m/s, this gives approximately −22.45 kPa. A positive reported cell minimum is therefore insufficient to certify positivity of this flux quantity. Repair and first-order update counts cover accepted steps, while retries count discarded trials. Integral budget maxima use the times when the solution is observed. Use history every step when checking transient budgets.

**[opened: source code](../../solver/compressible/shock.cpp)** The [common kernel](../../solver/compressible/hllc.h) and controller implement the model and cases in [the reference design](03-compressible.md).
The calculations are inviscid, with no transport of heat, viscosity, surface tension or gravity.
The setup accepts a full fluid box with identical spacing within each axis, continuous through internal block boundaries. Axes may have unequal spacings. The x direction is active. A one-cell y or z direction drops out of the divergence and CFL sums. All three momentum densities remain.

| Choice | Spatial and time accuracy | Conservation and robustness | Cost and precision |
|---|---|---|---|
| First-order HLLC | Piecewise constant, Euler | Conservative balances, strong diffusion at moving contacts, frequent pressure corrections in one liquid test | One stage, simplest implementation |
| Limited HLLC | Linear in smooth regions, SSPRK2 | Same conserved fields. Check intermediate stages and use the fallback if necessary | Two stages, two ghost layers, same CPU and Metal kernel |
| Local pressure redistribution | Extra diffusion where active | Conserves the seven patch sums and makes pressure positive if a suitable local average exists | Separate CPU double work for stiffened gases, no liquid single-precision path |

**[estimate]** These trade-offs describe the implementation below. No viscosity-ratio conclusion follows from these tests.
For example, the energy offset for pure Wong water is about 410 MJ/m³. A single binary32 spacing of 32 J/m³ there moves recovered pressure by about 164 Pa, and 1−10⁻⁸ rounds to 1 in binary32.

## Variables and fluxes

**[opened: Allaire, Clerc and Kokh, §4](https://www.cmap.polytechnique.fr/~allaire/ack.pdf), [Wong et al., §§2–3](https://arxiv.org/pdf/2102.05287#page=4)** One pressure p in Pa and one velocity v in m/s describe both phases. For phase i let γᵢ > 1 and Πᵢ ≥ 0 Pa be the stiffened-gas coefficients. Set Πᵢ = 0 for an ideal gas.
For α₁ = α, α₂ = 1−α and partial mass densities mᵢ = αᵢρᵢ in kg/m³ use

~~~
ρ = m₁ + m₂                 j = ρv                   K = |j|²/(2ρ)
A = Σ αᵢ/(γᵢ−1)            B = Σ αᵢγᵢΠᵢ/(γᵢ−1)
E = K + Ap + B              p = (E−K−B)/A            c² = ((A+1)p+B)/(ρA)
U = (m₁,m₂,j,E)             W = (U,α)                 u = v · n
F = (m₁u,m₂u,ju+pn,(E+p)u)
~~~

**[estimate]** E, K and B are energy densities in J/m³. Six entries of U follow conservative balances in three dimensions.
The seventh variable obeys ∂ₜα + v · ∇α = 0. With a normal n pointing along the positive mesh direction let L and R denote the two face states and bars denote arithmetic means.

**[opened: Wong et al., Eqs. 22–45](https://arxiv.org/pdf/2102.05287#page=8)** Use their outer wave and contact estimates.

~~~
S_L = min(u_L−c_L, ū−c̄)                   S_R = max(u_R+c_R, ū+c̄)
D_K = ρ_K (S_K−u_K)                       K ∈ {L,R}
s = ū + [(p_R−p_L)+(u_L−ū)D_L−(u_R−ū)D_R]/(D_L−D_R)
χ = (S_K−u_K)/(S_K−s)                     p* = p_K + D_K(s−u_K)
E* = χ [E_K + (s−u_K)(ρ_K s + p_K/(S_K−u_K))]
~~~

**[estimate]** If S_L < s < S_R fails, try the full endpoint envelope min(u_L−c_L,u_R−c_R), max(u_L+c_L,u_R+c_R), recompute s and reject a still unordered fan.
This special case matters for a stationary ideal gas with left (ρ,p) = (1,1), right (0.001,10⁻⁸), γ = 1.4. The original S_R ≈ 0.594 m/s is below s ≈ 0.845 m/s independently of the time step. The wider choice follows the endpoint principle in [Hantke's discussion of Davis estimates](https://opendata.uni-halle.de/bitstream/1981185920/11248/1/habil_hantke_2018.pdf#page=128), here using one mixture acoustic speed per side.

**[estimate]** For S_L ≥ 0 take F_L and for S_R ≤ 0 take F_R. Inside the fan take K = L when s ≥ 0 and R otherwise. The star flux is

~~~
F* = (m₁,K χs, m₂,K χs, ρ_K χs [v_K + (s−u_K)n] + p*n, s(E*+p*))
~~~

**[estimate]** The expression is algebraically F_K + S_K(U*_K−U_K). Its direct form avoids cancellation at slow contacts.
Compute each shared face once and update U by flux differences. For either branch of the conservative flux choose α_f by the sign of s. For outward contact speeds s_f, face areas a_f and cell volume V use

~~~
α' = α − (Δt/V) Σ_f a_f s_f (α_f−α)
~~~

**[opened: Wong et al., §3.1](https://arxiv.org/pdf/2102.05287#page=8)** The contact speed enters both terms of this flux and source pair.
**[estimate]** Constant α therefore survives compression. A uniform p and v contact has χ = 1 and s = u, and its energy is affine in the partial masses and α. The cell update preserves that relation.
A wall or slip face reflects the normal velocity. Open or outflow boundaries extend the nearest interior value, so returning waves can affect long runs. Periodic faces use wrapped cell pairs. Two halo layers supply directional slopes without corner stencils.

## Stages and safeguards

**[opened: implementation](../../solver/compressible/hllc.h)** For order two, reconstruct each component of (m₁,m₂,v,p,α) with half-cell increments. Given backward and forward differences a and b, use zero slope for opposite signs and otherwise sign(a) min(1.5|a|, |a+b|/2, 1.5|b|).
An invalid reconstructed side reverts as a group to its source average. If H denotes the unsplit Euler update, the trial stages are W¹ = H(Wⁿ) and Wⁿ⁺¹ = (Wⁿ + H(W¹))/2.
Check the unblended Euler state and the final blend.

**[opened: controller](../../solver/compressible/shock.cpp)** For each stage compute the bound R = Σ_d max(|v_d|+c)/h_d in s⁻¹ over center and reconstructed states in each active axis d.
For input Courant limit C in (0,0.5], try Δt = min(requested ceiling,0.99 C/R_previous).
If Δt max(R_stages) > C, retry at 0.97 C/max(R_stages).
Reject nonfinite states, negative partial masses, zero total density, fractions outside [0,1], c² ≤ 0 and unresolved wave ordering. Retries restart from the saved state. Try first order on a failed high-order update and halve Δt on a failed first-order update. Stop after 20 failed attempts.
These numerical factors and the limiter coefficient are implementation choices.

**[opened: controller](../../solver/compressible/shock.cpp)** The report sums signed boundary flux times area and Δt for each conserved component, with half weight per SSP stage. A reflecting wall supplies its normal pressure impulse. Periodic faces cancel.
Rejected steps contribute nothing. Accepted extrema include both Euler states after any pressure correction and the SSP blend. CPU and GPU share the arithmetic source. The GPU stores all states and fluxes and returns a reduction per 32-cell x segment to the host at each stage.
The controller uses double precision for time and budget accumulation. The GPU uses the rounded single-precision stage Δt in both the update and flux integral.

### Pressure correction for stiffened gases

**[opened: Allaire et al., Fig. 5 discussion](https://www.cmap.polytechnique.fr/~allaire/ack.pdf#page=30), [Wong et al., §2](https://arxiv.org/pdf/2102.05287#page=5)** A stiffened mixture may admit real sound speeds while its computed absolute pressure is negative.
The published admissibility argument applies to its own EOS restrictions, fluxes and limiting.
**[estimate]** A negative absolute pressure in either of the tests below is a numerical failure for pressure prediction, even if c² remains positive.

**[opened: Griffin and Shu, §2.4](https://arxiv.org/pdf/2510.27025#page=8)** Their pressure treatment uses convex scaling and conservative exchanges for Euler flow.
**[estimate]** Here the relevant concave quantity is M(W) = E − |j|²/(2ρ) − B(α) = Ap.
The kinetic term is convex for positive mass by the perspective of a quadratic, and B is affine.
Thus M > 0 is a convex admissible region. This argument applies even when p itself lacks concavity in W.

**[opened: local implementation](../../solver/compressible/shock.cpp)** For a tentative Euler state that passes the mass, fraction and c² checks but has p ≤ 0, proceed before SSP averaging.

1. Visit failing cells in storage order, skipping any already made positive. Grow a face-connected patch in complete rings to the first positive M of its arithmetic mean W̄. Wrap periodic neighbors and omit nonperiodic ghosts. Reject if no such mean exists within 12 rings.
2. Set b = M(W̄) > 0 and a = min_patch M(W) ≤ 0. With θ = (0.5 b − a)/(b − a), update every patch member by W ← W + θ(W̄ − W). Record one correction per patch. The half-margin and 12-ring cap are numerical choices.
3. Recheck the full corrected state. Apply the SSP blend if required, then recheck the blend. Any failure follows the ordinary rejection path.

**[estimate]** For each member M_new ≥ (1−θ)a + θb = b/2 > 0 in exact arithmetic.
The same θ for the whole patch preserves every component sum, since increments sum to zero. Equivalently each pair exchanges θ(W_j−W_i)/N on an N-cell patch. These transfers can be routed through the connected internal faces without external flux. The implementation evaluates the mean directly.
This reasoning relies on equal cell volumes. It supplies neither an entropy guarantee nor a bound on physical pressure error. Correction adds local diffusion and overlapping patches can depend on visit order. No component is independently clipped.

## Direct tests

**[opened: tests](../../solver/tests/compressible.cpp)** Run from `solver/`.

~~~sh
make compressible-test
make compressible-metal-test
./bin/compressible-test raw
./bin/compressible-test series
python3 tests/riemann_reference.py --check
~~~

**[estimate]** The last two solver modes print the uncorrected and corrected tube series, respectively. The raw diagnostic deliberately allows negative absolute pressure when c² > 0. Normal runs require positive absolute pressure. The test balance for each of the six conserved fields is the absolute value of the integral change minus signed influx and divided by the largest of one SI unit, absolute influx and the sum of initial and final integrals of absolute field values.
The tests require a maximum below 5×10⁻¹¹ in double and 4×10⁻⁵ in single precision.

**[measured]** Periodic transport of α = 0.45 + 0.3 sin(2πx) at u = 0.7 on the unit interval to t = 0.15 used 32, 64 and 128 cells.
The minimum consecutive L¹ convergence rates must exceed 0.8 in first order and 1.6 in second order.
A periodic 16×8×12 moving contact kept the mean α at 0.125 to within 2×10⁻⁶ on all three backends.
A reflecting 36×24 pressure pulse exercised CFL retries. A ±10 m/s water–air contact at 101325 Pa gave a worst relative pressure error below 6.1×10⁻¹² in double across both orders.

| Backend | First-order rate | Second-order rate | Mean bubble pressure difference / 101325 Pa | Mean bubble α difference |
|---|---:|---:|---:|---:|
| CPU double | 0.9770 | 2.0141 | reference | reference |
| CPU single | 0.9770 | 2.0133 | 1.50×10⁻⁷ | 1.44×10⁻⁸ |
| Metal single | 0.9770 | 2.0133 | 1.44×10⁻⁷ | 1.38×10⁻⁸ |

**[opened: Coralic and Colonius, Eq. 38](https://www.its.caltech.edu/~colonius/pdfs/CoralicColonius2014.pdf#page=13)** The rounded helium–air mixture and incident shock states are listed in [the test specification](03-compressible.md#planar-shock-striking-a-helium-cylinder).
**[measured]** The direct test uses 130×18 cell centers, the half-cylinder, slip on both transverse ends and extrapolation on both x ends.
At 120 μs after initialization all three trajectories took 232 steps with no fallback. The table gives mean absolute differences against double. Limits were 0.002 in normalized pressure and 0.0002 in α.
This checks backend agreement on a curved material interface. Measured experimental feature speeds require a separate comparison.

**[opened: Guisset et al., §5.5](https://guisset.perso.math.cnrs.fr/Articles/ALE_3D_multimat.pdf#page=30), [Wong et al., Table 6](https://arxiv.org/pdf/2102.05287#page=31)** The [tube specification](03-compressible.md#reproducible-1-d-benchmarks) gives the initial densities, volume fractions, pressures and stiffened-gas parameters.
**[estimate]** Both direct tests end at 240 μs to avoid the Wong expansion reaching the left boundary.
The [independent oracle](../../solver/tests/riemann_reference.py) places the Guisset contact and shock at 0.817880 and 0.852062 m. The Wong values at this earlier time are 0.915849 and 0.941861 m.

**[measured]** Finest direct tubes, CFL 0.4, CPU double. Minima include intermediate stages.
The two last columns are corrected positions in m at the upper edge of the last cell above α = 0.5 or above the approximate midpoint pressure (Guisset 0.88 MPa, Wong 2.95 MPa).

| Case | Order | Raw minimum p, MPa | Corrected minimum p, Pa | Patches | Contact | Shock |
|---|---:|---:|---:|---:|---:|---:|
| Guisset 1000 | 1 | −5.09448 | 0.000537 | 4125 | 0.818 | 0.863 |
| Guisset 1000 | 2 | −17.0193 | 678 | 72 | 0.818 | 0.855 |
| Wong 1200 | 1 | −1.07481 | 1219 | 15 | 0.91625 | 0.9525 |
| Wong 1200 | 2 | −14.2913 | 100000 | 3 | 0.91625 | 0.945 |

**[measured]** Second-order Guisset shock positions were 0.864, 0.858 and 0.855 m for 250, 500 and 1000 cells.
Wong gave 0.955, 0.9475 and 0.945 m for 300, 600 and 1200 cells. The largest corrected tube balance across these six runs was below 1.8×10⁻¹⁴.
The finest direct tests require both locations to lie within 0.025 m.
A preliminary 400-cell uncorrected first-order Guisset trial missed that shock limit by about 0.44 mm. Corrected first order at 250 cells still errs by about 36 mm. Its 1000-cell pressure nearly vanishes, so the positive-pressure check alone would be misleading.

**[opened: integrated validation protocol](14-shocks.md), [tube results](../results/tubes.csv)** The executable also shortens steps for scheduled outputs and interpolates front locations. Those results have their own accuracy requirements, including a 0.005 m limit on the finest second-order front errors. They can differ slightly from the direct diagnostics above in step counts, correction counts and positions. Use the integrated protocol when assessing accuracy.
