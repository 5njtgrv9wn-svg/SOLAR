# Compressible flow with a material interface

## What is implemented

SOLAR advances two inviscid materials with one velocity and one pressure. The five-equation model uses HLLC fluxes, including a common contact speed in the volume-fraction update. The default second-order method uses limited primitive reconstruction and SSPRK2. First order is available as a comparison and for retrying inadmissible stages. The [implementation note](12-hllc.md) details pressure redistribution and limitations. The [independent reference](../../solver/tests/riemann_reference.py) supplies the one-dimensional targets in the [integrated protocol](14-shocks.md).

## Choices

**[estimate]** All options below share one face flux for both partial masses, total momentum and total energy. Volume fraction follows a nonconservative transport equation. These inviscid tests contain no viscosity term and cannot establish robustness for high viscosity ratios.

| Method | Accuracy, robustness and effort | GPU and single precision |
|---|---|---|
| First-order HLLC | Resolves an isolated stationary contact. Diffuses moving interfaces. Has an admissibility argument under the assumptions below. Smallest implementation | One Riemann solve per face. Roundoff in energy recovery matters even at rest |
| Limited linear reconstruction, HLLC and SSPRK2 | Higher accuracy in smooth regions. Check both reconstructed and updated states, particularly near density jumps. Intermediate effort | Two stages, neighbor loads and a fallback path. Same cancellation risk |
| Wong's limited WCNS | Good wave separation on the strong water–air test. Requires its own stencil, flux limiter and stages. Largest effort | More memory traffic, nonlinear weights and limiter branching. No float guarantee |

**[opened: Wong et al., §§3–6](https://arxiv.org/pdf/2102.05287)** The paper gives a first-order argument and a particular high-order limiting procedure. Its §6.3 reports severe overlap of contact and shock in the first-order solution on the coarse mesh. Its high-order method also shows larger excursions near the expansion. **[estimate]** Do not transfer the paper's high-order guarantee to an untested reconstruction.

## Model and units

**[opened: Allaire, Clerc and Kokh, Eqs. 6–10 and §4](https://www.cmap.polytechnique.fr/~allaire/ack.pdf), [Wong et al., Eqs. 1–12](https://arxiv.org/pdf/2102.05287#page=4)** Use a common velocity vector v in m/s and absolute pressure p in Pa. Let α be phase 1 volume fraction, α₂ = 1−α, mᵢ = αᵢρᵢ the partial densities in kg/m³, ρ = m₁+m₂ and j = ρv. Total energy E is per volume in J/m³. The phase stiffened-gas law with zero energy offset is ρᵢeᵢ = (p+γᵢΠᵢ)/(γᵢ−1). Use γᵢ > 1 and Πᵢ in Pa, with Πᵢ = 0 for ideal gases.

```
A = Σ αᵢ/(γᵢ−1)                         B = Σ αᵢγᵢΠᵢ/(γᵢ−1)
K = |j|²/(2ρ)                             E = K + A p + B
p = (E−K−B)/A                             γ = 1 + 1/A
Π = B/(A+1)                               c² = γ(p+Π)/ρ
U = (m₁, m₂, j, E)                        u = v · n
Fₙ(U) = (m₁u, m₂u, j u + p n, (E+p)u)
∂ₜU + div F = 0                           ∂ₜα + v · ∇α = 0
```

**[estimate]** n is an outward unit normal. The closure uses the volume fractions in A and B. It entails neither phase change nor thermal equilibration. A nonzero co-volume or energy shift requires different thermodynamics. The water constants below are case inputs. Keep them separate from the range-limited low-speed density fits and any Noble–Abel record.

**[opened: Le Métayer and Saurel, Table V](https://www.rs2n.eu/_files/ugd/67506f_e9f9e12c95b44daeada63dd11f01afb0.pdf#page=22)** The liquid-water NASG set has γ = 1.19, Π = 702.8 MPa, b = 0.000661 m³/kg and q = −1177788 J/kg. **[estimate]** Dropping b and q while retaining γ and Π would change both the energy and the wave speed. Override `water` with the complete γ,Π pair specified by the test. Neither literature pair is a universal water EOS. Use CPU double for the liquid tubes. In the gas cylinder use the paper's γ = 1.67 for helium explicitly, since the monatomic database record uses 5/3. Air has γ = 1.4 and Π = 0 throughout.

## One HLLC stage

**[opened: Wong et al., Eqs. 22–45](https://arxiv.org/pdf/2102.05287#page=9)** At each face take L and R in the direction n from L to R. Bars are arithmetic means over L and R. Define the outside wave speeds and the approximate contact speed, in m/s, by

```
S_L = min(u_L−c_L, ū−c̄)             S_R = max(u_R+c_R, ū+c̄)
D_K = ρ_K(S_K−u_K)                  K ∈ {L,R}
s = (p_R−p_L + u_L D_L − u_R D_R)/(D_L−D_R)
χ_K = (S_K−u_K)/(S_K−s)
U*_K = χ_K (m₁,K, m₂,K, ρ_K [v_K + (s−u_K)n],
            E_K + (s−u_K)[ρ_K s + p_K/(S_K−u_K)])
```

**[opened: Wong et al., Eqs. 38–44]** If S_L ≥ 0 use F_L. If S_R ≤ 0 use F_R. Inside the fan use F_K + S_K(U*_K−U_K), K = L for s ≥ 0 and R otherwise. At s = 0 the two star fluxes coincide in exact arithmetic. The star volume fraction on each side is unchanged. Separately transport α with the speed s in both terms of ∂ₜα + div(αv) = α div v, including faces where the conservative flux uses the outer state. In cell i with volume V, face areas a_f and outward speeds s_f,

```
U' = Uᵢ − (Δt/V) Σ a_f F̂_f
α' = αᵢ − (Δt/V) Σ a_f s_f (α_up,f − αᵢ)
```

**[estimate]** The upwind α is the value on the side selected by the sign of s_f. Reverse both normal flux and speed for the other cell. Evaluate the difference form directly to preserve constant α. For constant p and v, s = u and χ = 1. The transported energy is then the same linear combination of partial masses, α and a constant on every face and in every cell. With a closed geometric area sum this keeps p and v uniform even when the density jumps. Test this identity on a moving contact before testing shocks.

**[opened: Coralic and Colonius, Appendix D, especially D.2 and D.6](https://www.its.caltech.edu/~colonius/pdfs/CoralicColonius2014.pdf#page=24)** Their volume flux uses a different numerical velocity, u_K + S_K(χ_K−1) inside the fan, u_K outside. **[estimate]** Inside the fan that gives χ_K s. Combining their flux with Wong's source velocity would change even a spatially constant α in a compression.

### Stability and failure handling

**[opened: Wong et al., Eq. 12, Lemma 1, Theorem 1, §§3.3 and 5](https://arxiv.org/pdf/2102.05287#page=5)** Require m₁,m₂ ≥ 0, ρ > 0, α in [0,1] and E−K−Π > 0, equivalently c² > 0. Convexity holds here for two ideal gases or one ideal gas and one stiffened liquid with γ_liquid ≥ γ_gas. This condition by itself allows negative p in a stiffened gas. For Cartesian spacings h_d and the directional components v_d use the stage limit

```
Δt Σ_d max_cells(|v_d| + c)/h_d ≤ 0.5 .
```

**[estimate]** Start at 0.4 and include face states in the maxima. Check finite inputs, pressure, shifted pressure, wave ordering S_L < s < S_R, denominators, and all stage outputs. For an absent phase do not divide by αᵢ. Log the extrema of α, mᵢ, p and c². For the positive-pressure benchmarks report any crossing of zero pressure separately. A cavitation model is outside this test.

**[estimate]** For the second-order method in [hllc.h](../../solver/compressible/hllc.h), use the componentwise slope minmod(1.5 Δ⁻, 0.5 (Δ⁻+Δ⁺), 1.5 Δ⁺) for (m₁,m₂,v,p,α), where Δ⁻ and Δ⁺ are the two one-sided differences in each coordinate. Extrapolate by half a cell. Set invalid slopes to zero as a group. With H the forward Euler update, use W¹ = H(Wⁿ) and Wⁿ⁺¹ = (Wⁿ + H(W¹))/2, W = (U,α). Check each Euler update before averaging. Retry a failed step from Wⁿ with first-order shared fluxes. Halve Δt for step-size failures and stop with diagnostics on an invalid input or a persistently invalid Riemann problem. Record retries. Independent cell clipping breaks flux balances.

**[estimate]** If a numerical correction is used for negative absolute pressure, test it separately. In [shock.cpp](../../solver/compressible/shock.cpp) the optional correction blends all variables of an equal-volume patch toward its common mean. The margin E−K−B is concave, so a positive margin at that mean permits a common mixing weight that restores positive pressure everywhere in the patch. This preserves patch sums but spreads gradients. Report all corrections and check sensitivity to mesh size. Wong's sound-speed argument alone gives no bound on this added diffusion.

**[estimate]** For pure water with γ = 6.12 and Π = 343 MPa, B is about 4.10e8 J/m³. One binary32 spacing there is 32 J/m³, or about 164 Pa in recovered pressure. Also, binary32 rounds 1−1e−8 to 1. Use double for reference runs and quantify pressure and trace-phase errors separately before permitting a float variant.

## Reproducible 1-D benchmarks

**[opened: Wong et al., Tables 1 and 6 and §6.3](https://arxiv.org/pdf/2102.05287#page=31)** The `wong` initial states are (m₁,m₂,u,p,α) = (1000,1e−8,0,1e9,1−1e−8) to the left and (1e−8,20,0,1e5,1e−8) to the right of x₀ = 0.8 m. Use water (6.12,343e6 Pa) and air (1.4,0 Pa). The domain is [0,1.5] m with extrapolated ends. The paper uses 200 points, Δt = 1.25 μs and t = 300 μs. Its comparison solution is numerical on 4000 points.

**[opened: Guisset et al., §5.5 and Figs. 13–15](https://guisset.perso.math.cnrs.fr/Articles/ALE_3D_multimat.pdf#page=30)** The `guisset` case has pure states (1000,0,0,1e9,1) and (0,5,0,1e5,0), with water (4.4,6e8) and air (1.4,0). Use x₀ = 0.7 on [0,1], 1000 cells and final time 240e−6. The extracted figure description places the contact near 0.818, the shock near 0.852 and the compressed air density near 22. **[estimate]** Interpret this case in SI. The ALE paper's CFL of 0.9 belongs to its own method.

**[estimate]** The `contact` regression uses the Wong EOS on [0,1] m with 100 cells and x₀ = 0.5 m. Pure water on the left has ρ = 1000 and pure air on the right has ρ = 1.204 kg/m³. Both have p = 101325 Pa and u = 10 m/s. At 250 μs the interface is at 0.5025 m. The cell [0.5,0.51] has α = 0.25, m₁ = 250 and m₂ = 0.903 kg/m³. Demand uniform pressure and velocity to accumulated roundoff, including mixed cells. Repeat at rest and with reversed advection.

### Exact reference construction

**[opened: Tammann Riemann derivation, shock jump conditions](https://www.clawpack.org/riemann_book/html/Euler_Tammann.html)** Across an acoustic wave the material parameters are fixed. **[estimate]** In this model both α and the mass fractions are fixed there. With the resulting frozen γ and Π, the shifted pair P = p+Π, E′ = E−Π obeys the ideal-gas identities on that side. In particular E′+P = E+p. This gives independent shock and isentropic curves. For a trial p define P_K = p_K+Π_K, r = (p+Π_K)/P_K, β = (γ_K−1)/(γ_K+1), dropping K on γ and c below.

```
f_K(p) = (p−p_K) sqrt(2/[(γ+1) ρ_K P_K (r+β)])       if p > p_K
       = 2 c/(γ−1) [r^((γ−1)/(2γ))−1]                 otherwise
f_L(p*) + f_R(p*) + u_R − u_L = 0
u* = u_L − f_L(p*) = u_R + f_R(p*)
```

**[estimate]** Bisect above −min(Π_L,Π_R), rejecting vacuum. Use d = −1 on the left and +1 on the right. A shock scales the density by (r+β)/(1+βr) and travels at u_K + d c sqrt(1+(γ+1)(r−1)/(2γ)). A fan scales density by r^(1/γ). Its head and tail travel at u_K + d c and u* + d c r^((γ−1)/(2γ)). Inside the fan at ξ = (x−x₀)/t, use u = [2(ξ−d c)+(γ−1)u_K]/(γ+1), local sound speed d(ξ−u), and the isentrope P/ρ^γ = constant.

**[estimate]** For exact cell integrals evaluate (x−x₀)U−tF at the right and left faces and subtract. Its spatial derivative is U by self-similarity, and jump balance keeps the expression continuous across shocks and the contact. Integrate α geometrically on either side of the contact. The CSV columns m1, m2, momentum, energy and alpha are cell averages. Its rho, u and p are recovered from those averages. Use `Solution.sample(x,t)` for point values.

```sh
python3 solver/tests/riemann_reference.py --check
python3 solver/tests/riemann_reference.py --case guisset
python3 solver/tests/riemann_reference.py --case wong --cells 200 --time 0 --csv -
python3 solver/tests/riemann_reference.py --case wong --cells 200 --csv -
```

**[measured]** The independent script gives the following double-precision results. Its checks cover shock and contact jumps, expansion invariants, conservation before boundary interaction, equilibrium, vacuum rejection and the incident air shock. These numbers are analytical targets, with no numerical flow-solver result implied.

| Quantity at specified final time | wong | guisset |
|---|---:|---:|
| p* in Pa | 5806444.88227 | 1655990.19983 |
| u* in m/s | 482.705670 | 491.165443 |
| Left and right star ρ in kg/m³ | 802.290115, 109.073388 | 800.683666, 22.242874 |
| Fan head and tail x in m | −0.0600723, 0.4554573 | 0.0632080, 0.3814832 |
| Contact and shock x in m | 0.9448117, 0.9773268 | 0.8178797, 0.8520619 |
| Shock speed in m/s | 591.089482 | 633.591073 |

**[estimate]** The reference is the infinite-line solution. Wong's head exits the left end at about 279 μs. For an exact whole-domain comparison either prescribe exact ghost states, extend the domain, or compare earlier. At 200 equal volumes x₀ cuts a cell. Initialize it from the time-zero averages, or report the changed x₀ explicitly. On successive mesh doublings report separate L¹ errors in each field, contact and shock position error, and the change in each conserved integral minus its time-integrated boundary contribution. A single global density norm can miss the air shock.

## Planar shock striking a helium cylinder

**[opened: Haas, thesis abstract](https://thesis.caltech.edu/2701/)** The experiment used 5 cm diameter cylindrical cells with a thin membrane as well as spherical soap bubbles. **[opened: Coralic and Colonius, Tables 1–2, §4.5, Eq. 38](https://www.its.caltech.edu/~colonius/pdfs/CoralicColonius2014.pdf#page=13)** Model the cylindrical case in two Cartesian dimensions. Phase 1 is helium, γ = 1.67. Phase 2 is air, γ = 1.40. Both Π are zero. For the left-moving incident Mach 1.22 shock, use the published rounded states below. Transverse velocity vanishes.

| Region | m₁, m₂ in kg/m³ | u in m/s | p in Pa | α |
|---|---|---:|---:|---:|
| Air ahead | 0, 1.204 | 0 | 101325 | 0 |
| Air behind | 0, 1.658 | −114.49 | 159060 | 0 |
| Cylinder | 0.158, 0.061 | 0 | 101325 | 0.95 |

**[estimate]** The cylinder contains about 28% air by mass. A pure helium initialization would change the refraction. As a separate incident-wave check, `--case bubble_incident` uses the normal-shock jump relations. For exactly M = 1.22 it gives speed −418.764 m/s, postshock ρ = 1.65714 kg/m³, u = −114.510 m/s and p = 159059.985 Pa. Do not silently replace the published rounded inputs.

**[opened: Dai et al., Fig. 9 and accompanying text](https://dukespace.lib.duke.edu/bitstreams/72aaae65-fd4f-47f6-a72d-97b2c37908c6/download#page=11)** Their 325 × 89 mm domain has a 25 mm clear gap between shock and cylinder and 100 mm of postshock air. They use nonreflecting ends and solid horizontal walls. **[estimate]** A reproducible small test places the center at (0,0), radius 0.025 m, shock at x = 0.05 m and ends at −0.175 and 0.15 m. Use y in [0,0.0445] m with symmetry at zero and slip at the top. The two papers employ different numerical methods. These dimensions specify the small test.

**[opened: Coralic and Colonius, §4.5]** The larger reference calculation uses the top half with 6000 × 890 cells, stretches away from x in [−0.10,0.10] m, and has 50 μm square cells in that central region. Use left outflow, right inflow and a reflecting top. Time is measured from first impact at the right rim. The paper runs to 983 μs at CFL 0.4. The figure image for the full stretched grid was unavailable in the page reader. The paper gives the comparison windows and rounded error bands below. **[opened: Haas and Sturtevant, Table 2 and Fig. 18](https://authors.library.caltech.edu/records/t7qth-xcj88)** The original Mach 1.22 cylinder measurements confirm the six speeds. The reported 10% is an estimated error. The jet head starts from the upstream interface and forms at about 100 μs. The original article is copyrighted by Cambridge University Press. Only selected measurement facts are used.

| Feature | Window relative to impact in μs | Experimental m/s |
|---|---:|---:|
| Incident shock | −60 to 0 | 410 ± 41 |
| Refracted shock | 0 to 52 | 900 ± 90 |
| Transmitted shock | 52 to 240 | 393 ± 39 |
| Upstream interface | 10 to 52 | 170 ± 17 |
| Downstream interface | 140 to 240 | 145 ± 15 |
| Jet | 140 to 240 | 230 ± 23 |

## Measuring the six paths

**[estimate]** Use `python3 solver/tools/shock_tracker.py RUN` from Solar or import `analyze(x_faces, samples, impact_s=None)`. Each sample is (time in seconds, axial p in Pa, axial helium fraction). Use `--impact-s` only for an independently known time. The [test case](../../cases/shock_bubble.json) moves the initial shock to 0.052 m to allow the entire incident window, a nominal 64.5 μs before impact. The [protocol](14-shocks.md) uses z for the transverse coordinate. The [targets](../../data/shock_bubble.csv) are fixed independently of the extracted positions.

1. Read `axes.json` and stream the first axial row from `centerline.csv` if present. Otherwise read just the centerline from the little-endian float32 fields, ordered by variable, k, j and i. For a full grid interpolate between rows straddling the axis. For a symmetric half grid use the adjacent row. The default transverse center is zero.
2. Start from undisturbed air on the left. Locate the first pair of consecutive pressures above 1.015 times the undisturbed pressure. Estimate the first local peak from the contiguous rising branch over at most about 1.5 mm or four cell spacings, whichever is larger. Reject a rise smaller than 6% of ambient. Interpolate the 25%, 50% and 75% crossings of that rise. Selecting the leading branch avoids substituting stronger reflected or diffracted waves behind it.
3. At each of 25%, 50% and 75% of the initial helium fraction 0.95, require a single helium interval spanning at least two cell centers. Interpolate both edges. Its left boundary tracks the downstream interface. Its right boundary tracks the initial upstream interface and, in the late window, the penetrating air jet tip. Multiple resolved intervals, a missing crossing or an interval touching an end make that measurement ambiguous.
4. Extrapolate the fitted incident 50% position to the initial upstream 50% helium rim. Fit the incident trajectory for timing only while more than 2 mm of clear gap remains. Require at least five such frames. Use this one impact time for all features. No fitting to the experimental velocities enters the time shift.
5. In each prescribed interval fit x against time by ordinary least squares using all available frames. Report minus the signed slope for leftward travel. The 50% speed is primary. Also report all three slopes, sampling times, largest distance residual and 50% endpoint secant. A rightward speed fails. Require at least eight frames, gaps of at most 4 μs including the interval ends, no ambiguous samples, all three speeds inside the rounded experimental band, and maximum distance residual at most the speed error times the sampled duration. The extra sampling and residual tests are numerical screening rules.

**[measured]** `python3 solver/tools/shock_tracker.py --check` exercises all six manufactured trajectories with a stronger trailing pulse, diffuse interfaces, sparse samples, multiple intervals, an isolated pressure spike and a truncated CSV. A successful score covers these short-time axial features only. Mesh effects, wall placement and late breakup require separate checks.
