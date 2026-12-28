# Choosing viscosity data and testing viscous flow

## Recommendation

**[estimate]** Use one record per measured fluid grade and a separate record per interface. Select temperature, absolute pressure and shear interval before sampling. For an isothermal Newtonian phase evaluate once in double. For a shear-dependent phase use a table of log dynamic viscosity against log shear rate. Freeze the positive coefficients for one implicit symmetric stress step, as in [discretization](04-discretization.md). If stress or flow rate changes appreciably on halving the step, shorten the step or iterate the viscosity and velocity together. If the sample shears outside the measured interval, obtain appropriate data before interpreting the result.

## Model choice

**[estimate]** Each of these closures supplies a coefficient. Conservation depends on sharing face tractions and transported mass. Neither a smooth fit nor a more accurate lookup repairs an inconsistent momentum flux.

| Model | Accuracy and limitations | GPU, precision and effort |
|---|---|---|
| Direct constant | Exact at a specified state. Cannot follow temperature or shear | One scalar per phase |
| Sutherland or IAPWS temperature sum | Useful for dilute air or liquid water only in the specified window | Evaluate once or interpolate over temperature. Double-precision setup avoids cancellation |
| Andrade, Vogel, polynomial in log viscosity | Captures the observed behavior of a given sample. Do not extrapolate near a pole | Same single table lookup regardless of fit form |
| Walther | Works on kinematic data. Requires density at the same state | Convert once on CPU. Risk of order-of-magnitude unit errors |
| Carreau or Carreau–Yasuda | Resolves two finite plateaus. Excludes elastic stresses | Bilinear interpolation if temperature also varies. Large slopes may need more points or shorter steps |
| Capped power law or regularized yield model | Cutoffs can affect the plug and total flow. Require sensitivity tests | Log grid is efficient over decades. Check the corners where a bound becomes active |

## Equations and source trace

**[opened: Sutherland tables 5-2 and 5-3](https://doc.comsol.com/6.4/doc/com.comsol.help.cfd/cfd_ug_fluidflow_high_mach.08.46.html)** For dry air take
`μ = 1.716e-5 (T/273)^1.5 (273+111)/(T+111)` Pa s with temperatures in K. **[estimate]** Use the dilute ideal-gas density at the case reference pressure, never the incompressible pressure increment. [Dry-air Table 1](https://www.egbc.ca/getmedia/a6d6f7f2-df8e-4c57-a9a2-385bb243e17d/16-Chem-B1#page=7) gives separate checks. The thermal conductivity Sutherland model exceeded the 1.5% check tolerance at 400 K by predicting 0.033604 instead of 0.03305 W/(m K). The shipped quadratic interpolates that table with separate check temperatures.

**[opened: IAPWS SR6-08 (2011), §§3, 4 and 6, Table 8](https://iapws.org/technical-guidance/release/LiquidWater)** For liquid water near atmospheric pressure let `x = T/(300 K)`. Use
`μ = 1e-6 (280.68 x^-1.9 + 511.45 x^-7.7 + 61.131 x^-19.6 + 0.45903 x^-40)` Pa s. At 298.15 K and 100000 Pa the published test gives 0.000889996774 Pa s. The quoted stable-liquid uncertainty is 1%. Stay on the liquid side of saturation. The release permits a wider metastable temperature range than the local record. **[opened: IAPWS R1-76 (2014)](https://iapws.org/technical-guidance/release/Surf-H2O)** The surface tension formula describes the liquid against its own vapor. **[estimate]** For a clean air interface at low pressure this is an approximation.

**[opened: Shin-Etsu KF-96, §3, Tables 1 and 5 and §§14, 16, 18](https://www.shinetsusilicone-global.com/catalog/pdf/kf96_e.pdf)** Specific gravity is given relative to water at 4 °C. **[estimate]** Multiply it by 1000 kg/m³ to the precision of these data. For kinematic viscosity ν in cSt the dynamic viscosity is `μ = ρ ν × 1e-6` Pa s. Thus 1000 cSt at 970 kg/m³ is 0.970 Pa s. The fitted temperature law may differ slightly from the nominal grade. The manufacturer warns of shear thinning from the 1000 cSt grade upward. A constant value for a heavy silicone oil is a low-shear approximation only.

**[extract: VFT equation 3](https://doi.org/10.1007/s00397-025-01516-9)** For dynamic viscosity, `μ = A exp(B/(T−C))` where A is in Pa s and B and C are in K. **[estimate]** C = 0 gives the Andrade form. Fit log μ against inverse temperature with the shift constrained below all samples. For the 1000 cSt grade fit `log10(log10(ν_cSt+0.7)) = A − B log10(T_K)`. This is a simplified Walther fit in the high-viscosity range, without a low-viscosity correction. **[extract: STLE, March 2021](https://www.stle.org/archive/lubrication-fundamentals-march-2021)** The Walther relation uses two constants. No compliance claim for the full ASTM test procedure is implied.

**[opened: Huber and Friend, Tables 2 and 9](https://doi.org/10.1007/s10765-026-03816-5)** Use the two endpoint viscosities at 200 and 500 K on the 0.1 MPa isobar. **[estimate]** The fitted helium relation is μ = 15.134e−6 (T/200 K)^0.6842945382 Pa s. The 300 K value is 0.31% above the paper. **[opened: NASA CR 4755, Eqs. 58 and 60d](https://ntrs.nasa.gov/api/citations/19960054368/downloads/19960054368.pdf#page=26)** Use the monatomic approximation k = (15/4)Rμ. **[opened: Daigle et al., Appendix C](https://ntrs.nasa.gov/api/citations/20140004902/downloads/20140004902.pdf#page=24)** Take R = 2077 J/(kg K), γ = 5/3. **[estimate]** Use only near ambient pressure. The conductivity check is against the 298.15 K value of [Assael et al., Table 1](https://doi.org/10.1063/1.5036625).

**[opened: Langley and Thoroddsen, Table 1](https://doi.org/10.1017/jfm.2019.682)** The Clearco 10000 and 100000 cSt grades have nominal dynamic viscosities 9.75 and 97.7 Pa s at 298.15 K. The authors attribute the values to the supplier. The [10000 sheet](https://www.clearcoproducts.com/wp-content/uploads/2025/08/TDS-PSF-10000cSt-Silicone-Fluid.pdf) includes inconsistent 5000 cSt prose. For the 100000 cSt check, take the kinematic grade from the [Clearco list](https://www.clearcoproducts.com/product/high-viscosity-pure-silicone-fluids/) and specific gravity 0.977 from the [grade sheet](https://www.clearcoproducts.com/wp-content/uploads/2025/08/TDS-PSF-100000cSt-Silicone-Fluid.pdf). Its approximate density of 977 kg/m³ agrees with Table 1. The list alone gives 0.975 and would yield 97.5 Pa s. **[estimate]** Treat both grades as low-shear approximations. These sources provide no measured cutoff for either grade.

**[opened: Hohl, Röhl and Kraume, §3 and Table 1](https://doi.org/10.1002/ceat.202200589)** Their 20 °C measurements refer to specific Carl Roth oils. They measured density with an oscillating tube, dynamic viscosity with a cone and plate and interfacial tension by pendant drop after equilibration with ultrapure water. For M50 the water interface has σ = 0.0411 N/m. For M500 it has σ = 0.0376 N/m. **[opened: Röhl, Table 4.1](https://doi.org/10.14279/depositonce-20058)** A second report from the same group reproduces those results at nominal 293 K. **[estimate]** This checks transcription. It supplies no independent batch and gives no basis to substitute another brand or infer a temperature slope. The article's methods and table disagree on the M350/M300 designation, so neither is used.

**[opened: Chun et al., §III.C, Eq. 1, Fig. 2 and §IV](https://arxiv.org/pdf/2401.05513v2#page=4)** The xanthan record is for 0.3 wt% in deionized water at 298.15 K. For `g = sqrt(2 D:D)` in s⁻¹ and `D = (∇u + ∇uᵀ)/2`, use

```
μ(g) = μ∞ + (μ0 − μ∞) [1 + (λg)^a]^((n−1)/a)
μ0 = 4.5 Pa s, μ∞ = 0.0002 Pa s, λ = 18 s, a = 2, n = 0.36.
```

**[estimate]** Use the four parameters printed in Fig. 2 with exponent a = 2 from Eq. 1. The ratio μ∞/μ0 is 4.44e−5. The figure gives 4.44e−4, consistent with the critical Carreau number on p. 5 but inconsistent with the dimensional viscosities. The high-shear plateau therefore needs confirmation. A second reader estimated the plotted points at 0.01, 1 and 100/s as about 4.3, 0.65 and 0.04 Pa s. The 15% check screens for large transcription errors only. The authors approximate density as 1000 kg/m³. The solvent check is a consistency check. No measured surface tension for this exact solution is supplied.

**[estimate]** As a sensitivity check, replace μ∞ with 0.002 Pa s in the equation above, holding the other parameters fixed. The predicted viscosity increases by 0.081% at 0.3064 s⁻¹, the [core-flow test peak](07-rheology.md), and by 20.6% at 1000 s⁻¹. The record retains 0.0002 Pa s. The low-rate test cannot resolve the high-rate discrepancy.

## Discrete use

**[estimate]** Choose the intersection of all required property ranges. The low-speed solver fixes temperature and absolute reference pressure at setup. The projection pressure never enters the property laws. Saturation pressure depends on temperature alone. An empty `.clamped` set does not establish phase stability. For example, at 375 K and 101325 Pa, the liquid water fit is in range but the vapor pressure is about 108299 Pa.

The compressible water EOS uses a separate 300–500 K interval. Check `eos.has_temperature_range()` and `eos.in_range(T)` explicitly. The EOS evaluates the supplied state without clipping or setting property flags. Use the liquid density fit for an incompressible run. [Le Métayer and Saurel, Table V](https://www.rs2n.eu/_files/ugd/67506f_e9f9e12c95b44daeada63dd11f01afb0.pdf#page=22) and [reader example](../../fluids/FORMAT.md#checking-an-equation-of-state)

1. Evaluate ρ and μ in double at the operating state. For a table, start with 9 temperatures and 33 log-shear points in each varying dimension, one in a fixed dimension.
2. Store ρ or ln μ as float. Compare edge and cell midpoints against double. Refine by doubling intervals up to 4097 points per dimension. Require `head.max_error <= 0.001`. This sampled check is not a uniform error bound.
3. Keep each phase's table separate. Interpolate before combining viscosities. Direct Python and C++ viscosity calls flag shear rates outside the measured interval and continue the formula with a floor of 10⁻¹² s⁻¹ on shifted g. The CPU and Metal solvers clip lookups to the sampled endpoints. At zero shear the direct xanthan formula gives 4.5 Pa s and the solver uses about 4.45432 Pa s, the value at 0.01 s⁻¹.
4. Use the same shear traction on both adjacent control volumes. For two parallel layers in series the resistance is `h1/μ1 + h2/μ2`. In pure shear, harmonic conductance across a fitted discontinuity reproduces continuous tangential stress. Curved or oblique interfaces require refinement studies.

Read `shear_rate_enabled` in `status.json` before interpreting `max_shear` or `peak_shear`. When disabled, both zeros indicate a skipped calculation. When enabled, the maxima span both fluids. The endpoint warning describes how the solver handles out-of-range rates even if no sample exceeded a limit. [Viscosity diagnostics](../../fluids/FORMAT.md#evaluating-viscosity)

**[estimate]** For explicit scalar diffusion on a uniform Cartesian mesh, stability requires `Δt ≤ 1/(2ν Σ 1/h_i²)`, ν in m²/s. At h = 1 mm in two dimensions, the 100000 cSt nominal oil gives 2.5e−6 s. The implicit stress step removes that scalar restriction for fixed coefficients. Respect advective, capillary and accuracy limits, and refine time for strong shear dependence.

## Verification and limits

**[measured]** Run `make -C fluids check-cpu` for offline verification, or `make -C fluids check` to include Metal. The default database has 15 fluids, 11 interfaces and 67 property models. Of 137 check entries, 35 use a different source key from their model and 17 are marked independent. A second publication may repeat a supplier value or the same laboratory measurement. The tests regenerate all 18 fits from stored SI points. Some three-point fits and nominal grades check transcription only.

Only `xanthan_0p3` has a shear-dependent viscosity in this selection. Synthetic fixtures exercise the Cross, capped power-law and regularized yield models, temperature shifts and pressure corrections. The checks establish implementation consistency. Applying those models to a particular heavy oil requires measurements for that grade and operating range.

**[measured]** On Apple M6, 1,022 real and 926 synthetic cross-reader queries passed. Across 122,880 real Metal lookups the largest relative difference was 1.0771e−6 against the CPU float lookup and 9.4759e−4 against the double formula on the table domain. These errors describe implementation accuracy. Measurement uncertainty is separate. Couette verification and the backward Euler shear mode are in [the flow tests](04-discretization.md).

**[opened: IAPWS SR6-08](https://iapws.org/public/documents/fKF3T/LiquidWater.pdf), [IAPWS SR1-86](https://iapws.org/public/documents/6dGkr/Supp-sat.pdf)** The thermodynamic liquid equations define v, its derivatives and heat capacity at 0.1 MPa. Use ρ = 1/v and c = v / sqrt(−v_p − T v_T²/cp). For saturation use h_v−h_l = T (dp_sat/dT) (1/ρ_v−1/ρ_l). **[measured]** [Independent SI evaluations](../../fluids/tools/water.py) supply 25 fit temperatures for each of these five properties. On 501 temperatures between 273.16 and 375 K, all five relative differences from the original equations stayed below 7e−8. This measures interpolation at the reference pressure. The record neglects the 1325 Pa increment to a standard atmosphere. Above boiling it represents metastable water.

## Source and reuse notes

**[opened: IAPWS SR6-08, SR1-86 and R1-76, cover pages]** The International Association for the Properties of Water and Steam permits publication of SR6-08 and [R1-76](https://iapws.org/public/documents/CH-L9/Surf-H2O-2014.pdf) with attribution and allows unrestricted publication of SR1-86. **[opened: Huber and Friend, Open Access statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649922/pdf/)** Their helium article is [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The fit converts selected values to SI, fits an exponent and derives conductivity separately. Retain attribution and the license link.

**[opened: NIST Standard Reference Data](https://www.nist.gov/open/copyright-fair-use-and-licensing-statements-srd-data-software-and-technical-series-publications#SRD)** NIST distinguishes SRD from its other data products. **[estimate]** The default selection excludes the WebBook compilation and dependent fits. Other investigated records from Sandia, ThermoML and hydrocarbon tables are outside this selection.

**[opened: Shin-Etsu catalog notice](https://www.shinetsusilicone-global.com/catalog/pdf/kf96_e.pdf#page=36), [site precautions](https://www.shinetsusilicone-global.com/precaution/index.shtml)** Shin-Etsu requests contact before reproducing catalog or website material. The KF-96 records use selected grade values, SI conversions and original fits. The Clearco records use nominal supplier data reported by Langley and Thoroddsen. The Roth records convert selected measurements from [Hohl, Röhl and Kraume](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/ceat.202200589#page=1) to SI. Their article carries a CC BY-NC notice. The [Chun et al. distribution license](https://arxiv.org/abs/2401.05513) grants rights to arXiv.

**[estimate]** Retain the original credits and review third-party terms before redistribution. No blanket license is assumed for the linked publications or supplier materials. The [U.S. Copyright Office FAQ](https://copyright.gov/help/faq/faq-protect.html) distinguishes factual information from its expression. The database contains selected property facts, independently implemented equations and original fits. It omits original vendor and journal tables, graphics, prose and software.
## Sensitivity to an interface inside a cell

[The Couette test](../../solver/tests/flow.cpp) distinguishes stress continuity at a fitted interface from the mixing error within a cut cell. Two layers fill equal halves of a periodic channel with a gap of 1 m and lid velocity U = 0.001 m/s. A flat material interface remains stationary. Let μH denote the harmonic mean of the two viscosities and μA their arithmetic mean. The physical wall shear stress is UμH divided by the gap. With n equal cells across the channel, even n places the interface on a face. Odd n makes one cell half full. The solver blends viscosity arithmetically in the cell, then combines half-cell resistances in series for shear. For odd n the discrete-to-sharp traction ratio is

```text
τgrid / τsharp = 1 / [1 − (1 − μH / μA) / n].
```

| Pair | n | Excess shear stress |
|---|---:|---:|
| Bubble, 1 and 10 Pa s | 16 / 17 / 25 / 33 | 0 to rounding / 4.099% / 2.751% / 2.071% |
| Aqueous drop and oil, 0.00613 and 0.299 Pa s | 20 / 21 / 25 | 0 to rounding / 4.588% / 3.826% |

The test initializes the steady profile of this resistance model, advances both sweep orders and checks the returned velocities and tractions. A separate perturbation must trigger a viscous iteration and decay. The maximum absolute discrepancy from the predicted ratio was below 3 × 10⁻¹⁵ in CPU double and 9 × 10⁻⁷ in CPU and Metal single. These are errors in planar shear. A moving curved interface also involves pressure, advection, curvature and varying orientation. Its velocity error needs independent measurement. Reproduce with `make -C solver flow-test` and `make -C solver flow-metal-test`.
