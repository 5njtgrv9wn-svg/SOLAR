# SOLAR fluids database

Fluids and pairs of fluids with sourced properties, for Python, C++ and Metal.

```
python3 -c "from fluids.api import *; print(list_fluids('oil')); print(load('water').mu(293.15))"   # from the SOLAR folder
make -C fluids && fluids/bin/fluid water 293.15      # properties; two names give the surface tension
fluids/bin/fluid --list oil                          # identifiers and viscosity ranges
fluids/bin/fluid --pairs water                       # interface identifiers and ranges
fluids/bin/fluid water roth_m50 293.15               # clean liquid interface
fluids/bin/fluid glycerol_water_535 kf96_300 298.15  # settling-drop interface
make -C fluids check-cpu                             # offline refits, source data, CPU parity
make -C fluids check                                 # data, C++ against Python, GPU lookup
```

- `api.py`: `load(id)`, `pair(a, b)`, `list_fluids(category)`; `f.rho(T, p)`, `f.mu(T, p, g)`, `f.cp(T)`, `f.k(T)`, `f.c(T)`, `f.p_vap(T)`, `f.latent_heat(T)`, `f.eos`; `pair("air", "water").sigma(T)`.
- `fluid.hpp` provides the corresponding accessors and `list_fluids(category)` in namespace `solar`. `make_mu_table` and `make_rho_table` return `FluidTable {head, values}` in 32-bit floats. Check `head.max_error` against the requested relative tolerance, default 0.001. Refinement can reach the 4097-point cap. The error is a sampled estimate.
- `fluid_table.h`: the lookup, for C++ and Metal (`fluid_table_mu(head, values, T, g)`, `fluid_table_rho(head, values, T)`). Drop the `#pragma once` line before run-time Metal compilation if warnings matter.
- For fluid and pair properties outside their T or p range, the reader uses the edge value and adds the property's name to `.clamped`. Shear rates and equations of state have separate rules below.
- The density of an ideal gas depends on p; a rho table holds one pressure.
- Another data folder can be named in the environment variable `SOLAR_FLUIDS`.

## Choosing a record

Use `list_pairs()` in Python to find an available interface in either order. Absence is an error. Always inspect `.clamped` after evaluating a fluid or pair. Each object retains the flags until you clear them. A single-temperature record outside its range returns the recorded value with a flag. A missing thermal property throws an exception.

| Available identifiers | Data and limitations |
|---|---|
| `air`, `water` | Dry ideal gas and liquid water. The clean-surface approximation uses IAPWS. |
| `silicone_oil_10` through `silicone_oil_1000` | Shin-Etsu KF-96, grade number in cSt at 298.15 K. Choose from 10, 20, 50, 100, 1000. |
| `silicone_oil_10000`, `silicone_oil_100000` | Clearco grades at 298.15 K only. Nominal low-shear dynamic viscosity 9.75 and 97.7 Pa s. |
| `roth_m50`, `roth_m500` with `water` | Single experimental batches at 293.15 K. Each has a separate measured interfacial tension against ultrapure water. |
| `glycerol_water_535` with `kf96_300` | 53.5 wt% glycerol in purified water and Shin-Etsu KF-96-300cs silicone oil. Fixed at 298.15 K with a clean equilibrium interfacial tension of 0.0343 N/m. |
| `helium` | Near-atmospheric monatomic gas from 200 to 500 K. Use case-specific constants for published shock benchmarks. |
| `xanthan_0p3` | 0.3 wt% solution at 298.15 K. Approximate density. Supply a case-specific surface tension if needed. |

Choose conditions within the intersection of the ranges for the properties you need. A null pressure range indicates no independent pressure input. The low-speed solver uses the specified temperature and absolute reference pressure `p_abs` at setup. It holds both fixed for the property laws. The pressure field from the projection step never enters these laws.

An empty `.clamped` set says only that the requests stayed in the declared property ranges. For stable liquid water, also check that the absolute pressure exceeds the vapor pressure. At 375 K and 101325 Pa the density fit returns about 957.01 kg/m³ without a flag. The vapor pressure is about 108299 Pa, so this represents a metastable liquid. The database performs no phase change or temperature integration. [IAPWS SR6-08, §§2–3](https://iapws.org/public/documents/fKF3T/LiquidWater.pdf)

For the settling drop, use the reported dynamic viscosities of 0.00613 Pa s for the solution and 0.299 Pa s for the oil. The experiment used silica tracers in both liquids and Rhodamine B in the drop. Case 1 had no added Triton X-100, though the authors observed signs of possible trace contamination at the rear. The pair record uses the equilibrium pendant-drop measurement and omits surfactant transport. [Hosokawa et al. (2017), §§3–4.2](https://da.lib.kobe-u.ac.jp/da/kernel/90004649/90004649.pdf#page=9)

The two checks per bulk property verify transcription. The [same group in 2024, p. 4](https://www.lisbonsymposia.org/_files/ugd/2a3ff9_a155cc22bef548b5b186cbd6000c429d.pdf#page=4) reported the same values. Both studies controlled temperature at 25 ± 0.5 °C. The database takes 101325 Pa as nominal ambient pressure.

## Evaluating viscosity

Here `g = sqrt(2 D:D)` in s⁻¹, with D the symmetric velocity gradient. Only `xanthan_0p3` in the current selection has a shear-dependent viscosity. The direct and tabulated evaluations differ outside the sampled interval.

| Evaluation | Outside the interval | Xanthan at 298.15 K and zero shear |
|---|---|---|
| Python or C++ `f.mu(T, p, g)` | Flags requests outside `shear_range` and continues the formula with a floor of 10⁻¹² s⁻¹ on the shifted rate | 4.5 Pa s, flagged |
| Low-speed solver, CPU or Metal | Uses the nearest table endpoint. The xanthan table covers 0.01–1000 s⁻¹ | About 4.45432 Pa s, the 0.01 s⁻¹ value |

For a shear-dependent phase, `status.json` reports the viscosity at the lower endpoint in `fluids[].mu`. The table warning describes the endpoint rule even when all sampled rates stay in range. If `shear_rate_enabled` is false, zeros in `history.csv` (`max_shear`) and `status.json` (`peak_shear`) mean the solver skipped shear evaluation. When enabled, these maxima cover both fluids together. Neither diagnostic establishes a low-shear operating limit for a heavy oil. [Shin-Etsu §18](https://www.shinetsusilicone-global.com/catalog/pdf/kf96_e.pdf#page=20)

Each run also records the full isothermal table in `fluids[].shear_table`. Its entries are the natural logarithms of viscosities in Pa s. For entry j, the log shear rate in s⁻¹ is `log_g0 + j / inv_dlog_g`. The validation reader compares both coordinates and every knot with the bundled formula. It also evaluates interval midpoints independently. This detects changes that leave the lower endpoint unchanged.

The standalone C++ table builder defaults to a different interval of 10⁻³–10⁵ s⁻¹. To reproduce the solver's lookup for this record, specify the measured range explicitly.

```cpp
auto f = solar::load("xanthan_0p3");
const auto& law = f.get("viscosity");
auto table = solar::make_mu_table(f, 298.15, 298.15, 101325, law.shear_lo, law.shear_hi);
```

With a density-only case override, viscosity still comes from the database. In particular, the Walther formula converts its fitted kinematic viscosity using the **record's** density. Specify both density and dynamic viscosity to impose a new constant pair.

## Checking an equation of state

The compressible equation of state (EOS) has its own temperature range. In Python check that `f.eos` is present, and in C++ check `f.has_eos`. Both readers expose `eos.has_temperature_range()`, `eos.T_lo`, `eos.T_hi` and `eos.in_range(T)`. The last test requires a finite positive temperature and includes both endpoints of any declared interval. Without an interval it tests only positivity and finiteness. It makes no claim about pressure or phase stability. EOS formulas use the supplied state unchanged and leave `f.clamped` untouched.

This example checks water at 350 K and one atmosphere, within both the 300–500 K EOS range and the 273.16–375 K local vapor-pressure fit. Note the argument order of `eos.rho(p, T)` and the separate liquid property `f.rho(T, p)`. [Le Métayer and Saurel, Table V](https://www.rs2n.eu/_files/ugd/67506f_e9f9e12c95b44daeada63dd11f01afb0.pdf#page=22)

```python
from fluids.api import load

water = load("water")
T, p = 350.0, 101325.0
eos = water.eos
if eos is None or not eos.has_temperature_range() or not eos.in_range(T):
    raise ValueError("Water EOS temperature outside a documented range")
if p <= water.p_vap(T) or water.clamped:
    raise ValueError("Cannot confirm stable liquid at this state")
rho = eos.rho(p, T)
print(rho, eos.sound_speed(p, rho))
```

Check the reference state and energy convention before use. The [shock benchmarks](../docs/research/03-compressible.md) give their own helium and water constants. The water record has a nonzero co-volume and energy offset outside the scope of the stiffened-gas benchmark model.

## Sources and reuse

See [viscosity research and verification](../docs/research/05-viscosity.md) for model choices, discrepancies, test results and source notices. The defaults include no Chemistry WebBook SRD 69 data. The International Association for the Properties of Water and Steam supplies the water correlations verified in [tools/water.py](tools/water.py). The helium fit converts selected values from [Huber and Friend (2026)](https://doi.org/10.1007/s10765-026-03816-5) to SI and fits a power law under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Keep the record citations with the data. [Shin-Etsu](https://www.shinetsusilicone-global.com/catalog/pdf/kf96_e.pdf#page=36) requests contact before reproducing catalog material. [Clearco](https://www.clearcoproducts.com/product/high-viscosity-pure-silicone-fluids/) supplies nominal grades. The Roth values are selected measurements by [Hohl, Röhl and Kraume](https://onlinelibrary.wiley.com/doi/pdfdirect/10.1002/ceat.202200589#page=1), whose article carries a CC BY-NC notice. Check the terms of each original work before reusing its material.

# Data format

SI units everywhere (K, Pa, kg/m3, Pa.s, W/m/K, J/kg/K, N/m, m2/s). One JSON file per fluid, `data/fluids/<id>.json`; one per interface pair, `data/pairs/<a>__<b>.json` (ids alphabetical). id = lowercase snake_case.

## Fluid
{"id":"iso_vg_46_mineral_oil","name":"ISO VG 46 mineral oil","category":"gas|water|oil|liquid|refrigerant|cryogen|molten_metal|non_newtonian",
 "phase":"gas|liquid", "description":"one line, incl. what exactly this sample is",
 "molar_mass": kg/mol or null, "T_melt":K|null,"T_boil":K at 1 atm|null,"T_crit":|null,"p_crit":|null,
 "properties": { "density":MODEL, "viscosity":MODEL, "thermal_conductivity":MODEL, "heat_capacity":MODEL (cp), "vapor_pressure":MODEL(optional), "latent_heat":MODEL(optional) },
 "speed_of_sound": MODEL (optional; liquids should have it),
 "eos": {"type":"ideal_gas","gamma":,"R":} or {"type":"stiffened_gas","gamma":,"p_inf":Pa,"cv":,"q":J/kg, "fitted":"how, at which state", "source":} or {"type":"noble_abel_stiffened_gas", ... ,"b":m3/kg} (optional). Constants differ between papers: "eos" is one whole set, "eos_alternatives" a list of others, each with "name" and "source",
 "sources": {"key":{"citation":"authors, title, year, table/equation no.","url":""}},
 "notes":"caveats"}

An EOS may include `"T_range":[lo,hi]` in kelvin. Bounds must be finite, positive and ordered. Omission or null leaves the EOS temperature range unspecified. Property ranges remain separate.

## MODEL
{"model":NAME,"params":{...},"T_range":[lo,hi],"p_range":[lo,hi]|null,"uncertainty":"text or null",
 "source":"key","provenance":"published" (coefficients copied from source) | "fitted" (we fitted the formula to published points),
 "fit_points":[[T,value],...] (required when fitted),
 "checks":[{"T":,"p":101325,"shear_rate":(only if needed),"value":,"rtol":0.02,"source":"key"}]}
Supply at least 2 checks for each viscosity and density, 1 otherwise. Prefer a source independent of the model. State `"independent":true|false` and use `"basis"` to explain conversions or shared inputs. A different source key can repeat the same supplier value or experiment. Never compute a check value from the model itself.

T in K everywhere. Pressure factor: any viscosity MODEL may carry "pressure": {"model":"barus","params":{"alpha":1/Pa,"p0":101325},"source":key} (factor exp(alpha (p-p0))) or {"model":"roelands","params":{"z":,"p0":101325},"source":key} (Pa.s: mu=mu0*exp((ln mu0+9.67)*(-1+(1+5.1e-9 (p-p0))^z))).

Scalar models f(T[,p]):
- constant {value}
- polynomial {a:[a0,a1..],T_ref:0} sum a_i (T-T_ref)^i
- exp_polynomial {a:[..],T_ref:0} exp(sum a_i (T-T_ref)^i)
- power_sum {scale,T_ref,a:[..],b:[..]} scale*sum a_i (T/T_ref)^b_i   (IAPWS 0.1 MPa supplementary formulas)
- sutherland {ref,T0,S} ref (T/T0)^1.5 (T0+S)/(T+S)      viscosity or conductivity of gases
- power_law_T {ref,T0,n} ref (T/T0)^n
- vogel {A,B,C} A exp(B/(T-C))                            oils, glycerol; C=0 is Andrade
- walther {A,B,rho:"density"} log10(log10(nu_cSt+0.7)) = A - B log10(T); mu = nu*1e-6*density(T,p). Simplified high-viscosity relation. Store additional kinematic_fit_points in m²/s for refitting.
- ideal_gas {R} p/(R T)                                   density only
- linear_density {rho0,T0,beta,p0,K} rho0*(1-beta (T-T0))*(1+(p-p0)/K); K may be null
- tait {rho0,T0,beta,p0,B,C} rho0(1-beta(T-T0))/(1-C ln((B+p)/(B+p0)))
- antoine {A,B,C} 10^(A - B/(T+C)) in Pa, T in K         vapor pressure
- guggenheim {sigma0,Tc,n,b:0} sigma0 t^n (1+b t), t=1-T/Tc   surface tension, latent heat (Watson)

Shear-rate models (viscosity only; g = shear rate 1/s):
- power_law {K,n,mu_min,mu_max} clamp(K g^(n-1))
- carreau_yasuda {mu0,mu_inf,lambda,a,n} mu_inf+(mu0-mu_inf)(1+(lambda g)^a)^((n-1)/a)
- cross {mu0,mu_inf,lambda,m} mu_inf+(mu0-mu_inf)/(1+(lambda g)^m)
- herschel_bulkley {tau_y,K,n,m} K g^(n-1)+tau_y(1-exp(-m g))/g ; Papanastasiou m [s]; n=1 is Bingham; m is a numerical choice, say so
- casson {tau_y,mu_c,m} (sqrt(mu_c)+sqrt(tau_y/g)(1-exp(-sqrt(m g))))^2
Any of these may carry "shift":{"type":"arrhenius","Ea_over_R":K,"T0":K} (g-> aT g, mu-> aT mu).
Other shifts: {"type":"wlf","C1":,"C2":,"T0":} aT=10^(-C1 (T-T0)/(C2+T-T0)) for polymer melts; {"type":"model","T0":,"viscosity":{scalar MODEL}} aT=mu(T)/mu(T0), so a shear-thinning oil can follow Walther or Vogel in temperature.
Optional `shear_range` gives the measured rates [lo, hi] with 0 ≤ lo < hi. The solver uses a logarithmic table. If lo is zero, it starts at the smaller of 10⁻⁶ s⁻¹ and half of hi. Without a measured interval it uses 10⁻⁶ to 10⁶ s⁻¹. The driver reports these endpoint choices.
Need another formula? Say so in your report with its equation and parameters; do not bend data into a wrong one.

## Pair
{"id":"air__water","fluids":["air","water"],"kind":"gas-liquid|liquid-liquid","surface_tension":MODEL (T),"diffusivity":MODEL|null,"miscible":false,
 "contact_angles":[{"solid":"glass","angle_deg":,"type":"static|advancing|receding","source":key}], "sources":{...},"notes":""}

## Rules for data
1. Every number comes from a page/table you opened or a search result that states it. No values from memory. If you cannot find a source, leave the property out and list it as a gap; do not guess.
2. Note the exact sample for oils (commercial grade, base stock); oils with one name vary a lot.
3. A failing check means wrong data or a wrong range: find out which. Never widen rtol or drop a check only to pass; write the disagreement in notes.
4. Run `make check`. `tools/fit.py` has small fits without numpy.
