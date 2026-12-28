# Decay of a viscous standing wave

The [earlier wave test](08-capillary.md) measures the period and amplitude of an inviscid wave. This supplementary study checks interfacial motion when both fluids are viscous. It exercises geometric advection, the variable-density projection, viscous stresses and surface tension in the same freely evolving flow. The reference is an initial-value solution of the linearized equations. No experimental data enter this test.

## Protocol fixed before the runs

Start both fluids at rest in a box with horizontal period 1 m and vertical extent 3 m. The horizontal boundaries are periodic. The top and bottom are impermeable with free slip. Use two blocks in x and three in z. Gravity is zero. The lower fluid fills the region below z = 1.5 + 0.01 cos(2πx) in metres. The initial pressure is zero. The solver integrates the clipped cosine over each cell. These dimensions and the release from rest follow the standing wave in [Boniou, Schmitt and Vié, pp. 30–31, equations 70–74](https://arxiv.org/pdf/2106.01864#page=30). The material parameters, grids and checks below are choices for SOLAR.

Set the wavelength λ = 1 m, wavenumber k = 2π/λ and tension σ = 1 N/m. Use ρ₁ + ρ₂ = 2 kg/m³ and density ratios r = ρ₁/ρ₂ of 1 and 10. The first fluid is below the second. Write ω₀ = √[σ k³ / (ρ₁+ρ₂)] and T₀ = 2π/ω₀. Both fluids have ν k²/ω₀ = 0.064720863 with kinematic viscosity ν in m²/s. Their dynamic viscosities μᵢ = ρᵢν therefore differ by a factor of r. The cases use constant overrides. The material names serve as identifiers.

Follow two inviscid periods. Limit the capillary step factor to 0.5. Save 64 intervals per period with the initial field included. Use the following steps per period as lower bounds on time resolution. The actual step count can increase when the solver shortens a step.

| Grid | Cells per wavelength | Cells vertically | Maximum step | Backend |
|---|---:|---:|---:|---|
| Coarse | 24 | 72 | T₀/320 | CPU double |
| Medium | 48 | 144 | T₀/960 | CPU double |
| Fine | 96 | 288 | T₀/2688 | CPU double |
| Half step | 48 | 144 | T₀/1920 | CPU double |
| Medium repeat | 48 | 144 | T₀/960 | Metal single |
| Fine repeat | 96 | 288 | T₀/2688 | Metal single |

The case uses the signed first cosine coefficient of the height obtained by summing the first-fluid fraction times Δz in each column. Use the exact cell-average cosine factor for the initial check and divide by the measured initial amplitude for the evolving curve. Define RMS with equal weight at all 129 output times. Compare signed amplitude rather than its absolute value so that a phase error affects the result. Locate the first zero by linear interpolation and record amplitude at T₀ and 2T₀. All amplitude errors are fractions of the initial amplitude.

### Acceptance checks

- Require completed runs, bounded volume fraction, zero pressure or viscosity solver misses and relative drift of first-fluid volume below 10⁻⁸ on CPU and 2 × 10⁻⁵ on Metal. Check the initial amplitude to 2 × 10⁻⁵ relative in the stored binary32 fields and verify the output times.
- On coarse, medium and fine grids require RMS errors below 0.12, 0.07 and 0.04 respectively. Apply the medium criterion to the half-step solution. Require the RMS error to decrease at each spatial refinement within each backend.
- On both fine grids require the first zero time within 0.025 T₀ and the signed amplitudes at T₀ and 2T₀ within 0.06 of the analytical values.
- For the two medium CPU time steps require RMS change below 0.02. At the same mesh and step setting require RMS differences between CPU and Metal below 0.01 on both shared grids.

These engineering tolerances and the comparisons are separate from the 17-study validation suite. An observed discrepancy against the reference combines spatial truncation, the time step, finite amplitude and finite tank depth. The analytical fluids extend to infinity. A 1.5-wavelength layer here puts each lid 3π inverse wavenumbers from the equilibrium interface. The solution omits surfactants, gravity and any change in material properties.

## Analytical response and independent checks

Use dimensionless time τ = ω₀t, ξ = νk²/ω₀ and β = ρ₁ρ₂/(ρ₁+ρ₂)². [Denner, equations 12–13](https://arxiv.org/pdf/1607.08266#page=4) gives the initial-value solution attributed to [Prosperetti (1981)](https://doi.org/10.1063/1.863522) for equal kinematic viscosities. The four roots zⱼ of the dimensionless polynomial P and the weights wⱼ determine the amplitude. The calculation uses the signed amplitude before taking any error norms.

```text
h = (1 − 4β)ξ²
P(z) = z⁴ − 4β√ξ z³ + 2(1 − 6β)ξ z² + 4(1 − 3β)ξ^(3/2) z + 1 + h
wⱼ = −zⱼ / [P′(zⱼ) (zⱼ² − ξ)]
A(τ) = 4h erfc(√(ξτ)) / (1 + 8h)
       + Σⱼ wⱼ exp[(zⱼ² − ξ)τ] erfc(zⱼ√τ)
```

The [reference calculator](../../solver/tools/wave_reference.py) solves the quartic with Newton iteration from the four inviscid roots. For the complex error function it integrates the entire Gaussian along a straight segment with four Gauss points in each of 64 subintervals. This procedure is designed for the first two periods. At ξ = 0 it must recover cos τ. At density ratios 1 and 10 the first-period amplitudes are 0.428624 and 0.490304. At two periods they are 0.097365 and 0.212747.

An independent derivation checks the reference. In Laplace time s, measure vertical distance from the flat interface in units of 1/k. The lower-fluid vertical velocity is a combination of exp(z) and exp(mz), the upper one of exp(−z) and exp(−mz), where m = √(1 + s/ξ). Incompressibility and velocity continuity give equal velocity W and equal derivative B at the interface. The two coefficients of the viscous modes are (B − W)/(m − 1) below and (−B − W)/(m − 1) above. Equating tangential stress gives B/W = δ(m − 1)/(m + 1), where δ = (ρ₁−ρ₂)/(ρ₁+ρ₂). The normal stress jump and W = sÂ − 1 then give

```text
Z(s) = ξ [m(m + 1) − δ²(m − 1)²/(m + 1)]
Â(s) = Z(s) / [1 + s Z(s)].
```

The [unit tests](../../solver/tests/test_viscous_wave.py) compare this transform with the sum of the transforms of the five terms above. Each contribution has transform w/[Y(Y+z)] with Y = √(s + ξ). The first term uses z = √ξ. The tests also exchange the two densities and double the quadrature resolution. Independent Talbot inversion of Â at 42 decimal digits with mpmath 1.3.0 agreed to within 9 × 10⁻¹⁵ across both sets of 129 times. That calculation checks the reference implementation. It says nothing about the errors of the flow discretization.

## Reproduction

Build from the SOLAR root. Use a fresh working directory for each batch and a separate directory to rescore.

```sh
make -j4
python3 solver/tests/test_viscous_wave.py
python3 solver/tools/viscous_wave.py --metal --out runs/viscous-wave
python3 solver/tools/viscous_wave.py --read runs/viscous-wave --results runs/viscous-review
python3 solver/tools/viscous_wave_plot.py runs/viscous-review/viscous_wave_series.csv runs/viscous-review/viscous_wave.svg
```

Omitting `--metal` runs only the eight CPU cases. The study scripts and reference checks use the Python standard library. No downloaded table is needed. The independent high-precision inversion was a separate review. The reader verifies the six-block geometry and periodic and slip boundaries, archived case, resolution, material parameters, time history, frame layout and sample times. A malformed batch stops processing. Numerical or comparison failures appear in the output tables and give a nonzero exit status.

The file `protocol.json` lists the expected runs before the first solve starts. Keep it with the raw batch. A batch configured for Metal must include all four Metal runs when rescored, even when the read command omits `--metal`.

### Time steps and sampling

The inviscid period is 0.56418958 s. At each step the [driver](../../solver/driver/main.cpp) uses the minimum of the requested maximum step, the capillary limit, the advective CFL limit and the time remaining to the next output. The capillary bound in these cases is 0.5 √[(ρ₁+ρ₂)Δx³/(4πσ)]. On the coarse mesh each sample interval contains five steps of 0.0016965365 s and one shorter step of 0.0003327797 s. The two-period record therefore takes 768 steps. The medium, half-step and fine settings give 15, 30 and 42 equal steps per output interval, up to floating-point rounding. The two time-step choices on the medium grid use the same 129 sample times as every other run.

## Results

All [12 integrations](../results/viscous_wave.csv) and [12 comparisons](../results/viscous_wave_checks.csv) passed. The [signed amplitudes](../results/viscous_wave_series.csv) give the complete time series including the analytical solution. These runs supplement the 17-study suite.

![Analytical and computed wave amplitudes and the signed CPU errors for three grid spacings](../results/viscous_wave.svg)

Each entry below is the root mean square error over 129 times, as a percentage of initial wave amplitude.

| Density ratio | CPU 24 | CPU 48 | CPU 96 | CPU 48 half step | Metal 48 | Metal 96 |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0.746% | 0.287% | 0.222% | 0.210% | 0.283% | 0.245% |
| 10 | 1.729% | 0.950% | 0.560% | 0.866% | 0.949% | 0.572% |

On the default time-step schedule the RMS error decreased with every spatial refinement on both devices. Halving the step at 48 cells per wavelength changed the CPU curves by 0.0846% and 0.0906% RMS for ratios 1 and 10. At equal density this halved-step solution had a slightly smaller RMS discrepancy than the default 96-cell result. The tests therefore offer little basis for assigning a spatial order of accuracy. Across both density ratios and both common grids the largest RMS difference between CPU double and Metal single was 0.0717%.

The first crossing time is given as a fraction of T₀. Signed amplitudes are normalized by the initial value. These entries use 96 cells per wavelength.

| Ratio | Solution | First zero | At T₀ | At 2T₀ |
|---|---|---:|---:|---:|
| 1 | Linear theory | 0.284437 | 0.428624 | 0.097365 |
| 1 | CPU | 0.285008 | 0.427501 | 0.095639 |
| 1 | Metal | 0.284960 | 0.428515 | 0.096070 |
| 10 | Linear theory | 0.274214 | 0.490304 | 0.212747 |
| 10 | CPU | 0.275161 | 0.490986 | 0.211477 |
| 10 | Metal | 0.275112 | 0.491869 | 0.212299 |

**Conservation and repeatability.** The eight CPU and four Metal integrations took 23,808 and 14,592 steps respectively, with bounded phase fractions and zero pressure or viscosity tolerance misses. The largest relative drift in first-fluid volume was 2.00 × 10⁻¹⁵ on CPU and 4.21 × 10⁻⁹ or less on Metal. The batch took about 4 minutes 34 seconds on an Apple M6, including mesh generation and scoring, and occupied about 562 MiB.

Reading the saved fields reproduced all three tables byte for byte. An independent check used the first discrete Fourier coefficient of each column-height profile, with the phase shift for sampling at cell centres. Across all 1,548 fields it reproduced the normalized cosine amplitudes within 1.6 × 10⁻¹⁴. The orthogonal sine coefficient remained below 4.87 × 10⁻⁷ of the initial amplitude. The independent check used the numerical inverse Laplace transform above for all twelve error norms and confirmed each decision.
