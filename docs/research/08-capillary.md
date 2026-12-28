# Capillary validation protocol

The tests use the same low-speed stepper, including geometric advection,
estimated curvatures and the variable-coefficient projection. Initial velocity
and pressure are both zero. The grid covers a 1 m square with N = 24 and 48
cells in each solved direction. Both fluids are inviscid, gravity is zero and
σ = 1 N/m. Tests have no inlet, outlet or prescribed pressure jump. [estimate]

## Pass limits fixed before these runs

SOLAR defines the acceptance criteria for this benchmark. A separate
four-step kernel smoke test in `vof.cpp` was run before defining this longer
test. The static and wave criteria below apply independently. [estimate]

| Quantity | N = 24 | N = 48 |
|---|---:|---:|
| Drop, relative final pressure-jump error | < 4% | < 1.5% |
| Drop, maximum absolute face speed divided by Uσ, over all steps | < 0.10 | < 0.05 |
| Drop, final absolute fraction change summed over cells / initial drop area in cells | < 0.005 | < 0.005 |
| Wave, relative frequency error | < 8% | < 4% |
| Wave, RMS error of signed amplitude / initial amplitude | < 0.20 | < 0.12 |

Both tests require bounded fractions and relative phase-volume drift below
10⁻⁷ for double or 2×10⁻⁵ for single. Pressure-jump and wave RMS errors must
decrease on refinement. Repeat the N = 24 wave with half the time step and
require the RMS difference of the two signed amplitudes at corresponding
times, normalized by the initial amplitude, to be below 0.03. [estimate]

## Static drop

A circle of diameter D = 0.5 m, centred on (0.5, 0.5) m, has inside density
ρ = 1000 kg/m³ and outside density 1 kg/m³. All walls have free slip.
Integrate to 0.1 times √(ρD³/σ), with equal steps no larger than
0.25 √[(ρ + 1 kg/m³) Δ³/(2πσ)]. Use Uσ = √(σ/(ρD)).
Compare the spatially averaged pressure inside r < D/4 with that outside
r > 3D/4. The exact difference is σ/(D/2) = 4 Pa for a circular cylinder.
The interface can move. Also report drift of the entire fraction field
and the peak speed over time. [estimate]

The scales follow [Popinet, section 6.2](https://www.ljll.fr/~frey/papers/interfaces-free_surfaces/Popinet%20S.%2C%20An%20accurate%20adaptive%20solver%20for%20surface-tension%20driven%20interfacial%20flows.pdf).
That experiment used equal densities. Here the density contrast stresses
the mass flux and pressure coefficient. The inviscid test measures short-time
imbalance and cannot establish long-time viscous decay. [opened: Popinet, section 6.2] [estimate]

## Standing wave

Periodic in x, with free-slip rigid lids. Each layer has depth H = 0.5 m
and density 1 kg/m³. Initially the lower fluid fills the space below
z = H + a cos(kx), a = 0.005 m and k = 2π m⁻¹. Initialize the **cell average**
analytically. Zeros of the cosine fall on cell boundaries. [estimate]

For small-amplitude irrotational waves, vertical velocity satisfies the
Laplace equation, with a zero value on each lid. At the interface the lower
and upper potential amplitudes are respectively +ȧ coth(kH)/k and
−ȧ coth(kH)/k. Linear pressure is −ρ times the time derivative of potential.
Equating the pressure difference to σk²a gives

    ω² = σ k³ / [ρ₁ coth(kH) + ρ₂ coth(kH)]
    A(t) / A(0) = cos(ωt),   T = 2π/ω.

This is the dimensional, zero-gravity, equal-depth limit of the dispersion
relation in [Nilsson, equation 45](https://arxiv.org/pdf/1806.04714).
The small-amplitude approximation neglects nonlinear corrections in ka.
[opened: Nilsson, equations 42–45] [estimate]

Measure the signed cosine coefficient of the height field obtained by
summing C Δz down each column. Normalize by its initial value, removing
cell-averaging attenuation. Evolve one theoretical period in
ceil(2.5 N^(3/2)) equal steps. Linearly interpolate the first two zero
crossings and use π divided by their separation for the measured frequency.
The RMS comparison uses every time step. [estimate]

## Results on this Mac

[measured] From the SOLAR directory run `make -C solver capillary-test`,
`solver/bin/capillary-test --float` and
`make -C solver capillary-metal-test`. All three passed the limits above.
The executable is `solver/tests/capillary.cpp`.

| Backend | N | Steps | Pressure jump (Pa) | Relative error | Peak speed / Uσ | Fraction L1 / area |
|---|---:|---:|---:|---:|---:|---:|
| CPU double | 24 | 42 | 4.052840 | 0.013210 | 0.0027064 | 0.00045160 |
| CPU double | 48 | 118 | 4.013555 | 0.003389 | 0.0011012 | 0.00013657 |
| CPU single | 24 | 42 | 4.052840 | 0.013210 | 0.0027061 | 0.00045161 |
| CPU single | 48 | 118 | 4.013534 | 0.003383 | 0.0011011 | 0.00013627 |
| Metal | 24 | 42 | 4.052840 | 0.013210 | 0.0027064 | 0.00045161 |
| Metal | 48 | 118 | 4.013533 | 0.003383 | 0.0011007 | 0.00013626 |

[measured] The calculated linear frequency is 11.115878 rad/s.
The wave has a small phase lag and amplitude loss after one period.
The refined mesh reduces the RMS discrepancy by about 38%.
On the same coarse mesh the two time steps give an RMS difference of
0.0036844 in double, 0.0036803 in single and 0.0036816 on Metal.

| Backend | N | Steps | Δt (s) | ω (rad/s) | Relative error | RMS / a | A(T) / A(0) |
|---|---:|---:|---:|---:|---:|---:|---:|
| CPU double | 24 | 294 | 0.00192260 | 10.938355 | 0.015970 | 0.051916 | 0.96962 |
| CPU double | 24 | 588 | 0.00096130 | 10.938096 | 0.015994 | 0.048611 | 0.97025 |
| CPU double | 48 | 832 | 0.00067938 | 11.003785 | 0.010084 | 0.032258 | 0.97540 |
| CPU single | 24 | 294 | 0.00192260 | 10.938592 | 0.015949 | 0.051884 | 0.96960 |
| CPU single | 24 | 588 | 0.00096130 | 10.938327 | 0.015973 | 0.048583 | 0.97023 |
| CPU single | 48 | 832 | 0.00067938 | 11.003915 | 0.010072 | 0.032239 | 0.97539 |
| Metal | 24 | 294 | 0.00192260 | 10.938609 | 0.015947 | 0.051885 | 0.96960 |
| Metal | 24 | 588 | 0.00096130 | 10.938326 | 0.015973 | 0.048583 | 0.97022 |
| Metal | 48 | 832 | 0.00067938 | 11.003912 | 0.010073 | 0.032239 | 0.97539 |

[measured] The maximum relative phase-volume drift across both tests
was below 1.4×10⁻¹⁵ in double, 2.5×10⁻⁸ in CPU single and 2.7×10⁻⁸ on
Metal. These checks cover smooth, isolated interfaces. They leave finite
viscosity wave damping, breakup and contact-line dynamics untested.
