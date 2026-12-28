# Static silicone oil droplets in water

## Test fixed before the runs

At 293.15 K, place a 1 mm radius drop on the symmetry axis, centred 4 mm above the base of a cylindrical domain 4 mm in radius and 8 mm tall. Use four point-matched blocks, axial symmetry, slip on the outside, no gravity and stationary initial conditions. Use all bulk and interfacial values from the fluid database with no overrides. Run each grade for 5 ms on 32 × 64 and 64 × 128 meshes. Repeat the fine grid with Metal. The time step is bounded by CFL 0.35 and 0.4 √[(ρ₁+ρ₂) h³/(4πσ)].

The steady spherical pressure difference follows the Young–Laplace law, Δp = 2σ/R. [Hohl, Röhl and Kraume, Table 1](https://doi.org/10.1002/ceat.202200589) reports the batch measurements of viscosity, density and steady interfacial tension against ultrapure water. M50 uses 0.0411 N/m, M500 uses 0.0376 N/m. The respective target jumps are 82.2 and 75.2 Pa. This verifies a numerical balance using physical inputs. It does not measure a terminal rise speed or provide a test of surfactant dynamics.

Compute the time-weighted mean pressure difference, using volume-weighted mean gauge pressures over α > 0.99 and α < 0.01. Report time RMS error, peak speed in units of √[σ/(ρ_water R)] and water and oil parameters. Require mean pressure error below 5% on the coarser mesh and 2% on the finer mesh, decreasing on CPU refinement. Require the RMS error below 6%, peak nondimensional velocity below 0.05, relative oil volume error below 10⁻⁶ on double and 10⁻⁴ on single, bounded α and no range warnings. Require the Metal and CPU mean pressure jumps to agree within 0.25% of the reference. Report linear-solver tolerance misses separately. These are engineering limits.
## Results

[All six runs](../results/oil_drop.csv) met the criteria with zero pressure and viscosity tolerance misses. On CPU double, doubling the radial resolution from 32 to 64 reduced the M50 mean jump error from 0.115% to 0.00505% and the M500 error from 0.0963% to 0.00462%. The fine-grid means were 82.19585 and 75.19652 Pa. Metal differed from the corresponding CPU means by less than 0.000053 Pa. The largest nondimensional speed was 0.00136. Maximum relative volume drift on Metal was 1.17 × 10⁻⁷.

[All 11 catalog pairs](23-pair-drop.md) use this setup on the coarser mesh, including reverse phase order. That study explains how the startup pressure and cylindrical geometry affect the comparison.

[The settling study](17-settling.md) uses a different oil and a different aqueous phase to compare a moving interface with measured motion.
