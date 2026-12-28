# Run a two-fluid case

All examples start at the SOLAR root after `make -j4`. For a benchmark with a prescribed geometry, comparison and time-step sequence, use [the study scripts](reproduce.md). This guide shows the lower-level commands for your own cases.

## Make a tank and check the input

```sh
mesh/bin/box tank coarse grids --size 1 2 --cells 32 64 --blocks 2 2 \
  --side xmin=SLIP_WALL --side xmax=SLIP_WALL
mesh/bin/check grids/tank/coarse
solver/bin/solar --case cases/hysing1.json --grid grids/tank/coarse --dry-run
```

The tank is 1 m wide and 2 m high, split into four aligned blocks. Top and bottom are stationary no-slip walls by default. The dry run loads the grid, resolves fluid properties, paints the initial condition and prints diagnostic JSON without advancing time. Check the effective density, viscosity and surface tension. [This example](../cases/hysing1.json) overrides real material properties with benchmark constants.

Choose a new output directory. Here are two independent runs.

```sh
solver/bin/solar --case cases/hysing1.json --grid grids/tank/coarse --out runs/tank-cpu
solver/bin/solar --case cases/hysing1.json --grid grids/tank/coarse --out runs/tank-metal --device gpu
```

CPU defaults to double precision and accepts `--precision single`. Apple Metal uses single precision. Check `status.json` for completion, warnings, balance and linear residuals. Reaching the end time does not guarantee that a benchmark passed. For a portable interactive file, run

```sh
python3 solver/tools/viewer.py runs/tank-cpu runs/tank-metal --out runs/tanks.html
open runs/tanks.html
```

## Stop and resume

```sh
solver/bin/solar --case cases/hysing1.json --grid grids/tank/coarse \
  --out runs/first --pause-at-frame 1
solver/bin/solar --case cases/hysing1.json --grid grids/tank/coarse \
  --out runs/continued --restart runs/first
```

Frame 0 is the initial condition. This stops at 0.25 s with status `paused` and resumes to 3 s. For unattended runs use `--checkpoint` to replace `checkpoint.bin` at each field output. Both pause and restart enable checkpointing automatically. The solver closes a temporary file and renames it before continuing. If interrupted, keep the original folder intact and supply it to `--restart` with a new `--out`. The preceding checkpoint stays available until the final solution and completion record have been written. A checkpoint at the final time cannot be extended.

Use the same build, device, precision, resolved properties, mesh and byte-identical case. The binary contains the numerical state, time-step controls, diagnostic counters and output positions. It preserves information lost in the single-precision visualization files. A restart copies earlier snapshots and the corresponding portion of the logs into the new folder, leaving the prior run alone. Allow space for both folders. Checksums help detect accidental changes in the numerical state, the saved log prefixes and the completed frames, including their metadata. Later partial output is discarded during recovery. Resume only trusted files. See the [restart tests](../solver/tests/test_restart.py).

## Build a mesh

`mesh/bin/box --help` lists controls. The first argument must match the case's `grid` key. A level contains PLOT3D coordinates in `grid.x`, connectivity in `grid.nmf` and metadata in `grid.json`. Keep the three together.

- Give `--size`, `--cells`, `--origin` and `--blocks` in x, z order for two dimensions or x, y, z for three. `--cells` always specifies coarse counts. By default `medium` doubles and `fine` quadruples each active direction. `all` writes the three levels. Set `--ratio` to change the refinement factor.
- The 2D mesh has a single y cell as thick as the minimum spacing. Use three-component vectors in the case, with zero y velocity. In axisymmetry x is radius and z is axial position. Set `axisymmetric` to true and use `--side xmin=AXIS` at r = 0. Axisymmetric volumes account for revolution.
- For low-speed flow use `--at` for end spacing or `--fine` for a uniform band and `--growth` to set the target adjacent expansion. Check the actual ratios with `mesh/bin/check`. [The settling setup](../solver/tools/settling.py) demonstrates axial and radial bands. `--solid` removes grid-aligned boxes in uniformly spaced directions. Use one connected fluid domain.
- The solver checks point matches and assembles shared faces on common grid lines. A phase may occupy any number of blocks. There is one global array per field, including masked cells and halos. There is no partition-to-device mapping. See the [memory estimate](research/15-memory.md) before a large run.

## Select a database pair

Run `python3 fluids/tools/catalog.py --out runs/fluids.html` and open the resulting file in a browser. Inspect the curve at a different temperature or shear rate with the slider. Case creation uses the temperature stated under the surface tension. Only pairs with a documented interfacial property appear in the case form. The pure helium and xanthan records have no such pair in the current database.

Select the material inside the sphere first and the surroundings second. To generate and run the same JSON directly on CPU, start at the repository root with the tools built.

```sh
python3 fluids/tools/catalog.py --drop air silicone_oil_100000 --out runs/air-in-oil.json
mesh/bin/box oil_drop coarse runs/air-in-oil-grids --size .004 .008 --cells 32 64 \
    --blocks 2 2 --side xmin=AXIS --side xmax=SLIP_WALL --side zmin=SLIP_WALL --side zmax=SLIP_WALL
mesh/bin/check runs/air-in-oil-grids/oil_drop/coarse
solver/bin/solar --database fluids/data --case runs/air-in-oil.json \
    --grid runs/air-in-oil-grids/oil_drop/coarse --out runs/air-in-oil --device cpu
python3 solver/tools/viewer.py runs/air-in-oil --out runs/air-in-oil.html
```

Here the expected inside minus outside pressure is 43 Pa. The catalog compares the time-weighted mean from the published [static pair tests](research/23-pair-drop.md) with the Young–Laplace prediction. The browser displays stored results and prepares inputs. Run the commands above to do a new calculation. The interactive plots use the local data files. Only following source links requires internet access.

## Set low-speed inputs

Copy [a case](../cases) and keep `mode` equal to `lowspeed`. SI units apply. Choose two distinct `fluids` in order. The first determines `alpha1` and reported phase-one statistics. Use `T` in K and `p_abs` in Pa (default 101325) to evaluate material properties at a fixed state. The pressure field is the mechanical pressure of the projection. `gravity` is a vector in m/s².

The standard [database](../fluids/FORMAT.md) is under `fluids/data`. An explicit `--database DIR` takes precedence over `SOLAR_FLUIDS` and the default. You may set individual `rho` (kg/m³) and `mu` (Pa s) values under `overrides`. A fixed viscosity replaces any shear law. Set both viscosities to zero for inviscid transport. `sigma` overrides the pair property in N/m, for example `{"water|air": 0.072}`. Inspect endpoint warnings when using a shear-dependent law. The status flag `shear_rate_enabled` indicates whether the solver evaluates a shear law. If false, `max_shear` and `peak_shear` are zero placeholders and convey no physical shear-rate information. A table interpolation bound measures agreement with a formula and does not quantify fluid-property uncertainty.

`initial` gives `background`, `velocity`, `pressure` and an ordered `shapes` array. Each entry specifies `fluid` and `type`. Later shapes take precedence. The driver integrates cut-cell fractions. Available shapes include

| Type | Definition |
|---|---|
| `sphere` | `center` and `radius`. A disk in a planar run |
| `box` | Opposite corners `min` and `max` |
| `halfspace` | Positions satisfying (x − `point`) · `normal` ≤ 0 |
| `wave` | Below `z0` + `amplitude` cos(2πx / `wavelength`) |
| `cylinder` | 3D, capped at `p0` and `p1` with positive `radius` |

Set a patch by `--side xmax=OPEN:vent` in the mesh, then use its name as a key in `boundaries` in the case. Default outer names are left, right, front, back, bottom and top. Start with a divergence-free field compatible with normal velocities. A domain with through-flow needs compatible entry and exit conditions.

| Mesh type | Low-speed case data |
|---|---|
| `WALL` | Optional tangential `velocity` and static `contact_angle_deg` between 0 and 180 exclusive. Defaults are zero velocity and 90° |
| `SLIP_WALL`, `SYMMETRY`, `AXIS` | No extra values |
| `INFLOW` | Inward `velocity` and `fluid` |
| `OPEN` | Optional `pressure` and incoming `fluid`. Defaults are zero and the background fluid |
| `OUTFLOW` | Optional `pressure`, default zero |
| `PERIODIC` | Applies to the entire pair of opposite sides. Specify one side |

Set `t_end` in seconds and `output.every` to the field interval. `output.history_every` is in steps and defaults to 1. `output.probes` accepts a list of positions. An optional `dt_max` caps the adaptive step. The default `cfl` is 0.35, with a maximum of 0.5. The default `capillary_factor` is 0.5. Capillary and gravity limits, transport rate and output times can shorten the step. The [bubble series](../solver/tools/benchmark.py) adjusts `dt_max` with resolution. A direct run of the unchanged JSON uses the coarse limit.

For pure transport set `transport_only` to true. With a constant prescribed velocity, use compatible periodic or inflow boundaries. A positive `vortex_period` in seconds instead prescribes a reversible flow on a Cartesian unit square or cube. Time zero gives its maximum amplitude. The velocity changes sign at half a period, and a continuum interface would return to its starting shape after one period. The solver uses midpoint velocities for the fluxes and instantaneous velocities for the snapshots. In a closed cube it caches the spatial field on the selected device and multiplies by the time factor. This mode tests advection without evolving momentum.

## Set compressible inputs

Start with [a material contact](../cases/contact.json) or [the shock–bubble case](../cases/shock_bubble.json). Set `mode` to `compressible`. Use a filled Cartesian box with uniform spacing within each direction. Spacing may differ between directions. Use x for a tube, x–z for a plane or all three coordinates. Walls reflect the normal component. Open and outflow sides extrapolate the interior state. Periodic pairs wrap. This path has no imposed inlet, masks, axisymmetry, viscosity, surface forces or gravitational body force.

Specify `initial.background` and an ordered list of `initial.regions`, each with a `shape` and a full `state`. Use `type` and the geometric keys from the table without `fluid`. Each state uses positive absolute `pressure` in Pa, `velocity` in m/s, `alpha1` in [0,1] and **partial densities** `m1` and `m2` in kg/m³. For material i, mᵢ = αᵢρᵢ. An absent phase has zero volume and zero partial mass. Mixture density is their sum.

Supply `gamma` > 1 and `p_inf` ≥ 0 under `eos` for each override. The database path accepts a compatible ideal or stiffened gas with zero covolume and energy offset. A single stiffened fluid requires CPU double and a heat-capacity ratio at least as large as that of the ideal gas. [Water–air examples](research/12-hllc.md) use explicit benchmark constants. They do not model cavitation. For high speeds and very low pressures, single precision can lose the small difference between total and kinetic energy. The initial-state check uses the selected precision. Both the device calculation and the initial host estimate of wave speed must recover positive pressure from the stored conservative state. A very small trace of one material can also retain partial density when its volume fraction rounds to zero. Resolve trace fractions in CPU double before interpreting them.

`order` can be 1 or 2 (default), with default `cfl` 0.4 and maximum 0.5. Check the reported minimum pressure, rejected stages and pressure repairs alongside the integral budgets.

Set `output.centerline_every` to a positive interval in seconds to write pressure and fraction along a line parallel to x in one, two or three dimensions. With this option, `output.centerline_jk` chooses a pair of zero-based **cell** indices in y and z. It defaults to `[0, 0]`. Use zero in a collapsed direction. For a symmetric full box with even counts, there are two adjacent rows on either side of each midplane. In the [quarter tube](research/20-shock-sphere.md), the first cell lies half a spacing from both reflection planes. The selected indices and interval appear in `status.json`.

## Read the output

The resolved setting `startup_projection` is true for a coupled viscous calculation with gravity or surface tension. `capillary_startup_projection` indicates that surface tension participates in this same projection. The first step projects the explicit impulse before diffusion and projects the result again after diffusion. The initial frame still contains the specified pressure. The history sums the iterations and reports the larger residual from the two projections. Refinement is counted once for the step if either solve required a correction. Restarts retain the pressure and resume the normal one-projection sequence. The [closed column](research/02-pressure.md#hydrostatic-balance-at-a-no-slip-wall) and [static pair](research/23-pair-drop.md) studies measure the effect of this change.

- `case.json`, `axes.json` and `status.json` give the input, coordinate lines, effective model and completion record.
- `history.csv` and `probes.csv` retain time histories. The compressible path can also write centerline samples and a final 1D `solution.csv`.
- Each `fields_*.json` describes one `.bin`. Values are little-endian float32, ordered by variable, k, j, i with i fastest. Low-speed variables are `alpha1, alpha2, u, v, w, p, active`. Compressible runs add the partial densities, energy and mixture density. Always use the variable order in the sidecar. Ignore inactive cells.
- The [browser viewer](../solver/tools/viewer.py) accepts completed 2D and 3D runs. `--y-index J` selects a zero-based plane, defaulting to the middle. `--stride N` retains every Nth frame and the last. To distinguish variants of one case, add a `--label` for each folder in order, such as `--label Baseline --label "Half time step"`. Only the supplied labels appear alongside the run details. Folder paths stay private. For 1D use the solution table. For all three dimensions or complete compressible fields use the [VTK exporter](vtk.md).

## Explore a field and its history

Open the exported HTML locally in a modern browser with deflate decompression. The file contains the selected data and needs no network connection. Select a point on the field to see its cell coordinates, first-fluid fraction, pressure and speed. Use arrow keys on the field to move by one cell. Zoom at the probe or choose **Follow phase 1** to keep the region with α₁ ≥ 0.5 in view. Axisymmetric plots show the computed half-plane with r ≥ 0. Change the field to see pressure, speed and individual velocity components, plus density and total energy per volume in a compressible run. Color limits cover all packed frames.

When `history.csv` is available, use either graph selector to change diagnostics. Select a time on a plot to load the nearest saved frame, or focus the plot and press left or right to step. The lines summarize the full domain, including for a single 3D slice. They retain both extrema per time bin and the exact values at every displayed snapshot. The graphs are for inspection. Use the full CSV for fits, time integration and error estimates. The falling-drop view uses the downward phase velocity and the displacement from the first sampled centroid. Its velocity readout is instantaneous. The terminal-speed test in the [settling comparison](research/17-settling.md) instead fits a slope over a time interval.
## Inspect the interface in three dimensions

For a completed, uniformly spaced 3D box with all cells active, [surface.py](../solver/tools/surface.py) packs the full volume into a local file. Open it in a browser with WebGL 2 and deflate decompression.

```sh
python3 solver/tools/surface.py runs/extra3d/bubble_3d/fine runs/extra3d/shock_sphere/fine --out runs/surfaces.html
open runs/surfaces.html
```

Choose a simulation, play or step through saved times, and drag to turn the view. **View** snaps to an axis or restores the oblique view and zoom. **Follow** frames the moving fraction field. **Box** shows the full domain. The scale bar is in physical units. The helium-sphere example mirrors the simulated quadrant at y = 0 and z = 0 for display. Its grid counts describe the simulated volume. The other examples show the original domains.

Raise or lower the fraction threshold to inspect thin regions. For **Speed** and **Pressure** the legend covers all packed times in the selected run. Pressure is gauge for low-speed data and absolute for compressible data. The exporter packs α₁, speed and pressure on a linear 8-bit scale per variable and frame. It preserves the original cell counts and applies trilinear interpolation during display. The renderer finds the first visible threshold crossing along each ray. Subcell layers can disappear under interpolation, fraction quantization or ray sampling. Lighting alters the displayed colour. Topology and physical measurements in the validation scripts use the original data, independently of this viewer. Use `--stride N` to pack fewer times. Use the slice viewer or VTK for stretched meshes and solid masks.
