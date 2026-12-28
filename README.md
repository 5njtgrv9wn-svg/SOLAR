# SOLAR

SOLAR solves the motion of two immiscible fluids on a shared finite-volume mesh. Follow a rising bubble, calculate the pressure inside an oil drop, resolve a dam break, or trace a shock through a helium cylinder. Build a case from SI inputs and run the same numerical kernels on the CPU or an Apple Metal GPU.

![Computed pressure and helium fraction during impact of a Mach 1.22 shock, with experimental wave speeds](docs/results/shock-bubble.svg)

The [shock study](docs/research/14-shocks.md) tracks six features using pressure and volume fraction. The measurements come from [Haas and Sturtevant](https://authors.library.caltech.edu/records/t7qth-xcj88). Agreement depends on which part of the flow is measured. See the [validation record](docs/validation.md) for error definitions, sensitivity checks and known limitations.

## Try a rising bubble

The tested build uses Apple Silicon, macOS, Command Line Tools, Make, C++20 and Python 3.9 or newer. The standard workflow needs no Python packages, network access, or separate Metal compiler. From the repository root, run

```sh
make -j4
make sample
```

The sample creates a 32 × 64 four-block mesh, solves the first Hysing benchmark to 3 s on CPU double, and prints the location of the history, fields and summary. It exercises one resolution. To specify the output path and open an interactive view of the solution, run

```sh
python3 solver/tools/benchmark.py hysing1 --levels medium --out runs/bubble
python3 solver/tools/viewer.py runs/bubble/medium --out runs/bubble.html
open runs/bubble.html
```

Choose a new output directory for each run. Select a field, follow the interface and probe a cell. Select a point on a diagnostic curve to jump to the nearest saved field. [The VTK exporter](docs/vtk.md) also writes time-dependent rectilinear grids for ParaView.

![Rising bubble contours compared across two meshes and two density ratios](docs/results/bubble-shapes.svg)

## Choose the physics

| | Low speed | Compressible |
|---|---|---|
| Equations | Incompressible, one velocity and pressure, gravity, implicit viscous stresses, capillarity | Inviscid five-equation mixture, one pressure and velocity, ideal or stiffened gases |
| Interface | Piecewise-linear geometric volume of fluid. Momentum uses the transported phase masses | Diffuse interface. HLLC fluxes, limited linear reconstruction and two-stage time stepping |
| Coordinates | Planar x–z, axisymmetric r–z and 3D, uniform or stretched orthogonal grids, grid-aligned solids | 1D x, 2D x–z and 3D uniform Cartesian boxes |
| Precision | CPU double or single, Metal single | CPU double for stiffened liquids. Two ideal gases also support CPU single and Metal single |
| Example | [High-viscosity pipe startup](docs/research/07-rheology.md) | [Water–air releases](docs/research/12-hllc.md) |

The box mesher writes point-matched blocks. SOLAR assembles them on common grid lines, so the material interface crosses both cell faces and block joins. Blocks do not correspond to separate fluids. The [15 fluid records and 11 pairs](fluids/FORMAT.md) include air, water, helium, silicone oils up to 97.7 Pa s and a shear-thinning xanthan solution. Model inputs can be overridden for benchmark fluids.

## Select a fluid pair

Open a local catalog to compare viscosities, inspect sources and create a drop case. The case uses a documented surface tension at a temperature supported by both fluids. Switch phase order or compute device to see the corresponding pressure jump from the [44-run comparison](docs/research/23-pair-drop.md).

```sh
python3 fluids/tools/catalog.py --out runs/fluids.html
open runs/fluids.html
```

The catalog writes JSON and provides mesh, solver and viewer commands. The [command-line instructions](docs/run.md#select-a-database-pair) cover the same workflow. Each case uses a 1 mm radius sphere at zero gravity. The pressure comparison checks a static numerical balance. For flow driven by gravity see the [settling drop study](docs/research/17-settling.md).

![Analytical and computed profiles for 97.7 Pa s oil and a shear-thinning xanthan core](docs/results/rheology.svg)

## Inspect a 3D interface

The [3D volume viewer](docs/run.md) lets you rotate the interface, vary the volume-fraction threshold and color the surface by speed or pressure. It uses the computed volume at each saved time.

```sh
python3 solver/tools/validate.py --metal --only deformation --out runs/reversal
python3 solver/tools/surface.py runs/reversal/deformation/metal128 --out runs/reversal.html
open runs/reversal.html
```

![Water thickness through a prescribed 3D deformation and flow reversal](docs/results/water-depth.svg)

In the [block comparison](docs/research/24-block-scale.md) on 4,096,000 cells the one-block and 1,000-block Metal calculations produced identical field bytes and numerical histories. This checks how the code assembles a mesh on a single machine.

## What the tests show

All 73 standard integrations passed their checks. With the eight optional studies included, [164 runs](docs/results/runs.csv) completed and **16 of 17 studies passed**.

In a separate [viscous wave test](docs/research/28-viscous-wave.md), both fluids start at rest. Surface tension sets the interface in motion and viscosity damps it. At 96 cells per wavelength the RMS errors in the CPU wave amplitude over two periods were 0.222% of the initial height at equal density and 0.560% at a density ratio of 10.

In a [falling-drop experiment](docs/research/17-settling.md), the calculated speed in silicone oil was 28.265 mm/s, 2.78% above the measured 27.5 mm/s. The simulation followed an 8.3 mm drop for 10 s and measured its speed at the same travel distance as the experiment.

![Settling speed, travel through the measurement region and the shape of a drop in silicone oil](docs/results/settling.svg)

The [3D shock experiment](docs/research/20-shock-sphere.md) shows a limit of the current model. On the 1,152,000-cell grid the initial upstream edge of a helium sphere moved at 239.5 m/s, outside the measured 190 ± 19 m/s band. The incident, refracted and transmitted wave speeds were inside their bands.

## Run and verify

- [Mesh, cases, boundaries and restart](docs/run.md) covers direct use of the mesher and solver.
- [Reproduce the studies](docs/reproduce.md) lists the numerical tests, comparison scripts, and output paths.
- [Memory planning](docs/research/15-memory.md) estimates host and solver storage including padding.
- [Validation](docs/validation.md) separates code checks, analytical results, numerical benchmarks and experimental comparisons.

```sh
make check
make validate
```

These are research calculations. The solver currently omits turbulence closures, phase change, surfactant transport, structural response and conjugate heat transfer. The compressible energy equation does not include thermal diffusion. The grids are Cartesian or axisymmetric. For steady single-phase aerodynamics on body-fitted grids, see [ASTRA](https://github.com/5njtgrv9wn-svg/ASTRA).
