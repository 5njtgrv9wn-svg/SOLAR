# Reproduce the SOLAR studies

Start in a fresh checkout at the SOLAR root. The recorded runs used Apple Silicon, macOS, Command Line Tools and Python 3.9. Output directories must be new. Build and test with

```sh
make -j4
make sample
make check
```

`make sample` runs only the coarse bubble and prints its new output folder. `make check` includes the CPU tests and, on macOS, the Metal tests. Use `make check-cpu` for CPU checks alone. The checks exercise the mesh, fluid records, formula regeneration, pressure and capillary operators, viscous flow, geometric advection, compressible fluxes, exact references, restart, command line, field conversion and input rejection. The [validation record](validation.md) explains the physical comparisons.

## Run the standard series

```sh
python3 solver/tools/validate.py --metal --out runs/validation/series
cat runs/validation/series/progress.json
```

This includes 73 integrations in nine studies and regenerates five figures. A complete series took about 5½ minutes on an Apple M6 and occupied about 565 MiB. Timings vary with the build, other work and hardware. `make validate` chooses a timestamped directory and includes Metal on macOS. With no `--metal` flag, or with `make validate-cpu`, the series instead runs 52 CPU cases. This includes the fine shock–bubble grid on the CPU and excludes device comparisons.

The runner creates one subdirectory and a log per study. `progress.json` is updated after each study. Check for `passed: true`, a completed count equal to the expected count and zero linear-solve misses. The scripts use the bundled database, validate the case and mesh against each recipe and write compact CSVs to `results/`. The [recorded tables and figures](results) omit the large solution and mesh dumps. Tiny numerical differences may depend on compiler and hardware.

Run selected groups with `--only`. For instance, the first command builds the data for the shock figures, and the second runs the two oil-property studies.

```sh
python3 solver/tools/validate.py --metal --only tubes shock_bubble --out runs/waves
python3 solver/tools/validate.py --metal --only rheology oil_drop --out runs/oils
```

| Group | CPU only | With Metal | Study program |
|---|---:|---:|---|
| `hysing1` | 4 | 5 | [benchmark.py](../solver/tools/benchmark.py) |
| `hysing2` | 3 | 3 | [benchmark.py](../solver/tools/benchmark.py) |
| `dambreak` | 2 | 3 | [dambreak.py](../solver/tools/dambreak.py) |
| `rheology` | 10 | 12 | [rheology.py](../solver/tools/rheology.py) |
| `oil_drop` | 4 | 6 | [oil_drop.py](../solver/tools/oil_drop.py) |
| `spatial` | 9 | 17 | [spatial.py](../solver/tools/spatial.py) |
| `tubes` | 12 | 12 | [tubes.py](../solver/tools/tubes.py) |
| `shock_bubble` | 2 | 3 | [shock_bubble.py](../solver/tools/shock_bubble.py) |
| `shock_3d` | 6 | 12 | [shock_3d.py](../solver/tools/shock_3d.py) |

## Optional longer or larger calculations

Eight additional studies are separate from the standard suite. Run the [128³ sphere](research/11-spatial.md) in Metal single with a macOS process memory measurement, or omit both flags to use CPU double without measurement.

```sh
python3 solver/tools/large_drop.py --out runs/large --metal --measure
python3 solver/tools/large_drop.py --out runs/large --metal --summary-only
```

To repeat the [4,096,000-cell comparison](research/24-block-scale.md) on one and 1,000 blocks, keep both meshes and all the sidecar files in the batch folder. Allow several GiB of disk. With Metal enabled the study runs the 1,000-block case in CPU double and both layouts in Metal single. The CPU-only plan tests both layouts in double.

```sh
python3 solver/tools/block_scale.py --out runs/scale --metal --measure
python3 solver/tools/block_scale.py --read runs/scale --results runs/scale-review
```

The [settling study](research/17-settling.md) uses CPU double and checkpointing. Allow several hours for the full five-run sensitivity study. To start with only the base case and then add the remaining variants, use

```sh
python3 solver/tools/settling.py --out runs/settling/series --variants base
python3 solver/tools/settling.py --extend runs/settling/series --results runs/settling/all
```

For all five in one invocation use `python3 solver/tools/settling.py --out runs/settling/full`. To rescore completed cases supply `--read runs/settling/full --results runs/settling/review`. A partial study leaves sensitivities untested. The [run guide](run.md) describes interrupted jobs, fresh output paths, case data and how to check a grid.

To run both the [deformable bubble in a no-slip box](research/19-bubble-3d.md) and [incident shock on a helium sphere](research/20-shock-sphere.md), use

```sh
python3 solver/tools/validate.py --only bubble_3d shock_sphere --metal --out runs/extra3d
python3 solver/tools/bubble_3d.py --read runs/extra3d/bubble_3d --metal --results runs/extra3d/rise_review
python3 solver/tools/shock_sphere.py --read runs/extra3d/shock_sphere --results runs/extra3d/shock_review
```

The first command writes nine solution directories in total. The last two rescore them from the archived fields and histories. Omit both occurrences of `--metal` for seven CPU double calculations and the corresponding review. The two study protocols give the reference quantities and tolerances. A failed comparison leaves the numerical results available for inspection.

[Reversible 3D deformation](research/21-deformation.md) tests the return of a sphere after it has been stretched into a thin sheet. These commands run the CPU and Metal study, review it from the saved data and pack the full 3D volumes for interactive inspection.

```sh
python3 solver/tools/validate.py --only deformation --metal --out runs/reversal
python3 solver/tools/deformation.py --read runs/reversal/deformation --results runs/reversal/review
python3 solver/tools/surface.py runs/reversal/deformation/metal64 runs/reversal/deformation/metal128 --out runs/reversal.html
```

The first command uses CPU double at 32³ and Metal single at 32³, 64³, 96³ and 128³. Omit `--metal` for CPU double at 32³, 64³ and 96³, then select `cpu64` and `cpu96` in the viewer command. The [guide](run.md) describes the offline 3D view.

The [catalog comparison](research/23-pair-drop.md) runs 22 configurations in CPU double. With Metal enabled it repeats every configuration and checks device agreement. The [planar impact series](research/22-planar-impact.md) adds twelve CPU and twelve Metal comparisons with the exact gas-dynamics solution. To reproduce the combined 68 runs and rescore each group, use

```sh
python3 solver/tools/validate.py --metal --only pair_drop planar_impact --out runs/materials
python3 solver/tools/pair_drop.py --read runs/materials/pair_drop --results runs/pair-review
python3 solver/tools/planar_impact.py --read runs/materials/planar_impact --results runs/impact-review
```

The [spherical shock comparison](research/20-shock-sphere.md) above is expected to return a nonzero status even after all its runs have completed. Its 8–70 μs upstream interface fit misses the experimental band. Inspect the two CSVs and the annotated figure for the numerical and experimental checks separately. The shorter tube, the four input combinations and the [eight additional refinement runs](research/27-sphere-refinement.md) are diagnostics outside these eight optional studies.

## Repeat all 17 studies

For a single batch on Apple Silicon, the following two commands run the standard and optional studies and collect one row per integration. Allow several hours and several GiB of free disk. The first command returns 1 for the known experimental disagreement even with all 164 integrations complete. Run the second command separately, after checking `progress.json`. It can record completed calculations with failed physical comparisons. Omit both `--metal` and `--measure` to run 104 CPU double integrations.

```sh
python3 solver/tools/validate.py --extended --metal --measure --out runs/all
python3 solver/tools/run_table.py runs/all --complete --out runs/all.csv
```

[The table script](../solver/tools/run_table.py) also accepts multiple non-overlapping batch folders. The `--complete` flag requires all 17 studies. The `status` column is the integration result, and `study_passed` reports the enclosing study's checks, including comparisons between runs. Plotting jobs have separate return codes in `progress.json`. Blank diagnostic fields do not apply to the selected physics. Times are in seconds. SHA-256 values identify the exact input JSON and history bytes. Different hardware or compilers can change floating-point results. Use each study's tolerances to assess a repeat.

The [trajectory check](research/26-trajectory.md#reproduction) combines the 18 rising and settling trajectories to compare integrated velocity with displacement. It reuses the saved histories and fields.

### Repeated integrations on the same Mac

The [recorded extended batch](results/runs.csv) took 2 h 19 min and occupied about 5.7 GiB, including meshes, fields and checkpoints. All 164 case and history checksums matched the earlier separate studies. The comparison covered 3,336 files, including the inputs, metadata, probes, histories and saved fields. Each matched byte for byte. Status files were compared separately, excluding wall time and checking the new startup projection flag against the case. The numerical states inside all ten checkpoints also matched after excluding elapsed time, the configuration signature and the final checksum. A configuration change can prevent a restart. Keep the executable that wrote the checkpoint.

All 37 generated result files in the extended batch are included under [docs/results](results/). Process time and memory measurements in the block study are specific to this run. A second calculation on other hardware can produce different floating-point results. Check the criteria in each study even when file hashes differ.

## Supplementary test of viscous waves

The [standing-wave study](research/28-viscous-wave.md) follows the signed height of a small disturbance as it oscillates and decays. It has its own output directory and comparison rules separate from the 17 studies above. The first command runs eight CPU cases and four Metal repeats. Omit `--metal` for CPU only. The second command reads the fields independently of the saved tables. The last command plots a complete time series.

```sh
python3 solver/tools/viscous_wave.py --metal --out runs/viscous-wave
python3 solver/tools/viscous_wave.py --read runs/viscous-wave --results runs/viscous-review
python3 solver/tools/viscous_wave_plot.py runs/viscous-review/viscous_wave_series.csv runs/viscous-review/viscous_wave.svg
```

The analytical reference and the plotting script run without a solver build. To replot the saved results, use `docs/results/viscous_wave_series.csv` for the input and choose a new SVG output path.

## Inspect saved solutions

The following commands use the explicit standard output path above. Build a self-contained viewer with several computed fields or export selected frames to ParaView.

```sh
study=runs/validation/series
python3 solver/tools/viewer.py "$study/hysing1/fine" "$study/hysing2/fine" \
  "$study/dambreak/medium-cpu" "$study/shock_bubble/fine" --out runs/fields.html
python3 solver/tools/vtk.py "$study/hysing1/fine" --frames 0 6 12 --out runs/bubble-vtk
```

To rebuild just the static comparisons without solving, run

```sh
mkdir -p runs/redrawn
python3 solver/tools/interfaces.py --hysing1 "$study/hysing1" --hysing2 "$study/hysing2" \
  --dam "$study/dambreak" --out runs/redrawn
python3 solver/tools/shock_plots.py --bubble "$study/shock_bubble" --tubes "$study/tubes" --out runs/redrawn
```

Keep the inputs, `status.json`, logs, histories and frames together when archiving a study. `make clean` removes built programs and object files while leaving meshes and runs in place.
