# Reading the computed interfaces

## Rising bubbles

![Gas contours for the two Hysing benchmark cases on the coarse and fine meshes](../results/bubble-shapes.svg)

[measured] At all three times case 1 has one closed contour on each mesh. The meshes
differ most visibly at the lower corners at 2.25 s. At 3 s the fine
centroid reaches 1.0820 m, near the TP2D value of 1.0813 m.
[Hysing et al., Table 12](https://wwwold.mathematik.tu-dortmund.de/~featflow/media/bubble/HysingTurekKuzminParoliniBurmanGanesanTobiska2007.pdf#page=17)

[measured] Case 2 develops thin trailing arms. By 3 s the 0.5 contour
has split into 3 loops on the coarse grid and 15 on the fine grid.
Nine fine loops enclose less than one cell area each. Counting these
as resolved droplets would be misleading. The fine centroid of 1.1330 m
lies within the published 1.1249–1.1380 m range. The published groups
also differ on breakup, so this integral comparison cannot establish
a unique final shape. [Hysing et al., Figure 24 and Table 16](https://wwwold.mathematik.tu-dortmund.de/~featflow/media/bubble/HysingTurekKuzminParoliniBurmanGanesanTobiska2007.pdf#page=26)

## Water release

![Five free surfaces, measured station times, and signed errors on two meshes](../results/dam-front.svg)

[measured] The shaded region is water at 200 ms. Panel A uses elapsed
simulation time. Panels B and C reset time at each front's first arrival
at 82.296 mm. The 192 × 64 front arrives 12.81 ms early at the last
station, a discrepancy much larger than the 0.49 ms change between grids.
See [the experiment and timing protocol](10-free-surface.md) and
[Martin and Moyce, Table 1](https://www.math.ntu.edu.tw/~shyue/orch08/benchmarks/lowmach/broken-dam/91519.pdf#page=6).

## Reproduction

From SOLAR, with Python 3.9+ and the saved CPU runs, use

```sh
python3 solver/tools/interfaces.py --hysing1 runs/validation/series/hysing1 \
  --hysing2 runs/validation/series/hysing2 --dam runs/validation/series/dambreak --out runs/validation/series/plots
```

The program writes both static SVGs to `docs/results` or the folder
specified by `--out`. To regenerate the required inputs from a clean
checkout after building the mesh tools and solver, use new run directories.

```sh
python3 solver/tools/benchmark.py hysing1 --levels coarse fine --out runs/hysing1/figures
python3 solver/tools/benchmark.py hysing2 --levels coarse fine --out runs/hysing2/figures
python3 solver/tools/dambreak.py
python3 solver/tools/interfaces.py --hysing1 runs/hysing1/figures --hysing2 runs/hysing2/figures
```

Omitting `--dam` selects the newest complete CPU pair. The script reads
`alpha1` from the float32 snapshots and marches squares at 0.5 using
linear crossings and a bilinear saddle test. It extends the nearest
value to wall faces, keeps the same physical scale on both spatial axes
and applies no smoothing. The [circularity diagnostic](09-bubble.md)
uses filtered contours. Dots in the bubble panels use cell-weighted
centroids. Each displayed field's volume and vertical centroid must agree
with its history to 10⁻⁶ relative. Peak relative volume errors use the
solver's maximum absolute balance over all steps divided by initial phase
volume, taking the largest across the displayed runs. Station times come
from the full front histories and [measured means](../../data/dambreak.csv).
