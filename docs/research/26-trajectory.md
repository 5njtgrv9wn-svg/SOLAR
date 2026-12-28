# Centroid displacement and phase velocity

This check uses a second way to measure how far the simulated phase travels. It reuses the completed 2D and 3D rising bubbles and the axisymmetric [settling calculation](17-settling.md). It adds no reference observations and does not change any study's acceptance criteria.

Let C be the volume fraction of phase one and w the vertical velocity. In a closed tank with an incompressible velocity, no phase change and impermeable walls,

```
∂C/∂t + ∇·(C u) = 0
V = ∫ C dV                 Z = ∫ z C dV / V
dV/dt = 0                 dZ/dt = ∫ w C dV / V = W
```

The last equality follows by integrating the transport equation against z. The surface term vanishes. This particular check needs a closed vertical coordinate with no wraparound. The volume element includes the radius weight in the axisymmetric case.

In the [history](../../solver/driver/output.cpp), the velocity sample averages adjacent face velocities and weights the result by the cell's phase volume. The centroid uses the same weights and the geometric cell centre. Its change comes from [reconstructed material crossing faces](01-interface.md). The discrete measurements can differ, even at constant volume. For example, translation changes the material's position within a mixed cell before it crosses a face. A first moment formed with the cell centre cannot resolve that motion.

[The diagnostic](../../solver/tools/trajectory.py) compares vertical displacement from the initial centroid with the integrated mean velocity. Positive is upward, so a settling trajectory is negative. For each history interval, form three estimates of the displacement using the left endpoint, the right endpoint and their average. Multiply by the actual interval duration. The left value samples the velocity available to the geometric transport step. The trapezoidal value reduces the time quadrature error on a smooth curve. It cannot remove the difference between the material flux and the sample. Save the signed final mismatch (velocity integral minus centroid displacement), the peak absolute mismatch from release and the time of this peak. Normalize the peak by the magnitude of the final displacement. Inspect the absolute values when the net displacement is small. A case that returns exactly to its starting height has no relative result.

### Checks before comparing the trajectories

Use all consecutive steps, including output-alignment steps. Require the expected case, complete history, closed domain and nonzero phase volume. Check the saved phase volume, centroid and phase speed independently in all float32 snapshots, using the original axis locations. Limit the relative volume discrepancy to 10⁻⁶, centroid discrepancy to 10⁻⁶ m and velocity discrepancy to 10⁻⁶ m/s, as in the [3D bubble study](19-bubble-3d.md). These tolerances check the archive. The kinematic mismatch is a diagnostic without a pass threshold. The solver's original volume drift and independent physical comparisons remain in force.

## Results for rising bubbles

This table gives peak absolute trapezoidal mismatches from release in mm. The sample names refer to the individual studies. The 2D sequences use CPU double and the 3D sequence uses Metal single.

| Case | Coarse | Medium | Fine | Fine peak / net rise |
|---|---:|---:|---:|---:|
| Hysing 1 | 0.715 | 0.160 | 0.0929 | 0.0160% |
| Hysing 2 | 0.817 | 0.295 | 0.207 | 0.0327% |
| No-slip 3D box | 3.564 | 1.253 | 0.499 | 0.0511% |

The peaks decreased on each refinement. The grid and the allowed time step change together. On the medium mesh, halving the step cap reduced the Hysing 1 peak to 0.122 mm and increased the 3D peak to 1.662 mm. The corresponding 3D net rise increased by 0.861 mm. These changes rule out a general claim of monotone improvement from reducing the time step alone. On the 3D coarse mesh the CPU double peak differed from Metal single by about 0.0013 mm.

At 3 s the fine 3D centroid rise was 977.074 mm. The integral of the sampled velocity gave 976.574 mm. Their difference is small compared with the 9.074 mm difference between the predicted and [reference final heights](19-bubble-3d.md). Agreement between the two internal measurements does not establish physical accuracy.

## Results for the settling drop

During the [3.2 s runs](17-settling.md#results-over-32-seconds), velocity integration gave slightly less downward travel than the centroid. In each case the absolute difference was largest at the end. The base run gave 87.383 mm from velocity and 87.559 mm from the centroid. Refinement reduced the difference from 0.176 to 0.114 mm, or from 0.201% to 0.131% of the centroid travel.

At half the step cap the difference was 0.179 mm. For that run the left and right time sums differed by only 0.0042 mm. The difference between these sums is a measure of sensitivity to time quadrature. It places no bound on the spatial mismatch between phase flux and sampled velocity. The wider cylinder gave a difference of 0.176 mm.

In the 10 s calculation the integral gave 279.188 mm of travel and the centroid 279.754 mm. The difference reached 0.566 mm, 0.202% of the travel. The two measures are close enough to compare with the 8% experimental speed criterion. Their difference matters when interpreting the smaller changes between numerical variants.

Across all [18 trajectories](../results/trajectory.csv), the history spanned 120,784 steps. For all 462 snapshots, direct integration of the saved field agreed with the recorded history to within 2.54 × 10⁻⁹ in relative volume, 2.15 × 10⁻¹⁰ m in centroid height and 1.04 × 10⁻⁹ m/s in phase velocity. This verifies the saved values independently of the kinematic comparison.

## Reproduction

For the folder produced by [all 17 studies](../reproduce.md#repeat-all-17-studies), run the following in Bash or zsh. Each of the four sets of run folders can also be inspected separately. Keep the original meshes and case files with the fields.

```sh
python3 solver/tools/trajectory.py \
  runs/all/hysing1/{coarse,medium,fine,medium-half,medium-metal} \
  runs/all/hysing2/{coarse,medium,fine} \
  runs/all/bubble_3d/{coarse,medium,fine,half,cpu} \
  runs/all/settling/{base,fine,half,wide,long} \
  --out runs/trajectory.csv
```
