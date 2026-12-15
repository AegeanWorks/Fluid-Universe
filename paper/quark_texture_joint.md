<!-- coderabbit-ai-generated:v1 -->

# Joint phase test of the mass-only quark texture

The [sensitivity scan](quark_texture_sensitivity.md) found that the
fixed V_cb benchmark becomes individually attainable on a stress grid
at charm +28.75% and strange −28.75%. This batch asks what the same
two relative phases predict for V_us and V_ub. It uses the recorded
central inputs, the prior grid witness, and a second stress point at
+30% / −30%. Other masses stay fixed.

For each point, scan a 2048 × 2048 periodic grid of phase pairs and
compute all three matrix elements at each pair. Record the grid point
closest to V_cb and the point minimizing the joint Euclidean residual
normalized by absolute windows 0.005, 0.001 and 0.001 for V_us, V_cb
and V_ub respectively. These exploratory windows are not experimental
confidence intervals. Count grid points simultaneously inside all three.

| Charm / strange shifts | Criterion | V_us | V_cb | V_ub | Grid points within all windows |
|---|---|---:|---:|---:|---:|
| 0% / 0% | closest_vcb | 0.175198 | 0.071851 | 0.003751 | 0 |
| 0% / 0% | closest_joint | 0.223667 | 0.071877 | 0.003228 | 0 |
| 28.75% / -28.75% | closest_vcb | 0.230128 | 0.042200 | 0.001941 | 0 |
| 28.75% / -28.75% | closest_joint | 0.224007 | 0.042317 | 0.002014 | 0 |
| 30% / -30% | closest_vcb | 0.276806 | 0.042200 | 0.001592 | 0 |
| 30% / -30% | closest_joint | 0.224139 | 0.042251 | 0.002021 | 0 |

At the original grid witness, the closest V_cb point gives V_ub about
0.00194, below the 0.00394 benchmark; the nearest joint point gives
about 0.00201. No sampled phase pair meets all three windows at any of
the three tested mass points. This finite-grid result does not rule out
all continuous phases or other mass shifts. The witness was selected
using V_cb and is not independent discovery data.

Run: cargo run --locked --example quark_texture_prediction -- joint

[CSV results](../results/quark_texture_joint.csv) include the phase
pairs and both residuals. The base mode and benchmark inputs are unchanged.
