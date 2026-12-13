<!-- coderabbit-ai-generated:v1 -->

# Sensitivity of the mass-only quark texture

The [mass-only texture test](quark_texture_prediction.md) excludes the
repository's V_cb benchmark of 0.0422 for the central masses. Vary the
charm and strange inputs independently by up to ±50%, in steps of
0.25 percentage points, holding the other four masses fixed. For each
signed spectrum allowed by the texture, compute the exact interval
over both relative phases.

| Maximum shift in either input | Smallest V_cb magnitude on the grid | Branch pairs containing benchmark |
|---:|---:|---:|
| 0% | 0.071851 | 0 |
| 10% | 0.061842 | 0 |
| 20% | 0.051513 | 0 |
| 28.5% | 0.042401 | 0 |
| 28.75% | 0.042127 | 2 |

The first sampled box containing an admissible value has radius
**28.75%**. Its minimum occurs at charm +28.75% and strange −28.75%.
This is a deterministic stress grid; the shifts are not measurement
uncertainties, and admissibility of one entry is not a joint CKM fit.
The finite grid also does not bound the exact continuous threshold.

Run `timeout 900s cargo run --locked --example quark_texture_prediction -- sensitivity`.
The [CSV](../results/quark_texture_sensitivity.csv) reports the cumulative
boxes and the shifts that attain each grid minimum.
