<!-- coderabbit-ai-generated:v1 -->

# Hopfion batch: half-step check and checkpointed continuation

This follows [the 128³ onset run](hopfion_onset_128.md). Both experiments
use the same sampled analytic seed, box length 10, triatic coupling 20,
fixed boundary faces, tangent projection, and volume-weighted gradient
flow. The new experiment halves the flow step from 1/8192 to 1/16384.
The first 128 steps reach the earlier endpoint; a second process reloads
the field and diagnostic state and continues for another 128 steps. The
checkpoint checks its format, model parameters, grid, step, sample norms,
checksum and stored energy before continuation.

| Flow time | Step size | Triatic order | Spectral Hopf estimate | Largest component bond | Inconclusive transitions |
|---:|---:|---:|---:|---:|---:|
| 0.005859375 | 1/8192 | 0.5360 | 0.9983 | 0.4020 | 0 / 48 |
| 0.005859375 | 1/16384 | 0.5356 | 0.9980 | 0.4089 | 0 / 96 |
| 0.0078125 | 1/8192 | 0.6599 | 0.9841 | 0.5814 | 0 / 64 |
| 0.0078125 | 1/16384 | 0.6596 | 0.9806 | 0.6066 | 0 / 128 |
| 0.009765625 | 1/16384 | 0.7519 | 0.8154 | 1.3943 | 0 / 160 |
| 0.01171875 | 1/16384 | 0.8171 | 0.4299 | 1.6406 | 0 / 192 |
| 0.015625 | 1/16384 | 0.8909 | 0.2063 | 1.7696 | 15 / 256 |

The refinement leaves the early ordering signal nearly unchanged. At
0.005859375 the bond is still below the historical 0.5 threshold; by
0.0078125 both step sizes exceed it. Later the Hopf estimator degrades as
the bond grows. Up to step 192, all transitions pass the sampled
hemisphere guard even as the spectral estimate falls to 0.430; that
certificate is for the normalized multilinear interpolation of the
sampled maps. It does not certify an unsampled continuum trajectory or
make the spectral estimate accurate. At step 256 the guard is
inconclusive for 15 transitions. An inconclusive result does not establish
a topology change.

At the end, energy still falls 11.9% over the last recorded interval,
and the interior volume-weighted force RMS is 3.9955. The trajectory is
not a resolved steady state. That force uses a different normalization
from the historical raw force criterion. No upsampled Hopf estimator was
computed here, so the original production criteria have not all been
tested and claim 15 retains its status.

A meaningful next test would increase spatial resolution and validate the
spectral estimator around the steepening region, with two flow step sizes.
Continuing this under-resolved grid alone would not establish a continuum
endpoint.

## Reproduce

Use a fresh checkpoint path; `start` refuses to overwrite it. Each
segment has its own 900-second limit:

```sh
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- start /tmp/fu-checkpoint.dat
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- continue /tmp/fu-checkpoint.dat
timeout 900s cargo test --locked --example hopfion_checkpoint_flow
```

The checkpoint is an intermediate file, not an archived result.
[CSV results](../results/hopfion_checkpoint_convergence.csv) record both
segments; [the driver](../examples/hopfion_checkpoint_flow.rs) reproduces
them. The two runs use the same implementation; agreement checks
repeatability, not independent derivation.
