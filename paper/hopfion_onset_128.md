<!-- coderabbit-ai-generated:v1 -->

# Hopfion batch: refine the onset of triatic order

The [guarded flow batch](hopfion_guarded_flow.md) left a question around
the onset of ordering: at the same flow time, would spatial refinement
improve the Hopf estimate and the sampled topology margin without
eliminating triatic order? This batch compares its 64³ leg against 128³
at the same box size, anisotropy, analytic seed recipe, boundary update,
and volume-weighted flow step (1/8192). The fine leg covers the first 64
steps and records a snapshot every 16 steps.

The guard checks each transition, first testing an anchor hemisphere
and falling back to a cell mean. A positive margin certifies a
nonvanishing interpolation of the sampled fields; it does not certify
the unsampled continuum trajectory.

| Grid | Flow time | Triatic order | Spectral Hopf estimate | Largest component bond | Inconclusive steps (cumulative) |
|---|---:|---:|---:|---:|---:|
| 64³ | 0.00390625 | 0.3815 | 0.9929 | 0.8030 | 0 |
| 128³ | 0.00390625 | 0.3801 | 0.9998 | 0.3351 | 0 |
| 128³ | 0.005859375 | 0.5360 | 0.9983 | 0.4020 | 0 |
| 64³ | 0.0078125 | 0.6652 | 0.6443 | 1.6364 | 4 |
| 128³ | 0.0078125 | 0.6599 | 0.9841 | 0.5814 | 0 |

Finer sampling retains the onset of triatic order while improving the
Hopf estimate and the bond diagnostic. The finer leg certifies all 64
sampled transitions, with a minimum margin of 0.756. At step 48 the
triatic order is already above 0.5 and the largest component bond is
below 0.5. This coexistence is transient in the sense that it is observed
during active relaxation: the energy drops by about 23% in the last
checkpoint interval, the finer endpoint exceeds the historical bond
threshold, and no stationary endpoint or upsampled Hopf agreement is
demonstrated. Claim 15 retains its existing status.

The next useful batch is a step-halved 128³ leg through the same interval,
followed by a checkpointed continuation. Measure whether ordering
persists as force and energy drift fall and whether the bond and topology
checks still pass. The 128³ leg here uses a single flow step, so it does
not test time convergence at that resolution.

## Reproduce

```sh
timeout 900s cargo run --locked --example hopfion_guarded_flow -- onset-128
```

See [the refined output](../results/hopfion_onset_128.csv)
and [the 64³ comparison](../results/hopfion_guarded_flow.csv).
