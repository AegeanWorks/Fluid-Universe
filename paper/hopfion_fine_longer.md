<!-- coderabbit-ai-generated:v1 -->

# Hopfion batch: later 256³ continuation

Resume the step-384 checkpoint from
[the fine-grid continuation](hopfion_fine_steepening.md), retaining
the same flow step, boundary treatment, couplings and guard history.
Both fine-grid segments use a certified lift of an earlier coarse
checkpoint. This batch advances 64 steps and reports two snapshots.

| Flow time | Triatic order | Spectral Hopf estimate | Maximum component bond | Inconclusive fine transitions |
|---:|---:|---:|---:|---:|
| 0.011718750000 | 0.814629 | 0.999820 | 0.1972 | 0 |
| 0.012695312500 | 0.838346 | 0.999539 | 0.2339 | 0 |
| 0.013671875000 | 0.857510 | 0.998649 | 0.2968 | 0 |

At flow time 0.013671875 the 256³ field has a Hopf estimate of
0.998649 and bond
0.2968; the 128³ evolution at that
time gave 0.208824 and
1.7196. Triatic orders are
0.857510 and 0.861424 respectively.
The fine run has no inconclusive transitions after its certified lift.
The guard concerns sampled-map interpolations.

Energy still falls 6.17% in the
last interval. This is active relaxation from a common interpolated
restart, with only one fine-grid time step tested in this interval.
It does not establish a stable continuum soliton. Claim 15 is unchanged.

## Reproduce

Recreate the step-384 checkpoint using
[the preceding commands](hopfion_fine_steepening.md), then run:

```sh
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- continue-half-384 /tmp/fu-half-384.dat /tmp/fu-half-448.dat
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- check-half-448 /tmp/fu-half-448.dat
```

The [CSV](../results/hopfion_fine_longer.csv) records continuation
snapshots. The checkpoint is an intermediate, not archived in Git.
