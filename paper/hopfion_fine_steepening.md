<!-- coderabbit-ai-generated:v1 -->

# Hopfion batch: evolve the fine grid through coarse steepening

Resume the verified step-320 checkpoint from
[the half-step 256³ run](hopfion_fine_half_step.md). Both the prior and
new segments evolve the 256³ field with the same 1/32768 flow step,
couplings, boundary treatment and guarded transitions. The input
checkpoint comes from a lift of the earlier 128³ trajectory.

| Flow time | Triatic order | Spectral Hopf estimate | Maximum component bond | Inconclusive fine transitions |
|---:|---:|---:|---:|---:|
| 0.009765625000 | 0.750377 | 0.999937 | 0.1682 | 0 |
| 0.010742187500 | 0.785569 | 0.999910 | 0.1778 | 0 |
| 0.011718750000 | 0.814629 | 0.999820 | 0.1972 | 0 |

At flow time 0.01171875 the fine-grid Hopf estimate is
0.999820, triatic order 0.814629
and bond 0.1972. The corresponding
128³ evolution recorded Hopf estimate 0.429898,
order 0.817111 and bond 1.6406.
The fine transition guard has no inconclusive steps after the certified
lift. It certifies the sampled interpolations only.

Energy still falls 8.41% in the final
32-step interval. The run does not establish a steady state or a
continuum solution. It also uses an interpolated coarse restart and
only one fine-grid step size in this later interval. Claim 15 is unchanged.

## Reproduce

Recreate a step-320 checkpoint using the commands in
[the previous note](hopfion_fine_half_step.md), then run:

```sh
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- continue-half /tmp/fu-half-320.dat /tmp/fu-half-384.dat
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- check-half-384 /tmp/fu-half-384.dat
```

The [CSV](../results/hopfion_fine_steepening.csv) contains the
continuation rows; prior results contain the starting point. The
step-384 checkpoint is an intermediate and is not archived in Git.
