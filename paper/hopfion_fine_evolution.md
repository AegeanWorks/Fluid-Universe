<!-- coderabbit-ai-generated:v1 -->

# Hopfion batch: evolve the doubled grid at matched flow time

The [spatial estimator batch](hopfion_spatial_estimator.md) showed that
resampling a sharp field can change its spectral Hopf estimate. This
batch tests the discretized flow as well. Start from the validated 128³
checkpoint at step 128. Lift it with normalized periodic trilinear
interpolation; the positive static hemisphere checks certify the lift
for the sampled interpolants. Evolve the 256³ field for 32 steps using
the same tangent update, couplings and flow step (1/16384) as the
[128³ continuation](hopfion_checkpoint_convergence.md).

For the control, evolve on 128³ and resample only the endpoint. The
native control row matches the previous 128³ result byte for byte.
The resampled control has a static coarse margin of
0.520491. The fine trajectory certifies all
32 of its sampled transitions after the lift, with a minimum recorded
margin of 0.727275 including the restart checks.

At matched flow time **0.009765625**:

| Evolution grid | Measurement grid | Spectral Hopf estimate | Largest component bond |
|---|---|---:|---:|
| 128³ | 128³ | 0.815447 | 1.3943 |
| 128³ | 256³ (resampled control) | 0.996180 | 0.8886 |
| 256³ | 256³ | 0.999939 | 0.1687 |

Triatic order at that time is 0.7519 on the 128³ evolution
and 0.7505 on the 256³ evolution. At fixed measurement
grid, the independently evolved fine field has a substantially smaller
bond than the resampled coarse field. This separates the improvement in
the evolving texture from the improvement due to measuring on more points.

The fine run remains transient: energy falls
10.5% over its last 16 steps, and it
stops well before the late guard failures on the coarse run. This is a
short comparison from a common interpolated restart and uses one flow
step. It does not show spatial or temporal convergence, a continuum
topology theorem, or a resolved steady state. Claim 15 retains its status.
The next useful experiment is to continue the finer grid through the
coarse steepening window with a smaller flow step and saved checkpoints.

## Reproduce

Use a fresh checkpoint path and control CSV path:

```sh
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- start /tmp/fu-checkpoint.dat
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- evolve-fine /tmp/fu-checkpoint.dat
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- sample-control /tmp/fu-checkpoint.dat /tmp/fu-control.csv
```

See the [fine evolution](../results/hopfion_fine_evolution.csv),
[resampled control](../results/hopfion_fine_resampled_control.csv),
and [native evolution](../results/hopfion_spatial_native.csv).
