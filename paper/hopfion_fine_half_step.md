<!-- coderabbit-ai-generated:v1 -->

# Hopfion batch: finer-grid timestep check

Repeat the [256³ evolution](hopfion_fine_evolution.md) from the same
guarded lift of the 128³ checkpoint. Hold the box and couplings fixed.
Take 64 steps of 1/32768, so the midpoint and endpoint match the
previous 32-step evolution in flow time.

| Flow time | Step size | Spectral Hopf estimate | Triatic order | Largest component bond | Inconclusive transitions |
|---:|---:|---:|---:|---:|---:|
| 0.008789062500 | 1/32768 | 0.999943 | 0.708318 | 0.1670 | 0 |
| 0.008789062500 | 1/16384 | 0.999945 | 0.708384 | 0.1670 | 0 |
| 0.009765625000 | 1/32768 | 0.999937 | 0.750377 | 0.1682 | 0 |
| 0.009765625000 | 1/16384 | 0.999939 | 0.750489 | 0.1687 | 0 |

At the matched endpoint the absolute difference in triatic order is
0.000113 and the difference in the spectral
Hopf estimate is 0.000001.
The half-step run loses 10.48% energy in
the last measurement interval. This is an early-time step comparison
on one grid. It does not establish convergence to a steady state,
and the guard is for the interpolated sampled maps. Claim 15 keeps
its existing status.

The endpoint is saved as a step-320, 256³ checkpoint with its actual
step size and accumulated diagnostics. It passed checksum, shape,
time step, unit length and energy checks in a separate process.

## Reproduce

Use a fresh output path; the coarse input can be recreated with the
[start command](hopfion_checkpoint_convergence.md).

```sh
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- evolve-half /tmp/fu-checkpoint.dat /tmp/fu-half-320.dat
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- check-half /tmp/fu-half-320.dat
```

The [CSV](../results/hopfion_fine_half_step.csv) records the three
snapshots. The follow-up command `continue-half <input> <output>`
can advance the step-320 checkpoint to step 384, which corresponds
to the coarse steepening comparison at flow time 0.01171875.
