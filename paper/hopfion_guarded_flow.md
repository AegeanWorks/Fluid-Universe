<!-- coderabbit-ai-generated:v1 -->

# Hopfion batch: matched flow with sampled topology checks

This batch extends the early matched-flow diagnostic to three times its
original time window. It tests whether triatic ordering coexists with a
resolved Hopf texture as the field relaxes.

The gradient returned by `force_field` includes the cell volume. Each
leg divides it by that volume and advances the same volume-weighted
flow clock, starting from the analytic Hopf field. The gradient is
projected onto the sphere tangent plane, with no gradient update on
the boundary faces, and samples are renormalized. The run checks for
nonincreasing energy at every step. The topology check uses the anchor
hemisphere criterion and falls back to the cell mean when needed.
A positive margin certifies the constructed interpolation of the
sampled maps. An inconclusive check alone says nothing about whether
topology changed.

The two grids use the same box size. The half-step leg repeats the
finer grid at the same flow time. The larger box uses the coarse
spacing and pads the *same* sampled initial texture with the vacuum,
so it tests the effect of moving the frozen faces away from the
texture without changing the seed. The final control sets the
triatic coupling to zero on the finer grid.

## Results

Endpoint at flow time 0.01171875:

| Leg | Triatic order | Spectral Hopf estimate | Inconclusive transitions |
|---|---:|---:|---:|
| 32³, box 10 | 0.8451 | 0.2424 | 52 / 96 |
| 64³, box 10 | 0.8297 | 0.2832 | 36 / 96 |
| 64³, half step, box 10 | 0.8296 | 0.2777 | 73 / 192 |
| 64³, padded box 20 | 0.8455 | 0.2358 | 52 / 96 |
| 64³, box 10, triatic term off | 0.000024 | 0.9993 | 0 / 96 |

On the finer grid, triatic order is about 0.665 by the second
checkpoint, where its Hopf estimate has already fallen below 0.65 and
the sampled topology check has become inconclusive. Halving the step
does not resolve the texture. Enlarging the box at the coarse spacing
does little to the ordering or the loss of resolution. The no-triatic
control keeps a near-one Hopf estimate without generating appreciable
triatic order.

The CSV also reports the integral of transverse weight, the maximum
nearest-neighbor component jump, the fractional energy change since
the previous checkpoint, and the interior RMS of the projected
volume-normalized force. The integral is comparable between box
sizes; the RMS averages over different interior volumes in the padded
case and is not the raw force RMS in the historical claim 15 criterion.
The ordered legs still have large bond jumps and large energy drift.
This experiment does not establish coexistence, a topology change, or
continuum dynamics. Claim 15 retains its existing status.

## Reproduce

```sh
timeout 900s cargo run --locked --example hopfion_guarded_flow
```

See [the output CSV](../results/hopfion_guarded_flow.csv) and
[the driver](../examples/hopfion_guarded_flow.rs). The next useful
test is to resolve the onset of ordering on a finer grid, with
checkpoints concentrated around the first inconclusive transition.
If refinement restores the margin, use an independently relaxed seed
and compare the leading tangent Hessian mode across grids.
