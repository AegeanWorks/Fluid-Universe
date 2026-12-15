<!-- coderabbit-ai-generated:v1 -->

# Hopfion batch: spatial sampling of the checkpointed flow

The [half-step experiment](hopfion_checkpoint_convergence.md) found that
the native spectral Hopf estimate fell while sampled transitions were
still certified. This batch isolates the estimator's spatial sensitivity
and continues the 128³ flow by 32 more steps. The model, initial
checkpoint and flow step (1/16384) are the same as the half-step batch.

The 256³ estimate applies the same spectral estimator to normalized
periodic trilinear samples of the 128³ field. There is no independent
256³ time integration here. A positive coarse static hemisphere
margin certifies that the whole coarse-cell interpolant is nonzero.
In such a cell the renormalized fine samples and their interpolation
also lie in its separating hemisphere, giving a homotopy within the
cell to the normalized coarse interpolant. A positive minimum norm
measured only at the sampled positions does not give that certificate.

| Step | Flow time | Hopf estimate, 128³ | Hopf estimate, 256³ | Coarse static margin | Max component bond, 256³ |
|---:|---:|---:|---:|---:|---:|
| 128 | 0.007812500 | 0.9806 | 0.9999 | +0.7273 | 0.318 |
| 192 | 0.011718750 | 0.4299 | 0.9661 | +0.2012 | 1.036 |
| 256 | 0.015625000 | 0.2063 | 0.8741 | -0.2535 | 1.065 |
| 288 | 0.017578125 | 0.2586 | 0.8255 | -0.4257 | 1.171 |

At step 192 the estimate increases from 0.430 to 0.966 when resampled,
with a positive static margin and a certified transition history to that
step. This shows that spatial sampling explains much of the apparent
loss in the native estimate. The refined bond is already above the
historical 0.5 threshold. At steps 256 and 288 the static checks are
inconclusive, as are some earlier time transitions. Their refined
estimates do not establish the topology of those maps.

At step 288 the **128³ trajectory** has triatic order
0.9102 and 47 cumulative
inconclusive transitions. Energy still drops
8.6% over the last interval, so this
run does not demonstrate a resolved steady state. Claim 15 retains its
status. The next useful spatial test would integrate a finer grid at
matched flow times; resampling existing fields cannot establish spatial
convergence of the dynamics.

## Reproduce

Use a fresh checkpoint path and refined CSV path:

```sh
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- start /tmp/fu-checkpoint.dat
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- resolve /tmp/fu-checkpoint.dat /tmp/fu-refined.csv > /tmp/fu-native.csv
```

The [native CSV](../results/hopfion_spatial_native.csv) includes the
step-128 reference from the half-step start; the resolve command emits
the resumed native rows from step 160 onward. The
[refined CSV](../results/hopfion_spatial_refined.csv) records the
selected doubled-grid estimates and interpolation diagnostics. The
overlapping native rows agree byte for byte with the previous run.
