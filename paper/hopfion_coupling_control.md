<!-- coderabbit-ai-generated:v1 -->

# Hopfion coupling control at 128³

The archived [half-step trajectory](hopfion_checkpoint_convergence.md)
uses triatic coupling 20. Start from the same analytic field on the
128³ grid with the same box length, boundary update and step 1/16384,
changing only the triatic coupling to 10. Advance 320 steps and keep
the same energy and sampled topology checks. This is a fresh control
run; the saved fine-grid checkpoint was not available in the restored
sandbox and is not an input here.

Compare the order both at equal flow time and at equal coupling × time.
The second is a diagnostic: rescaling the coupling does not rescale
the other terms in the flow.

| Comparison | Flow time, coupling 10 | Flow time, coupling 20 | Order (10 / 20) | Hopf estimate (10 / 20) | Largest bond (10 / 20) |
|---|---:|---:|---:|---:|---:|
| Equal flow time | 0.007812500 | 0.007812500 | 0.3752 / 0.6596 | 0.9941 / 0.9806 | 0.4975 / 0.6066 |
| Equal flow time | 0.011718750 | 0.011718750 | 0.5269 / 0.8171 | 0.6712 / 0.4299 | 1.4195 / 1.6406 |
| Equal flow time | 0.015625000 | 0.015625000 | 0.6469 / 0.8909 | 0.1301 / 0.2063 | 1.6889 / 1.7696 |
| Equal coupling × time | 0.003906250 | 0.001953125 | 0.1961 / 0.1976 | 0.9999 / 1.0000 | 0.3186 / 0.3113 |
| Equal coupling × time | 0.015625000 | 0.007812500 | 0.6469 / 0.6596 | 0.1301 / 0.9806 | 1.6889 / 0.6066 |
| Equal coupling × time | 0.019531250 | 0.009765625 | 0.7357 / 0.7519 | 0.0195 / 0.8154 | 1.7130 / 1.3943 |

The control reaches triatic order 0.7357, Hopf estimate
0.0195 and maximum bond
1.7130, with
0 inconclusive sampled transitions.
At equal flow time, weaker coupling gives less order. At equal
coupling × time early order is close, but the Hopf and bond
diagnostics depend on the full trajectory. The endpoint energy
change in the last interval is 9.21%.
The guard concerns the sampled interpolations; this does not certify
a stable continuum soliton. Claim 15 is unchanged.

## Reproduce

```sh
timeout 900s cargo run --locked --example hopfion_checkpoint_flow -- coupling-control
```

See [the control CSV](../results/hopfion_coupling_control.csv) and
[the coupling-20 reference](../results/hopfion_checkpoint_convergence.csv).
