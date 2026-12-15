<!-- coderabbit-ai-generated:v1 -->

# Quark mixing from a mass-only nearest-neighbor texture

Use a Hermitian mass matrix in each quark sector with zeros at
`(1,1)`, `(2,2)`, `(1,3)` and the conjugate of `(1,3)`. The
only diagonal entry is `C`; the nearest-neighbor entries have
magnitudes `A` and `B`. This tests whether this restricted structure
can preserve the input masses and also accommodate mixing.

Use the [recorded running masses](../src/mass_convention.rs) at the
same reference scale. Try every signed spectrum up to overall sign,
and take the physical masses as the absolute values of the
eigenvalues. For a signed spectrum `(x,y,z)`, the trace, principal
minors and determinant give

```text
C = x + y + z
A² = -xyz/C
B² = -(xy + yz + zx) - A²
```

Only the middle-negative branch gives positive squared magnitudes in
both sectors for these inputs. Each chain can be made real by
diagonal rephasing. When the two eigenbases are compared, two
relative phases remain. For any one CKM element, sum its three
complex contributions. If their magnitudes sum to `S` and the
largest is `L`, its exact magnitude interval is
`[max(0, 2L - S), S]`. Alignment attains the upper endpoint, and
the lower is attained by opposing the largest term or closing a
triangle. An independent phase grid checks the endpoints.

| CKM magnitude | Reference | Minimum over phases | Maximum over phases |
|---|---:|---:|---:|
| V_us | 0.22430 | 0.17520 | 0.26181 |
| V_cb | 0.04220 | 0.07185 | 0.19178 |
| V_ub | 0.00394 | 0.00263 | 0.00911 |

The mixing references are the fixed values already used in
[the earlier perturbation diagnostic](../examples/d3_z3_breaking_ckm.rs).
The masses alone fix the texture magnitudes. The minimum predicted
`|V_cb|` is about **1.70 times** the reference, so even allowing
all relative phases cannot reproduce the three entries together.
The intervals are entrywise: membership for the other two entries
does not imply a shared phase choice fits both.

The conclusion is for this texture and these mass inputs. Relaxing
the diagonal zeros or adding operators changes the model. A follow-up
would need to constrain any extra parameters independently before
using mixing as a prediction.

## Reproduce

```sh
timeout 900s cargo run --locked --example quark_texture_prediction
timeout 900s cargo test --locked --example quark_texture_prediction
```

[CSV results](../results/quark_texture_prediction.csv) report the
full precision of the comparison and the zero-relative-phase control.
