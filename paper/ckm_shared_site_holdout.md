<!-- coderabbit-ai-generated:v1 -->

# CKM batch: shared breaking on generation sites

Pure circulant mass matrices share a Fourier basis and supply no nontrivial
mixing. The [earlier single-entry diagnostic](../examples/d3_z3_breaking_ckm.rs)
perturbed one sector and scored three mixing magnitudes together. Here both
sectors get a rank-one site projector with one shared positive strength.
Only the Cabibbo magnitude is used to fit it.

In the common Fourier basis the unperturbed matrices are diagonal, with
the repository's recorded quark masses at the reference scale `M_Z`. A
projector on site `s` adds `g v_s v_s†`, where
`(v_s)_j = exp(2 pi i s j / 3) / sqrt(3)`. Rephasing each sector turns its
matrix into a diagonal matrix plus `g/3` in every entry. The eigenvalues
come from its secular equation; the relative site phase is restored when
taking the overlap of up and down eigenvectors. Equal sites give a real
mixing matrix up to rephasing. The two distinct offsets are complex
conjugates, so one is sufficient when reporting magnitudes and absolute
Jarlskog invariant.

Two strength conventions are tested independently: the same strength in
GeV or the same fraction of each sector's heaviest input mass. A bounded
scan finds the first sampled bracket for `|V_us| = 0.2243`, then bisection
refines that bracket. The upper bound is one tenth of the heavy down mass
in the equal-GeV case, or one tenth of each respective heavy mass in the
fraction case. The scan is not a classification of all solutions.

## Held-out results

The reference values for `|V_cb|` and `|V_ub|` (0.0422 and 0.00394) are
the fixed benchmarks already used by the repository.

| Strength convention | Relative site | Predicted V_cb magnitude | Predicted V_ub magnitude | Largest relative mass shift |
|---|---|---:|---:|---:|
| Equal GeV | Same | 0.00499 | 0.00468 | 10.94 |
| Equal GeV | Distinct | 0.00422 | 0.00422 | 9.33 |
| Equal heavy fraction | Same | 0.0000185 | 0.00000440 | 117.25 |
| Equal heavy fraction | Distinct | 0.00150 | 0.00122 | 85.24 |

The same-site models have zero Jarlskog invariant; the distinct-site
models give absolute values of about 3.7–3.8e-7. The largest mass shift
column reports `abs(m_after/m_before - 1)`, not a percentage. Even the
smallest such shift among the fits is larger than nine. The tested model
can be calibrated to the Cabibbo magnitude, but it misses `|V_cb|` and
does not preserve the input spectrum. Relative sites alone do not solve
the mixing problem for these fits. The test does not cover negative
strengths, retuned diagonal inputs, other operators, or a dynamical
mechanism that fixes the relative sites.

A next test could impose an independent spectrum constraint before fitting
one mixing observable. An operator that requires refitting the input masses
and the held-out entries would need another independent prediction.

## Reproduce

```sh
timeout 900s cargo run --locked --example ckm_shared_site_holdout
timeout 900s cargo test --locked --example ckm_shared_site_holdout
```

See [the simulation](../examples/ckm_shared_site_holdout.rs) and
[the CSV](../results/ckm_shared_site_holdout.csv).
