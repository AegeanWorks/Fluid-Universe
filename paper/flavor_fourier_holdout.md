<!-- coderabbit-ai-generated:v1 -->

# Flavor batch: a held-out test of the two-mode family model

The charged-fermion shape fit in the repository does not itself predict the
third sector. This batch asks whether the restricted family operator with
one shared off-diagonal coefficient can do so. It tests the structure in
[family_symmetry_operator.rs](../examples/family_symmetry_operator.rs)
directly rather than refitting all three sectors at once.

For normalized circulant coupling `z = (c/a) exp(i delta)`, the two-mode
ansatz with common off-diagonal coupling gives `1/z_k = A + B omega^k`.
Use the fixed order lepton, down, up, with both orientations of the cube
root `omega` reported separately. The other Fourier coefficient is zero,
so the two training sectors determine the missing reciprocal exactly.
Recover the quotient and the canonical, permutation-invariant phase in
`[0, pi/3]`. The mass inputs are the repository's recorded central values
at the common reference scale `M_Z`; the calculation propagates no mass
uncertainties. Compare with the two training sectors' mean and with a line
through them in their fixed order. Neither baseline is a field theory.

## Result

| Model | Worst absolute quotient error | Worst absolute phase error (rad) | Positive-root predictions |
|---|---:|---:|---:|
| Fourier, positive orientation | 0.1762 | 0.2159 | 1 of 3 |
| Fourier, negative orientation | 0.2510 | 0.2978 | 2 of 3 |
| Two-sector mean | 0.1796 | 0.1452 | 2 of 3 |
| Linear interpolation or extrapolation | 0.0593 | 0.0729 | 2 of 3 |

No fixed orientation predicts all three held-out sectors on the positive-root
branch. The linear baseline also gives a nonphysical down-sector shape:
its predicted smallest normalized root is negative. Shape errors for such
rows describe formal predictions rather than errors on reconstructed
positive mass spectra. The result applies to the common off-diagonal
coefficient and fixed canonical phase convention. It does not cover signed-root
models, alternate relative phase lifts, or models with additional operators.
The sectors were already studied in this project; this is a test of a
restricted relation, not independent discovery data.

A useful next target is a cross-sector operator that fixes the correspondence
of roots and either predicts an independent mixing observable or survives a
held-out sector without fitting new coefficients to it.

## Reproduce

```sh
timeout 900s cargo run --locked --example flavor_fourier_holdout
timeout 900s cargo test --locked --example flavor_fourier_holdout
```

The full output is in [flavor_fourier_holdout.csv](../results/flavor_fourier_holdout.csv).
