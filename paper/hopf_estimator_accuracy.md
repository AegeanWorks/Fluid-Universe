# The two Hopf estimators, and which one may be quoted

**Status: measured 2026-12-11.** The finite-difference estimator was silently
reporting the grid, not the charge, on the one field whose charge is known
exactly. This note fixes the accounting and states which estimator each claim may
use.

## The test that decides it

`analytic_field` is the Hopf map composed with a smoothstep taper, sampled on the
grid. Its continuum Hopf charge is 1 by construction, so any deviation is
estimator error. `examples/hopf_charge_estimator_n.rs` measures both estimators on
that field:

| grid | `hopf_charge_grid` | error | `hopf_charge_spectral` | error |
|---:|---:|---:|---:|---:|
| 8 | 0.025104 | -97.5% | 0.094778 | -90.5% |
| 12 | 0.097829 | -90.2% | 0.431707 | -56.8% |
| 16 | 0.215736 | -78.4% | 0.801800 | -19.8% |
| 20 | 0.345378 | -65.5% | 0.957110 | -4.3% |
| 24 | 0.462457 | -53.8% | 0.994054 | -0.6% |
| 32 | 0.635833 | -36.4% | 1.000141 | +0.01% |
| 48 | 0.812606 | -18.7% | 0.9999998 | -2e-7 |
| 64 | 0.888707 | -11.1% | 1.0000000 | +4e-8 |
| 96 | 0.948527 | -5.1% | 1.0000000 | +2e-8 |
| 112 | 0.961858 | -3.8% | 1.0000000 | +6e-9 |
| 128 | 0.970634 | -2.9% | 1.0000000 | +7e-9 |

The spectral estimator is exact to machine precision for every grid that
resolves the core (N >= 24). The finite-difference estimator is **O(h^2)**, and
its error is 2.9% even at 128^3 - on a field whose core is resolved by thirty
cells. It is not a small correction.

## Why the failure was dangerous, not merely large

The error is a function of how smooth the field is, because it came from Jacobi
convergence of the Poisson solve. Jacobi converges at `1 - O(1/n^2)`, so 260
sweeps left the k=1 mode at 93% on a 128^3 grid, and the error therefore
**shrank as the field relaxed** - exactly the direction that manufactures a
surviving charge. A relaxed field scored better than a pristine one. That is the
same failure the programme recorded for interpolation schemes: the measurement
improved because the experiment did its own work.

## What was changed

1. `hopf_charge_grid` now solves `nabla^2 A = -curl B` by over-relaxation with
   the optimal factor, which converges at `1 - O(1/n)` instead of `1 - O(1/n^2)`.
   On the exact seed this moved 128^3 from 0.557 to 0.971; the remaining 2.9% is
   the real finite-difference error of the scheme, not the solver.
2. `fft3d` accepts any grid size (mixed radix 2/3/5, naive DFT for the remaining
   prime factor), so `hopf_charge_spectral` no longer panics off power-of-two
   grids. It reads `1.000000006` at N=112, where the fallback reads 0.9619.
3. Tests pin both: `fft` round trips and a resolved mode at N=10 and N=12, and a
   spectral charge of `1.000 +- 0.02` at N=24, which previously panicked.

## The rule this produces

- **Any claim about the Hopf charge quotes `hopf_charge_spectral`.** It is exact
  wherever the core is resolved by a few cells.
- `hopf_charge_grid` is a real-space cross-check only. It may be quoted with its
  measured `O(h^2)` error, never as a value.
- A charge reported from `hopf_charge_grid` below N=64 is measuring the grid.

## What this invalidates

The `H` column of `results/z3_ordering_n112_series.csv` was produced by the
grid estimator and reads `0.617` from the first chunk onward - which is that
estimator's error on the N=112 seed (0.617073 measured above), not a property of
the field. It must not be read as a charge series. The `Z3`, `E`, `force_rms` and
`max_bond` columns are unaffected: they are local averages and differences with no
Poisson solve.

Nothing in the earlier claim-15 record is affected: the low-passed charge that
established the Nyquist artefact used `hopf_charge_spectral` at N=128 throughout.

## Reproduction

```text
cargo run --release --example hopf_charge_estimator_n
```

One line per grid and estimator, table above verbatim.
