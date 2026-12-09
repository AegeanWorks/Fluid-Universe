# Specification: the preimage-linking estimator (Band C1)

Status: specification only; not implemented, not run. This is the last untested
item of reopening mechanism 2 in `paper/z3_negative_closure.md`: a
**non-quantized** topological order parameter that might be resolution-stable
where `Z3` is not. The Hopf charge is already measured and stable, but it is
integer-valued, so its stability is the stability of a defect count; the
question here is whether a *continuous* topological measure behaves differently.

## 1. Object

Let `psi = exp(3 i phi)` be the phase field of the recorded runs. For a
S^1-valued field on a 3-torus, the vortex lines are the curves where the phase
winds around a plaquette by `+/- 2 pi / 3`. On a grid, each such plaquette
carries a signed defect segment.

## 2. Estimator

1. **Extract** defect segments: for every plaquette, compute the wrapped phase
   sum `Sigma` around it; a segment exists where `|Sigma| >= 2 pi / 3`, oriented
   by the sign.
2. **Chain** segments into closed loops by matching endpoints to the nearest
   segment endpoint within one cell (the standard defect-chaining step). Discard
   open chains and record the discarded fraction.
3. **Link** every pair of loops with the Gauss double integral
   `Lk = (1/4 pi) oint oint (r1 - r2) . (dr1 x dr2) / |r1 - r2|^3`,
   evaluated on subsampled segment midpoints (O(M^2) per pair, M ~ 50 per loop).
4. **Report** `L = sum |Lk_ij| / V`, the linking density per unit physical
   volume, averaged over the run's late-time samples.

## 3. Controls

- **Integer check:** `Lk` between two loops must be an integer to within 0.02;
  if it is not, the extraction or the integral is wrong and nothing else counts.
- **Analytic seed:** on the analytic Hopfion, the linking of the preimage loops
  is known (it is the Hopf charge, 1). The estimator must return 1 for the
  analytic field before any dynamical value is quoted.
- **Null:** on a random phase field with the same spectrum, `L` must be zero
  within noise.
- **Resolution:** `L` at N = 64 / 96 / 128. Stable `L` while `Z3` falls by 3x
  reopens mechanism 2; `L` falling with `Z3` closes it.

## 4. Pre-registered reading

| outcome | criterion | verdict |
|---|---|---|
| reopened | `L(N)` varies by < 20% across the three grids and is non-zero | a continuous topological measure survives; claim 15 returns to candidate |
| closed | `L(N)` falls by more than 2x from N = 64 to 128 | the decay is not an artefact of the estimator's quantization |
| inconclusive | the integer check or the analytic-seed check fails | the estimator is not trusted and no conclusion is drawn |

The integer check comes first on purpose: a linking number that is not an
integer means the loops were chained wrongly, and a wrong estimator would
produce a confident nonsense either way.

## 5. Cost

Extractor and chaining: about 150 lines, 2-3 hours including tests. Runs: the
seed at each of three grids, about 20-30 min each, reusing
`examples/z3_seed_class.rs` for the field generation. Total: about half a day,
which is why it is Band C and not Band A.

## 6. What it cannot settle

Even a stable `L` would show only that *some* continuous topological measure
survives resolution; it would not by itself establish coexistence (claim 15),
because the linking density can be non-zero for a single Hopfion without any
long-range order. The honest outcome would be "the negative is estimator-specific
after all", which is exactly what mechanism 2 was for.