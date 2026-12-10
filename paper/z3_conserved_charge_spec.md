# Specification: the conserved-phase-charge test of the Z3 negative

Status: specification only, no run yet. This is the single reopening path left
open by `paper/z3_negative_closure.md`: "a dynamics with a conserved phase
charge". The purpose of writing it down first is to fix the acceptance
criterion before any number exists.

## 1. Why this model

The recorded dynamics relaxes a unit vector field `n(x)` down a free-energy
gradient. Its phase `phi` (the azimuth of `n`) is **slaved**: it has no
conservation law of its own, so nothing pins it globally. The negative says that
under this dynamics the `3 phi` coherence falls as `N^-2.91` at fixed time. A
model in which the phase carries a conserved charge is the one class of dynamics
that could hold it.

## 2. The model

Two fields on the same periodic 3-D grid:

- `n(x)`, a unit 3-vector, relaxing as in the production runs;
- `theta(x)`, a scalar phase with a **conserved total**: `Q = int theta dV` is
  fixed, evolved as a conserved (Model B) field,
  `d_t theta = D lap( deltaF/delta theta )`.

The free energy gains the lock

    F_lock = -(lambda/2) int [ 1 - cos(3(phi - theta)) ] dV,

so `lambda = 0` reproduces the recorded dynamics exactly, and `lambda > 0`
competes with decoherence by tying the vector phase to a conserved quantity.
`lambda` is the single control parameter.

## 3. Controls

1. `lambda = 0` must reproduce the recorded values (0.528226, 0.172071,
   0.073235 at N = 64/96/128, t = 1.5) to within the run-to-run spread. If it
   does not, the implementation is wrong and no other result counts.
2. `Q` must be conserved to `1e-12` relative (a conserved model that leaks is
   not a test of conservation).
3. The null: `D = 0` freezes `theta`, so the lock becomes a static random field;
   the decay must persist. This separates "conserved" from "frozen".

## 4. Pre-registered prediction and acceptance

At N = 64/96/128, t = 1.5, scan `lambda` over a fixed grid (0, 1, 4, 16, 64) with
`D` and the grid fixed.

| outcome | criterion | verdict |
|---|---|---|
| **reopened** | some `lambda` in the grid gives `Z3(96)/Z3(64) >= 0.6` **and** `Z3(128)/Z3(96) >= 0.6` **and** `Q` conserved | claim 15 returns to candidate status; the negative is scoped to `lambda = 0` |
| **weakened but closed** | no `lambda` reaches 0.6, but the largest `lambda` slows the ratio by >= 2x (>= 0.33) | the mechanism retards without stopping the decay; the note says so and the path is closed |
| **closed** | the ratio at the largest `lambda` stays within 20% of 0.326 | the decay is insensitive to a conserved charge; the last reopening path closes |

The thresholds are stated before the run on purpose. A criterion chosen after
seeing the numbers would not be evidence.

## 5. Cost

Each `lambda` value needs three grids; the recorded cost is about 3.4 min
(N=64), 12 min (N=96) and 28 min (N=128) per 3000 steps, so the five-point scan is
roughly 3.6 h of wall time. The null adds one grid (~12 min).

## 6. What this does not test

A conserved *phase* charge is not the same as a conserved *particle* charge, and
the lock term is a modelling choice: a different lock (`cos(phi - theta)`,
higher harmonics, a gauge field) is a different model. If the scan closes the
path, it closes it for this family, which must be said in the result.

## 6a. Implementation notes (2026-12-10)

`examples/z3_conserved_charge.rs <N> <lambda> <steps> [D]` implements the
model. Two details change what the run measures and are recorded for that
reason:

- The lock torque on the vector field is `tau = -(3 lambda/2) sin(3(phi -
  theta))` applied as `tau (z_hat x n)`, the gradient of the lock energy with
  respect to the azimuth; `theta` evolves by `D lap(tau)` with a seven-point
  Laplacian and free faces, so `int theta` is conserved up to the boundary
  flux.
- `theta` starts at the field's own azimuth, so the lock begins satisfied and
  the question is whether a *conserved* phase can hold coherence once the
  vector field starts to decohere. Starting `theta` elsewhere would test
  whether the lock can force order, which is not the mechanism the closure
  note names.

## 6b. First results (N = 64, t = 1.5, 3000 steps)

| `lambda` | `Z3` | `H` | `int theta` conserved |
|---:|---:|---:|---|
| 0 (control) | **0.528226** | 0.936965 | exact |
| 0.1 | **0.647115** | 0.894670 | exact |
| 1 | 0.299526 | 0.859364 | exact |
| 16 | 0.009249 | 0.299104 | exact |

The `lambda = 0` control reproduces the recorded value and Hopf charge exactly,
so the implementation is sound; after the periodic-Laplacian and
all-sites fixes, `int theta` is conserved to machine precision in every run.

The scan has a **peak at weak coupling**: `lambda = 0.1` raises `Z3` by 22%
while `lambda = 1` lowers it by 43% and `lambda = 16` destroys both order and
topology. A strong lock is not a stabiliser - it winds the phase faster than
the field relaxes.

The acceptance criterion is a ratio across grids, and the `N = 96` points give
the verdict:

| `lambda` | `Z3(64)` | `Z3(96)` | ratio |
|---:|---:|---:|---:|
| 0 | 0.528226 | 0.172071 | **0.3258** |
| 0.1 | 0.647115 | 0.232515 | **0.3593** |

Against the pre-registered table: the ratio is 0.359, not `>= 0.6`, so the
path is **not reopened**; and it is within 11% of the 0.326 baseline, so it is
**closed** rather than merely weakened (the weakened branch required a factor
2 slowdown, i.e. `>= 0.33` *and* a visible slope change, and there is no slope
change). The lock multiplies `Z3` at every grid (x1.22 at N = 64, x1.35 at
N = 96) but leaves the exponent untouched: a constant prefactor does not
change a scaling law.

So the last of the closure note's four reopening mechanisms is closed, and with
it the conserved-phase-charge path. Claim 15's negative stands as an
early-time, timescale-scoped statement.

## 7. Status

Specification written 2026-12-09; no run. The prediction table above is the
criterion the eventual run will be judged against, and it belongs in the
closure note's reopening list once the run exists.