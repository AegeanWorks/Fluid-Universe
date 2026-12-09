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

## 7. Status

Specification written 2026-12-09; no run. The prediction table above is the
criterion the eventual run will be judged against, and it belongs in the
closure note's reopening list once the run exists.