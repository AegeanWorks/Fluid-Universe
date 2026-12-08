# The vessel-potential test: the Z3 decay is not caused by the flat amplitude

Status: exploratory internal note in the motif-test series. No claim is promoted.
Pre-registered criteria were recorded in the task ledger before the runs.

## Hypothesis

Every motif test converged on one fact: in the FN+Z3 energy the amplitude
`rho^2 = a^2 + b^2` is a flat direction at the vacua. Two failures were blamed
on it: the raqia cannot be a density membrane, and the bulk Z3 order decays as
`N^-2.87` with no stationary domain. The Kabbalah layer names the missing
ingredient (the sefirot are lights *and vessels*), so the test was: add a vessel
potential and see whether it fixes either failure.

## Model

    E = (k/2)|grad n|^2 + (kappa/2) F^2 + mu rho^2 (1 - cos 3 phi) + V_rho

  mode=anchor  V_rho = (lambda/4)(rho^2 - v^2)^2, v = 0.8, lambda = 20
  mode=double  V_rho = (lambda/4)(rho^2 - 0.81)^2 (rho^2 - 0.09)^2

`lambda = 20` gives a mass `lambda v^2` and an interface width of order 0.3.
`examples/vessel_potential.rs` adds the analytic `V_rho` force on top of
`force_field` and relaxes with the production scheme (`mu=20, K=kappa=1,
dt=5e-4, L=10`, fixed faces).

## Pre-registered criteria

- wall: contrast decay **< 2%** means a real membrane.
- bulk: `Z3(96)/Z3(64) > 0.6` means the flat direction caused the decay.

## Results

Wall, `double`, N=48, 2000 steps:

| t | lo | hi | contrast | width |
|---|---:|---:|---:|---:|
| 0.00 | 0.3000 | 0.9000 | 0.6000 | 0.614 |
| 0.50 | 0.3281 | 0.8798 | 0.5518 | 0.856 |
| 1.00 | 0.3937 | 0.8033 | 0.4096 | 0.985 |

Bulk, `anchor`, analytic seed, 3000 steps:

| N | Z3(t=1.5) | standard control |
|---:|---:|---:|
| 64 | 0.4711 | 0.5282 |
| 96 | 0.1542 | 0.1721 |
| ratio | **0.327** | **0.326** |

## Outcome against the criteria

- **Bulk: hypothesis falsified.** The anchored model reproduces the standard
  resolution ratio to three digits (0.327 vs 0.326), far below the 0.6 threshold.
  Anchoring the amplitude does not stabilise the Z3 order. The `N^-2.87` decay
  is therefore not an effect of the flat `rho` direction; it is in the phase
  dynamics itself.
- **Wall: no stationary membrane demonstrated.** The contrast decays by 31.7%,
  seven times the flat-direction case (8.5%), and the width is still growing at
  t = 1. The metric is suspect for a broad wall in a finite box with fixed
  ends: the 10-90% levels are read next to the boundaries, inside the wall
  tails, so the measured "convergence" mixes a genuine broadening with the
  finite-box interpolation. This run does not establish a membrane and does not
  cleanly refute one.

## Verdict

The vessel term is not the missing ingredient for the Z3 order: the headline
negative survives an amplitude potential. For the firmament, a double well is
not sufficient in this geometry, and a better test needs either a wider box or
an energy-per-area measurement of a wall whose ends are held at the two vacua.

The motif remains a source of well-posed questions; it has now produced one
clean negative with a pre-registered criterion (the bulk ratio) and one
inconclusive test (the wall).

## Caveats

- The anchor changes the vacuum manifold to `rho = 0.8`, so the bulk result is a
  statement about the anchored model, not a refutation of the earlier runs.
- One grid pair, one `lambda`, one wall geometry; the wall metric needs
  replacing before that question is settled.
- Exploratory: no claim, no audit record.

## Reproduction

    cargo run --example vessel_potential -- 48 2000 double wall
    cargo run --example vessel_potential -- 64 3000 anchor bulk
    cargo run --example vessel_potential -- 96 3000 anchor bulk