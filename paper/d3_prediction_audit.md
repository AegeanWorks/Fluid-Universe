# Look-elsewhere audit of the d=3 closed-form "predictions"

## Question

The repository's d=3 framework quotes seven closed-form matches to measured
constants at the 0.003%–0.4% level, and argues they are "not readily dismissed
as coincidence". This note tests that claim quantitatively: how many simple
formulas built from the same ingredients hit each constant at the same
precision, and is the quoted formula special compared with neighbouring values?

## Method (reproducible: examples/d3_prediction_audit.rs)

Formula space: atoms {1..13, pi, sqrt2, e, phi, 2pi, pi^2, sqrt3, sqrt5, ln2,
21, 34, 55, 89, 144, 233} combined with +, -, *, /, a^b and the unary
operations sqrt, square, reciprocal, up to three atoms (144,711 distinct
values after deduplication).

For each target: count distinct values within the quoted relative precision
("hits"), and calibrate against a null by shifting the target by up to +-10%
in 200 deterministic trials and averaging the hit count at the same window.
If the true target's count is comparable to the null mean, the match carries
no evidence beyond the size of the formula space.

## Results

| target | claimed error | hits at window | null mean | ratio |
|---|---:|---:|---:|---:|
| alpha_em^-1 | 2.9e-5 | 1 | 0.61 | 1.6 |
| sin^2 theta_W | 3.0e-3 | 37 | 21.4 | 1.7 |
| alpha_s(M_Z) | 2.1e-3 | 12 | 16.7 | 0.7 |
| m_p/m_e | 1.9e-5 | 1 | 0.17 | 5.9 |
| m_H/v | 1.5e-3 (v as input) | 2 | 2.8 | 0.7 |
| m_W | 8.3e-4 (literal 80.31) | 23 | 21.9 | 1.1 |
| m_Z | 4.2e-3 (from m_W) | 178 | 157 | 1.1 |

## Reading

- The sub-percent matches (sin^2 theta_W = 3/13, alpha_s = sqrt2/12, m_Z ratio)
  are hit by 12–178 distinct simple formulas; their counts are within a factor
  1.7 of the null. They are numerologically ordinary.
- The two ppm-level matches are not derived: alpha_em^-1 = 137.04 is quoted as
  a four-digit literal, and m_p/m_e = 6 pi^5 is a closed form whose hit count
  (1) exceeds the null mean (0.17) but with a Poisson probability of order
  0.16 for at least one hit; it is a known numerical coincidence without a
  derivation.
- Three of the seven entries use measured inputs (v for m_H, the literal 80.31
  for m_W, m_W for m_Z), so the "seven independent parameter-free predictions"
  reduces to at most four, none of which is statistically special here.

## Caveats

The null depends on the formula grammar and the window. A different atom set
or operator set changes the counts; the conclusion is conditional on a
"simple formula" space that is generous enough to contain the quoted forms.
The audit tests numerical evidence, not the algebraic identities elsewhere in
the repository (the signed Koide identities and the WZW monodromy constructions
are exact and are unaffected).

## Joint three-sector pattern (the one non-generic result)

The individual constants are not evidence, but the *relation across sectors* is
different. The d=3 synthesis gives Q(n) = 1/3 + (d^2+1)/(6(d^2-d-n)), i.e.
Q(n) = (11-n)/(18-3n), predicted to be {2/3, 3/4, 8/9} for n = 1,2,3
(lepton, down, up). Measured: 0.6666645, 0.7480651, 0.8875692; the relative
errors are 3.3e-6, 2.6e-3 and 1.5e-3, i.e. inside the framework's claimed
sub-percent precision.

Joint null test (`examples/d3_joint_null.rs`): enumerate canonical rational
functions (pn+q)/(rn+s) with |coefficients| <= 20 (about 2.8 million), and
count those matching all three measured Q values simultaneously within
(1e-5, 3e-3, 3e-3). Exactly **one** function matches — the d=3 formula itself.
Shifting the three targets independently by up to +-5% and repeating 200 times
produces **zero** matches, so the null rate is below 0.005 per trial.

Read this carefully: the per-constant "predictions" are consistent with a large
formula space, but a single low-complexity rational function fitting all three
sectors at once is not. The joint relation is the framework's only numerical
structure that survives a look-elsewhere test. It is still not a derivation:
the formula may have been chosen to produce these values, the family is
rational by construction, and three points cannot distinguish a deep law from a
three-parameter interpolation. What it does establish is a sharp, falsifiable
target for any future derivation: Q(n) = (11-n)/(18-3n) across the three
sectors.

## Scale dependence of the joint relation

The relation is not renormalization-group invariant, so its success has a scale.
With the repository's M_Z masses the errors are -0.26% (down) and -0.15% (up);
with PDG 2 GeV running masses they grow to -2.5% (down) and -4.5% (up)
(`examples/d3_scale_dependence.rs`). The illustrative quark-running module
moves the down-quark ratio further: Q_down = 0.7336 at M_Z in that truncated
model and 0.7217 at 10^16 GeV, about 3.8% below the predicted 3/4 at the GUT
scale.

At the common scale M_Z the relation is scale-consistent for all three sectors:
the full-SM MS-bar lepton value from `results/rg_run.json` is Q = 0.667824
(+0.174%), with down -0.258% and up -0.149%. Every sector is within 0.26% of
the prediction at one scale, which removes the earlier scheme mismatch between
pole leptons and M_Z quarks.

Consequence: the d=3 Q(n) relation is an electroweak-scale statement. A unified
derivation must produce it at the scale where the d=3 geometry acts; a
GUT-scale unification that predicts the relation at 10^16 GeV is disfavoured by
this run (within the illustrative RGE's limitations).

## Generation counting

For positive masses Q lies in [1/3, 1] (Cauchy-Schwarz on the square roots), so
the rule Q(n) = 1/3 + 10/(6(6-n)) is admissible only while Q(n) <= 1. Numerically
Q(3) = 8/9 is admissible and Q(4) = 7/6 > 1 is not, so **no fourth generation**
is possible under the rule. The only remaining slot is n = 0, Q(0) = 11/18 =
0.6111; the measured neutrino maximum is Q_nu <= 0.5856 (NO), which excludes it
by about 4%. Hence the rule's admissible and empirically allowed domain is
exactly n = 1, 2, 3, i.e. the three charged-fermion sectors.

This is a prediction of the rule (conditional on the rule), not of d=3 alone,
and it is falsifiable: a fourth chiral generation, or a neutrino sector with
Q = 0.611, would break it.

## Consequence for the unification programme

Closed-form numerical agreement with this formula space is not evidence for a
unified theory. What survives as evidence are exact structures with a
derivation (the circulant identities, the WZW realizability/minimality results)
and reproducible dynamics (the field simulations). A genuine d=3 unification
would have to derive alpha_em or m_p/m_e from a dynamics, not match them with a
four-digit expression.
