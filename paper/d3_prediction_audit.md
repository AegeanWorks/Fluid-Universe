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

## Precision of the quoted matches

Percent-level agreement is not agreement within the experimental precision.
Comparing each quoted form with the measured central value and uncertainty
(PDG, via `examples/d3_gauge_precision_check.rs`):

| form | prediction | measured | z |
|---|---:|---:|---:|
| 3/13 | 0.230769 | 0.23122 +- 0.00004 | -11.3 |
| sqrt2/12 | 0.117851 | 0.1179 +- 0.0009 | -0.05 |
| 6 pi^5 | 1836.118 | 1836.15267 | -3.5e6 |
| v (2/pi)^(3/2) | 125.067 | 125.25 +- 0.17 | -1.1 |
| 80.31 (m_W) | 80.31 | 80.3692 +- 0.0134 | -4.4 |
| m_W sqrt(13/10) (m_Z) | 91.567 | 91.1876 +- 0.0021 | +181 |

The exact rational 3/13 is excluded at 11 sigma at M_Z; the repository compares
it with the older value 0.231453, which is 17 sigma away. The pure-number form
6 pi^5 misses m_p/m_e by 1.9e-5, i.e. 3.5e6 sigma given the 1e-11 precision of
the ratio. Only alpha_s = sqrt2/12 survives (0.05 sigma), and the two entries
that use measured inputs (v, 80.31) are not parameter-free anyway. The "seven
sub-percent predictions" are percent-level coincidences, not precision
predictions; among the parameter-free exact forms, one of three is consistent.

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

The uniqueness is not an artefact of the lepton scheme. Repeating the count
with the MS-bar lepton value at M_Z (0.667824) and windows of 2e-3 or 5e-3
instead of the pole value with 1e-5 still leaves exactly one function, and it is
the same one.

> **Correction (2026-12-08, paper/d3_joint_null_audit.md).** The counts above
> are right, but the family size and the null calibration are not. The scan
> covers 1,270,687 distinct functions, not 2.8 million: (p,q,r,s) and
> (-p,-q,-r,-s) are the same function and the quoted figure counts both signs.
> The +-5% null is 18-4880 measurement sigma away from the data, so its zero
> rate does not calibrate whether the observed match is accidental; at the
> measurement precision 33% of 1-sigma draws and 11% of 2-sigma draws still
> admit a match. The surviving statement is the direct six-value agreement
> (chi^2 = 6.23 for 6 dof, p = 0.40), not a look-elsewhere p-value.

The functional form is not determined, however. In the wider family
(a n^2 + b n + c)/(d n + e) the unique match is a different function,
(n+1)^2/(6n), i.e. rho^2 = (n+1/n)/2, which reproduces the same three values
within their uncertainties and diverges elsewhere (n = 0: 11/18 versus
singular; n = 4: 7/6 versus 25/24). Three points constrain the values, not the
interpolation, so "the rule" should be read as the three ratios rather than as
a unique closed form (`examples/d3_form_multiplicity.rs`).

Read this carefully: the per-constant "predictions" are consistent with a large
formula space, but a single low-complexity rational function fitting all three
sectors at once is not. The joint relation is the framework's only numerical
structure that is consistent across all three sectors at once (chi^2 = 6.23 for
6 dof); the recorded look-elsewhere p-value is withdrawn by the correction
above. It is still not a derivation:
the formula may have been chosen to produce these values, the family is
rational by construction, and three points cannot distinguish a deep law from a
three-parameter interpolation. What it does establish is a sharp, falsifiable
target for any future derivation: Q(n) = (11-n)/(18-3n) across the three
sectors.

## Scale behaviour: stable, not electroweak-specific

An earlier version of this note reported that the relation degrades at 2 GeV to
-2.5% (down) and -4.5% (up). That comparison was a scale mismatch: it used
PDG's m_b(m_b) = 4.18 GeV as though it were m_b(2 GeV), while m_d and m_s were
quoted at 2 GeV. Running m_b down from m_b to 2 GeV (one loop, nf = 4,
gamma0/(2 beta0) = 0.48) gives m_b(2 GeV) = 4.85 GeV, and then

  Q_down(2 GeV) = 0.745556   vs   Q_down(M_Z) = 0.748065

i.e. -0.59% and -0.26% against the predicted 3/4. Varying the running exponent
between 0.48 and 0.60 moves m_b(2 GeV) to 5.04 GeV and Q_down(2 GeV) to
0.748187 (-0.24%), bracketing the M_Z value. The apparent degradation was
almost entirely the mixed-scale bottom mass (`examples/d3_scale_dependence.rs`).

The lepton side behaves the same way: `results/rg_run.json` runs Q from
0.667823994 at M_Z to 0.667826882 at 1e16 GeV (4e-6 over 32 e-folds) and the
phase from 0.221129392 to 0.221125852 (1.6e-5).

This is expected rather than surprising: at one loop the QCD mass anomalous
dimension is flavour-universal, so a common rescaling leaves Q exactly
invariant; ratios move only through Yukawa and threshold effects. The relation
is therefore not tied to the electroweak scale, and the GUT-scale falsification
suggested earlier is withdrawn.

What does depend on scheme and scale is the lepton sector. With pole masses
(each mass at its own scale) Q = 0.666665 and the phase is 0.222225, i.e. 1e-5
from 2/3 and 2/9; with MS-bar masses at the common scale M_Z, Q = 0.667824
(+0.17%) and the phase is 0.221129 (-0.49%). The famous 1e-5 lepton agreement
is a pole-mass statement, not a common-scale one.

## Generation counting

For positive masses Q lies in [1/3, 1] (Cauchy-Schwarz on the square roots), so
the rule Q(n) = 1/3 + 10/(6(6-n)) is admissible only while Q(n) <= 1. Numerically
Q(3) = 8/9 is admissible and Q(4) = 7/6 > 1 is not, so **no fourth generation**
is possible under the rule. The only remaining slot is n = 0, Q(0) = 11/18 =
0.6111. Oscillation data give Q_nu = 0.5857 for normal ordering at m1 = 0, and
the quotient falls rapidly with the lightest mass (0.515 at 0.5 meV, 0.492 at
1 meV, 0.418 at 5 meV); inverted ordering gives 0.500. So 11/18 lies 4.2% above
the largest value the data allow, and the gap only grows with m1 or under inversion
(`examples/d3_generation_counting.rs`). This n = 0 statement depends on the
(11-n)/(18-3n) form; the alternative (n+1)^2/(6n) is singular at n = 0 and
makes no prediction there. The n = 4 exclusion (Q > 1) holds for both forms. Hence the rule's admissible and empirically allowed domain is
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
