# Calibration audit of the d=3 joint-uniqueness count

Status: internal assessment note (G-004 exemption: no manuscript). It corrects
the look-elsewhere calibration of an existing result and promotes no claim.

## The recorded result

`paper/unification_status.md` states that among "about 2.8 million canonical
rational functions (pn+q)/(rn+s), |coeff| <= 20, exactly one matches all three
measured Koide ratios simultaneously; 200 independently shifted triples produce
zero matches (p < 0.005)".

`examples/d3_joint_null.rs` reproduces all of that: the pole scenario and both
MS-bar scenarios give one hit, and 200 triples shifted by up to +/-5% relative
give zero. The arithmetic is correct. Three calibration points are not.

## 1. The family size is half of the quoted number

The loop takes r in 1..=20 (r < 0 is skipped) and keeps only
gcd(p,q,r,s) = 1. The number of distinct functions scanned is 1,270,687, not
2.8 million. The quoted figure is the raw coefficient-tuple count over both
signs of every tuple (41^3 * 40 = 2,756,840), and (p,q,r,s) and
(-p,-q,-r,-s) are the same rational function, so each function is counted
twice. This is a wording error, not an arithmetic one.

## 2. The null is thousands of sigma away from the data

The windows are relative: 1e-5 on the lepton and 3e-3 on the quarks. The null
shifts each target by up to 5e-2 of its value, against a lepton window of
1e-5. In units of the measurement uncertainty sigma_Q (sigma_rho2/3 from the
propagated PDG inputs in `examples/d3_mass_prediction.rs`, 6.83e-6 / 2.06e-3 /
7.33e-4) that shift is 4880 sigma (lepton), 18 sigma (down) and 61 sigma (up).

A null hypothesis that the true values differ from the rule by 18-4880 sigma is
already excluded by the measurement itself. Rejecting it (0/200) therefore says
nothing about whether the observed match is accidental; the test has no power
against the only alternative that matters, namely a triple inside the
measurement uncertainty that still admits a matching function.

## 3. The statistic measures the rationality of the targets

The count is one only because the lepton target lies within the window of the
low-denominator rational 2/3. The rule's relative deviation at n = 1 is
3.1e-6, so the count is 1 for every lepton window >= 3.1e-6 and 0 below it:
2.5e-6 gives 0, 5e-6 gives 1. Moving the lepton target by +1.1e-5 (1.6 sigma,
still consistent with the measurement) also gives 0. At n = 1 the family
only takes values (p+q)/(r+s) with numerator and denominator below 40, so a
target farther than the window from all such rationals has no interpolant at
all: the count is a threshold on proximity to 2/3, not a smooth measure of
agreement.

## Calibrated replacement

Drawing each Q from N(measured, sigma) and keeping the recorded windows:
33% of 1-sigma draws and 11% of 2-sigma draws still admit a matching function
(200 draws each, fixed seed). The observed triple sits at 0.3-1.8 sigma from
the rule, so the count of one is ordinary at the data's own precision. The
honest evidence is the direct agreement of the six rule values,

    z = (-0.306, +0.286, -0.938, +0.010, -1.796, +1.395)
    chi^2 = 6.23 with 6 dof, p = 0.40

a consistency result, not a selection. It does not disturb the other recorded
statements: the form is still not unique between (11-n)/(18-3n) and
(n+1)^2/(6n), the phases are still three values rather than a rule, and nothing
here derives the pattern.

## Reproduction

    cargo run --target x86_64-pc-windows-gnu --example joint_null_calibration

Key lines at this tree: family_size=1270687; observed_joint_hits_pole=1;
observed_joint_hits_MZ_2e-3=1; observed_joint_hits_MZ_5e-3=1;
shift_rel=5.0e-2 fraction=0.000; sigma_scale=1 fraction=0.330;
sigma_scale=2 fraction=0.110; data_sigma_for_5pct_shift 4880.4 / 18.2 / 60.5;
eps_lepton=2.5e-6 joint_hits=0; eps_lepton=5.0e-6 joint_hits=1;
delta_Q_lepton=1.1e-5 joint_hits=0 in_sigma=1.61; chi2_six=6.227 p=0.398.

## Consequence for the programme

The Q(n) rule remains the sharpest numerical target in the programme, but its
status is "six predicted values agree with the data at 0.3-1.8 sigma", not
"unique among 2.8 million functions". The latter statement, used as evidence,
must be withdrawn; the rule count is a property of the rational targets. The
open derivation problems listed in the status note (why n = 1,2,3, why the
phases, why the gauge embedding) are unchanged.