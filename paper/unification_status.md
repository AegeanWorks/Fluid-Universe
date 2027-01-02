# Status of the unification programme: what is established, what is not

This note is a map, not a theory. It states precisely which parts of the
repository's unification attempt are exact, which are numerical patterns, which
are falsified, and what a genuine unified theory would still have to derive.
Nothing here is a validated theory of everything.

## Layer 1: exact algebra (proved, machine-checked)

- **Signed Koide identity.** For a Hermitian circulant
  M = circ(a, c e^{i d}, c e^{-i d}) with a != 0, the signed-root ratio is
  Q = 1/3 + 2c^2/(3a^2), and Q = 2/3 iff |c|/|a| = 1/sqrt2. Proved by exact
  Fourier/trace algebra over Z[sqrt3, i]; audited in two processes (claims
  1a/1c, audit.koide_exact_*). The algebra is likely known (Brannen 2006); the
  Z3 structure by itself does not predict Q=2/3.
- **Derrick scaling.** d=3 exponents (1, -1, 3) and virial E2 - E4 + 3V = 0,
  verified on analytic profiles to 1e-14 (claim 14a).
- **Affine monodromy denominator theorem.** In the standard SU(N)
  normalization, every four-point monodromy exponent has reduced denominator
  dividing 4N(k+N); hosting {2/9, 1/10, 2/39} forces 585 | N(k+N), which
  explains the witness levels SU(2)_2338 and SU(7)_1163 (claim 96,
  audit.monodromy_denominator_bound).
- **WZW realizability.** Fundamental external fields are excluded at every
  rank and level; identical higher-spin SU(2) fields realize the triple at
  level 2338 (spin 279; minimal in level) with minimal external spin 144
  (common orientation) or 90 (independent orientations); SU(7)_1163 is the
  lowest-rank host within labels <= 20 (claims 64-70, 81-86).

These are real results, independent of whether the physical interpretation
survives.

## Layer 2: numerical structure (patterns, with a look-elsewhere audit)

The d=3 rule Q(n) = 1/3 + (d^2+1)/(6(d^2-d-n)) gives Q = 2/3, 3/4, 8/9 for
n = 1,2,3 (lepton, down, up).

- **Joint structure (count calibration corrected).** Exactly one canonical
  bilinear function (pn+q)/(rn+s), |coeff| <= 20, reproduces all three measured
  Koide ratios inside the recorded windows (1e-5 relative lepton, 3e-3
  quarks, about 1 sigma), in all three scenarios (pole, MS-bar at M_Z with
  2e-3 and 5e-3 windows). The family is 1,270,687 distinct functions, not
  "2.8 million": that figure counts the raw coefficient tuples with both signs,
  and (p,q,r,s) and (-p,-q,-r,-s) are the same function
  (`examples/d3_joint_null.rs`, `examples/joint_null_calibration.rs`).
  The count is a property of the targets, not independent evidence: the
  measured triple lies within 0.3-1.8 sigma of the low-denominator rationals
  2/3, 3/4 and 8/9, the statistic is a hard threshold at 3.1e-6 relative on
  proximity to 2/3 (a window of 2.5e-6 gives zero hits, and moving the lepton
  target by 1.1e-5 - 1.6 sigma - also gives zero), and a null at the
  measurement precision still admits a match in 33% (1 sigma draws) and 11%
  (2 sigma draws). The recorded "0/200 shifted triples, p < 0.005" null shifts
  the targets by up to 5% relative, which is 18-4880 measurement sigma away
  and is excluded by the data rather than by the pattern, so it does not
  calibrate whether the observed match is accidental
  (`paper/d3_joint_null_audit.md`).
- **The form is not unique.** In the wider quadratic/linear family the unique
  match is a different function, (n+1)^2/(6n), i.e. rho^2 = (n+1/n)/2. Both
  reproduce the three values within their uncertainties and diverge outside
  n = 1,2,3 (n = 0: 11/18 versus singular; n = 4: 7/6 versus 25/24). Three
  points constrain the values, not the interpolation
  (`examples/d3_form_multiplicity.rs`).
- **Common-scale consistency.** At M_Z all three sectors are within 0.26%:
  lepton +0.174%, down -0.258%, up -0.149%.
- **Direct agreement.** With n assigned by the observed factor ordering
  (rho^2 increases with n) the rule fixes six numbers with no continuous
  parameter. Three sourced uncertainty sets are carried side by side
  (`examples/d3_pdg_uncertainty_audit.rs`): assumed scheme spreads, PDG-2024,
  and the recorded Huang-Zhou 40k-sample propagation. The deviations range from
  z = (-0.13, +0.29, -0.29, +0.00, -0.95, +0.68) to
  (-0.31, +0.29, -0.39, +0.00, -1.90, +1.47) for (rho^2, delta) in each sector,
  with chi^2 = 1.55, 6.11 and 6.23 for 6 dof (p = 0.96, 0.41 and 0.40). The six
  values are consistent under every set; the PDG set gives the largest up-sector
  deviation (1.90 sigma) and is quoted below. The recorded Huang-Zhou set needs
  one correction before use and is not a reproduction of published inputs: its
  quantity is A^2 = 2 rho^2, so the amplitude widths must be halved, and the raw
  pair is infeasible for any independent per-mass error model while the halved
  pair is feasible (`examples/d3_hz_width_provenance.rs`); the converted widths
  are 1.35x (down) and 2.0-2.2x (up) the PDG-2024 propagation, so they act as a
  conservative envelope. That consistency over six predictions is the surviving
  evidence for the rule (`examples/d3_mass_prediction.rs`,
  `examples/joint_null_calibration.rs`).
- **Which of the six values are actually selected.** The same discriminating
  power test on the amplitudes (`examples/d3_amplitude_precision_audit.rs`)
  gives only the lepton value as unique: 1 is the sole denominator-200 rational
  inside 2 sigma. The down value 5/4 is the lowest-denominator member of 21
  compatible rationals at 1 sigma within denominator 50 (362 within 200), and
  the up value 5/3 sits at 1.90 sigma, outside 1 sigma, where the
  lowest-denominator compatible value is 93/56 at 0.96 sigma. The amplitude fit
  is chi^2 = 3.86 for 3 dof (p = 0.28). So of the six values only the lepton
  amplitude and the lepton phase are sharply selected; the other four are
  consistency checks at 0.0-1.9 sigma, the up sector being the weak side of
  both halves. The counts move with the width: under the recorded Huang-Zhou
  widths they become 32 (down amplitude) and 4 (up amplitude) at 1 sigma within
  denominator 50, and 9 and 1 for the down and up phases. Wider credible
  uncertainties therefore weaken the discrimination without removing the
  agreement, and only the two lepton values stay unique in every set.
- **RGE stability.** The relation is not electroweak-specific. One-loop QCD
  running is flavour-universal, so Q is invariant; the earlier "2 GeV
  degradation" was a scale mismatch (m_b(m_b) used as m_b(2 GeV)). With
  m_b(2 GeV) = 4.85-5.04 GeV the down value is 0.7456-0.7482 (rule error
  -0.6% to -0.2%), and the repository's lepton run drifts Q by 4e-6 and the
  phase by 1.6e-5 over 32 e-folds. The GUT-scale falsification is withdrawn.
- **Generation counting.** Positivity gives Q <= 1, so the rule admits n <= 3
  (Q(4) = 7/6). The remaining slot n = 0 gives 11/18 = 0.611, while
  oscillation data give Q_nu = 0.5857 at m1 = 0 (normal ordering), falling to
  0.492 at m1 = 1 meV and 0.500 under inversion (`examples/d3_generation_counting.rs`).
  The slot is excluded by 4.2% at its most favourable point, so the rule admits
  exactly the three observed charged-fermion sectors. Two qualifications
  matter: the n = 4 exclusion holds for both interpolating forms (7/6 and
  25/24, both above 1), but the n = 0 statement belongs to the
  (11-n)/(18-3n) form, since (n+1)^2/(6n) is singular at n = 0.
  Extending the first form to n = -1 gives Q = 4/7 = 0.5714, which a neutrino
  sector with m1 = 1.6e-5 eV satisfies, so the rule does not exclude a neutrino
  sector - only the n = 0 assignment. That extension is not predictive,
  however: with Q = 4/7 (rho^2 = 5/7) the scale-free ratio
  dm2_31/dm2_21 = 33.9 depends on the phase, and the natural extrapolation
  delta = 2/11 gives 177 (five times too large); matching the data needs
  delta = 0.413 rad, a value the rule does not supply
  (`examples/d3_generation_counting.rs`).
- **Honest counterweight.** The individual closed-form constant matches
  (sin^2 theta_W = 3/13, alpha_s = sqrt2/12, m_p/m_e = 6 pi^5, ...) are
  numerologically ordinary: a 144k-formula null shows each hit count within
  ~1.7x of a shifted-target null, and three of the "seven predictions" use
  measured inputs (`paper/d3_prediction_audit.md`). Against the measurement uncertainties,
  3/13 is 11.3 sigma from sin^2 theta_W(M_Z) (the repository uses the older
  0.231453, 17 sigma away), 6 pi^5 is 3.5e6 sigma from m_p/m_e, and among the
  parameter-free exact forms only alpha_s = sqrt2/12 is consistent
  (0.05 sigma; `examples/d3_gauge_precision_check.rs`).

## Layer 2b: does the rule predict the masses? (example d3_mass_prediction.rs)

In the Koide parametrisation sqrt(m_k) = M (1 + sqrt2 rho cos(delta + 2 pi k/3)),
the rule fixes two numbers per sector: rho^2(n) = 5/(6-n) and delta(n).

| sector | rho^2 measured | vs 5/(6-n) | delta measured | vs rule | worst mass error |
|---|---:|---:|---:|---:|---:|
| lepton | 0.999994 | -6.3e-6 | 0.2222246 | +1.1e-5 | 2.6e-5 |
| down | 1.244195 | -4.6e-3 | 0.1000175 | +1.7e-4 | 5.3e-2 |
| up | 1.662708 | -2.4e-3 | 0.0518263 | +1.1e-2 | 8.9e-2 |

Reconstructing all nine masses from the rule values with only the per-sector
overall scale taken from data gives the leptons to 2.6e-5 and the heavy quarks
to 0.2-2%, but m_d to 5.3% and m_u to 8.9%.

That is not a failure of the rule; it is a statement about which observables the
rule controls. The lightest mass is the near-cancellation mode
(1 + sqrt2 rho cos phi = 0.0087 for the up sector), with sensitivity
d ln m/drho = -202 and d ln m/ddelta = +401. The rule's 0.24% amplitude and 1.1%
phase deviations therefore produce the full 9% shift in m_u by themselves. The
rule's information is carried by (rho, delta); the light-quark masses are
exponentially sensitive and cannot discriminate it.

Measured against the PDG-2024 mass uncertainties, all six rule values agree
with the data: leptons -0.31 sigma (rho^2) and +0.29 sigma (delta), down -0.39
and +0.00, up -1.90 and +1.47. The up values are driven by the m_u and m_t
widths and reach 2 sigma if the m_t half-width falls below 1.0%; the MS-bar
1.1% value keeps them at 1.90 and 1.47 sigma. The lepton agreement is limited
only by the 6.8e-5 uncertainty of m_tau
(`examples/d3_pdg_uncertainty_audit.rs`).

Those lepton numbers use pole masses, each at its own scale, which is the
convention in which the 1e-5 agreement holds. For MS-bar masses at M_Z
(0.48307, 101.766, 1728.56 MeV) the same rule values give rho^2 = 1.003472
(+0.35%) and delta = 0.221129 (-0.49%), while the quarks are quoted at M_Z. So
at one common scale all six rule values hold within 1.1%, and the 1e-5 figure is
a pole-mass statement.

## Layer 2c: the flavour sector predicts zero mixing (example d3_circulant_mixing.rs)

With sqrt(m_k) = a (1 + sqrt2 rho cos(delta + 2 pi k/3)), the mass matrix
N = M^2 is Hermitian circulant with eigenvalues m_k. Every circulant is
diagonalised by the same Fourier basis, so for *any* parameters the up- and
down-type matrices share an eigenbasis and V = F_u^dag F_d is the identity:
|V_us| = |V_cb| = |V_ub| = 0, verified numerically to 2e-16 while the measured
magnitudes are 0.2243, 0.0422 and 0.00394.

Mixing therefore requires Z3 breaking. First-order estimates for a single
off-diagonal entry eps in the up-type mass matrix give:

| entry | |dm| | eps | eps/m_t |
|---|---:|---:|---:|
| V_us | 0.619 GeV | 0.21 GeV | 1.2e-3 |
| V_ub | 168.3 GeV | 2.0 GeV | 1.2e-2 |
| V_cb | 167.6 GeV | 21 GeV | 1.3e-1 |

From the down sector the corresponding fractions of m_b are 0.6% and 12%. The
required breaking is strongly non-uniform (a factor of order 100 between the
light and heavy pairs), and the framework contains no rule for that pattern.

Two consequences. First, per sector the rule fixes (rho, delta) - exactly the
two mass ratios - so the intra-sector mass fit is a reparametrisation, not a
prediction; the predictive content is entirely the rule values 5/(6-n), 2/9,
1/10 and 2/39.

The phase values are not a single rule. Among rational functions (pn+q)/(rn+s)
with |coefficients| <= 40, none matches the three measured phases at their data
precision (windows 1e-5, 1e-3, 1e-3), while the same family contains the unique
Q rule (11-n)/(18-3n) at coefficient complexity 33. The exact interpolation of
the phases, (46-8n)/(129n+42), has complexity 225; the simplest function
matching them to 1% has complexity 59 and still misses the up-type phase by
1.7% (`examples/d3_phase_rule_search.rs`). So Q(n) is one rule of n; the phases
are three values, only the lepton one (2/9, exact to 1e-5) being distinguished.
A discriminating-power audit makes that precise (`examples/d3_phase_precision_audit.rs`):
the measured phases are known to 3.8e-5 (lepton), 4.5% (down) and 0.72% (up)
relative, and 2/9 is the unique reduced rational with denominator up to 200
inside 2 sigma, while 1/10 is the lowest-denominator member of 7 such
rationals at 1 sigma within denominator 50 (111 within 200), and 2/39 sits at
1.47 sigma (outside 1 sigma; the lowest-denominator compatible value at 1
sigma is 3/58 at 0.28 sigma, and ten rationals with denominator up to 200 are
compatible). The three phase values therefore agree with the rule at chi^2 =
2.23 for 3 dof (p = 0.53), but only the lepton phase is sharply selected; the
down and up values are consistent rather than pinned.

Second, a flavour theory needs an additional Z3-breaking sector
with a specific hierarchical pattern that nothing here derives.

### Minimal completion fails (example d3_z3_breaking_ckm.rs)

The smallest Z3-breaking completion is one real off-diagonal entry eps in one
sector. Diagonalising exactly (3x3 Hermitian Jacobi; eps = 0 reproduces the
identity to 0 and V is unitary to 1e-16) and scanning eps gives:

| fitted target | eps | predicted |V_us| | predicted |V_cb| | predicted |V_ub| |
|---|---:|---:|---:|---:|
| |V_us| = 0.2243 | 0.23 GeV | 0.228 | 4.6e-4 | 4.5e-4 |
| |V_cb| = 0.0422 | 22.5 GeV | 0.698 | 0.0426 | 0.0425 |
| |V_ub| = 0.0039 | 2.0 GeV | 0.620 | 3.9e-3 | 0.0039 |

One parameter cannot fit the hierarchy: matching |V_us| leaves |V_cb| 92 times
too small, and matching |V_cb| leaves |V_us| three times too large. The best
joint fit leaves an rms residual of 4.0e-2, dominated by |V_cb|. The CKM
therefore needs at least two breaking structures whose sizes differ by a factor
of about 100 (0.2 GeV for the light pair, 22 GeV for the heavy pair).

## Layer 2d: what the amplitude rule is (example d3_traceless_fraction.rs)

For the Koide circulant the quotient is Q = 1/3 + 2|c|^2/(3a^2), so
rho^2 = 2|c|^2/a^2 is exactly the ratio of the squared Frobenius norms of the
traceless and trace parts of the mass matrix (verified to 2e-16 in all three
sectors). The symmetric 3x3 matrices have dimension m = d(d+1)/2 = 6, one trace
plus five traceless, so

  rho^2(n) = (m-1)/(m-n) = 5/(6-n).

The amplitude rule is therefore a pure d=3 dimension ratio - traceless content
per remaining symmetric direction - with no fitted constant. The phases also
have d=3 forms: 2/d^2 = 2/9, 1/(d^2+1) = 1/10 and 2/(d(d^2+d+1)) = 2/39, though
as three separate expressions rather than one rule of n, and only the lepton
value is matched to 1e-5 (Layer 2b).

What remains open is why a sector with n = 1,2,3 carries the traceless fraction
(m-1)/(m-n): no dynamics or constraint here fixes n per sector. The assignment
is forced by the observed ordering Q_lep < Q_down < Q_up (rho^2 is monotone in
n), so the rule passes a monotonicity test, but it is not derived.

The Z3 decomposition does not support the dimension reading above. Under the
site permutation, sym(3) decomposes as 1+1+2+2 with a two-dimensional invariant
subspace (not 1+5), and the Hermitian 3x3 matrices - the space the mass matrix
actually occupies once the hopping phase is nonzero - decompose as 3+6 with a
three-dimensional invariant subspace (the circulants). The counting
(m-1)/(m-n) reproduces (1, 5/4, 5/3) only for m = 6, the total dimension of the
real symmetric space, which is incompatible with a nonzero phase; for the
Hermitian space the same counting gives (1, 8/7, 4/3). The Z3 eigenvalues have
phases 0, +-2 pi/3, and delta/(2 pi/3) = 0.106, 0.048, 0.024 for the three
Koide phases, not integers. Neither the amplitude rule nor the phases therefore
follow from the Z3 representation structure
(`examples/z3_representation_counting.rs`). The m = 6 reading is in fact
excluded: a real symmetric circulant has eigenvalues a+2c, a-c, a-c, so two
of the square roots coincide exactly (verified to 1e-15), and the observed
triples are non-degenerate. A complex hopping is required, which places the
mass matrix in the Hermitian space whose invariant subspace has dimension 3.

The second interpolating form, rho^2 = (n+1/n)/2, fares no better under a
variational test. Writing the two conjugate isotypic directions as q = e^s,
p = e^{-s} (normalisation q p = 1) gives the equipartition amplitude
rho^2 = cosh(2s), whose unconstrained minimum is exactly 1 at s = 0 for every
n: the values 1, 5/4, 5/3 appear only when q/p = n is imposed by hand, so the
sector index is an input. The same configuration has relative angle
theta = atan(1/n) = 0.785, 0.464, 0.322 against the measured phases 0.222,
0.100, 0.051 - off by factors 3.5, 4.6 and 6.3
(`examples/am_gm_equipartition.rs`). The
dimension reading belongs to the 5/(6-n) form; the other interpolating form,
rho^2 = (n+1/n)/2, is the arithmetic mean of n and 1/n, equally simple and
equally consistent with the data, so the geometric interpretation is not forced
either.

### The 6-mode route does not derive the rule

A generic Z3-invariant two-orbital six-mode Hamiltonian has 12 real parameters
(a 2x2 Hermitian on-site block, four real, plus a 2x2 complex hopping, eight
real); the three Q values impose three conditions, leaving a nine-parameter
family, so matching them is not evidence for any particular structure. The
simplest one-coupling case, H = (P + P^dag) x I_2 + r sigma_z with masses
lambda^2, is overdetermined by two: scanning its single parameter, no three
3-multisets of the six masses come closer than 1.8% (max) to (2/3, 3/4, 8/9).
Adding the Z3 flux phi as a second parameter reaches 1.4e-3 max but still misses
the lepton value by 1.3e-4, thirteen times its 1e-5 precision; and tuning r so
that some triple has Q = 2/3 exactly predicts a phase delta = 0.1975 against the
measured 2/9, 11% off (`examples/d3_six_mode_test.rs`). The simplest six-mode
structures therefore do not reproduce even the lepton sector's two numbers.

## Layer 3: dynamics and simulations (falsifications, not support)

- The 3D FN+Z3 simulations do not reach coexistence: at N=64 H falls to 0.788
  with Z3=0.607 but the field is under-resolved; at N=96 and N=128, H and
  resolution can pass at t=6.0 while Z3 lags (0.285) and drift fails; longer
  runs worsen H (t=9: H natively 0.510). At fixed physical time the Z3 order
  scales as N^-2.91 (R^2 = 0.9996 over the five points N = 64/96/128/144/192 at
  t = 1.5; N^-2.58 over N = 96/128 at t = 6.0) while H moves towards 1, so the
  Z3 signal has no demonstrated continuum limit: the extrapolations are 0.0096
  at N = 256 and 0.0013 at N = 512, and neither N = 128 nor N = 144 reaches
  Z3 = 0.5 inside the t = 1.5 window. That window is the caveat: at N = 96 the
  same seed gives Z3 = 0.172, 0.334, 0.599 at t = 1.5, 3, 6, and the N-decay
  softens from -2.91 to -2.58 between t = 1.5 and t = 6 - the signature of a
  slow ordering transient. At N = 128 the same runs give Z3 = 0.073235,
  0.145548 and 0.284742 at t = 1.5, 3 and 6 with H = 0.999998, 0.999991 and
  0.999932, so Z3 ~ t^0.98 while the topology is intact: the field orders,
  and the ordering time scales as N^2.9. The negative is therefore established
  for early times only; the late-time exponent is unmeasured. The fifth point is an out-of-sample
  test, predicted from the four-point law before the run: 0.02287 expected,
  0.02175 measured (-4.9%), inside the pre-registered band. The fourth point is a check, not a
  refit in search of a better answer: the three-point law predicted
  Z3(144) = 0.05308 against the observed 0.05150, a 3.0% miss, and the
  pairwise exponents steepen (-2.77, -2.97, -2.99)
  (`examples/hopfion_z3_resolution_scaling.rs`,
  `examples/hopfion_z3_resolution_refit.rs`). A scale-split control rules out the
  possibility that the site-averaged estimator is resolving lattice noise
  (`examples/z3_scale_split.rs`): block-averaging on the same physical scale
  changes Z3 by <3% at both N=64 and N=96, while the order at that scale still
  drops by a factor 3.07 between the grids, the same factor as the native
  values. The resolution dependence is therefore in the field at scales up to
  6% of the box, not in the measurement. A weighting control
  (`examples/z3_weighting_test.rs`) rules out the last alternative: the
  unweighted coherence falls 0.371 -> 0.110 (ratio 0.296) alongside the weighted
  0.528 -> 0.172, so the phase field itself broadens; the rho^2 weighting does
  not carry the loss (the weighted value is 1.42-1.57x the unweighted), and the
  anti-aligned weight fraction doubles (0.188 -> 0.391). A seed-class control
  (`examples/z3_seed_class.rs`) closes the closure note's fourth reopening
  mechanism: the mirror seed is identical by symmetry and a random-phase seed
  gives a ratio of 0.3260 against 0.3258, within 1.1%. A box-size scan at
  matched spacing (`examples/z3_seed_class.rs 192 3000 base 20`, `dx = 0.104`)
  gives Z3 = 0.192257 against 0.172071 at N = 96/L = 10: doubling the box
  raises Z3 by 11.7%, a 10% systematic rather than the cause of the decay, and
  at that slope a 4x box would still reach only 0.215. The nine controls are
  consolidated in `paper/z3_negative_closure.md`, which states the surviving
  claim and the four specific mechanisms that would reopen it. Three are now
  settled from the data in hand: the seed class is universal, the box size is
  closed for a doubling (11.7% systematic), and a different order parameter is
  partly answered because the resolution-stable measure (the Hopf charge) is
  quantized while the non-quantized defect density falls with Z3. A dynamics
  with a conserved phase charge is the one open path. The t = 1.5 residuals
  converge at different orders (`examples/hopfion_resolution_convergence.rs`):
  1 - H as roughly N^-15 (not a power law; the pairwise slopes are -17.2 and
  -11.9), Z3 as N^-2.91 over N = 64..192 (five points), force_rms as N^-2.59 and max_bond only near N^-1.98,
  saturating between the last two steps. The fitted thresholds need N ~ 109
  for force <= 0.01 and N ~ 99 for bond <= 0.5, both met at N = 128; the
  remaining N = 128 failure is the Z3 order, not a force or bond resolution
  deficit. Claims 14b/15 remain UNVERIFIED or FALSIFIED; the evidence chain is
  Rust-reproduced.
- The scale-stationary Hopfion candidate is a saddle: independent tangent
  Lanczos gives min eigenvalue -5.799300 (recorded -5.799863) at N=64, and the
  analytic H=1 field gives -2.59755 (claim 14e recorded -2.600799). No stable
  Hopfion is exhibited. A nonlinear check confirms the meaning of that
  eigenvalue: with the Ritz vector extracted and the field displaced along it,
  the total energy is a maximum at the candidate, symmetric in sign,
  E(eps) - E(0) = -5.19e-4 at eps = 0.02 and -8.30e-3 at eps = 0.08, and
  2 dE/eps^2 = -2.595 matches the Ritz value -2.596. The negative mode is a real
  descent direction of the energy, not an artifact of the quadratic form, and
  no nearby minimum appears up to eps = 0.08 (the drop is 2.3e-5 of E)
  (`examples/hopfion_saddle_profile.rs`). A second negative mode sits at
  -2.450. Launching the tangential gradient flow from the displaced field
  (eps = 0.02 along the negative mode) lowers the energy monotonically from
  361.66 to 359.93 over 400 steps (0.5%) while the Hopf charge is conserved to
  1e-5, and a control run without the displacement follows within 4e-6
  relative (`examples/hopfion_saddle_flow.rs`). The saddle is shallow enough
  that the unstable mode does not produce a distinct endpoint at this
  timescale: the flow is dominated by uniform relaxation, not by the
  instability. The earlier sign error in this example (a flow that climbed the
  gradient) was caught by the energy rising with step number and fixed.
  Extending the run to 2000 steps settles the qualitative question: the energy
  falls monotonically to 353.58 (2.2%) with no plateau, the perturbed run drops
  progressively below the control (by 0.093 at step 2000) and its Hopf charge
  decays from 0.99999 to 0.99867 while the control stays at 0.999999; Z3 stays
  at zero. That is the Derrick behaviour - no stable soliton, slow
  delocalization - rather than a transition to another soliton.
- The dynamical Z3 order does not carry a flavour phase. Under the mu = 20
  tangential flow the order parameter grows steadily from 0 to 0.193 in 2000
  steps while its phase stays at zero within 2.2e-6; none of 2/9, 1/10, 2/39 is
  selected (`examples/hopfion_z3_phase.rs`). The flavour phases have no
  counterpart in this field dynamics. That rotation test was vacuous: the analytic
  seed has a = b = 0, so the transverse phase is undefined and rotating it
  changes nothing. With a non-zero transverse component the potential
  V = mu rho^2 (1 - cos 3 phi) is explicitly U(1)-breaking, with minima at
  phi = 0, 2 pi/3, 4 pi/3; the Koide phase 2/9 costs 1.07e3 relative to the
  vacuum, and pi/6 costs 2.5e3 (`examples/hopfion_phase_landscape.rs`). The
  flow's phase-lock at zero is therefore vacuum alignment, and the dynamics
  selects 0 or +-2 pi/3, not the flavour phases. A linear transverse
  tilt cannot change that: deforming the potential to
  V = mu rho^2 (1 - cos 3 phi) - c rho cos phi and scanning c over [-120, 120]
  (2401 values), the minima stay at 0 or near +-pi and none lands within 2e-3
  of 2/9; the tilt that balances the cubic at 2/9 (c = -84.2) makes 2/9 a
  maximum (`examples/hopfion_phase_tilt.rs`). A background field can place the
  vacuum at any chosen phase, but that is an input, not a prediction. Principled deformation
  families fare no better: simulating vacuum selection for a charge-n cosine
  (two parameters), a tilt scaling as n (one) and Z_(3m) potentials (one
  integer) leaves best simultaneous deviations of 4.0% (over
  b in [-20,20]), 0.22 rad and 3.5% respectively, while weighting the breaking
  term by the amplitude rule, b rho^2(n), reaches only 9.7%, and a phase-current term is a
  total derivative on a periodic box (integral 2.5e-16) so it cannot shift a
  uniform vacuum. In the large-|b| limit the charge-n cosine dominates and the
  vacua approach (psi + 2 pi k)/n, so one psi would need 2/9, 1/5 and 2/13 to be
  congruent mod 2 pi; they are not (differences 1/45 and 3/65). Quantised
  mechanisms are excluded as well: a holonomy or anomaly angle is 2 pi p/q, so
  the phases would need delta/(2 pi) rational. For 2/9, 1/10 and 2/39 the best
  p/q with q <= 50 misses by 2.2e-3, 2.6e-2 and 5.1e-2 rad; exactly, they are
  irrational multiples of 2 pi. Only a continuous potential minimum can yield
  these values, and the natural potentials tested do not. A two-field variant, with the
  phase set by a secondary field whose sigma0^2 is fixed by the amplitude rule,
  also fails: the exact reduction gives harmonics 1, 2, 3 with tied
  coefficients, and scanning the three shared parameters leaves a best
  simultaneous deviation of 3.0% (-0.205, +0.061, +0.079 against 0.222, 0.100,
  0.051), confirmed by a full 2D grid. The obstruction is structural: the tilt
  b_n = lambda(v^2 - rho_n^2) would need the ratios 4.33 : 1.95 : 1, but
  matching the first forces v^2 = 1.867, which gives 1.41 for the second
  (`examples/phase_two_field.rs`)
  (`examples/phase_mechanism_scan.rs`). Reproducing 2/9, 1/10 and 2/39 would
  need per-sector or higher-harmonic parameters, i.e. fitting rather than a
  principle.
- The widened Guerra-Morato trial does not re-select the Gaussian: dense
  Newton stalls at K=2 with J - bank = -1.74e-5 and a negative Hessian mode;
  K=4/K=6 stall above the bank (claim 59, UNVERIFIED structurally).

## What a unified theory would still have to derive

1. **Q(n) itself.** The rule is a three-point interpolation with no dynamics.
   A derivation must produce 10/(6-n) from a d=3 structure, not fit it.
2. **The phase rules** delta = 2/9, 1/10, 2/39. The repository has three
   separate d=3 constructions and no single natural rule (a rational
   interpolant exists but is not d=3-natural).
3. **Scale.** Not an obstruction: Q and the phase are RGE-stable (lepton drift
   4e-6 and 1.6e-5 over 32 e-folds; down-type rule error -0.6% to -0.2% at
   2 GeV and -0.26% at M_Z), so the rule is not tied to the electroweak scale.
   What does need explaining is the pole-versus-MS-bar split of the lepton
   numbers (1e-5 at the pole, 0.35% at M_Z).
4. **The gauge sector.** The WZW hosts cannot embed the Standard Model gauge
   algebra (c > 12, three weight-one currents vs twelve); a decoupled product
   supplies current algebra only. The matter content is not derived.
5. **Dynamics.** No simulation in this repository produces a stable,
  coexistence-satisfying soliton; the variational selection is a saddle.

## Epistemic verdict

The exact algebra and the WZW realizability results are publishable as
mathematics. The Q(n) values 2/3, 3/4, 8/9 are a genuine numerical lead: one
parameter-free rule reproduces all six amplitude and phase values inside their
measurement windows for every sourced uncertainty set (0.0-1.9 sigma) and is
robust to the lepton scheme. The earlier "unique
among 2.8 million rational functions" framing is withdrawn as evidence - the
count reflects the rationality of the targets, and at the measurement precision
a third of 1-sigma draws admit such a rule (`paper/d3_joint_null_audit.md`).
Only the lepton phase is pinned at the data's precision: 2/9 is the unique
denominator-200 rational inside 2 sigma, while 1/10 has 7 compatible
alternatives at 1 sigma within denominator 50 (111 within 200) and 2/39 sits
at 1.47 sigma; the up amplitude (5/3) is likewise at 1.90 sigma and reaches
2 sigma if the m_t half-width falls below 1.0%
(`examples/d3_phase_precision_audit.rs`, `examples/d3_amplitude_precision_audit.rs`,
`examples/d3_pdg_uncertainty_audit.rs`). Under the recorded Huang-Zhou widths the
same counts multiply (32 and 4), so wider uncertainties keep the agreement but
weaken the selection. Three points do not determine the
functional form, the phases are not a single rule of n, and none of it is
derived. The gauge companions do not survive a precision comparison (3/13 is
11.3 sigma from the measured sin^2 theta_W). The dynamical sector falsifies
the concrete models tested: the pure-FN field is a saddle whose gradient flow
drops 2.2% in 2000 steps with no plateau, its Z3 order is phase-locked at zero,
and at fixed time the 3D Z3 order scales as N^-2.87 while the force and bond
thresholds are already met at N = 128, so the coexistence signal has no
demonstrated continuum limit and the dynamics does not generate the flavour
phases. A unified theory of physics is **not established**
here; what exists is a precisely delimited programme with one sharp numerical
target and a set of exact results it must eventually explain.

The failures above share one structural cause. The pattern spans three sectors
that the model treats as independent fields: nothing in the d=3 structure acts
on the flavour index, the site permutation is a symmetry of each sector's mass
matrix separately, and the sectors share no couplings. A cross-sector rule
relating the lepton, down and up triples therefore cannot be derived from this
model at all - it would require a symmetry or a dynamical attractor linking the
sectors, and the model supplies neither. That is why the dynamical, operatorial,
representation and variational routes each fail at the same place: they can
constrain one sector, not relate three.

A cross-sector test refines this. A single family-symmetric operator
M = I_f x A + T x B (T the family 3-cycle) has the three Z3 family modes
M_k = A + omega^k B, so the three sectors are its Fourier modes. With A and B
both circulants (six real shape parameters) it reproduces all three amplitudes
and all three phases exactly (residual 9.5e-14): the pattern *is* compatible
with a Z3 family symmetry. But six parameters for six numbers is a
re-parametrisation, and the natural reductions fail: B = bI (four parameters)
leaves a 9.0% error, and aligning b and d to the common phase -2 pi/3 with c
real (three parameters) leaves a residual of 2.49. The structure can be imposed
after the fact; it does not predict
(`examples/family_symmetry_operator.rs`, `...2.rs`, `...3.rs`). A five-parameter
reduction, letting b and d share a phase and leaving c free, reaches only a
0.4-0.6% error on the amplitudes - within the quark precision but 400 times the
lepton's 1e-5 - so the shared phase seen in the six-parameter solution is
accidental and the exact embedding really does use six parameters for six
numbers (`examples/family_symmetry_operator4.rs`). Natural reductions of the six-parameter
operator all fail: b = d leaves a 23% amplitude error, c = d 4.1%, b = c 3.0%,
and a single shared complex coupling b = c = d (two parameters) 83%
(`examples/family_symmetry_operator5.rs`). The exact embedding needs six
parameters for six numbers, and no natural degeneracy restores predictivity. The embedding is unique up to
discrete choices: with a fixed mode assignment and phase orientation the
optimiser converges to a single parameter set, and the apparent multiplicity in
a broad search comes from complex conjugation and mode relabelling
(`examples/family_symmetry_degeneracy.rs`). The data therefore fix the six
couplings once the family structure is assumed - but six couplings for six
numbers is still a re-parametrisation.

A minimal family-breaking sector cannot generate those couplings. Three complex
fields with the Z3-invariant potential V = sum_i(-mu_i^2 |chi_i|^2 +
lambda |chi_i|^4) + kappa Re(chi_1 chi_2 chi_3) have VEV phases summing to 0 or
pi; numerical minimisation for four parameter sets gives 0, 2 pi, pi and 0. The
couplings required by the exact family fit have phase sum -4.414, i.e. 1.869
mod 2 pi (4.414 under conjugation), neither 0 nor pi. The minimal sector is
therefore excluded, and a richer potential would need extra terms, i.e. more
parameters (`examples/family_breaking_sector.rs`).

How many phase-breaking terms would be needed was then computed exactly: at the
required VEVs the stationarity conditions are linear in the parameters, and
with kappa = 0 the phases are flat, so a trivial solution always exists.
Requiring kappa != 0: one added term gives no stationary point (best residual
0.32-0.44 against a gradient scale of 3.07); two terms give rank 6 with nullity
0, so the only stationary point is the trivial one; three terms admit a
stationary point for 10 of 20 combinations, but the Hessian at the target has a
negative eigenvalue (-1.91), i.e. a saddle; four terms (eight parameters) admit
a local minimum for one combination (Re(chi1^2 chi2*), Re(chi1 chi2*),
Re(chi1^2 chi3*), Re(chi1 chi2^2)) with smallest Hessian eigenvalue +0.024. A
genuine minimum therefore needs four phase-breaking terms, i.e. eight parameters
for six observables (`examples/family_phase_terms.rs`).

Discrete-charge flavons do not close the gap either. Scanning single-flavon
assignments b = Phi^q1, c = Phi^q2, d = Phi^q3 (with conjugates) over charges in
[-5,5] and fitting |Phi| and arg Phi leaves a best residual of 3.2e-2 at
q = (-2,-3,-5), with errors of 5-10%. A two-flavon model built on the b,d
near-alignment (b = Phi1^p, d = Phi1^r, c = Phi2^q) does better but still fails:
the best charges p = 5, r = 11 give |Phi1| = 0.952 and residual 1.4e-4, with b
off by 0.19% in modulus and 0.012 rad in phase - about a thousand times the
lepton precision. Discrete charges therefore do not reduce the effective count
below eight (`examples/family_charge_flavon.rs`).

Charges fixed by the Z3 family symmetry do not fix the couplings either. With
field charges i_j and flavon charges (q1,q2), the allowed exponents satisfy
p q1 + r q2 + i_j = 0 (mod 3), so the symmetry fixes them only modulo 3:
enumerating all allowed assignments gives 5832 cases. Solving each for the two
flavon VEVs by linear least squares, the best (flavon charges (0,1), field
charges [1,0,1], exponents [(1,2),(1,0),(2,2)]) misses the required couplings by
3.3% in modulus and 0.055 rad in phase - thousands of times the lepton
precision. Symmetry-fixed charges therefore do not produce the couplings
(`examples/family_two_flavon_charges.rs`).

A fully specified SU(3) family model with a single spurion is excluded before
any minimum analysis. With one spurion chi and one Yukawa per sector, each
sector's mass matrix is M_s = y_s chi, so the eigenvalues scale with y_s and
every scale-invariant shape - Q, delta, rho^2 - is shared. Numerically a
deterministic Hermitian spurion gives Q = 0.4825 and delta = 0.5337 for Yukawas
1, 0.5 and 0.1 alike, while the data require Q = 2/3, 3/4, 8/9 (spread 0.222)
and delta = 2/9, 1/10, 2/39 (spread 0.171). The single-spurion prediction
therefore misses the three required shapes by up to 0.41 in Q and 0.48 in
delta. An SU(3) family symmetry can only work if the sectors receive different
spurion combinations, i.e. more than one spurion, which returns to the
parameter barrier (`examples/su3_single_spurion.rs`).

A d=3 dynamical spectrum does not produce the shapes either. For three sites
with two orbitals each, a translation-invariant single-particle Hamiltonian has
momentum modes k = 0, 2 pi/3, 4 pi/3, and a free-fermion ground state fills them
integrally: M = (1/3) sum_k n_k e^{i k (i-j)} with n_k in {0,1,2}. Enumerating
the fillings gives a discrete Koide spectrum Q in {1/3, 0.36, 0.375, 0.5, 0.556,
1} and delta in {0, 0.262, 0.524, 1.047}, which does not contain the required
(2/3, 3/4, 8/9) or (2/9, 1/10, 2/39); the closest approach is 0.11 in Q. A
single-particle sector is a pure state with rho^2 = 2 (Q = 1) at any interaction
strength, so it cannot give any of the three shapes. Interactions make rho^2
continuous, but only at the cost of a per-sector coupling or filling
assignment, which returns to the parameter barrier
(`examples/d3_dynamical_spectrum.rs`).

The interacting 3-site/6-mode Hubbard model was solved by exact diagonalisation
(6, 21 and 56 Fock states for N = 1,2,3) with a flux and a Hubbard U. The
site-density-matrix shape varies continuously with U and phi (rho^2 from 0.03
to 1.8 at N = 2,3), so individual target values are attainable, but a single
(U, phi) cannot reproduce the triple: N = 1 is a pure state with rho^2 = 2 at
every coupling, and the best simultaneous fit (phi = 2 pi/3, U = 4) leaves a
residual of 0.28 with rho^2 = 0.785, 1.327 and 2.000 against the required 1,
1.25 and 1.667 (deviations 21%, 6% and 20%) and phases of the wrong sign and
size. Per-sector tuning of U or the filling would fit each shape separately,
which is the parameter barrier again (`examples/hubbard_koide.rs`).

A two-spurion SU(3) model (chi in the 3bar, eta in the 6, M = eta + r S(chi chi))
does not work either. With the group-fixed alignment chi = (1,1,1), so that
S(chi chi) = J is rank one, the mass matrix is a rank-one perturbation of a
fixed eta spectrum. For five eta spectra [(1,2,4), (1,2,3), (1,1,2), (1,4,9),
(2,3,5)] the shape curve (Q(r), delta(r)) stays at Q ~ 0.35-0.45 and never
approaches the targets: the closest distances in the (Q, delta) plane are
0.39-0.72. The obstruction is structural - a rank-one perturbation gives spiky
spectra with Q < 1/2, while Q = 2/3, 3/4, 8/9 need nearly equal masses. A
circulant alignment instead gives a line at fixed delta, and the three targets
have different deltas, so that fails too
(`examples/su3_two_spurion.rs`).

The Koide phases do arise as monodromy exponents in the minimal hosts, but
non-uniquely. In SU(2)_2338, with h_j = j(j+1)/2340, the combinations
h_a + h_b - h_c equal 2/9, 1/10 and 2/39 in 2929, 3374 and 3918 triples
respectively (smallest doubled-spin examples J = (30,33,5), (22,22,10) and
(13,16,1)). In SU(7)_1163, enumerating primaries with Dynkin labels up to 3
(4096 representations, max h = 0.179), the counts are 6.3e5, 5.3e7 and 6.6e7.
The phases are therefore consistent with both hosts, but the hosts do not
select them: a derivation would need a unique triple or a principle fixing it
(`examples/wzw_monodromy_phases.rs`, `examples/su7_monodromy_phases.rs`).

A non-rank-one variant of the two-spurion arrangement does not exist in this
form. With chi in the 3bar, the 6 spurion built from it is
S(chi chi)_ij = chi_i chi_j, an outer product and therefore rank one for every
alignment, the (1, omega, omega^2) alignment included; its eigenvalues are
(0, 3, 0). With eta a Hermitian circulant and M(r) = eta + r S(chi chi), the
shape curve stays at Q ~ 0.39-0.43 for four eta alignments, with closest
distances 0.24-0.50 from the required points, and as r grows it approaches the
rank-one spectrum (0,3,0), so it cannot reach Q > 2/3. There is no candidate
minimum at which to run the rank/nullity or Hessian analysis
(`examples/su3_circulant_spurion.rs`).

A selection principle inside the algebra was tested and fails. Requiring the
three phases to be the three crossed exponents of one four-point function fixes
the weights to h = (59/780, 16/117, 29/180), i.e. Casimirs 88.5, 160 and 188.5
in SU(7)_1163. SU(7) Casimirs have fractional parts only in {0, 3/14, 5/14,
3/7} (from (1/2)(integer - s^2/7) with s = sum of Dynkin labels), never 1/2, so
88.5 and 188.5 are unachievable: enumerating 117,649 representations gives zero
exact matches for them (closest deviation exactly 1/14) and 82 matches for 160.
The phases are therefore not the crossed exponents of a single correlator
(`examples/su7_crossed_exponents.rs`).

A fusion-channel selection does not single the phases out either. Requiring
c to appear in the fusion a x b for SU(2)_2338 reduces the realizing triples
only from 2929 to 2517, 3374 to 2895 and 3918 to 3414 - about 13%, leaving
thousands. The same applies at SU(7)_1163, where the level is far above the
labels so the fusion rules are the classical tensor products with large
multiplicities (`examples/su2_fusion_selection.rs`).

An anomaly-constrained gauged family symmetry is incompatible with the Koide
structure. For a U(1)_F acting on the three generations the cancellation
conditions sum q_i = 0 and sum q_i^3 = 0 have only the solutions (a, -a, 0) up
to permutation (73 triples with |q| <= 12, all of that form). A mass-matrix
entry M_ij is then allowed only if q_i + q_j + s = 0 for some spurion charge s,
so a single spurion gives at most three nonzero entries and never a circulant.
For s = 0 the matrix is [[0,m,0],[m,0,0],[0,0,n]], whose masses (m^2, m^2, n^2)
contain a degenerate pair; Q can be tuned to 2/3 (n/m = 8.24) but the spectrum
stays degenerate, while the Koide triple requires three distinct masses and a
nonzero phase. More spurions would reintroduce one parameter per entry
(`examples/anomaly_family_charges.rs`).

A non-Abelian family symmetry removes the Abelian obstruction but restores the
parameter barrier. With SU(2)_F and the generations in 2 + 1 the allowed mass
matrix is M = [[m1,0,v],[0,m1,0],[v*,0,m3]], whose spectrum is non-degenerate
for v != 0. Scanning (m1/m3, |v|/m3) gives Q in [1/3, 0.998] and |delta| up to
1.047, and all three required shapes are reachable (closest grid distances
0.035, 0.007 and 0.012, limited only by the grid). The structure therefore fits
each sector, but with two shape parameters per sector against two shape
observables, so the fit is a re-parametrisation and there is no rank
deficiency to exploit. The Abelian case was excluded because anomaly
cancellation forced degenerate spectra; the non-Abelian case avoids degeneracy
but costs exactly as many parameters as it explains
(`examples/su2_family_mass_structure.rs`).

SU(3)_F with generations in the 3 and a single adjoint spurion is excluded. A
mass matrix built from one Hermitian traceless Phi is a polynomial in Phi,
M = aI + b Phi + c Phi^2, so the masses are m_i = a + b lambda_i + c lambda_i^2
on a traceless spectrum lambda = r(cos phi, cos(phi+2pi/3), cos(phi+4pi/3)).
Scanning the three shape parameters (phi, b r/a, c r^2/a) gives Q only in
[1/3, 0.502]: the structure caps Q below the required 2/3, and the closest
distances to the three targets are 0.288, 0.374 and 0.514. A single adjoint
spurion therefore cannot produce the Koide shapes
(`examples/su3_adjoint_spurion.rs`).

The two-spurion SU(3)_F structure (adjoint Phi plus 3bar chi,
M = aI + b Phi + c Phi^2 + i e A with A the antisymmetric matrix built from
chi) is flexible enough to fit all three shapes. A Monte Carlo scan reaches Q
in [1/3, 0.851], and local refinement brings the distance to each target to
0.0001, 0.0001 and 0.0024 for 2/9, 1/10 and 2/39. The structure therefore fits,
but it carries six shape parameters per sector (the two eigenvalues of Phi and
a, b, c, e) against two observables, so the map is locally rank 2, the fit is a
re-parametrisation with four free parameters, and there is no prediction
(`examples/su3_two_spurion_adjoint.rs`).

A potential can fix the spurion VEVs but not the shape. The two-spurion adjoint
mass matrix has four per-sector couplings (a, b, c, e), and the shape
(Q, delta) depends on only two combinations of them: the Jacobian
d(Q, delta)/d(a,b,c,e) has rank 2 (largest 2x2 minor 7.2e-2), so two directions
are flat, the overall scale being one of them. A single potential can fix the
shared VEVs Phi and chi, but those enter every sector identically, while the
Yukawa couplings are per-sector and remain free. The shape therefore still costs
two parameters per sector against two observables, exactly as in the
SU(2)_F 2+1 case, and fixing the VEVs dynamically does not reduce that count
(`examples/su3_two_spurion_potential.rs`).

A coupling-fixing dynamics hits the same wall in a sharper form. If the
per-sector Yukawas are VEVs of coupling fields, a Z3-symmetric potential has a
minimum of the form (a, -b, a): the symmetry forces the first and third sectors
to be equal, so at most two distinct shapes can appear, while the data need
three. Numerically the minimum is (1.004, -1.088, 1.004) and the two equal
sectors give Q = 0.350, delta = 0.322. Explicit breaking of the family symmetry
is therefore required, which costs one parameter per independent coupling -
twelve in all for six observables. The rank/nullity analysis at a shape-fitting
point is unchanged (two combinations of four couplings per sector), so the
couplings are fitted, not derived
(`examples/coupling_vev_dynamics.rs`).

A breaking sector that sets the scales and the shapes together was tested and
excluded. Taking the sector mass matrix to be M_s = a_s I + Phi, with a shared
adjoint spectrum and a_s the observed sector scale, the shape is a function of
lambda/a_s alone, so two shared parameters would predict six observables. The
best fit gives Q = 0.476, 0.434 and 0.335 against the required 0.667, 0.750 and
0.889 (worst error 0.554): the construction predicts Q *decreasing* with the
sector scale, while the data *increase* (2/3 -> 3/4 -> 8/9). It is therefore
excluded and cannot be the common source of the scales and the shapes
(`examples/scales_predict_shapes.rs`).

The scale-driven construction cannot be repaired by a sign flip or a
permutation. For M_s = a_s I + Phi with a traceless spectrum the sqrt-masses are
a_s + lambda_i, and the Koide quotient is exactly
Q = 1/3 + (sum lambda_i^2)/(9 a_s^2) - verified to 1e-16 for both signs. This is
a monotone decreasing function of the sector scale for every lambda, and
changing the sign or permuting the spectrum leaves sum lambda_i^2 unchanged
(permutation invariance verified). The best possible fit, with the single
constant C = sum lambda^2 / 9, gives Q = 0.757, 0.634 and 0.339 against the
required 0.667, 0.750 and 0.889 (worst error 0.55). The observed trend is
increasing, so the construction is structurally excluded rather than misfitted
(`examples/scales_predict_shapes_signs.rs`).

A non-linear shape-scale map does not help. For M_s = a_s exp(Phi/a_s) the
sqrt-masses are a_s exp(lambda_i/a_s); the common factor a_s cancels from both
Q and delta, so the map is the scale-free exp(lambda_i/a_s). Scanning the shared
traceless spectrum gives a best worst-error of 0.40, with Q = 0.9999, 0.9997 and
0.4896 against the required 0.667, 0.750 and 0.889, and delta = 0, 0 and 0.021
against 0.222, 0.100 and 0.051. The best fit drives the first two sectors to
near-degenerate masses and the third far below - the wrong pattern in both Q
and delta - so the exponential map is excluded
(`examples/scales_predict_shapes_exp.rs`).

An off-diagonal shared spurion does not help either. With the sector scale
entering through a fixed projector P = u u^dag (u = (1,1,1)/sqrt 3) and an
off-diagonal spurion, M_s = c I + a_s P + Phi, the sqrt-masses are no longer
a_s + lambda_i and the linear identity does not apply. A 400,000-point scan over
the four spurion parameters gives a best worst-error of 0.408, with Q = 0.4365,
0.4366 and 0.4885 against the required 0.6667, 0.7500 and 0.8889. The Q values
stay below 1/2 and the trend is essentially flat, so the off-diagonal
construction is excluded as well
(`examples/scales_predict_shapes_offdiag.rs`).

The Koide shapes are not infrared fixed points of the family-coupling RG flow.
For a Hermitian mass matrix the one-loop RGE is a function of M, so the
eigenvectors are fixed and the eigenvalues obey
dm_i/dt = (3/2) m_i^3/(16 pi^2) plus universal terms that cancel from the shape.
Toward the infrared the cubic term acts most strongly on the largest mass, so
the masses equalise: eight runs from random initial triples give
Q = 0.334-0.382 (approaching 1/3), against the required 2/3, 3/4 and 8/9, and
the phase wanders over 0.53-0.99 instead of converging to 2/9, 1/10, 2/39. The
Koide points are therefore not attractors of this flow
(`examples/rg_shape_attractor.rs`).

A systematic search over low-parameter operators and a quantisation check both
fail. In the four-parameter family
M_s = diag(1,x,y) + lambda_s u u^dag with u = (1, e^{i theta}, e^{i phi})/sqrt3,
a 300,000-point scan leaves a best worst-shape error of 0.26, so no point
reproduces the three shapes. Quantisation alternatives are excluded too: flux
quantisation gives phases that are rational multiples of 2 pi, and the observed
phases have delta/(2 pi) = 0.035368, 0.015915 and 0.008162, whose best p/q with
q <= 200 miss by 8.9e-5, 2.6e-4 and 2.0e-4 rad - orders of magnitude above the
lepton precision. Instanton-induced scales would require the log ratios
(0, 0.1725, 2.120) to be small-integer multiples of one action, but their ratio
is 12.29. Neither route fixes the couplings
(`examples/lowparam_operator_search.rs`).

A search for low-degree integer relations among the six numbers finds only the
relations implied by the near-rational values. Counting degree-one relations
a1 v1 + a2 v2 + a3 v3 = integer with |a| <= 12 gives, at the lepton tolerance
1e-5, 2 hits for the Q values (null mean 0.2) and 6 for the phases (null mean
0.4); at 1e-3 the counts are 74 and 62 against nulls of 31. The specific
relation Q1 + Q2 + Q3 = 83/36, implied by the rational triple, holds only to
3.3e-3, the quark precision. The pairwise differences have irrational-looking
ratios (Q 1.714, phases 2.536). The excess over the null reflects proximity to
small rationals, not a new algebraic law, and no low-degree relation holds
jointly at lepton precision
(`examples/algebraic_relations.rs`).

A two-Higgs-doublet/SUSY completion does not constrain the Koide shape. In a 2HDM
the charged-lepton masses are y_i v cos(beta)/sqrt2, a common factor, so Q is
independent of tan(beta): scanning tan(beta) from 1 to 50 leaves Q unchanged to
2.2e-16. A partner matrix related to the charged-lepton matrix by a common
factor - the natural joint constraint in a two-doublet completion - has exactly
the same shape, so it predicts Q = 2/3 for the partner; the only experimental
partner, the neutrino sector, has Q = 0.5857 (normal ordering, m1 = 0), a
difference of 0.081. The 2HDM partner route is therefore excluded rather than
constraining (`examples/thdm_shape_constraint.rs`).

The modular S matrix of the host does not supply the phases either. The
implementation is validated two ways: it reproduces the closed-form SU(2)_1
matrix (1/sqrt2, 1/sqrt2, -1/sqrt2) and its Verlinde coefficients for SU(3)_3
are integers to 1e-15 with a unit row norm. For SU(7)_1163 a first pass over
low-lying representations is unusable: there the Weyl sum is a high-order
alternating difference, |S| ~ 1e-24, at the double-precision cancellation
floor, so those phases are noise. Over 2000 generic representations (labels
uniform in 0..200) the entries have median |S| = 8.1e-9, sixteen orders above
the floor. No entry for any of the three canonical witnesses lies within 1e-4
rad of 2/9, 1/10 or 2/39 (0 hits, uniform-null expectation 0.06). Since a
global S phase is unphysical, the invariant test aligns all three witness
phases with one common shift: the best residual is 0.033 rad, against an
empirical null over 200 random target triples with median 0.043 rad and 5th
percentile 0.011 rad, and 75 of 200 random triples match at least as well. The
closest approach to 2/9 falls from 5.4e-2 rad at 100 representations to 6.3e-4
rad at 1600 - the look-elsewhere growth, not a signal. Exactly, no match is
possible at all: every S entry is algebraic (a Weyl sum of roots of unity times
i^m/((k+N)^((N-1)/2) sqrt N)), so S/|S| is algebraic, while e^(i delta) is
transcendental for every algebraic delta != 0 by Lindemann-Weierstrass; an S
phase therefore can never equal 2/9, 1/10 or 2/39. The S matrix is excluded as
the origin of the phases (`examples/su7_modular_s_matrix.rs`).

Quantum dimensions and fusion multiplicities do not supply the quotients either,
and here the exclusion is exact rather than numerical. The sine-product formula
d_lambda = prod [m_ij]_q/[j-i]_q reproduces S_{0 lambda}/S_{00} to 8e-16 at
three small levels. In SU(7)_1163 the witness dimensions are 1.1365e11,
4.0724e8 and 4.5687e5, within 1e-3 of their classical integer dimensions
(1.1416e11, 4.0809e8, 4.5738e5) - the near-rationality that makes a tolerance
scan misleading. Every d_lambda lies in Q(zeta_2340), whose rational elements
are Q itself, so rationality is decidable by Galois invariance under
sigma_a: sin(pi n/M) -> sin(pi a n/M). Over 18,564 representations and three
witnesses (55,692 ratios and products) no non-trivial ratio or product is
Galois-invariant: 0 rational ratios, 0 rational products, and only 4 ratios
equal to 1 (two identities and two conjugate pairs; the conjugate of the first
witness lies outside the pool). The rank/nullity test on the 3-column
matrix B[a][i] = log|sigma_a(d_i)/d_i| gives rank 3, nullity 0, so the only
integer exponent vector with a rational product is c = 0. A tolerance scan
agrees: 18 hits at 1e-3 against an empirical null median of 25, and 0 hits at
1e-5 against a null median of 0. The closest ratio - d_1/d_mu at rep
[0,9,0,2,0,1] - misses a target by 1.33e-5, just outside lepton precision, but
its Galois deviation is 9.2, so it is irrational and cannot equal that rational
exactly. Fusion multiplicities are integers, so Q could only appear as a ratio
3N_a = 2N_b; at SU(3)_3, SU(4)_2 and SU(5)_2 (integrality to 2e-15) there are 0
such pairs. The nine tensor-product highest weights of the witnesses
(label sums up to 32) were tested the same way: 54 witness ratios and products,
none rational, the closest to a target 0.62
(`examples/su7_quantum_dimensions.rs`).

The closed form Q(n) = (n+1)^2/(6n) is an exact one-parameter compression of the
three quotients, but it is neither a derivation nor a selector. The circulant
identity Q = 1/3 + 2|c|^2/(3a^2) makes the rule equivalent to
|c|^2/a^2 = (n^2+1)/(4n), exact for n = 1, 2, 3 (1/2, 5/8, 5/6). In the same
parametrisation the sqrt-masses are a + 2|c| cos(delta + 2 pi k/3), so Q depends
only on |c|/a while delta = arg c is an independent direction: scanning delta
over the physical window leaves Q fixed to 1e-15 (866, 532 and 182 phases for
n = 1, 2, 3) and returns delta itself to 7e-16. No function of Q can therefore
fix the phases. The rule family is also not unique: quadratic-over-linear rules
give a rank-3 system in five coefficients with nullity 2, one direction being
the common scaling, so a one-parameter family fits the quotients exactly
((n+1)^2/(6n) and (11-n)/(18-3n) are two members). The phases are matched by the
unique bilinear rule (46-8n)/(129n+42) up to scale - three effective parameters
for three values - and by the unique 2/(4n^2-n+6); a two-parameter rule
2/(an+b) is inconsistent with the third value. Over 20,000 random
small-rational triples a rational quadratic rule exists for every triple while
an integral one exists for 1.04%, so the existence of a rule is not evidence.
The closed form describes the pattern; it does not produce it
(`examples/q_rule_derivation.rs`).

The three complex couplings c_n = (|c|/a) exp(i delta_n) carry all six real
numbers and do not lie on a low-parameter complex rule. The complex quadratic
in n (three complex coefficients, six real parameters) interpolates them
exactly, residual 2e-33, but that is one parameter per observable. Every family
with four real parameters fails at the precision of the data (exact algebraic
moduli, rational phases): the complex line A + B n misses by 2.2e-2, A + B/n by
5.4e-2, and A q^n by 2.8e-2 at its best (|q| = 1.137, arg q = -0.087); the
two-parameter A n^p misses by 11%. A modulus-phase relation
delta = k (1 - |c|/a)^m costs two parameters and misses by 28%. The linear-fit
residual 4.7e-4 sits in the 0.2% tail of 2000 random phase triples (4 do at
least as well), but that tail measures smoothness, not a rule: the second
difference |c_1 - 2 c_2 + c_3| is 0.0529, 6.6% of the mean modulus, and the
fit absorbs it only because three nearby points are being fitted by two
parameters. The complex triple is therefore six independent numbers
(`examples/complex_coupling_rule.rs`).

The rule fails every out-of-sample test it can be given, and has no
out-of-sample integer domain at all. For positive masses Q lies in [1/3, 1]
(Cauchy-Schwarz; verified on 20,000 random triples, which give [0.3335,
0.9999]), so the rule requires (n+1)^2 <= 6n, that is n in
[2 - sqrt3, 2 + sqrt3] = [0.268, 3.732]. The only integers in that window are
1, 2 and 3 - the fitted points. A fourth generation (n = 4) would need
Q = 25/24 > 1, impossible for positive masses. The neutrino sector lies below
the rule's minimum 2/3 (attained only at n = 1): the normal ordering gives
Q = 0.5857 and the inverted ordering Q = 0.5000, both with negative
discriminant 12Q(3Q - 2) (-1.71 and -3.00), so no real n exists at all (the
formal roots are complex, 0.757 +/- 0.653 i and 0.500 +/- 0.866 i). The rule
therefore makes zero surviving out-of-sample predictions: it is a three-point
interpolation, not a falsifiable law (`examples/q_rule_out_of_sample.rs`).

A gauge-invariant Kaehler potential with a discrete R-symmetry does not select
the couplings either. Four explicit R-symmetric constructions were solved. With
canonical K and W = sum y_n Phi_n^2 the potential is sum 4|y_n|^2 |Phi_n|^2,
whose Hessian eigenvalues (1.96, 4.84, 10.24 for y = 0.7, 1.1, 1.6) are
positive and whose only stationary point is Phi = 0: no VEV. With one spurion
S of R-charge 2 - p and W = S sum y_n Phi_n^2, the S = 0 potential is
|sum Phi_n^2|^2; at the sample stationary point Phi = (1, i, 0) its 6x6 Hessian
has eigenvalues (0, 0, 0, 0, 16, 16), nullity 4: the VEV magnitudes and phases
are flat directions. If the discrete symmetry permutes the sectors, the minimum
has equal moduli - 20 gradient-descent minima give a relative spread 7e-10,
against the observed 0.256, so the symmetric vacuum is excluded. With distinct
R-charges each sector gets its own operator and couplings, one complex
parameter per sector, six parameters for six observables. The mechanism
therefore either gives no VEV, leaves a four-dimensional flat manifold,
predicts equal moduli (excluded), or costs one parameter per observable
(`examples/kahler_r_symmetry_selection.rs`).

A CP-odd invariant does not generate the phases either, for a reason independent
of the model. With couplings c_n = (|c_n|/a) exp(i delta_n) and one family U(1)
of charges (1, 1, -1), the Jarlskog-like invariant J1 = Im(c1 c2 c3*) evaluates
to 0.136578 (phase combination u = delta1 + delta2 - delta3 = 0.270940), while
the pairwise invariants give Im(c1 c3*) = 0.109805 and Im(c2 c3*) = 0.035145.
One invariant is one condition on three phases: the Hessian of
(J1 - J1_obs)^2 at the measured point has eigenvalues (0, 0, 1.451), nullity 2,
and three explicit triples - (0, 0, -0.271), (1, 0.5, 1.229) and
(2.5, -1, 1.229) - reproduce J1 exactly with different phases. Adding the
second invariant lowers the nullity to 1 (eigenvalues 0, 0.281, 2.788). No third
independent invariant exists: the charge matrix has rank 1, so the zero-charge
lattice has rank 2 = 3 - 1, and one phase direction is never fixed. The observed
J1 is also typical: 17.2% of random phase triples give |J1| below it (34,306 of
200,000). One CP-odd invariant is one parameter for two or three observables and
leaves a flat direction (`examples/cp_invariant_phases.rs`).

Finite modular symmetry does not select the couplings either. Assigning them to
the weight-2 modular forms of level 2 or level 3 at a common modulus,
c_n = y Y_n(tau), leaves four real parameters (y and tau) for six observables,
so there are exactly two constraints, and those constraints are the exact
identities of the rings. The level-2 forms satisfy e1 + e2 + e3 = 0; the
measured couplings give |c1 + c2 + c3| = 2.405, 2.99 times the mean modulus, so
the sum rule fails at O(1) - only 0.2% of random phase triples violate it as
badly. The level-3 triplet satisfies Y1^2 + 2 Y2 Y3 = 0; the three possible
assignments give |c_a^2 + 2 c_b c_c| = 1.927, 1.915 and 1.940, about 2.95 times
the mean squared modulus, so the cone identity fails for every assignment (9.2%
of random triples violate it as badly). Both identities are homogeneous and
independent of tau, so no choice of tau rescues the assignment. With three free
coefficients the map has six real parameters for six observables, a
reparametrisation rather than a prediction
(`examples/modular_form_selection.rs`).

Nothing in the framework fixes the label n. The canonical SU(7)_1163 witnesses
carry integer invariants - boxes (16, 10, 6), nonzero Dynkin labels (4, 3, 1),
largest label (11, 6, 6), conformal numerator T (3736, 1734, 936) and braiding
numerator |T - 96| (3640, 1638, 840) - and none equals (1, 2, 3) in the Q
ordering; 18 derived integer triples (boxes mod m, gcd with k+N, quotients) give
0 matches, and only ceil(boxes/6) gives the reversed (3, 2, 1). The braiding
numerators do reproduce the phases exactly (3640/16380 = 2/9, 1638/16380 = 1/10,
840/16380 = 2/39), so the discrete data that exists is the phase data already
recorded, not an independent label. The only way to obtain n = 1, 2, 3 is to
define n as the rank of the sectors, which is automatic for any three objects
and therefore explains nothing. Even a derived n could not fix the phases: the
one-parameter rule A n^p has best worst error 7.9%, while the unique
2/(4n^2 - n + 6) spends three parameters on three values
(`examples/integer_label_derivation.rs`).

A spectral-action selection does not work, and counting forbids its strongest
form: one 3x3 operator has three eigenvalues, hence one Q and one delta, while
three sectors need three triples. The natural 3-site operators give Q = 0.375
(ring adjacency, spectrum -2, 1, 1, delta = 0) and Q = 0.5 with delta = pi/3
(path adjacency and ring Laplacian), none of the targets. The only
single-operator way to obtain three triples is a 9x9 construction: the product
A (x) F gives scaled copies and therefore identical Q in every sector (Q is
scale invariant), while the sum A (x) I + I (x) F gives shifted copies;
enumerating integer family spectra and all assignments (1,480 valid pairs)
leaves a best joint error of 0.254 with nothing within 1e-3, and the
look-elsewhere null matches 0 of 2,000 random target triples at that tolerance.
Exactly, an integer spectrum with rational Q must consist of perfect squares,
and an exhaustive search over square triples with roots up to 40 finds 0 exact
solutions for 2/3, 3/4 and 8/9 - the closest misses by 1.4e-4 to 3.8e-4.
Continuous spectra escape the counting but match (Q, delta) with two free
parameters per sector, the same one-parameter-per-observable outcome
(`examples/spectral_action_selection.rs`).

A lattice Hamiltonian with couplings fixed by the discrete structure does not
select the numbers either. On the 3-site triangle the spin-1/2 Heisenberg model
(J = 1) has the exact spectrum -3/4 (four states) and 3/4 (four states), which
matches the analytic result; the three lowest states are degenerate, so their
mass triple is (1, 1, 1) and Q = 1/3. The XY model (J = 1) has spectrum -1, -1,
0, 0, 1/2 (four states); its three lowest states give Q = 3/8, and its bond
order parameter <S0^+ S1^-> = 1/6 is real. A real Hamiltonian has real
eigenstates, so every order parameter has phase 0 or pi; a quantised twist
theta = 2 pi p/3 shifts the bond phase by theta/3 = 2 pi p/9, again a rational
multiple of 2 pi. The targets are 2/9 rad = (2/(9 pi)) pi and so on, irrational
multiples of pi, which no rational multiple of pi can equal. Over the six
discrete members (two models, three twists) there are 0 matches to (Q, phase)
(`examples/lattice_dynamics_selection.rs`).

The sector scales do not follow a parameter-free rule either. With
s = (0.5519, 0.6558, 4.5980) the log-ratios are L1 = 0.1725 and L2 = 2.1200, so
L2/L1 = 12.29: an integer-charge grading s_k = s0 exp(A k) requires this ratio to
be a ratio of small integers, and it is not (the nearest, 12, misses by 5%, 13
by 6%). The natural two-parameter families fail by factors of 6-7: exp(A k)
predicts s3 = 0.656 and the power law k^p (p = 0.249) predicts 0.725, against
4.598. Exact fits need three parameters (exp(A k + B k^2), k^p exp(A k), the
grading rho1^k rho2^(k^2)), one per observable. Searching integer charges m up
to 40 does find a near-miss, charges (31, 381) with L2 error 6e-5, but the
look-elsewhere null over 20,000 random scale triples gives a median best error
of 6e-4 and reproduces the observed value or better in 11.2% of trials, so the
near-miss carries no information; the charges of the best approximations
(7, 86), (31, 381) are not framework integers
(`examples/scale_rule_selection.rs`).

A degree-two coupled Diophantine search does not produce a relation either, and
its outcome is a lesson in look-elsewhere control. Enumerating
a Q_i Q_j + b Q_i + c phi_k + d with |coeff| <= 6 (474,552 templates) on the
measured values gives 10 hits at 1e-6 and 108 at 1e-5 - but all 10 of the 1e-6
hits involve only the lepton pair Q0, phi0, whose values are precise to 1e-6,
and none survives at the quark precision (the quark values deviate from their
rationals at 1e-3). The rational targets themselves satisfy 684 exact relations
in the same template family, because rationals satisfy a lattice of polynomial
identities; random small-denominator rational triples give a mean of 94 hits
per trial at 1e-6, and 57% of trials reach at least the observed 10. The count
is therefore uninformative: the search space is dense with arithmetic
coincidences, and the only hits on the data are the rational identities of the
lepton pair (`examples/diophantine_degree_two.rs`).

The modular group's fixed points do not supply the couplings either.
PSL(2,Z) has exactly three fixed points - tau = i, rho = e^(2 pi i/3) and
i infinity - where the modular lambda function takes the fixed algebraic values
1/2, e^(i pi/3) and 1 (verified with theta series to 1e-16). The weight-2
level-2 forms there, e1 = (2 - lambda)/3, e2 = (2 lambda - 1)/3 and
e3 = -(1 + lambda)/3, have no free parameter; their moduli give
(Q, delta) = (1/2, pi/3) at tau = i, (1/3, 0) at rho (the triple is degenerate)
and (3/8, 0) at infinity. None is a target: the best joint distance to
(2/3, 3/4, 8/9) and (2/9, 1/10, 2/39) is 0.367. Because the fixed points are
unique, this is a one-shot prediction rather than a scan, and it fails
(`examples/modular_fixed_points.rs`).

The braiding matrix completes the modular audit and sharpens the host's known
positive result. The modular data are consistent: at SU(3)_3, S^2 = C to 4.9e-16
and (ST)^3 = S^2 to 6.9e-16, with h(fundamental) = 2/9, and the R matrices are
unitary to 4.5e-16. For the three canonical witnesses (h = 0.228083, 0.105861,
0.057143) the 27 braiding phases exp(i pi (h_c - h_a - h_b)) lie on the grid
pi m/16380 (spacing 1.9e-4). The targets 2/9 rad = (2/(9 pi)) pi are irrational
multiples of pi, so no grid point can equal them; the closest is R(1,1,0) =
0.051401 against 2/39 = 0.051282, a difference of 1.2e-4 that is a grid-level
coincidence (probability 0.9% per target, 2.6% over the three). The one genuine
clarification is that the host's known phase match uses the exponent
(T - 96)/(2N(k+N)) as a number equal to 2/9, whereas the physical braiding angle
is 2 pi times that exponent (0.1028 for the monodromy, 0.0514 for R); the match
is therefore numerical, not an equality of phase angles
(`examples/braiding_r_matrix.rs`).

Claim 66 survives as an existence statement about Casimir expressions but not as
a phase-angle realization. The exact rational identities are
3640/16380 = 2/9, 1638/16380 = 1/10 and 840/16380 = 2/39. Under the standard CFT
normalization the conformal-weight combination enters as exp(2 pi i h), so the
physical angle is 2 pi times the exponent: 1.396, 0.628 and 0.322 rad, which
miss the targets by 0.92, 0.53 and 0.27 rad (folded modulo 2 pi/3). Exact
agreement is impossible because the angles are rational multiples of 2 pi while
the targets divided by 2 pi are 2/(9 pi), 1/(10 pi) and 2/(39 pi), all
irrational. Approximate agreement is uninformative: 1891 of 2000 levels lie
within 1e-3 of the first target and the best over k <= 2000 is 8e-7, so a search
over levels would always "find" a match at any finite tolerance. Claim 66 must
therefore be restated: the host's Casimir ratios equal the phase values as
dimensionless numbers, a numerical coincidence between a Casimir ratio and a
phase, not a derivation of the phases
(`examples/exponent_angle_check.rs`).

<!-- coderabbit-ai-generated:v1 -->

<!-- coderabbit-ai-generated-section:v1:ae17dd18a1bd775c5bdb8d6efe86af3f63cd260f74ca2bff89d1fdb45e6f506a -->

The inverse problem is non-unique. In the symmetry-preserving model, the
stationarity equations for the moduli leave a family of actions, and the
phases are exact flat directions. The six numbers do not determine the
action ([inverse diagnostic](../examples/inverse_problem_uniqueness.rs)).

One breaking monomial still leaves two flat phase directions. To obtain a
full-rank phase Hessian from a sum of such terms, their charge vectors must
span the phase space. A positive-definite Hessian establishes a strict local
minimum at a stationary point. The number of independent charge vectors
does not count tunable coefficients. For example, a common strength
multiplying `-cos(2 theta_1) - cos(theta_2) - cos(theta_3)` gives isolated
minima with full-rank Hessians and more than one global minimum. This corrects
the earlier interpretation of the rank check in
[the single monomial diagnostic](../examples/spurion_phase_breaking.rs).

The homogeneous sum with modulus weights still fails for its own reasons.
Allowing a shared angular offset does not make the target stationary over the
tested charges. In this family the global minima can be written exactly:
all three phases coincide modulo a full turn, with the common phase fixed
up to discrete branches. See [the simulation batches](simulation_batches.md)
for the derivation, CSV output, and next tests.

<!-- /coderabbit-ai-generated:v1 -->

The quotients factorise into powers of 2 and 3: 2/3 = 2^1 3^-1, 3/4 = 2^-2 3^1 and
8/9 = 2^3 3^-2. This makes two exact multiplicative identities visible:
Q1 = Q2 Q3 (2/3 = (3/4)(8/9)) and Q1 Q2 Q3 = 4/9 = (2/3)^2. Both hold exactly for
the rational targets and both fail on the measured values by 4.1e-3, the quark
precision: Q2 Q3 = 0.66396 against Q1 = 0.66666, and Q1 Q2 Q3 = 0.44264 against
4/9. The exponents are (1, -2, 3) for 2 and (-1, 1, -2) for 3, with
|alpha - beta| = (2, 3, 5) - the first Fibonacci numbers - a pattern that occurs
in 0.6% of random small rationals, a curiosity rather than a signal at this
point in the record. The prime-power form is a restatement of (n+1)^2/(6n), not a
new constraint (`examples/prime_power_form.rs`).

Two attempts to beat that barrier failed. A single complex order parameter
cannot generate the couplings: the power maps (Phi, Phi^2, Phi^3),
(Phi, Phi^2, conj(Phi)^3) and (Phi, conj(Phi), Phi^3) fit with rms residuals
0.46, 0.54 and 0.67, so b, c and d are not powers of one VEV. A symmetry-fixed
Z3 triplet does not help either: with the four-term potential
(m^2, lambda, lambda', kappa) the stationarity matrix has rank 3 and its null
direction has kappa = 0, leaving the phases flat; with the full
symmetry-allowed content (three quadratic/quartic plus three cubic invariants,
six parameters) the matrix has rank 6 and nullity 0, so no non-zero potential
has the required VEVs stationary. The eight-parameter barrier therefore stands
without ad hoc terms (`examples/family_power_hypothesis.rs`).

The embedding is also incomplete: it matches the scale-free shapes (rho^2,
delta), not the sector scales. With a = 1 and the fitted b, the sector scales
|a_k| = |1 + omega^k b| are 0.891, 1.781 and 0.930, a largest ratio of 2.0,
while the observed mean sqrt(m) scales 0.5519, 0.6558 and 4.5980 GeV^(1/2) have
a largest ratio of 8.33. A single shared A and B therefore cannot describe the
three sectors' overall mass scales; a hierarchy mechanism would be needed
(`examples/family_scale_check.rs`). Adding one does not help: a one-parameter
flavon grading lambda_k = rho^k cannot fit the observed scale ratios (1, 1.188,
8.331) - the best rho = 2.07 leaves factors 3.48 and 0.54 - while a
two-parameter grading lambda_k = rho1^k rho2^(k^2) fits the two ratios exactly
(rho1 = 0.125, rho2 = 4.75) but is again a re-parametrisation. With the six
shape parameters the total is 8 for 8 observables, so the hierarchy buys no
prediction (`examples/family_hierarchy.rs`).

The four-term minimum is also not a unique point, so its parameters carry no
residual structure: the stationarity system has a two-dimensional null space,
and sampling it gives 96 parameter sets with a positive Hessian at the target
while the coupling ratios |g_i/g_0| range over [0.946, 1.126], [0.000, 0.213]
and [0.144, 0.399]. The values at any single grid point (g = 1.450, 1.492,
0.166, 0.380, ratios 1, 1.029, 0.1145, 0.2618) are therefore not invariant, and
no residual discrete symmetry or simple algebraic relation fixes them. The
effective count is not reduced below eight
(`examples/family_phase_terms.rs`).

## Update 2026-12-19: DH-4 response surface and the Koide cone (ADR-368)

Two parts of the "what a unified theory would still have to derive" list can now be
stated more sharply. (1) Coupling (DH-4): the spectator response is linear in the mean
local texture contrast for g <= 0.005 across t=3..480 and both seeds,
delta r = g [1.39 delta<Z3w> + 1.44 delta<wall> + 0.0163 delta<grad2>], with K scaling
as 1/mu2 within 5-6%; the finite-g response is concave (17-27% quadratic at g=0.05) and
the derivative operator is superlinear. The value of g remains an input: reproducing the
observed spread 0.2965 needs g ~ 0.3-0.4. (2) Doublet law: alpha = 1/(2 sqrt 2) is
pinned to 0.02% by the profile, but kappa = 0.0712672 is 0.79% above alpha/5 (the
hypothesis is disfavoured by 7.5% in rms), and the residual is the 4.1% splitting
non-universality; the law is a 0.13% parametrization that misses the lepton r by 1.1e-3.
(3) Koide cone: Q = S2/S1^2 = 1/(3 cos^2 theta); Q=2/3 is the 45-degree cone around the
democratic vector for x=sqrt(m), and V = (2 S1^2 - 3 S2)^2 = 9|x|^4 cos^2(2 theta) is an
S3-symmetric non-negative quartic whose zero set is exactly the Koide cone, flat in the
phase delta. It is an attractor form, not a derivation; the phase and the lepton-only
selection remain open, as do routes 4 and 5.

## Update 2026-12-19: exact CKM spurion, exact doublet solve, DH-4 coupling budget (ADR-370)

Route 4: with the recorded M_Z quark masses and one circulant sector, the exact
mass-preserving spurion for the measured CKM is dense and effectively rank 2:
||G||_F = 10.051 GeV in the up sector (5.9735% of ||D_u||_F) or 0.16782 GeV in the
down sector (5.9103% of ||D_d||_F), with largest entries 6.951 GeV and 0.1175 GeV
(the (2,3) mass-basis element) and third singular value 0.3-1.4% of the first. The
optimal split of the rotation puts it entirely in the down sector (cost ratio 3587
because m_t/m_b = 59.3); two real angles give |V_ub| = 0.00947 (2.40x target) and
J = 0. A simple sparse spurion is therefore excluded quantitatively.

Route 2: solved exactly for (r0, alpha, kappa, r_nu) the doublet law gives
r0 = 0.802541, alpha = 0.356748 (+0.90% vs 1/(2 sqrt 2)), kappa = 0.072363
(kappa/alpha = 0.202840, +1.42% vs 1/5) and r_nu* = 0.611674; the mismatch with
the m1 = 0 oscillation input (0.615259) is the whole of the fixed-input rms
0.00107. The kappa = alpha/5 hypothesis is compatible (F-test p = 0.78). The
law predicts Q_nu* = 0.582763, i.e. normal-ordering m1 = 0.649 ueV = 649 neV (set A;
0.600 ueV = 600 neV set B) and sum m_nu = 58.78 meV, with m1 < 5.3e-6 eV at rms < 0.002;
inverted ordering is 32x worse.

Route 1: the literal DH-4 combined action has a coupling energy per site at
g = 0.005 equal to 7.0x the smooth texture energy (z3w operator), 5.7x clean_t480
and 2.0x s3_t384; |coupling| equals the texture energy at g ~ 0.71e-3 (smooth),
0.88e-3 (clean_t480, z3w) and 1.5e-3 (clean_t480, wall). The frozen-texture
linear response is therefore self-consistent only below g ~ 1e-3, and a two-way
(back-reaction) calculation is required before any O(1) coupling can be
inferred. Routes 3 and 5 are unchanged.

## Update 2026-12-19: CKM spurion family-basis no-go and DH-4 two-way screening (ADR-371)

Route 4 has a structural obstruction: in the circulant family basis the exact
mass-preserving CKM spurion is 99.92% (up) / 99.93% (down) off-diagonal
(||H_u||_F = 10.051 GeV with largest off-diagonal 6.951 GeV; ||H_d||_F = 0.1678 GeV
with largest off-diagonal 0.1175 GeV), whereas the DH-4 operator templates
Q1 = diag(-2,1,1) and Q2 = I are family-diagonal (zero off-diagonal inner product;
Q1 explains < 0.02% of H). Because every DH-4 coupling is a scalar local texture
T(n) times one of these matrices, it is circulant and gives CKM = identity exactly;
a family-off-diagonal spurion (lambda_k lambda_l cross terms or a k-mixing
operator) is required.

Route 1: the two-way coupled relaxation (op2 coupling, 40 rounds x (5 lambda sweeps
+ 5 normalised-GD n steps), g = 0.005/0.02/0.05) shows a negative-feedback
screening of the frozen family response by 0.17-0.52% on clean_t3 and 1.15-1.42% on
clean_t480 (grad2 down 0.3-0.7%), even though the op2 coupling energy is 30-558% of
the texture energy at g = 0.005 (clean_t3/t480) and the force ratio reaches 2.8-28
at g = 0.05. The screening is small because 200 normalised steps are a short arc;
a long-time coupled run is the next step. The ADR-370 budget is corrected for the
smooth z3w measure (0.9790 instead of 0.7530; smooth z3w coupling at g = 0.005 is
9.10x the texture energy, threshold g* = 0.55e-3).

## Update 2026-12-19: CKM spurion template structure and long two-way DH-4 screening (ADR-372)

Route 4: the exact CKM spurion is a nearly real family-off-diagonal pair block on
(k=1,k=2): pair (1,2) explains 95.65% (up: Re -6.949, Im +0.135 GeV) and 98.12%
(down: Re +0.11755, Im +0.00004 GeV) of ||H||^2; pair (0,2) adds 4.12%/0.85% and pair
(0,1) 0.07%/0.90%. Real-symmetric off-diagonal part 99.12%/99.13%, imaginary 0.72%/0.73%,
diagonal 0.13%/0.16%. The spurion is rank 2 to 0.9999+. Up and down templates are
anti-aligned (overlap -0.9703, purely real) with H_d = -0.016201 H_u (5.85% squared
residual). A pure off-diagonal template shifts m_u by -48.3x and m_d by -96.5%, so the
small family-diagonal part is the obligatory second-order compensation. The leading
template R_12 is the Hessian of a pair-selective lambda_1 lambda_2 cross term, which
breaks S3 to 1<->2; S3-invariant potentials cannot produce it.

Route 1: extending the coupled relaxation to 2000 normalised steps reduces the frozen
response by 4.59% (clean_t3, g=0.05), 11.42% (clean_t480, g=0.05) and 13.53% (g=0.02),
but the coupled response equals the frozen response on the final texture to 2e-4 relative
in every case: the family tracks the instantaneous texture quasi-statically, so the
screening is entirely the coupling-driven texture smoothing (grad2 down 2.6-6.8%, z3w
0.9946 -> 0.9736 on clean_t480, wall 0.5782 -> 0.5389). g=0.02 and g=0.05 converge to
nearly the same smoothed texture. A higher-g sweep and a coupled quench are the next
route-1 steps.

## Update 2026-12-19: CKM spurion truncation ladder, Koide-Hessian alignment, high-g DH-4 saturation (ADR-373)

Route 4: the CKM parameters map cleanly onto the family-basis spurion templates.
The (1,2) real pair block R12 alone gives V_cb = 0.0414 (up) / 0.0421 (down)
with V_us = V_ub = 0; adding R02 brings V_us (0.105 up / 0.010 down), adding R01
the rest (0.301 / 0.228); the real off-diagonals plus the exact diagonal give
V_us, V_cb exactly but V_ub = 0.001631 (2.4x too small) and J = 0, so the CP-odd
part is carried by the imaginary off-diagonal entries, chiefly Im H_02: dropping
it gives V_ub 0.00222 (up) / 0.00163 (down) and J 1.1e-5 / 5.2e-7. The Koide
quartic's Hessian at the vacuum is rank 1 along w = (-0.1691, 0.6969, 0.6969),
overlapping 0.9963 (up) and 0.9631 (down) with the symmetric (1+2) spurion
eigenvector; a pair coupling aligned with the Koide radial direction is the
natural generator. Heavy-mass scaling is entry-selective: (1,2) Re to 0.25%,
Im (0,1) to 0.27%, (2,2) diagonal to 1.5%, others do not scale.

Route 1: extending the two-way sweep to g = 0.1 and 0.2 leaves the texture state
saturated (clean_t480 at 2000 steps: grad2 1.7447/1.7408/1.7378 and z3w
0.9736/0.9715/0.9701 for g = 0.05/0.1/0.2) because the normalised-gradient path
converges to the g -> infinity pure-coupling direction; coupled still equals
frozen-on-final-texture to 2e-6.

Quench side: seed 1's post-crest descent re-accelerated to H(540) = +22.708
(slope -0.16; accelerating-decay band hit; S1 deepening, S3 turning negative);
seed 3's second crest is +50.957 at t = 135.6 (1.105x the first, half-swings
growing 3.2x) and has turned to +50.650 at 138.

## Update 2026-12-19: S3 decomposition of the CKM spurion, 8000-step quasi-static check, quench descent (ADR-374)

Route 4: in the 3A1 + 3E decomposition under S3, the exact spurions are E-dominant
with a large A1 (equal-pair) admixture: up E 0.773 (realoff_E1 0.745, realoff_A1
0.224), down E 0.579 (realoff_E1 0.571, realoff_A1 0.418). The up/down relation is
irrep-dependent: realoff and imag anti-aligned at -0.01625 and -0.01635 (cos -0.973,
-0.970), diagonal aligned at +0.01413 (cos +0.918), A1 scale -0.02273 vs E scale
-0.01429 (59% apart), with the A1 part anti-aligned to 0.9992 and the E part to
0.9887. Neither the A1-only nor the E-only projection reproduces the CKM. A mechanism
must therefore supply an E pair-selective spurion plus an A1 equal-pair piece with
irrep-specific up/down scales and an oppositely aligned diagonal.

Route 1: at 8000 normalised-GD steps the coupled response still equals the frozen
response on the final texture (ratios 1.000046 and 1.000022); the coupled state on
clean_t480 has grad2 1.3503 (-27.8% vs control), z3w 0.8684, wall 0.4186. The g=0
control on clean_t3 coarsens strongly (z3w 0.6087 -> 0.7303, E_n -14.3%), so at long
times texture evolution under E_n is no longer negligible.

Quench: seed-1 descent H(570)=+15.508 (slope peaked at -0.333 mid-window then -0.143;
collapse band hit; S3 now negative); seed-3 plunge to H(150)=+44.340 (mean slope
-0.526, far steeper than any seed-1 post-crest analogy).

## Update 2026-12-19: spurion irrep-model fit, seed-1 second-lobe damping, seed-3 descent (ADR-375)

Route 4: in the orthonormal 3A1+3E basis the exact spurion needs at least two shapes:
a single shared multiplet (rank-1 in up/down) fits only to 5.85% squared (cosine
-0.9703); two shapes (one A1, one E) with independent up/down normalizations fit to
1.37% squared, with A1 scale -0.022727 (cos -0.9992) and E scale -0.014287 (cos
-0.9887). The A1/E norm ratio differs between sectors (0.5416 up vs 0.8524 down,
ratio 1.574), excluding any single multiplet with a fixed A1:E ratio. Two real
templates R12 + R_A1 leave 25% of ||H||^2, so the R02/R01 asymmetry is essential.
The diagonal compensation is reproduced by second-order perturbation theory from the
off-diagonal part (down to 1.7%).

Quench: seed 1's second lobe turns at +12.999 (t=598.6) and sits at +13.006 at 600 -
strongly damped relative to the first lobe (at the same age, t=221.1, the first lobe
was -24.995). Seed 3 descends to +39.078 at t=162 (band hit; E and d0 slightly low).

## Update 2026-12-20: two-multiplet spurion shapes/scales, seed-1 slow descent, seed-3 plunge (ADR-376)

Route 4: the A1 and E shapes are shared across sectors up to sign (cosines -0.9992 and
-0.9887; E sub-copies realoff -0.9932, diagonal +0.9180, imaginary -0.9565), but the
A1/E relative scale is 1.5907 and matches none of 12 simple mass-hierarchy functions
within 25%. The minimal real two-template model (alpha R_A1 + beta R_E1 plus
second-order diagonal) gives J = 0 and |V_us| = 0.815 (up) / 0.148 (down): the
imaginary (CP-odd) components and the E2 admixture are essential, and a viable
mechanism needs two spurion multiplets with independent couplings and a phase.

Quench: seed-1's turn at +12.999 was a brief bump (max 13.016 at t=601.8); descent
resumed to H(630)=+10.637 (63.6% below the crest, still positive-side at age 161 where
the first lobe was -28.9). Seed 3 plunges to +31.010 at t=174 (mean slope -0.672; every
shell except S30+ now falls).

## Update 2026-12-20: contraction-model no-go for a single shared spurion; quench plateaus (ADR-377)

Route 4: a single shared Hermitian family spurion S entering via H_s = a_s {D_s,S},
a_s i[D_s,S], a_s D_s S D_s or the combined form cannot reproduce both exact spurions:
the shared-S down residual is 66.6%, 23.1%, 99.9% and 34.0% respectively (separate-S
fits are exact for the invertible maps and 5.6% for i[D,S]). The two-copy A1+E
structure found in ADR-375/376 is therefore irreducible at the level of linear
mass-matrix contractions; a viable mechanism needs a two-tensor spurion.

Quench: seed-1 descent nearly stalls at +9.56 (mean slope -0.036 over 630-660, with a
wiggle 9.815/9.843/9.561, S4 cancelling S1/S3); seed-3 plunge eases to +24.586 at
t=186 (mean slope -0.535, S4 now the main driver).

## Update 2026-12-20: two-tensor spurion fits but does not predict the 1.59 ratio; S3 audit corrects 3A1+3E to 2A1+A2+3E (ADR-378)

Route 4: under the stated S3 action the 9-real-dimensional Hermitian spurion space
decomposes as 2A1 + A2 + 3E (characters 9/+1/0), not 3A1 + 3E; the legacy imag_A1 used
in ADR-374-377 is not a singlet (8/9 of its squared norm lies in the legacy E imaginary
copies), and the strict A2 singlet is (1/3)b2 - 0.471405 b7 + 0.816496 b8. In the strict
basis the exact spurion scales are A1 -0.022835993, A2 -0.020459963, E -0.014278713
(A1/E 1.599303, A2/E 1.432900, A1/A2 1.116131); the legacy A-block/E ratio 1.590734103
is reproduced but is a singlet-block/E ratio. A two-tensor anticommutator model
H_s = a_s^A {D_s,S_A} + a_s^E {D_s,S_E} fits both exact spurions to 0.04-0.10% squared
in the joint normalized fit (legacy traceful res2 0.000963794/0.000588781; strict
three-tensor 0.000824963/0.000360655), but the fitted A1/E coupling double ratio is
1.104045 (normalized) / 1.089660 (unnormalized), and the contraction-trace double ratio
is 0.992578/1.141167; both are ~30% below 1.59 and the 1.59 ratio remains an independent
input, not predicted by the contraction dynamics. The CP-odd A2 singlet (-0.3897 up,
0.0080 down) and E imaginary components are required.

Quench: seed-1 descent resumed after the 646-652 wiggle to H(690)=+7.568 (mean slope
-0.066; band [+6.5,+8.5] hit); seed-3 plunge decelerated sharply to H(198)=+21.812
(mean slope -0.231, last-3 slope -0.037; band [+18,+22] hit by value).

## Update 2026-12-20: strict projections of the two-tensor fit fix the 1.59 reading; S3 invariant audit (ADR-379)

Route 4: projecting the reconstructed two-tensor H onto the strict basis shows the
normalized fits reproduce the exact strict A1/E ratio to <=0.8% (legacy traceful
1.608377, tracezero 1.605952, strict two-tensor singlet+E 1.611300, strict
three-tensor 1.610724 vs exact 1.599303; the strict two-tensor also gives A2/E
1.455490 and A1/A2 1.107050 vs 1.432900/1.116131). The ADR-378 raw coupling double
ratio 1.104 was not the irrep ratio: {D_s,S} mixes irreps, so the 1.59 ratio IS
reproduced at the spurion level by the normalized two-tensor fits. The remaining
problem is deriving the tensors/couplings and CP phase from a potential. S3-invariant
polynomial counts on tracezero 8-space are 1,8,21,59 (full9 2,10,31,90; quartic split
36 CP-even/23 CP-odd), far too many to predict the ratios; the exact CP-odd fraction is
0.007197 up/0.007335 down; E-copy orientation spreads 32.4/28.8 deg exclude a single
S3-breaking orientation parameter.

Quench: seed-1 descent slowed to H(720)=+5.887 (mean slope -0.056; band [+5.5,+7.0]
hit; drop 79.83%); seed-3 re-steepened to H(210)=+21.010 (last-3 slope -0.127, S2 now
the main negative driver; band [+20.5,+22.5] hit).

## Update 2026-12-20: S3-invariant quartic potential is too flexible; single E multiplet excluded (ADR-380)

Route 4: the sym-averaged gradient map from S3-invariant polynomials of degrees 2-4
to the 8 gradient components at the exact spurion directions has rank 8 for all
monomials, CP-even, CP-odd and degree2+4 CP-even subsets in both sectors, so S3
invariance plus quartic order alone can make any direction stationary (and a CP-odd
coupling is not symmetry-forced). After aligning the realoff/imag E copies to the diag
copy's S3 basis with the orthogonal intertwiners, the standardized E-copy orientations
are up -22.304606, -110.140151, -162.215242 (spread 92.164455 deg) and down
1.058586, 63.189765, 32.245026 (spread 62.131180 deg); a single E spurion multiplet
with S3-equivariant embeddings predicts equal orientations and is excluded. The three
E copies need independent orientations (tensor spurion with three E copies or multiple
E multiplets) plus a CP-odd phase.

Quench: seed-1 turned at a local minimum 5.704 at t=727.5 and rebounded to
H(750)=+8.181 (last-3 slope +0.148; rebound band >+6.5 hit; S1 +1.992); seed-3
steepened to H(222)=+19.312 (last-3 slope -0.205; steepening band [+18,+19.5] hit).

## Update 2026-12-20: quadratic-only S3 potential fails jointly; cubic/quartic leave 43-72 free couplings (ADR-381)

Route 4: by-degree single-sector gradient ranks at the exact normalized spurion
directions are d1 1/1/0, d2 7/6/2, d3 8/8/7, d4 8/8/8 (all/CP-even/CP-odd; up and down
identical); trace-zero invariant dimensions are d1 1, d2 8 (6/2), d3 21 (14/7), d4 59
(36/23). Joint up+down ranks/nullities (unit shapes, stacked 16-row map): d2 8/8/0
(no nonzero quadratic S3-invariant potential makes both spurions stationary); d3
16/21/5 (even 14/14/0, odd 7/7/0); d4 16/59/43 (even 16/36/20, odd 16/23/7); d23
16/29/13; d24 16/67/51; d34 16/80/64; d234 16/88/72 (even 16/56/40, odd 16/32/16).
Cubic or quartic invariant potentials can make both exact spurion shapes stationary
but leave 43-72 couplings free after the 16 stationarity conditions; combined with the
ADR-380 orientation spread (92/62 deg), the generic S3-invariant polynomial-potential
route is over-parameterized and cannot predict the ratios/orientations/CP phase.

Quench: seed-1 rebound decelerated to H(780)=+11.415 (slow-rebound band hit at upper
edge; slope +0.157 -> +0.051; S1 +4.415); seed-3 collapsed to H(234)=+14.628
(collapse band <+15 hit; last-3 slope -0.406; S2/S4 drive; 71.3% below crest 2).

## Update 2026-12-20: jet ranks 81/88; cubic+quartic S3 potential can make both spurions nondegenerate minima (ADR-382)

Route 4: gradient+Hessian (jet) maps on the strict trace-zero 8-space, unit-normalized
exact up/down directions. Single-direction jet (44 components: 8 gradient + 36
symmetric Hessian) ranks are 43 (up) and 43 (down), with one jet constraint; the
identity-Hessian target (gradient 0, Hessian I) is exact (residual 3.8e-16 up / 1.7e-16
down). Joint up+down jet (88 components) rank 81, identity-target residual 6.6e-14.
By-degree joint ranks / identity-target relative residuals: d2 8 / 0.3065; d3 21 /
0.9903; d4 59 / 0.1650; d2+3 29 / 0.3060; d2+4 67 / 0.1542; d3+4 80 / 2.6e-13; d2-4
81 / 6.6e-14. A cubic+quartic S3-invariant potential exists making both exact
normalized spurion shapes nondegenerate stationary points with positive-definite
Hessian I; adding quadratic terms raises the joint rank by only one (80 -> 81), while
quadratic-only, cubic-only, quartic-only and quadratic+quartic families fail the
equal-curvature target. Hessian positivity therefore does not narrow the S3-invariant
potential freedom; generic S3-invariant potentials remain non-predictive for the
A1/A2/E ratios, E-copy orientations and CP phase.

Quench: seed-1 rebound re-accelerated to H(810)=+14.039 (re-accelerating band
[+13.5,+16] hit; slope +0.051 -> +0.102; S1 +4.021, S2 -2.557, mid +0.729; 51.9%
below crest); seed-3 plunge continued to H(246)=+10.308 (band [+8.5,+11] hit; last-3
slope -0.372; 79.8% below crest 2).

## Update 2026-12-20: OMP sparse invariant support equals full jet rank 81/486 (ADR-383)

Route 4: greedy Orthogonal Matching Pursuit over the 486 sym-averaged degree-2-4 joint
jet columns (88 components, unit-normalized exact up/down directions, normalized
columns, identity-Hessian target). Support 81 columns (d2 8, d3 20, d4 53 of maximum
trace-zero invariant dimensions 8, 21, 59); relative residual 0.8661 after step 1,
0.7077 step 2, 0.5600 step 3, 0.4346 step 4, 0.2810 step 5, 0.1494 step 10, 0.1270
step 20, 0.1233 step 50, 0.0949 step 69, 0.0774 step 79, 1.11e-4 step 80, 3.14e-14
step 81. Thresholds: <0.1 at 69, <0.01 and <1e-3 at 80, <1e-4/<1e-6/<1e-10 at 81.
The greedy support equals the full jet rank 81: no small sparse invariant subset
exists (OMP is a greedy upper bound, not an L0 proof), reinforcing that generic and
sparse S3-invariant potentials cannot predict the ratios, E orientations or CP phase;
route 4 now requires explicit restricted tensor-spurion content/UV couplings.

Quench: seed-1 decelerated to H(840)=+15.871 (numeric band [+15.5,+18] hit, slope
+0.102 -> +0.050; S1 +3.225 vs S2 -3.538; 45.6% below crest); seed-3 plunge continued
to H(258)=+5.573 (band [+4.5,+7.5] hit; last-3 slope -0.416; 89.1% below crest 2).

## Update 2026-12-20: explicit 81-term cubic+quartic S3 potential is unbounded below (ADR-384)

Route 4: fixed-coupling boundedness audit on the 81-term OMP support (d2 8, d3 20, d4
53). QR coefficient solve for the joint identity-Hessian target: relative residual
1.79e-12; coefficient norm 5.874e6 (max +1.683e6, min -4.052e6). Potential components
at both unit directions: F2 +3.807927351, F3 -5.410569801, F4 +2.153963675, total
+0.551321225 (equal to printed precision). Quartic form on 20,000 pseudo-random unit
directions: min -2.019826e5, max +2.960964e5, mean -2.662007e3; projected-gradient
refined min -2.283361e5. The quartic form is indefinite, so the explicit potential is
unbounded below along negative quartic directions; the ADR-382/383 existence proof
realizes both exact shapes as isolated Hessian-I minima at equal depth, but only as a
fine-tuned local-minimum interpolation. A viable model needs a positive quartic tail
(higher-order stabilization) or restricted field content/UV couplings.

Quench: seed-1 steady ascent to H(870)=+17.630 (band [+16.5,+18.5] hit; slope mean
+0.061 -> +0.059; S1 +3.318 vs S2 -3.188, S3 +1.287, S6 +0.611; 39.6% below crest);
seed-3 approached zero to H(270)=+0.0291 (band [0,+2.5] hit; last-3 -0.434; 99.94%
below crest 2; no crossing yet).

## Update 2026-12-21: positive radial quartic tail restores stationarity but leaves both spurion shapes as saddles (ADR-385)

Route 4: adding mu*(x.x)^2 with mu=300000 to the explicit OMP quartic form makes
the quartic form positive on the unit sphere (random min +9.801745e4, refined min
+7.166388e4; old min -2.283361e5). Refitting only degree-2+3 coefficients (156
columns, joint gradient rank 16) by minimum-norm least squares cancels the combined
gradient at both exact shapes (residual 2.456784e-9, coefficient norm 1.484955e6).
Hessian spectra after refit: up min -1.270077e5 (max 2.395143e6), down min -1.940198e5
(max 2.400051e6), psd=false; potential totals up -2.990309e5, down -2.999421e5. The
radial tail removes the unbounded-below quartic direction and restores stationarity,
but the least-norm lower-degree refit leaves both shapes as saddles; recovering minima
needs optimizing the 13-dimensional degree-2+3 gradient nullspace or a restricted /
sextic stabilization.

Quench: seed-1 steady ascent slowed to H(900)=+19.095 (band [+18,+20.5] hit; mean
slope +0.059 -> +0.049; S1 +3.466 vs S2 -3.587, S3 +0.672, S4 +0.593, S6 +0.393;
34.6% below crest); seed-3 crossed zero at t=270.067 and reached H(282)=-5.008
(band [-7,-4.5] hit; last-3 slope -0.311; 109.8% below crest 2).

## Update 2026-12-21: subgradient nullspace optimization finds positive-definite Hessians for both spurion shapes (ADR-386)

Route 4: on the 29-dimensional degree-2+3 invariant space (gradient rank 16, nullspace
dim 13) with the fixed positive radial-tail quartic F4_new (mu=300000), subgradient
optimization (3x12000 iterations) finds psd=true: up min +277.0867, max 2.399837e6;
down min +277.0202, max 2.396869e6; gradient residual 3.086139e-9; alpha norm
3.356841e6; potential totals up -2.990041e5, down -2.990067e5. With the positive quartic
tail the potential is bounded below and both exact normalized spurion shapes are strict
local minima with equal depth (difference 2.6 in 3e5; curvature condition ~8660).
This resolves ADR-385's saddle obstruction mechanically; the pre-registered negative
optimum and psd=false bands were MISSED favorably because the earlier Nelder-Mead /
coordinate prototype had stalled on the nonsmooth concave objective. The solution is
extremely fine-tuned; global minimality is not established.

Quench: seed-1 peaked at 19.274 (t=907.84) and turned down to H(930)=+18.781
(decelerating band [+18,+19.5] hit; last-3 slope -0.041; 35.7% below crest); seed-3
rebounded from a minimum -5.676 at t=287.80 to H(294)=-5.288 (rebound band [-5.5,-2.0]
hit; 110.4% below crest 2).

## Update 2026-12-21: positive-Hessian spurion potential has no lower radial minimum in 5000 random directions but a ~0.023% fine-tuning corridor (ADR-387)

Route 4: global radial landscape scan over 5000 pseudo-random unit directions (minimize
V(r u)=A r^2+B r^3+C r^4 over r>0) gives target depths up -2.990041e5, down -2.990067e5,
random minimum -2.952802e5 (gap +3726.5 above target), 0 directions below target, best
r=0.996425. Scaling s of the degree-2+3 Hessian contribution: s=0.99 min eigen
+1.2274e4, s=1.0 +277, s=1.01 -1.1720e4, zero crossing 1.000231. Radial-mass mu
sensitivity: mu=275000 min -9.972e4, mu=300000 +277, mu=325000 +1.00277e5, zero crossing
299930.737 (margin 69.3). The two exact shapes are local minima and no lower radial
minimum was found in random sampling, but the positive-Hessian solution sits in an
extremely narrow corridor (~0.023% in scaling and mu) and is highly fine-tuned/fragile.

Quench: seed-1 accelerated downward to H(960)=+16.325 (steeper-descent band
[+15.5,+17.5) hit; last-3 slope -0.134; 44.1% below crest); seed-3 rolled over from its
maximum -5.280 at t=294.76 and fell to H(306)=-6.306 (band [-6.5,-4.8) hit numerically;
last-3 slope -0.154; 112.4% below crest 2).

## Update 2026-12-21: re-optimizing the degree-2+3 nullspace across mu leaves the intrinsic threshold mu~299937 (ADR-388)

Route 4: for each radial mass mu in [250000, 275000, 300000, 325000, 350000] the
13-dimensional degree-2+3 nullspace was re-optimized by subgradient (2x12000). Maximum
min Hessian eigenvalue: mu=250000 -1.997396e5 (psd false); 275000 -9.978514e4 (false);
300000 +2.641093e2 (true); 325000 +1.002415e5 (true); 350000 +2.002452e5 (true). Linear
fit slope 3.999848, zero crossing mu=299936.792, compared with the fixed-beta threshold
299930.737 (difference +6.055); quartic boundedness threshold mu_bound=228336.117. Thus
the window [228336, 299937] has a positive-definite quartic tail (bounded potential) but
no degree-2+3 choice makes both exact spurion shapes minima; the ~0.02% fine-tuning
corridor is intrinsic to the affine Hessian family rather than an artifact of fixing
beta at mu=300000.

Quench: seed-1 fast collapse to H(990)=+8.987 (band <+10 hit; last-3 slope -0.265;
S2 -5.819, S3 -2.660 drive; 69.2% below crest); seed-3 continued descent to
H(318)=-8.078 (band [-8.5,-7] hit; last-3 slope -0.072; 115.9% below crest 2).

## Update 2026-12-21: log-determinant Hessian-margin optimization widens the positivity corridors ~5x (ADR-389)

Route 4: starting from the ADR-387/388 subgradient solution (min Hessian eigenvalue
+277/+277 at mu=300000), damped Newton on J(beta)=log det H_up + log det H_down over the
13-dimensional degree-2+3 nullspace converged in 9 iterations: J=209.012310, gradient
norm 2.27e-12, up min/max +1.376047e3/+1.590820e7, down min/max +3.392019e3/+1.173873e7,
psd=true, jet-gradient residual 1.93e-8. Corridors: scaling of the degree-2+3 Hessian
contribution has positive minima at s=0.99 (+1.336294e4/+1.563126e4) and negative at
s=1.01 (-1.061087e4/-8.959757e3), limiting threshold 1.001148 (margin 0.115%, ~5x wider
than ADR-387's 0.023%); the radial mass mu has negative minima at 290000
(-3.862611e4/-3.804362e4), positive at 310000 (+4.137793e4/+4.388184e4), limiting
threshold 299656.007 (margin 343.993, ~5x wider than ADR-387's 69). Minimum curvature is
~5x (up) to ~12x (down) larger than the subgradient solution at the cost of much larger
maximum eigenvalues (~1.6e7/1.2e7 vs ~2.4e6); the optimum is a well-conditioned interior
maximum, so the fine-tuning is substantially reduced but remains intrinsic to the affine
Hessian family.

Quench: seed-1 descent eased to H(1020)=+3.135 (band [2.5,5.0] hit; last-3 slope -0.174;
S2 -3.122, S3 -1.582, S4 -0.682 drive; 89.3% below crest; new post-crest minimum 2.570
below the 5.704 at t=727.57); seed-3 re-accelerated to H(330)=-9.765 (band [-10.0,-8.5)
hit; last-3 slope -0.261; 119.2% below crest 2).

## Update 2026-12-22: the log-det optimum is locally unique but globally broken; a Pareto sweet spot at t~0.30-0.32 gives 2.5x corridor without spurious minima; seed-1 crosses zero; seed-3 runs away (ADR-390)

Route 4: the ADR-389 log-det optimum is a strict locally unique maximum of J in the
13-dim nullspace (negative Hessian eigenvalues 1.72e-16 to 8.44e-9, psd, cond 4.9e7;
20/20 perturbed Newton starts return to it within 1.6e-6 relative), but the 5000-direction
radial landscape audit fails: 98/5000 directions have radial minima far below the two
exact shapes (random_min -4.11e8 at r=8.87 vs target -2.93e5), because the degree-2+3
coefficients are ~14x larger (alpha norm 2.95e7 vs 2.07e6). Interpolating
beta(t)=(1-t)beta_sub+t*beta_ld shows the trade-off is not a pure cliff: at t=0.30 the
Hessian minima are +683.63/+1501.00 (up/down, vs +277/+277), the scaling corridor is
1.000570 (2.5x the ADR-387 margin), and the landscape is still clean (0/5000 below
target, gap +1.77e4). A post-hoc fine grid places the last clean point at t=0.32 (up min
+705.39, down min +1573.98, gap +1.85e4, 0/5000 spurious, best_r 0.9969) and the first
break at t=0.33 (1 direction below target, rmin -4.07e5, r=2.48); beyond that spurious
minima deepen to -4.11e8 at t=1. The full log-det optimum overpays: a controlled
interpolation delivers a real ~2.5x positivity-corridor gain at zero landscape cost.

Quench: seed-1 crossed zero at t=1036.9005 and reached H(1050)=-2.288 (near-zero band
hit; 107.8% below crest); seed-3 accelerated beyond all forecasts to H(342)=-13.595 and
H(354)=-19.883 (accelerating and run-away bands hit; 139.0% below crest 2).

Route 1: the high-g two-way sweep at g=0.5, 1, 2 gives coupled/frozen_final_coupled
ratios 1.000000, 1.000000, 1.000001 with saturated textures (grad2 1.7315-1.7343, z3w
0.9679-0.9688); g=5 is NaN (fixed-step DT=0.05 lambda integrator instability, force
ratio 2804). Quasi-static equivalence holds to g=2, ten times the prior maximum.

## Update 2026-12-22: Pareto bifurcation pinned to t=0.326 with one fixed direction; norm-constrained max-min beats the interpolation; seed-1 re-accelerates; seed-3 run-away continues; Route-1 dt_l=0.01 stable to g=10 (ADR-391)

Route 4: the clean-landscape boundary of the subgradient-to-logdet interpolation is
t_first=0.326 (bracket [0.324,0.326]), not 0.33. The deepest spurious direction is the
same at every t from 0.326 to 0.340: x=(0.254310,-0.080187,0.402382,-0.836134,0.093630,
-0.007494,0.169150,-0.174444). Along x the radial potential V(r)=A r^2+B r^3+C r^4 has
C=2.497137e5 constant and a pre-existing lower critical point r1 (2.4335 at t=0.326,
3.1952 at t=0.40) whose value crosses the target depth at t_first: the break is a depth
crossing, not the creation of a new minimum. A norm-constrained max-min ascent at the
same norm N32=1.080102e7 reaches balanced Hessian minima +1.064e3..+1.138e3 (up and down
both ~+1.1e3) with scale_limit 1.000888-1.000949, beating the t=0.32 interpolation
bottleneck (+705.39) by 1.51-1.61x while remaining clean (gap +2.05e4, +2.42e4, 0/5000
below target) in 2 of 3 restarts; the start at beta(0.32) breaks (below 1, gap -9.28e4,
r 2.4553), so the clean set is not convex.

Quench: seed-1 re-accelerated inside the window to H(1080)=-8.836 (accelerating band
hit; last-3 -0.275; 130.3% below crest); seed-3 run-away continued to H(366)=-27.888
(band [-29.0,-26.5) hit; last-3 -0.726; S1 -3.065 now slightly exceeds S3 -2.334 as top
driver; 154.7% below crest 2).

Route 1: adding an optional --dt-l flag and rerunning clean_t480 at g=2,5,10 with
dt_l=0.01 removes the g=5 NaN (fixed-step DT=0.05 integrator instability): ratios
final_coupled are 1.000172, 1.000020, 1.000008, textures saturate at grad2 1.7282,
1.7231, 1.7193 and z3w 0.9668, 0.9651, 0.9636. The g=2 control differs from ADR-390
(dt=0.05) by 8.8e-4 in r and 5.5e-3 in grad2, a fixed-sweep finite-dt/under-relaxation
effect; no back-reaction regime appears up to g=10 (50x the prior maximum g=0.2).

## Update 2026-12-22: the SM-doublet law organizes the four Koide phases; a three-sector fit predicts the neutrino phase 1.48% high, 0.90% above the NH m1=0 ceiling; common-scale fit is better and the prediction 0.98% high (ADR-392)

Route 2: the DH-3 doublet organization r_s = r0 (1+alpha Y_s)(1+kappa tau_s) extends
from the four sector shapes to the four Koide phases. With Y = (-1/2, -1/2, +1/6,
+1/6), tau = (+1, -1, +1, -1) and phases (e 0.222224623 pole, nu 0.422616077 NH
set A, u 0.051826346, d 0.100017486 M_Z), the 2x2 table has singular values
0.490588589 and 0.000659822; the multiplicative law delta = delta0 (1+aY)(1+b
tau) is its rank-1 truncation: delta0=0.137639741, a=-2.684526768, b=-0.311109151,
rms 3.299109e-4 rad, max 5.684963e-4; residual pattern e -1.341177e-4, nu
+7.046895e-5, u +5.684963e-4, d -2.987028e-4. Additive OLS gives rms
3.805008e-2 rad with alternating signs (115x worse), weighted chi2 1102.95 vs
0.104; the exponential NLS form gives the same rms (3.299109e-4) and b is
negative, inverted relative to the shape law (the heavier doublet member has the
smaller phase). Fitting the three charged sectors and predicting the neutrino
phase: delta_nu_pred = delta_e delta_d/delta_u = 0.428861956 vs observed
0.422616077 (+1.48%); since the NH phase maximum is 0.425033247 at m1=0, the
central prediction sits 0.003829 rad above the NH ceiling and no NH m1>=0
reaches it (set B 0.423020981, IH 1.040907422). The prediction's 1-sigma
uncertainty from the PDG-set phase errors is 0.019356 rad (down-dominated), so
the excess is 0.20 sigma (soft). A single complex bilinear law for c = r exp(i
delta) fails (multiplicative rms 1.97e-2, additive 1.15e-2, per-sector
residuals 1.8-5.4%), and the phase-law constants are not closed-form relatives
of the shape constants (|a| alpha 0.949, |b| sqrt10 0.984, delta0/((sqrt2-1)/3)
0.997). Using the common-scale M_Z MS-bar lepton phase 0.221129392 (-0.49%)
improves the multiplicative fit to rms 2.184876e-4 (max 3.768527e-4, 0.662x the
pole rms; delta0 0.137471727, a -2.682439261, b -0.313222446) and moves the
prediction to 0.426748 (+0.98%), still 0.001715 rad above the NH maximum; all
pre-registered bands hit. Unit correction: the ADR-370 neutrino mass
m1*=6.49218e-7 eV is 0.649218 ueV = 649.218 neV (the earlier 0.65 neV label was
1000x low; the numeric eV columns were correct).

## Update 2026-12-22: joint shape+phase doublet neutrino prediction undershoots dm31/dm21 by 2.6-4.0%; the measured phase is the ratio-exact value (ADR-393)

Route 2: combining the ADR-370 shape-doublet prediction r_nu* = 0.6116737394
(rho_nu* = sqrt(2) r_nu* = 0.864747, rho_nu_star2 = 0.748289527) with the ADR-392
phase-doublet prediction delta_nu gives a scale-free prediction of the
normal-ordering neutrino oscillation ratio R = dm31/dm21 = (m3^2 - m1^2)/
(m2^2 - m1^2). Observed R = 2.517e-3/7.42e-5 = 33.921832884. R(pole_pred
0.428861956) = 32.574888 (-3.9707%); R(MZ_pred 0.426748316) = 33.023919
(-2.6470%); R(observed phase 0.422616077) = 33.921833 (ratio-exact); R(m1=0
0.425033247) = 33.393342 (-1.5580%); R(exact d=3 rule phase 13/30 = 0.433333333)
= 31.647185 (-6.7056%). The exact-rule substitution delta_nu = delta_e
delta_d/delta_u = (2/9)(1/10)/(2/39) = 13/30 with b3 = -19/59 = -0.322033898
sits 0.008300086 rad (+1.9528%) above the NH m1=0 phase ceiling and +2.5359%
above the observed phase; the delta that reproduces the observed ratio is
0.422616077, equal to the measured neutrino phase to 1.4e-10. All
pre-registered bands hit. The neutrino sector is the consistent weak side of
both doublet laws: shape prediction -0.58% vs the m1=0 oscillation input, phase
prediction +0.98% (M_Z) to +1.48% (pole), combined R -2.6% to -4.0%. Given the
down-phase-dominated prediction uncertainty (0.019 rad, ~0.2-0.3 sigma) this is
a soft consistent bias, not a rejection.

## Update 2026-12-22: weighted audit of the doublet laws; alpha=1/(2 sqrt2) pin does not survive weighting; cross-ratio tests not yet significant (ADR-394)

Route 2: the SM-doublet laws pass properly weighted fits (PDG-set widths plus
oscillation-propagated neutrino errors): shapes F0=0.80434247, a=0.35667650,
b=0.06991573, chi2=0.8068 (1 dof, p=0.369); phases delta0=0.13706448,
a=-2.70617911, b=-0.31098481, chi2=0.1007 (1 dof, p=0.751), all residuals
<= 0.82 sigma. The unweighted rank-1 values quoted in ADR-368/392 are
statistically inconsistent with the precise charged-lepton data (+153 sigma
lepton shape, -15.96 sigma lepton phase) and are superseded by the weighted
constants. Fixing alpha = 1/(2 sqrt2) = 0.353553 raises chi2 by 11.9 (assumed
widths) / 14.7 (PDG) / 3.5 (HZ), i.e. 3.45 / 3.84 / 1.88 sigma; the one-scale
shape model (alpha and kappa=alpha/5 fixed, F0 free) gives chi2 = 14.63 /
16.22 / 4.79 (p = 0.0022 / 0.0010 / 0.188) with the up shape 3.9 sigma off in
the PDG set. The "alpha pinned to 0.02%" statement was an unweighted-fit
artifact; the shape constants are two fitted parameters until a mechanism
fixes them (kappa vs alpha/5 remains compatible at -0.67 sigma).

Out-of-sample neutrino predictions: 3-point charged-sector fits give r_nu =
0.611674227 (-0.583% vs 0.615259) and delta_nu = 0.428861956 (+1.478%),
or 0.612737090 (-0.410%) and 0.426748316 (+0.978%) with the common-scale M_Z
lepton. The phase prediction is +1.73 sigma from the NH set-A value and lies
0.003829 rad above the NH m1=0 ceiling 0.425033 (1.06 sigma from oscillation
errors, 0.19 sigma combined with the 0.0194 rad prediction error). The shape
prediction implies m1* = 6.49e-7 eV (sigma 5.7e-7, 88%) and sum m_nu = 58.78
meV. R = dm31/dm21 = 33.9218: pole 32.5750 (z -1.31), M_Z phase 33.0240
(z -0.87), M_Z both 33.1760 (z -0.72).

The 1-dof cross-ratio tests are not yet significant: shape mismatch -0.583%
(sigma_rel 0.652%, z -0.89; Monte Carlo p 0.459; 4/24 permutations as good or
better) and phase +1.478% (sigma_rel 4.59%, z +0.32; MC p 0.238; 8/24).
Three-sigma discrimination needs the phase cross-ratio sigma_rel <= 0.493%
(9.3x better, dominated by the down phase), the shape sigma_rel <= 0.194%
(3.36x better), and for the phase ceiling a combined sigma <= 0.001276 rad
(prediction error 15x and oscillation error 2.8x smaller). The d=3 rule
neutrino slots (Q=11/18, r=sqrt(5/12), delta(0)=1/3) are far from the data
(+4.3%/+4.9%/-21%) compared with the doublet completions.

## Update 2026-12-22: clean Route-4 frontier caps near N32 (0.98 N32, min +1119); explicit lambda integrator has O(dt) error (ADR-395)

Route 4 (Rust endpoint, beta_sub norm 2.695958e6): the clean-landscape region
of the norm-constrained max-min is narrow. Validation trials 0-2 reproduce
ADR-391; the seven new restarts at N32 (amplitudes 0.10-1.00) all keep positive
Hessians but all have spurious radial minima (below_target 1,3,5,19,16,3,3,
best_r 2.61-3.49), so only 2 of 10 restarts are clean. Along the scaled
beta(0.32) direction the branch is clean for caps 0.80-0.98 N32 (min +926.9,
+1033.2, +1089.2, +1119.112 at 0.98 N32 with scale_limit 1.000933, norm
1.0585e7, gap +1.8355e4, 0/5000 spurious, best_r 0.995390) and breaks at 1.02
N32 (min +1160.310, gap -2.211e5, below_target 1, best_r 2.524, norm
1.1017e7). Above that, the minimum eigenvalue and corridor rise smoothly
(+1355.4 at 1.20, +1672.5 at 1.50 with scale_limit 1.001396, +1885.0 at 1.70)
but spurious directions grow from 1 to 14 (random_min -2.925e7 at 1.70 N32),
and four restarts at 1.50 N32 are all broken (below 8,2,2,2). The first-break
direction is the same fixed vector found at the t=0.326 line break:
x=(0.254310,-0.080187,0.402382,-0.836134,0.093630,-0.007494,0.169150,
-0.174444). The earlier Python-prototype suggestion of a clean branch to
1.62 N32 was an endpoint artifact. The best clean Route-4 point remains the
sweet spot: +1119.112 at 0.98 N32 (up/down balanced, 2.5x the t=0.32 line
value +705.39, scaling margin 0.093%), only marginally above ADR-391's
+1113.081 at N32. The log-det optimum (+1376/+3392, corridor 1.001148) is not
reachable by clean points in the probed neighbourhood; the clean Pareto
frontier is capped near N32.

Route 1: a relaxation-budget audit on the fixed clean_t480 chunk-1600 texture
shows the dt=0.01 frozen relaxation is converged by 1000 sweeps (identical to
3000) and 200 sweeps is within 1.02e-5 of it, while dt=0.05/200 vs dt=0.05/1000
differ by 4.4e-6. The converged frozen delta_r at g=2 is 0.183134962 for
dt=0.05 and 0.182293992 for dt=0.01 (difference 8.41e-4, 0.46%), a genuine
first-order O(dt) discretisation error of the explicit Euler lambda update;
Richardson extrapolation to dt->0 gives ~+0.182084. At g=10 dt=0.05 is NaN
even with 1000 sweeps while dt=0.01 converges to +0.237212836. This corrects
ADR-391: the dt=0.01 control miss at g=2 was time-step error, not
under-relaxation. The quasi-static ratios (2e-4) and the no-back-reaction
conclusion to g=10 survive because the dt error affects coupled and frozen
responses nearly equally.

## Update 2026-12-23: seed-1 eases to -0.250/unit at H(1110)=-16.878; seed-3 run-away eases to H(378)=-35.231; explicit lambda update is dt-independent inside its stability range (ADR-396)

Seed-1 clean periodic quench: H(1110)=-16.878171667 (band [-19,-16) hit).
The descent accelerated briefly to -0.301 (1083.3-1086.3) then eased
monotonically to -0.249..-0.250 per unit (last-3 -0.250266, mean -0.268058);
157.8% below the crest; all four aux bands hit (Z3w 0.997372289, E 975.074,
gamma 6.4591e-7, wall 0.5852, d0 0.060667). S1 -2.980, S2 -1.959 and S3
-1.549 drive the window; S6 -0.598 and the mid remainder -0.462 drag.

Seed-3 quench: the run-away eased off to H(378)=-35.231211440 (easing band
[-35.5,-32.5) hit; the run-away-continues band [-39,-35.5) misses above by
0.269). Bins decelerate monotonically: -0.692, -0.653, -0.563, last-3 -0.522;
mean -0.612; 169.1% below crest 2. S1's rate fell (-0.233 -> -0.170), S2
nearly stopped (-0.072 -> -0.011), S3 and S5 slowed; S4 still falls at -0.133.

Route 1: the --relax-audit lambda time-step ladder (dt 0.0025-0.05 at fixed
T=10, frozen relaxation on the fixed chunk-1600 field) shows the explicit
Euler descent converges to a dt-independent fixed point to 9 decimals for
every stable dt (delta_r=+0.182293992 at g=2 for dt=0.0025..0.042;
+0.237212836 at g=10 for dt<=0.01). There is no first-order O(dt) error. At
g=2, dt=0.05 is an unstable period-2 limit cycle (sweeps 200/1000
0.183139350/0.183134962, sweeps 201/202 0.182065772/0.183139277); at g=10,
dt>=0.02 diverges (NaN). Stability boundaries: between 0.045 and 0.05 at g=2,
between 0.01 and 0.02 at g=10. This corrects ADR-395 (its Richardson
extrapolation +0.1820838 is invalid); the ADR-391 dt_l=0.01 coupled runs at
g=2, 5, 10 are stable, and the ADR-390 dt=0.05 g=2 numbers carry a ~8.8e-4
limit-cycle offset that largely cancels in their coupled/frozen ratios.

## Update 2026-12-23: seed-1 re-accelerates to H(1140)=-25.602 (3.43 above the all-time record); seed-3 eases to H(390)=-40.426; explicit lambda stability boundary mapped (ADR-397)

Seed-1 clean periodic quench: H(1140)=-25.601796225 (band [-26.5,-23.5)
steady descent hit). The slope held flat at ~-0.26 for four bins
(-0.258, -0.264, -0.253, -0.258), then re-accelerated monotonically to
-0.326 in the last bin (last-3 -0.3198, mean -0.2908); 187.7% below the
crest. S1 -4.777, S2 -2.007 and S3 -1.530 drive the window; S30+ turned
positive (+0.346) and S5 is slightly positive (+0.285); the mid remainder
stays a drag (-0.308). The all-time record -29.028971 (t=245.4) stands
3.427 below, reachable near t~1151 at -0.32/unit. Aux: Z3w 0.997417622 hit,
E 955.488 hit but gamma 7.0076e-7 is above the pre-registered 6.2-6.6e-7
(the re-acceleration steepens E's decay), wall 0.5852 hit, d0 0.061967 hit.

Seed-3 quench: easing continued to H(390)=-40.426497313 (band
[-41.0,-38.5) hit; the continues-at-0.55-0.65 band [-43.5,-41.0) misses
above by 0.574). Bins decelerate monotonically: -0.468, -0.431, -0.420,
last-3 -0.406 (mean -0.433); 179.3% below crest 2. S3 -1.631, S1 -1.521 and
S4 -1.420 drive; S2 turned positive (+0.791) and S30+ deepens (-0.849).
Aux: Z3w, E (gamma 8.8313e-7), wall, d0 all hit.

Route 1: the explicit-Euler lambda stability boundary on the fixed
chunk-1600 texture was bisected at T=10 convergence: dt_c(2) = 0.045356,
dt_c(5) = 0.025875, dt_c(10) = 0.016115 (each bracket 1e-5 wide). The
hyperbola dt_c = 2/(a + b g) fits with a=25.524, b=9.940, R^2=0.99794 (just
below the pre-registered 0.999 because lambda_max = 2/dt_c has slope 11.06
from g=2 to 5 and 9.37 from 5 to 10). Thus dt_l=0.01 is stable up to g~17.5,
dt_l=0.02 up to ~7.5, and dt_l=0.05 only up to ~1.46: the ADR-391 dt_l=0.01
coupled runs at g=2, 5, 10 are stable, while the ADR-390 dt_l=0.05 runs are
cleanly inside the stability region only for g <= 1 (at g=2 a period-2 limit
cycle with ~8.8e-4 offset, and NaN at larger g or larger dt).

## Update 2026-12-24: seed-1 sets a new all-time minimum (record crossed at t=1151.66, H(1170)=-33.560); seed-3 eases to H(402)=-45.128; the weighted doublet constants are generic numbers (ADR-398)

Seed-1 clean periodic quench: the twist set a new all-time minimum, crossing
the old record -29.028971 (t=245.4) at t=1151.6633, then eased to
H(1170)=-33.559804729 (band [-36.5,-33.5) hit). Bin slopes fell from -0.301
to -0.234 (last-3 -0.236, mean -0.265); 215% below the crest. S1 -3.828 and
S2 -2.320 drive; the mid remainder -0.820 drags; S3 and S4 stalled. Aux:
Z3w 0.997466337, E 937.023 (gamma 6.8746e-7), wall 0.5851 all hit; d0
0.062967 misses low by 3.3e-5.

Seed-3 quench: easing descent continued to H(402)=-45.127930304 (band
[-45.5,-42.0) hit; bins -0.405, -0.406, -0.389, last-3 -0.367; 188.6% below
crest 2, the largest relative drop). S1 -1.400, S3 -1.227 and S4 -0.981
drive; all four aux bands hit.

Route 2: the look-elsewhere audit of the weighted doublet-law constants
(alpha=0.35667650+-0.00081270, kappa=0.06991573+-0.00118024, delta0=
0.13706448+-0.00084156, |a|=2.70617911+-0.01370841, |b|=0.31098481+-
0.00378278) is negative. A 40,019-value formula family from small atoms
(1..12, sqrt2, sqrt3, sqrt5, sqrt6, sqrt7, sqrt10, pi, e, phi; up to three
atoms with +,-,*,/ and sqrt) produces 19-94 hits within 1 sigma for each
constant; shifted-target nulls give p = 0.16-0.92 at 1 and 2 sigma, so the
hit counts are exactly what generic numbers look like. The ADR-394
near-misses (alpha vs 1/(2 sqrt2), kappa vs alpha/5, |a| vs 6/sqrt5, |b| vs
0.88 alpha, delta0 vs (sqrt2-1)/3) are ordinary numerological coincidences;
their z-scores under the fitted sigmas are -3.84, +0.67, -1.67, +0.04 and
+1.20. Paired rational/ratio rules have no significant hits: the only 2-sigma
candidate is the shared-denominator pair (alpha, kappa) = (5/14, 1/14) (null
p 0.042 for that family; exact version with F0 from the lepton shape gives
r_nu 0.612824, -0.40%, and r_u/r_d within 0.2%), and the phase constants have
no paired rational or ratio form within 2 sigma. The doublet constants are
therefore fitted parameters (3 shapes, 3 phases) with no closed-form
derivation; H1's strong form remains an open requirement.

## Update 2026-12-25: seed-1 extends the record to -40.29, seed-3 eases to -48.58; DH-4 transfer law validated on the late texture; a dynamical Z3-breaking spurion generates the CKM at one anisotropy point; N=160 stationarity run continues (ADR-399)

Seed-1 clean periodic quench: H(1200)=-40.291452481, extending the
all-time minimum (the old record -29.028971 was crossed at t=1151.6633).
Pre-registered band [-43.0,-40.0) hit at the lower edge; the descent eased
for eight bins (-0.235 to -0.202) then re-steepened in the last bin
(-0.226) and last 3 units (-0.251); mean -0.220; 238% below the crest.
S2 (-4.027) is now the largest driver, then S1 (-2.846); S30+ (+0.464),
S5 (+0.497) and S4 (+0.269) offset. Aux hit (Z3w 0.997527571, E 918.972,
gamma 6.9874e-7, wall 0.5851, d0 0.063867).

Seed-3 quench: easing descent to H(414)=-48.583635309 (band
[-50.5,-48.0) hit; bins -0.315, -0.275, -0.282, last-3 -0.272, mean
-0.283; drop 195.34% of crest 2). Z3w/E/gamma/wall aux hit; d0ex 0.015167
misses low by 3.3e-5. S3 (-1.126), S2 (-0.819), S1 (-0.767) drive; mid
+0.601 offsets.

DH-4: the spectator-root transfer law is validated on the late new-record
quench texture (t=1170) against the smooth analytic background: all seven
pre-registered bands hit. Smooth wall 0.0318, z3w 0.9790; late quench wall
0.5851, local z3w 0.9969. The op1 z3w response reverses sign (+0.000932 at
g=0.10 vs early -0.021124) because the late local z3w is above the smooth
value; the op1 wall response is +0.055207 (K_wall 0.998 vs early 0.978) and
the op2 grad2 response +0.024764 is 6.5% below its early value. The
transfer coefficient is texture-independent at the 10% level, so the
observed family-shape spread can be inverted to the required coupling on a
real texture.

Route 2, first dynamical flavour-mixing test: a Z3-invariant Hermitian
3x3 spurion potential V = -1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 + (c/3)
Tr Phi^3 + g |Tr(Phi P)|^2 relaxed on an 11x7 (c,g) grid gives 136
distinct vacua; the best generates the full CKM with two sector Yukawas:
score 0.0034577 at c=0, g=1.5, eigenvalues (-0.814, -0.575, -0.078),
y_u=1.7357, y_d=0.3613, residuals within 4.1%, commutator ratio 0.920,
all eigenvalues negative. Second 0.0268349 at (0,1.5), third 0.1306524 at
(0,0), median 1.0616; only (0,1.5) is below 0.05 and only (0,1.5) and
(0,0) are below 0.15. The mechanism therefore exists but only at the most
anisotropic O(1) point; the orientation is fixed by the anisotropy, the
Yukawa ratio 4.80 is not the mass ratio and the hierarchy is unexplained.
The c=0 line is a flat O(3) orbit, so the eigenvalue ratios of the best
vacuum are sampled by the start stream, not predicted.

N=160 FN+Z3 stationarity rerun: chunks 1-3 reproduce the registered series
exactly; the detached run continues through chunk 90 (t=45) in the
background. Early chunks show no plateau (force_rms ~3.3e-3,
chunk_drift ~1.5e-2), so the stationarity question remains open until the
run reaches the resolved-window edge.

## Update 2026-12-25: seed-1 re-accelerates to -48.76 (drop 267%), seed-3 eases to -51.44; the DH-4 texture coupling is closed as an explanation of the family-shape spread; the CKM spurion fit is generic on the flat c=0 manifold and fails c!=0; a single spurion does not fit CKM and PMNS together (ADR-400)

Seed-1 clean periodic quench: H(1230)=-48.759515140, extending the all-time
minimum continuously (every sample below the t=1200 record -40.291452481).
The last-bin re-steepening at t=1200 developed into a steady re-acceleration:
bins -0.264, -0.264, -0.279, -0.288, -0.288, -0.280, -0.283, -0.291, -0.295;
last-3 -0.292, mean -0.282; 267.03% below the crest 29.192264, H/peak2
-1.6703. S2 (-4.977) and S1 (-3.228) drive; S30+ (+0.719) and S5 (+0.471)
offset; S3 (-0.800) and the mid remainder (-0.443) drag; S4 is nearly
frozen. Aux hit: Z3w 0.997566043 (increment +0.000038472), E 901.714 (gamma
6.9423e-7, last-3 7.0275e-7), wall 0.5856, d0 0.064867 (slope 3.0e-5/unit).

Seed-3 quench: H(426)=-51.444205617; the descent kept easing monotonically
from -0.315 to -0.268 to -0.215 (last-3), sitting on the easing parent;
bins -0.260, -0.247, -0.226; mean -0.238; drop 102.4009 (200.96% of crest 2),
H/crest2 -1.0096. E (gamma 8.4101e-7, last 6 units 8.4227e-7) and wall
0.6051 hit; Z3w 0.994761538 misses low by 8.5e-6 and d0ex 0.015067 misses
low by 3.3e-5 (flat).

Route 1, DH-4 spread inversion (new example dh4_spread_inversion.rs): the
observed doublet family-shape spread (leptons 0.7071, neutrinos 0.6153, up
0.9118, down 0.7887; full spread 0.296527, fractional 0.3924) cannot come
from the frozen-texture coupling. The calibrated transfer coefficients
(wall K_end 0.9978, K_small 1.4288; z3w 0.5207/0.8714; grad2 0.1326/0.0770)
invert the full up-neutrino spread to g_wall 0.5371 (K_end) or 0.3751
(small-g) and z3w to 31.82 or 19.01. Even the smallest pairwise spread
(leptons-down 0.0816) needs g_wall 0.148. These are 248-356x above the
late-texture wall threshold g_star=0.00151, where the coupling energy
already equals the texture energy per site (and 179-256x above the DH-3
bound 2.1e-3). At g_star the quadratic wall curve gives delta_r=0.001543
(0.52% of the spread); reaching 10% of the spread needs g=0.0375. The
texture coupling survives only as a sub-0.7% perturbation, invisible at the
3% shape precision. (Band 3 of the plan missed through a prototype formula
slip; the corrected z3w numbers strengthen the negative.)

Route 2, fine Z3 spurion scan and PMNS (new example
z3_breaking_mixing_fine.rs): on the finer 7x5 grid (16 recorded starts per
cell) there are 121 distinct vacua; best score 0.0004567 at c=0, g=2.0,
eigenvalues (-0.459, 0.013, 0.888), y_u=34.15, y_d=0.394; second 0.00601 at
(0,1.25); c=0 cell bests by g: 0.169, 0.0060, 0.0819, 0.0694, 0.000457;
median 0.9215; cells below 0.05: (0,1.25) and (0,2.0); cells below 0.15:
four g values at c=0. No c!=0 vacuum fits (best 0.8037, none below 0.15).
The ADR-399 success at (0,1.5) was therefore not special: the c=0 potential
has a flat orientation manifold (at g>0, Tr(Phi P)=0) on which the
start-drawn orientation sets the eigenvalue pattern and several orientations
fit the CKM at 0.05-8%; the cubic term c!=0 lifts the manifold and destroys
the fit.

PMNS test: the plan's prototype compared |J| with the signed J=-0.02625 and
wrongly rejected every fit; the example compares |J| with |J|. With the
correct comparison a single spurion can fit the PMNS with a rank-1
orientation (best score 0.004437 at c=-0.25, g=1.5, eig 0,0,1.133; y_e
4.82e18 eV, y_nu 3.41e-3 eV; 12 of 136 vacua <0.05, 24 <0.15, median
0.7880), but all PMNS-only fits have y_e at 1e18-5e18 eV, so the spurion
completely dominates the charged-lepton masses: the fit is mixing-only and
mass-blind, not a physical lepton mass fit. The CKM-best vacuum (0,1.5)
gives PMNS score 0.1950 with residuals +27%, -26%, -4%, -23%; no vacuum has
both CKM and PMNS scores below 0.15 (best joint max 0.1950). A single
spurion orientation therefore cannot generate both the quark and lepton
mixings; the next tests are two spurions or a sector-dependent orientation.

N=160 stationarity rerun: restarted from field_12.bin in a WMI-detached
process that survives the session; chunks 13-16 appended (t=6.5..8.0; chunk
16 E=3886.755, Z3=0.1974, force_rms=3.19e-3, max_bond=0.2461, drift
=1.59e-2). Still deep in relaxation; the t=35/40/45 bands and the
stationarity verdict remain pending the background run.

## Update 2026-12-25: seed-1 deepens to -57.71 (drop 298%, S1 leads), seed-3 descends to -54.07 (drop 206%, d0ex falls); the single Z3 spurion cannot fit the PMNS with preserved doublet masses (ADR-401)

Seed-1 clean periodic quench: H(1260)=-57.707601588, extending the all-time
minimum continuously. After two flat bins (-0.269, -0.269) the descent
deepened over the last three bins (-0.314, -0.323, -0.341) and the last 3
units (-0.357); mean -0.298. The drop from the crest 29.192264 is now 86.900
(297.68%), H/peak2 -1.9768. S1 (-4.069) took over as the largest driver,
then S2 (-3.231); S3 (-1.092) and S4 (-0.546) deepen, the mid remainder
turned negative (-0.600), S30+ (+0.592) still offsets. Aux hit: Z3w
0.997599595, E 885.271 (gamma 6.8662e-7, last-3 6.9853e-7), wall 0.5859, d0
0.065767.

Seed-3 quench: H(438)=-54.070885990. The easing flattened (-0.208, -0.206)
then deepened in the last bin (-0.232) and last-3 (-0.232), mean -0.219;
drop 105.028 (206.11% of crest 2), H/crest2 -1.0611. S1 (-1.332) is now the
largest driver, then S3 (-0.958) and S4 (-0.492); S2 (+0.360) and S6
(+0.136) turned positive and the mid remainder (+0.162) offsets far less.
Aux: Z3w 0.994844631, E 1761.086 (gamma 8.4445e-7, last-6 8.4723e-7), wall
0.6059 hit; d0ex 0.014767 misses low by 2.3e-4: the previously flat d0ex
line now falls (-2.5e-5/unit).

Route 2, mass-preserving PMNS test (new example z3_pmns_mass_test.rs):
ADR-400's PMNS-only fit (score 0.0044) used y_e=4.8e18 eV, so the spurion
dominated the charged-lepton masses and the fit was mass-blind. Adding the
three charged-lepton and three neutrino mass deviations to the four PMNS
residuals gives an absolute best total 0.754146 with PMNS part 0.543371 at
c=0, g=1.5, eigenvalues (-0.544, 0.096, 0.833), y_e=1e-6 eV (zero) and
y_nu=0.0374 eV: the charged-lepton sector is untouched and the neutrino
spurion alone yields residuals +51% |U_e2|, -42% |U_mu3|, -29% |U_e3|, -15%
J (with neutrino masses off by -31% and +34%). No vacuum has a
mass-preserving PMNS part below 0.5 (minimum 0.543371) and only one is below
0.8; the medians are 3.2499 (total) and 3.2499 (PMNS part). The
unconstrained fits are unphysical: the median maximum mass deviation is
2.5e7 (minimum 718), the ADR-400 PMNS-best vacuum distorts masses by
3.07e9, and the CKM-best vacuum (0,1.5) has a mass-preserving PMNS part of
3.24997. A single Z3-breaking spurion therefore fails for the leptons both
jointly with the CKM (ADR-400) and alone once the masses are respected; the
next construction needs two spurions or a sector-dependent spurion that
protects the charged-lepton hierarchy.

N=160 stationarity run: the detached loop reached chunk 24 (t=12.0; E
3410.729, Z3 0.2911, force_rms 3.03e-3, max_bond 0.2507, drift 1.64e-2);
still deep in relaxation; the t=35/40/45 bands and the stationarity verdict
remain pending (~8 h remaining).

## Update 2026-12-25: seed-1 deepens to -67.74 (drop 332%, easing after a -0.369 peak), seed-3 eases to -55.86 (drop 210%); two independent spurion orientations do not rescue the lepton PMNS (ADR-402)

Seed-1 clean periodic quench: H(1290)=-67.735222371, extending the all-time
minimum continuously. The first four bins steepened to a peak of -0.369
(1266.3-1269.3), then the descent eased monotonically over the last five
bins (-0.369 to -0.297, last-3 -0.297, mean -0.334). Drop from crest
29.192264 is 96.928 (332.03%), H/peak2 -2.3203. S1 (-5.487) leads, S2
(-4.181) is second; S3 (-0.594) and S4 (-0.142) have nearly stalled; S6
(+0.089) and S30+ (+0.664) offset; mid -0.243. Aux hit: Z3w 0.997648714,
E 868.880 (gamma 7.1032e-7, last-3 7.5587e-7), wall 0.5863, d0 0.066767
(slope 3.3e-5/unit).

Seed-3 quench: H(450)=-55.855223710. The descent decelerated past the
easing parent: bins -0.175, -0.121, -0.137, last-3 -0.157, mean -0.149;
the easing band [-56.0,-54.0) hits and the descent-continues band misses
above by 0.145. Drop 106.812 (209.61% of crest 2), H/crest2 -1.0961. S4
(-0.591) is now the largest driver, then S3 (-0.479), S1 (-0.393) and S5
(-0.393); S2 (+0.332) still offsets. Aux hit: Z3w 0.994941459, E 1729.614
(gamma 8.6101e-7, last-6 8.7305e-7), wall 0.6068, d0ex 0.014567 (falling).

Route 2, two-spurion lepton PMNS test (new example
z3_two_spurion_lepton.rs): giving the charged-lepton and neutrino sectors
independent spurion orientations chosen exhaustively among the 136 ADR-399
vacua (18,496 ordered pairs) does not rescue the lepton sector. The best
mass-preserving total is 0.752509 (PMNS part 0.540156), a 0.2% total / 0.6%
PMNS-part improvement over the single-spurion 0.754146/0.543371, at
Phi_A=(0,0.75) with y_e=2.79e5 eV and Phi_B=(0,1.5) with y_nu=0.0374 eV;
the best neutrino spurion is the same (0,1.5) vacuum as in the
single-spurion fit, and the residuals stay +51% |U_e2|, -42% |U_mu3|, -28%
|U_e3|, -15% J with neutrino masses off by -31%/+34%. Only the 136 pairs
that use the best neutrino vacuum are below 0.8. The limiting factor is
the shape of the neutrino spurion, not the compatibility of two
orientations; a two-spurion construction would need a different potential
or representation to generate new orientations.

N=160 stationarity run: the detached loop reached chunk 55 (t=27.5; E
2027.209, Z3 0.5932, force_rms 2.32e-3, max_bond 0.3420, drift 1.63e-2);
still in relaxation; the t=35/40/45 bands and the stationarity verdict
remain pending (~5.5 h remaining).

## Update 2026-12-25: N=160 FN+Z3 run complete and scored (no plateau through t=45; resolved Hopf charge intact: low-pass H=1.000000 for kc<=24, 0.9985 at kc=64); seed-1 deepens to -76.38, seed-3 slowly descends to -57.14 (ADR-403)

N=160 FN+Z3 stationarity run (n160q_stat, chunks 1-90, t=45.0; completed
by the wave-31 detached loop; scored by the new example
z3_ordering_n160_final.rs). Final state: E=1219.995504126, full-band
H=0.675934692, Z3=0.794213464, force_rms=0.001571030, max_bond=1.604624438,
min_pre_norm=1.0, chunk_drift=0.012421237; the driver's own criterion at
t=30 printed resolved=false topology_preserved=true. Scoring of the
pre-registered bands: 16 items HIT and 3 MISS (all three on the high-k
tail of the full-band estimator): chunks 1-60 reproduce the registered
series exactly; t=35 E/Z3/force/max_bond all hit; t=40 E and Z3 hit,
max_bond 0.9397 misses above [0.45,0.75]; t=45 E 1220.0 and Z3 0.7942 hit,
max_bond 1.6046 misses above [0.50,1.10], full-band H 0.6759 misses below
[0.85,0.99]; no plateau (max plateau run 0, force_rms falls smoothly
2.21e-3 -> 1.57e-3, |chunk_drift| 1.59e-2 -> 1.24e-2) and non-stationary
through t=40..45; max_bond crosses 0.5 at chunk 69 (t=34.5), earlier than
the registered t=37-44; topology preserved (min_pre_norm 1.0 throughout).

Resolved low-pass Hopf charge (hopf_charge_lowpass on field_60.bin and
field_90.bin, N=160): the unit Hopf charge is INTACT through t=45. At t=30:
full-band H=0.995327, kc=2 0.041576, kc=4..64 all 1.000000. At t=45:
full-band H=0.675935, kc=2 0.038859, kc=4 0.999999, kc=6..24 1.000000,
kc=32 0.999998, kc=48 0.999964, kc=64 0.998515. Seven of eight bands hit;
the predicted near-Nyquist loss at kc=64 does not happen even at kc=64
(band (d) misses high, a stronger positive). The apparent full-band decay
H 0.995 -> 0.676 is confined to the top spectral band beyond kc=64
(Nyquist 80): the resolution trap again. The Claim-15 t=30 stationarity
question is therefore answered toward continued slow monotonic relaxation
of a unit-charge Hopf texture through t=45, not a plateau and not decay.

Seed-1 clean periodic quench: H(1320)=-76.375382550 (easing band
[-78.5,-75.5) hit). The descent steepened to -0.331 (1299.3-1302.3) and
then eased monotonically over the last four bins to -0.234 (last-3 -0.240,
mean -0.288). Drop from crest 105.568 (361.63%), H/peak2 -2.6163. S1
(-5.367) and S2 (-4.096) still drive but S2 collapsed from +7.01 to +2.92
and is approaching zero; S3 turned positive (+0.602); S4 frozen; S30+
(+0.269) offsets; mid -0.402. Aux: Z3w 0.997688009, E 853.116 (gamma
7.0888e-7, second-15 6.8275e-7) hit; wall 0.5863 misses low by 1e-4, d0
0.067567 misses low by 3.3e-5 (slope slowing to 2.67e-5/unit).

Seed-3 quench: H(462)=-57.143604793 (slow-descent band [-58.0,-56.5) hit).
Bins -0.096, -0.091, -0.115; last-3 -0.126, mean -0.107; nearly on the
easing parent. Drop 108.100 (212.14% of crest 2), H/crest2 -1.1214. S4
(-0.561) is now the sole large negative driver, then S30+ (-0.504), S6
(-0.249) and S5 (-0.195); S1 turned positive (+0.345) and offsets; S2/S3
flat. Aux: Z3w 0.995016864, wall 0.6074, d0ex 0.014367 (falling) hit; E
1699.457 misses low by 2.5 (gamma 8.5497e-7).

## Update 2026-12-26: N=160 non-stationarity is resolved-carried (kc<=48 holds 99.8-100% of the energy and 97.8-100% of the force); the c=0 lepton manifold is closed in the continuum and the quartic anisotropy fails worse; seed-1 deepens to -83.81, seed-3 stalls at -57.92 (ADR-404)

N=160 resolved stationarity (new example z3_ordering_n160_resolved.rs, low-pass
kc=48 and kc=32): at t=30/35/40/45 the low-passed energy fraction is
1.0000152/1.0000853/1.0004678/1.0022353, |Z3_48 - Z3_full| <= 3.5e-5, the
low-passed tangential force is 0.99965/0.99868/0.99069/0.97753 of the
full-band rms, and the low-passed energy drift per unit t is
0.031780/0.029611/0.026933/0.024321 (full band 0.031785/0.029637/0.027078/
0.024842, within 2.1%). The cutoff sensitivity is |E32-E48|/E_full <= 2.7e-5,
and bond48(45)=0.416 (full-band 1.6046). The resolved force (1.536e-3) and
drift (0.0243) at t=45 are 15x and 24x the plateau thresholds: the ADR-403
no-plateau verdict is robust and the missed full-band items (max_bond,
H_native) were pure high-k tail. The Claim-15 stationarity question is closed:
a unit-charge Hopf texture relaxing monotonically, non-stationary in its
resolved modes through t=45.

Route 2, c=0 continuum and quartic anisotropy (new example z3_manifold_wide.rs):
the flat c=0, g>0 manifold {Tr(Phi P)=0, Tr(Phi^2)=1} is a 6-dimensional
continuum of zero-gradient vacua; in the F-basis it is {Phi_F = tI + H, H
zero-diagonal}, i.e. a CONSTANT diagonal. The exact y_e=0 lepton target
T = U_PMNS diag(m_nu) U_PMNS^dag - diag(m_nu) has diag(T) = (0.003690,
0.021279, -0.024969) eV (spread 0.046248 eV, comparable to m3-m2 = 0.0416 eV)
so the constant-diagonal condition fails structurally. A continuum
optimization over the manifold (48 xorshift starts, 11-parameter LM) reaches
best total 0.332279 (PMNS part 0.262245, y_e->0, y_nu=0.0314 eV, eigenvalues
-0.510, 0.062, 0.858; residuals +6.9% |U_e2|, -50.4% |U_mu3|, +1.5% |U_e3|,
-5.9% J, zero charged-lepton mass error, neutrino masses 0, -3.4%, +26.2%;
CKM score at the same point 0.667), p10 = median ~ 0.3323, 35/48 starts below
0.35, none below 0.15. The alternative quartic anisotropy h|Tr(Phi^2 P)|^2
(c=0) has the 6-dimensional manifold {Tr Phi^2=1, Tr(Phi^2 P)=0} = equal
F-basis row norms (1/3); the target has row-norm^2 ratio max/min = 14.5679
(and TrT3 = -0.105924), so it is not on this manifold either. Its 48 gradient
descent vacua at h=1.5 give best 0.9158, median 3.2493, none below 0.15.
Both natural single-anisotropy manifolds are therefore closed for the lepton
sector; any next candidate potential must leave the F-basis diagonal free and
bear strongly unequal row norms.

Seed-1: H(1350) = -83.807746503 (easing-continues band [-85.0,-82.0) hit; the
descent drifted around -0.25/-0.26 for five bins, held at -0.2516, then eased
over the last two bins to -0.2332; last-3 -0.225, mean -0.248; drop 387.09% of
the crest 29.192264, H/peak2 -2.8709). S1 (-5.549) remains the only large
driver; S2 (-1.167) is small; the mid remainder (-1.031) is the second largest
drag; S3, S5, S6 and S30+ offset. Aux: Z3w 0.997741603, E 837.306 (gamma
7.3777e-7), wall 0.5868, d0 0.068467 (slope 3.0e-5/unit) all hit.

Seed-3: H(474) = -57.921979299; the descent stalled (bins -0.082, -0.039,
-0.055; last-3 -0.079, mean -0.065; drop 213.67% of crest 2, H/crest2
-1.1367). Scored against the registered bands the near-turn band hit; the
ADR-403 next-step parents for seed 3 were miscomputed (H0 ~ -59.4 instead of
-57.14); with the correct parents the actual sits on the easing parent
(-57.98), a stall rather than a turn. S4 (-0.860) is the largest negative
driver, S1 (+0.804) and S2 (+0.551) offset, S30+ (-0.494) drags. Aux: Z3w
0.995113433, wall 0.6082, d0ex 0.014067 (falling) hit; E 1669.503 misses low
by 0.50 (gamma 8.7977e-7).

## Update 2026-12-26: a free Hermitian spurion fits the mass-preserving lepton PMNS exactly and nearly fits CKM+leptons jointly; the three-term Z3 potential cannot have the target as a critical point; seed-1 eases to -88.42, seed-3 descends to -59.40 (ADR-405)

Route 2, free Hermitian spurion (new example z3_free_spurion.rs). Removing the
anisotropy entirely (any Hermitian Phi with Tr Phi^2 = 1) changes the picture:
the single-spurion framework does fit the data once the orientation is free.
Part A (lepton mass-preserving, 10 residuals): total 0.000000000, max
residual 1.6e-7, at the exact target Ts = (-0.740073, 0.071342, 0.668731)
with y_nu = 0.046247 eV and y_e on a flat direction (any value from 0 to a
few eV is exact since y_e << m_e; the prototype drifted to 0.2-0.23 eV, the
Rust run stayed at its 1.0 eV start). 168 of 200 starts reach total < 1e-3:
a broad solution family. Part B (joint CKM + mass-preserving leptons, 14
residuals): total 0.026730571 (CKM part 0.005553, lepton part 0.021178) at
y_u = 0.2251 GeV, y_d = 0.2234 GeV, y_nu = 0.0451 eV, y_e flat; all
residuals are <= 4.7% except the leptonic Jarlskog phase (-26.9%).
Part C: the target has Tr Ts^3 = -0.105924, |Tr(Ts P)| = 0.874283,
|Tr(Ts^2 P)| = 0.452929 and F-basis diagonal (0.079785, 0.460123, -0.539908)
(diagonal spread 0.046248 eV, row-norm ratio 14.57). The tangent gradients
of Tr Phi^3, |Tr(Phi P)|^2 and |Tr(Phi^2 P)|^2 at Ts are linearly independent
(singular values 0.7476, 0.9482, 1.2418), so no (a, g, h) makes Ts a critical
point of the three-term potential. Therefore the earlier lepton no-gos are
orientation-selection no-gos of the tested potentials; the open problem is
to find a Z3-invariant potential (more invariants, or a second spurion) with
a minimum near Ts that also reduces the J_PMNS tension.

Seed-1: H(1380) = -88.418684595, the strong-easing band [-89.5,-86.5) hit
(all other bands missed: the easing was deeper than the easing parent -88.91
by 0.49). Bins -0.206..-0.124 (mean -0.154), last-3 -0.105; drop 402.88% of
the crest 29.192264, H/peak2 -3.0288. S1 (-3.415) is still the largest single
negative but its rate fell from -0.134 to -0.094 per unit t; the mid
remainder (-0.679) and S3 (-0.502) are now comparable drags; S4, S6 and S30+
are flat or positive. Aux: E 822.972 (gamma 6.9336e-7), wall 0.5873,
d0 0.069667 hit; Z3w 0.997781973 misses low by 8e-6.

Seed-3: H(486) = -59.395609290, the slow-descent band [-59.8,-58.3) hit; the
stall broke into a re-steepening (bins -0.117, -0.152, -0.141) and then eased
in the last 3 units (-0.081); drop 216.56% of crest 2, H/crest2 -1.1656.
S3 (-0.587) and S4 (-0.550) lead, with S30+ (-0.516) and S5 (-0.330); S2
(+0.548) and S1 (+0.182) offset. All four aux hit: Z3w 0.995195534, E
1640.230610 (gamma 8.9081e-7), wall 0.6089, d0ex 0.013867 (falling).

## Update 2026-12-26: a degree-4 Z3-invariant trace-ring potential has the PMNS spurion as a strict local minimum; the trace ring has an exact U(1)^2 rephasing torus; seed-1 eases to -90.53, seed-3 resumes descent to -60.90 (ADR-406)

Route 2, degree-4 invariant potential (new example z3_invariant_potential.rs
with the recorded coefficient fixture z3_potential_coeffs.txt). ADR-405's
three-term no-critical-point result was a property of the truncated ansatz.
In the F-basis (P diagonal) the ring of trace invariants of conjugation by
the circulant group is generated by L1 = Tr Phi, L2 = Re Tr(Phi P),
L3 = Im Tr(Phi P), x1 = |(Phi_F)_01|^2, x2 = |(Phi_F)_02|^2,
x3 = |(Phi_F)_12|^2, and the holonomy u + iv = (Phi_F)_01 (Phi_F)_12
conj((Phi_F)_02). All generators are exactly invariant under the U(1)^2 torus
of F-basis diagonal phase rotations, so every trace-ring gradient has rank
at most 7 on the unit sphere and every Hessian has at least two exact zero
modes. The 78 monomials of degree <= 4 (L degree 1, x degree 2, u,v degree 3)
give a gradient matrix at Ts of rank 7 (kernel dim 71) with singular values
4.9223, 2.9245, 2.1001, 1.0394, 0.3272, 0.2036, 0.0764, 0, 0.

A recorded coefficient vector a (||a|| = 1) defines Vpoly = sum a_i M_i and
Vtotal = Vpoly - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2, a quartic Z3-invariant
bounded-below potential (Vtotal >= 3.8e4 at radius 20 along 16 directions)
with grad = 0 at Ts (norm 6.8e-12) and Hessian eigenvalues (-0, 0, 0.097359,
0.166581, 0.281204, 0.286893, 0.311540, 0.511085, 3.024508): two torus zeros
and seven positive eigenvalues, smallest positive 0.09736. Gradient flow from
a perturbation of Ts returns to the torus orbit (generator distance 3.5e-11).
So Ts is a strict local minimum (modulo the exact torus symmetry) of an
explicit degree-4 Z3-invariant trace-ring potential. The potential is
non-unique (71-dimensional critical family) and Ts is only a local minimum
of this a (in 40 random flows, 25 reach Ts and 15 reach a deeper minimum at
V = -0.50119); the torus flatness is structural for every trace-ring
potential. The earlier 20-term direct-linear dual certificate (lambda_min
0.138) is superseded by the wider polynomial ring, which includes product and
square terms.

Seed-1: H(1410) = -90.534095145, the strong-easing band [-91.0,-88.0) hit
(descent-continues band missed above by 0.47). Bins -0.103..-0.042 (mean
-0.0705), last-3 -0.029; the easing decelerated sharply at the end. Drop
410.13% of the crest 29.192264, H/peak2 -3.1013. S1 (-1.499) is still the
largest negative driver, then S3 (-0.381) and the mid remainder (-0.291); S6,
S30+ and S4 are flat or positive. Aux: Z3w 0.997806798, E 809.786 (gamma
6.5955e-7: first-15 6.4700e-7, second-15 6.7211e-7), wall 0.5878, d0 0.070767
all hit.

Seed-3: H(498) = -60.904660963, the descent-continues band [-61.2,-59.6) hit;
after the stall the descent resumed at a steady -0.126 mean (bins -0.113,
-0.143, -0.134; last-3 -0.117), drop 219.52% of crest 2, H/crest2 -1.1952.
S30+ (-0.607) is the largest negative driver, then S1 (-0.378), S5 (-0.349),
S3 (-0.227), S6 (-0.193); S2 (+0.314) offsets. All four aux hit: Z3w
0.995276477, E 1611.069 (gamma 9.1963e-7), wall 0.6098, d0ex 0.013767.

## Update 2026-12-26: a 12-term sparse degree-4 Z3-invariant trace-ring potential has the PMNS spurion as a strict local minimum; seed-1 turns a corner at -90.82 (local min at t=1416.47, local max at t=1425.06), seed-3 nearly stalls at -61.23 (ADR-407)

Route 2, sparse potential (new example z3_sparse_potential.rs). ADR-406's
78-term potential can be reduced to 12 terms: the first support size whose
best transverse Hessian is positive definite is k=12 (no PD support among
4000 random supports of size k<=11 each; k=8 best lmin 2e-9, k=9 3.7e-6,
k=10 0.0, k=11 1.1e-8). The found support is [7, 8, 14, 19, 25, 37, 51, 62,
69, 72, 74, 77] = L2L3, L3L3, L1L1L3, L2L2L3, L2x1, L1L1L2L3, L1L2x1, L2L3x3,
x2x2, L1u, L2u, L3v, with coefficients 7:-0.0553, 8:0.0019, 14:0.5146,
19:0.2300, 25:0.0240, 37:-0.6216, 51:-0.5232, 62:0.0010, 69:0.0230, 72:0.1285,
74:-0.0385, 77:0.0066. Transverse eigenvalues 0.001493, 0.002800, 0.003970,
0.004658, 0.591803, 2.287602; full 9x9 Hessian eigenvalues 0, 0, 0.001493,
0.002796, 0.003970, 0.004658, 0.589420, 2.010924, 2.287602 (the two torus
zeros are structural). FD gradient norm at Ts 3.4e-10; Vtotal(Ts) =
-0.251426485; quartic growth at radius 20 in [2.2e4, 6.1e4].

Seed-1: H(1440) = -90.819121732, the decelerating-descent band [-92.5,-90.5)
hit. The window contains a local minimum at t=1416.47 (-90.61574) and a local
maximum at t=1425.06 (-90.54789): the descent turned, rose by +0.068 over 8.6
units, then fell again to the new all-time minimum -90.819 (every sample of
the window lies below the t=1410 record). Bins -0.016..+0.012..-0.023, last-3
-0.0141, mean -0.0095; drop 411.11% of the crest, H/peak2 -3.1111. S1 (-1.134)
remains the dominant negative driver; S30+ (+0.330) and S3 (+0.173) offset,
S5 (-0.222) drags, S2/S4/S6 slightly positive. Aux hit: Z3w 0.997841507, E
796.380 (gamma 6.9291e-7), wall 0.5883, d0 0.071767.

Seed-3: H(510) = -61.228981132, the strong-easing band [-61.6,-60.5) hit
(steady-descent missed above by 0.37). The descent collapsed to -0.012 and
-0.003 bins, oscillated around a local minimum at t=504.27 (-61.13636) and a
local maximum at t=506.20 (-61.11980), and resumed only weakly (-0.032 last 3
units); every sample lies below the t=498 record and the new minimum is
-61.228981. Drop 220.16% of crest 2, H/crest2 -1.2016. S30+ (-0.552) is the
largest negative driver; S6 (-0.242), S5 (-0.153), S4 (-0.133) drag; S2
(+0.375), S3 (+0.254), S1 (+0.111) offset. Aux: Z3w 0.995353922, E 1581.869500
(gamma 9.5479e-7), wall 0.6107 hit; d0ex 0.013767 misses high by 6.7e-5 (flat).

## Update 2026-12-26: degree 3 is the minimal degree for an invariant potential with the PMNS spurion as a strict local minimum; seed-1 rebounds to -90.62 after a new record -90.8364; seed-3 turns up sharply to -59.72 after a new record -61.2431 (ADR-408)

Route 2, cubic potential (new example z3_cubic_potential.rs with the recorded
fixture z3_cubic_coeffs.txt). ADR-406/407 used degree-4 trace-ring potentials
(78 terms and a sparse 12-term one). Truncating the Z3-breaking part at degree
3 (33 monomials: L, LL, x, LLL, Lx, u, v) still gives a strict local minimum
at Ts, with the largest margin found so far; degree <= 2 (12 monomials: L,
LL, x) cannot. Degree <= 2 has gradient rank 6 at Ts (kernel 6) and a
transverse Hessian that is never positive definite (20000 kernel samples best
lmin6 1e-9). Degree <= 3 has gradient rank 7 (singular values 3.7106, 2.6748,
1.9176, 0.8706, 0.2809, 0.1731, 0.0575, 0, 0; kernel 26). The recorded
fixture b (||b|| = 1) gives Vtotal = Vpoly - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2
with gradient 1.2e-10 at Ts and full 9x9 Hessian eigenvalues (-0.000000,
-0.000000, 0.041852, 0.041852, 0.075313, 0.109657, 0.469569, 0.477931,
2.331284): two torus zeros and seven positive eigenvalues; Vpoly(Ts) =
-0.089470, Vtotal(Ts) = -0.339470; growth at R=20 in [3.9e4, 4.0e4];
random cubic kernel samples (20000) reach transverse lmin6 0.0163 and total
(radial + transverse, adding the radial term Hessian 2 u u^T) lmin7 0.0162.
Note the radial term is essential: the Vpoly-only Hessian of the
transverse-optimal cubic has an eigenvalue -0.08514, and the 2 u u^T term
makes the total Hessian positive on all seven non-torus directions.

Seed-1: H(1470) = -90.617810236, the easing-to-a-stall band [-91.0,-90.0)
hit. The window went down to a new all-time minimum -90.836397 at t=1443.29
(chunk 4811), rose to a local maximum -90.565444 at t=1463.73 (chunk 4879,
+0.271), then fell again to -90.6178. Bins -0.005, +0.003, +0.006, +0.019,
+0.022, +0.023, +0.015, +0.002, -0.004; last-3 -0.0138, mean +0.0067; drop
410.42% of the crest, H/peak2 -3.1042. S1 (-1.817) is the only large negative
driver; S3 (+0.608), S30+ (+0.572), S4 (+0.492), S2 (+0.196) and mid (+0.149)
offset. Aux: Z3w 0.997866826, E 783.526 (gamma 6.8668e-7), wall 0.5883 hit;
d0 0.072667 misses low by 3.3e-5.

Seed-3: H(522) = -59.720290948, the rebound band >-59.9 hit (turning-up band
missed above by 0.18). After a new all-time minimum -61.243147 at t=511.2
(chunk 1704) the twist rose sharply by +1.509 over the window: bins +0.028,
+0.121, +0.177; last-3 +0.198, mean +0.126; drop 217.20% of crest 2. S3
(+1.041) and S2 (+1.002) drive the rise; S30+ (-0.306) and mid (-0.288)
still drag; S1 +0.115. All four aux hit: Z3w 0.995432025, E 1554.129 (gamma
9.4031e-7), wall 0.6115, d0ex 0.013867 (flat).

## Update 2026-12-27: the joint CKM+lepton optimal spurion orientation is a strict local minimum of a cubic trace-ring potential; the cubic potential reduces to 9 sparse terms; seed-1 deepens monotonically to -91.76; seed-3 rebounds to -57.87 (ADR-409)

Route 2, joint-orientation cubic potential (new example z3_joint_cubic.rs
with the recorded fixture z3_joint_cubic_fixture.txt). ADR-405's global joint
fit of a free Hermitian spurion to CKM + mass-preserving leptons has total
0.026730570 (CKM part 0.005552567, lepton part 0.021178004; |J_PMNS| 27% low,
the rest within 4.7%). Its orientation u_j is shown here to be a strict local
minimum of a degree-3 Z3-invariant trace-ring potential with all 33 cubic
monomials: the recorded coefficient vector b (||b|| = 1) gives gradient
7.9e-11 at u_j and full 9x9 Hessian eigenvalues (-0, 0, 0.027320, 0.027320,
0.027320, 0.356800, 0.548949, 0.550463, 2.335639), i.e. two exact torus zeros
and seven positive eigenvalues (smallest 0.027320). At u_j the gradient matrix
G3 has rank 7 (singular values 3.608646, 2.640233, 1.903191, 0.876849,
0.313783, 0.126961, 0.059899, 0, 0), the torus tangent norms are 0.822166 and
0.727567, Vtotal(u_j) = -0.320403775, random kernel samples reach best lmin7
0.009442 (not a knife-edge), and the quartic growth at radius 20 is >= 3.76e4.
A single cubic invariant potential therefore stabilizes the joint quark+lepton
optimum: the single-spurion framework is consistent for both sectors at one
orientation, and the J_PMNS tension is a fit property, not a potential
obstruction (the construction is still a non-unique existence result).

Sparse cubic potential (new example z3_cubic_sparse.rs). Within the 33-term
cubic class, a deterministic xorshift search (k = 5..16) finds no positive
total-Hessian support for k <= 12 (best lmin7 <= 3.1e-7) and a first hit at
k = 13 (lmin7 0.003602587, support [1, 2, 4, 6, 9, 11, 13, 15, 21, 27, 29, 31,
32]). A drop/swap hill-climb with eigenvector ascent then reduces the support:
drops reach 10 terms with lmin7 0.031110; with swap passes it reaches 9 terms,
support [3, 6, 7, 9, 20, 27, 29, 31, 32] = L1L1, L2L2, L2L3, x1, L2L3L3, L2x3,
L3x2, u, v, with lmin7 0.004756830 (coeffs 3:+0.016627, 6:+0.817840,
7:-0.458258, 9:+0.082009, 20:+0.260990, 27:+0.024930, 29:+0.033547,
31:-0.131509, 32:+0.164250). Verification: gradient 5.6e-11; full 9x9 Hessian
2 torus zeros + 7 positive (0.004757, 0.044093, 0.099763, 0.111269, 0.114046,
1.951181, 2.549970); Vtotal(u0) = -0.261713723; growth at R=20 in [3.955e4,
4.066e4]. The sparse 9-term potential is the Ts (lepton-target) potential;
the analogous sparse reduction for the joint-optimal orientation u_j is open.

Seed-1: H(1500) = -91.760977379, the descent-continues band [-92.3,-90.8) hit
(all other bands missed). The window is a monotone descent (no extremum):
bins -0.030, -0.046, -0.045, -0.036, -0.042, -0.033, -0.026, -0.036, -0.043;
last-3 -0.0474, mean -0.0381. It crossed the previous all-time record
-90.836397 (t=1443.29) at t=1476.3 and H(1500) is the new all-time minimum.
Drop 414.33% of the crest, H/peak2 -3.1433. S2 (-1.094) is now the largest
negative driver (S1 nearly flat at -0.255); S5 (-0.345) and the mid remainder
(-0.316) drag; S4 (+0.375), S30+ (+0.275), S3 (+0.142) offset. Aux: Z3w
0.997903003, E 769.698 (gamma 7.6428e-7), d0 0.073467 hit; wall 0.5881 misses
low by 1e-4.

Seed-3: H(534) = -57.865280651, the rebound-continues band [-58.0,-56.5) hit
(the accelerating band missed below by 1.37). The rise is decelerating:
bins +0.182, +0.165, +0.123; last-3 +0.140, mean +0.155. Drop 213.56% of
crest 2, H/crest2 -1.1356. S2 (+1.430) and S3 (+1.145) drive the rebound;
S4 +0.295; S30+ (-0.299) and the mid remainder (-0.442) drag. Aux: E 1528.220
(gamma 9.0907e-7), wall 0.6124, d0ex 0.013867 hit; Z3w 0.995498266 misses
low by 1.7e-6.

## Update 2026-12-27: a 10-term sparse cubic potential for the joint-optimal orientation u_j; the recorded Ts cubic shows no deeper minimum and Ts as its dominant attractor; seed-1 accelerates to -94.68; seed-3 accelerates to -54.73 (ADR-410)

Route 2, sparse cubic potential for u_j (new example z3_joint_cubic_sparse.rs).
ADR-409 found a 9-term sparse cubic for the lepton target Ts and a 33-term
cubic for the joint orientation u_j. Repeating the search/reduction at u_j
gives: search k=5..11 no support with positive total-Hessian eigenvalue (best
<= 2.2e-8); k=12 first hit lmin7 0.002016032 at support [0, 2, 3, 11, 19, 20,
21, 24, 25, 26, 31, 32]. The drop/swap hill-climb reduces it to 10 terms:
final support [4, 6, 7, 9, 10, 13, 20, 27, 31, 32] = L1L2, L2L2, L2L3, x1,
x2, L1L1L2, L2L3L3, L2x3, u, v, lmin7 0.011736256 (coefficients 4:+0.001264,
6:+0.652347, 7:-0.453638, 9:+0.038996, 10:+0.293752, 13:+0.035829,
20:+0.267411, 27:+0.035043, 31:-0.299437, 32:+0.342288). Verification:
gradient 5.6e-11; full 9x9 Hessian 2 torus zeros + 7 positive (0.011736,
0.030418, 0.053701, 0.334501, 0.337707, 1.755367, 2.252975); Vtotal(u_j) =
-0.263064570; growth at R=20 in [3.959e4, 4.032e4]. (The numpy prototype
found the sibling support with 16 instead of 4; both have rank 7, kernel dim
3.) Both single-spurion orientations now admit sparse cubic potentials: 10
terms for u_j and 9 for Ts.

Route 2, landscape of the recorded Ts cubic (new example
z3_cubic_landscape.rs). The ADR-406 78-term quartic potential had a deeper
minimum at V = -0.50119; the recorded ADR-408 Ts cubic does not. In 200
xorshift gradient flows on the sphere (3000 steps, lr 0.05), 192 reach V
within 1e-4 of V(Ts) = -0.339469750, 199 within 1e-3, 163 within generator
distance 1e-3 and 190 within 1e-2 of Ts; no flow finds a deeper value (min V =
-0.339469750); the 8 outliers (|V - V0| >= 1e-4) are all still descending at
the 3000-step cap (tangential gradient 1.1e-3..6.7e-3). Ts is the dominant
attractor and, numerically, the global minimum of the recorded Ts cubic
potential.

Seed-1: H(1530) = -94.678549413, the re-acceleration band [-95.2,-93.8) hit
(all other bands missed). The descent accelerated monotonically through the
window (no extremum): bins -0.056, -0.072, -0.079, -0.086, -0.094, -0.104,
-0.110, -0.113, -0.128; last-3 -0.140, mean -0.097 (from -0.038). Drop 424.33%
of the crest, H/peak2 -3.2433. S2 (-1.518) is the largest negative driver, then
S3 (-0.585), the mid remainder (-0.364) and S1 (-0.272); S30+ (-0.204) is now
negative too; S4 (+0.071) is the only meaningful positive. Aux: Z3w
0.997923833, E 759.153 (gamma 6.0160e-7: first-15 6.4386e-7, second-15
5.5934e-7), wall 0.5881, d0 0.074267 all hit.

Seed-3: H(546) = -54.729648342, the accelerating-rebound band [-55.5,-54.0)
hit. The rebound accelerated monotonically: bins +0.180, +0.237, +0.286;
last-3 +0.359, mean +0.261. Drop 207.40% of crest 2, H/crest2 -1.0740. S2
(+1.591), S3 (+1.411), S1 (+0.358) and S4 (+0.318) drive; S6 (-0.192) and the
mid remainder (-0.225) drag. Aux: Z3w 0.995570705, E 1504.308 (gamma
8.6681e-7), wall 0.6129, d0ex 0.013967 (rising) all hit.

## Update 2026-12-27: globality audit of the recorded cubic potentials: only the 33-term Ts cubic is globally minimized by its target; the joint u_j cubic and both sparse cubics have deeper competing minima; seed-1 accelerates to -98.42; seed-3 accelerates to -49.65 (ADR-411)

Route 2, globality audit (new examples z3_joint_landscape.rs and
z3_sparse_landscape.rs). ADR-410 showed the recorded 33-term Ts cubic is
globally minimized by Ts (192/200 random gradient flows within 1e-4 of
V(Ts), no deeper minimum). The same 200-flow test on the other recorded cubic
potentials gives the opposite answer.

33-term joint u_j cubic (ADR-409 fixture): u_j is a LOCAL minimum only. Only
32/200 starts stay in its basin (still descending at the 3000-step cap),
while 168/200 reach two much deeper minima: V = -1.005591 (n=104) and
V = -0.988971 (n=64), about 3.1x deeper than V(u_j) = -0.320403775.

Sparse cubic potentials (coefficients parsed from the recorded
final,coeffs CSV rows, rounded to 6 decimals and renormalised): the 9-term Ts
potential has a deep minimum at V = -0.472347 reached by 101/200 starts (99
stay near Ts, still descending at the cap, V0 = -0.261713676); the 10-term
u_j potential has a deep minimum at V = -0.508025 reached by 98/200 starts
(102 near u_j, V0 = -0.263064576). The rounding shifts the gradients at the
targets only to ~5e-7 and ~1.6e-7.

So among the four recorded cubic potentials (33-term Ts, 33-term u_j, 9-term
Ts sparse, 10-term u_j sparse), only the 33-term Ts cubic has its target
orientation as the global minimum in the sampled flows. The existence
results of ADR-406..410 stand (a strict local minimum exists with explicit
coefficients), but parsimony costs globality and the joint-orientation
potential is only locally stabilized; global minimization is an additional
selection constraint not met by these b vectors.

Seed-1: H(1560) = -98.424321022, the re-acceleration-continues band
[-100.5,-97.5) hit (all other bands missed). The descent eased out of its
acceleration peak (bin -0.1408) and settled near -0.12 per unit: bins
-0.141, -0.127, -0.126, -0.130, -0.118, -0.117, -0.124, -0.117, -0.124;
last-3 -0.1231, mean -0.1249. Drop 437.16% of the crest, H/peak2 -3.3716.
S1 (-1.863) leads, then S3 (-0.996) and S2 (-0.881; its rate collapsed from
-0.059 to -0.015 per unit); S4 (+0.183) and S5 (+0.163) offset. Aux: Z3w
0.997947000, E 749.662 (gamma 5.5590e-7), wall 0.5880, d0 0.075267 all hit.

Seed-3: H(558) = -49.648327607, the accelerating-rebound band [-50.0,-48.5)
hit; the strong-rebound band [-51.8,-50.0) missed above by 0.352. Bins
+0.403, +0.434, +0.441; last-3 +0.4217, mean +0.4234; drop 197.43% of crest
2, H/crest2 -0.9743. S2 (+1.870), S1 (+1.272), S3 (+1.135) and S4 (+0.585)
drive the rise; S6 (-0.077) is the only meaningful negative. Aux: E 1481.345
(gamma 8.5871e-7), wall 0.6135, d0ex 0.014067 (rising) hit; Z3w 0.995626697
misses low by 3.3e-6.

## Update 2026-12-27: a cubic Z3-invariant trace-ring potential with the joint CKM+lepton orientation u_j as its global minimum; seed-1 eases to -101.37; seed-3 rebound decelerates to -44.89 (ADR-412)

Route 2, globality for the joint orientation (new example z3_joint_global.rs,
fixture z3_joint_global_coeffs.txt). ADR-411 showed the recorded 33-term joint
u_j cubic has u_j only as a local minimum (168/200 random flows reach deeper
minima) and posed the search over the 26-dim cubic critical family at u_j.
The iterative-lift candidate b found there (||b|| = 1, 33-term support) has
Vtotal(u_j) = -0.401352713, FD gradient 1.9e-10, and a 9x9 Hessian with 0
negative eigenvalues, the 2 structural zeros (U(1)^2 rephasing torus) and 7
positive eigenvalues (smallest 0.003036, largest 4.021139). In three 200-flow
seeds (same 200 xorshift starts, ITERS 3000, lr 0.05 protocol as ADR-410/411;
seeds 0x5EED_2026_1244, 0x1111, 0x2222) there are 0 deeper endpoints (0/600):
430/600 starts end within 1e-4 of V(u_j), 73/600 settle at a shallow secondary
minimum V = -0.382054 (4.8% above V(u_j), every one converged with |g_t| <
1e-6), and 97/600 are still slowly descending in the u_j basin at the step
cap. The candidate was obtained by lifting against the competing minima as
representatives (2 initial deep minima; round 0 added 2 more at -1.441455 and
-1.016922; the final b has margins 1.467597, 0.662426, 1.114904, 0.709318
against the 4 representatives).

Caveats: globality is established over sampled flows only (not analytically);
the two flat directions are structural; the candidate is full 33-term support
(no parsimony); the shallow -0.382054 minimum still captures about 12% of
starts. With the 33-term Ts cubic (ADR-408/410), both optimal orientations now
have an explicit cubic whose sampled-flow global minimum is the target; the
ADR-409/410 u_j cubic and both sparse cubics remain local-only (ADR-411).

Seed-1: H(1590) = -101.374102138, the easing band [-101.5,-99.0) hit (all
other bands missed). The descent slowed from -0.124 to -0.050 per unit: bins
-0.1241, -0.1242, -0.1226, -0.1171, -0.1142, -0.0960, -0.0785, -0.0818,
-0.0675; last-3 -0.0502, mean -0.0983; drop 447.26% of the crest, H/peak2
-3.4726. S1 (-2.887) is the only large negative driver; S3 (-0.191) and mid
(-0.180) drag; S4 (+0.124), S30+ (+0.216) and S2 (+0.009) offset. Aux: Z3w
0.997970105, E 740.228 (gamma 5.6668e-7), wall 0.5879, d0 0.076167 all hit.

Seed-3: H(570) = -44.893364248, the rebound-continues band [-45.5,-43.8) hit;
the rebound decelerated across the three 3-unit bins (+0.421, +0.392, +0.373)
and the last 3 units ticked back to +0.396; mean +0.3962; drop 188.10% of
crest 2, H/crest2 -0.8810. S2 (+1.597), S1 (+1.381), S3 (+0.717) and S4
(+0.407) drive the rise; every shell is positive (S6 +0.059, S30+ +0.307,
mid +0.254). Aux: Z3w 0.995688880, E 1458.441 (gamma 8.8345e-7), wall 0.6142,
d0ex 0.014167 hit; the last-6 gamma 8.9079e-7 sits just above the
parenthetical 7.8-8.8e-7 guide.

## Update 2026-12-27: the ADR-412 global cubic survives a 10x flow budget; sparse cubic lifts exist at 14, 15, 16 terms; seed-1 reaches -103.86; seed-3 rebound decelerates to -40.71 (ADR-413)

Route 2, robustness of the global minimum (new example z3_global_robust.rs).
With ITERS = 30000 (10x the ADR-412 budget) the 475 slow-descent stragglers of
the three ADR-412 seeds all converge within 1e-4 of V(u_j) (gap_max 2.3e-5 ..
5.3e-5), 0 deeper; two fresh seeds (0x3333, 0x4444) give 167 and 179 endpoints
within 1e-4 and 0 deeper. Across all 1000 long-budget flows, 873/1000 end
within 1e-4 of V(u_j) = -0.401352713, 127/1000 at the shallow minimum
V = -0.382054107, nothing deeper. That shallow minimum is a Z3-symmetric
(circulant, Fourier-diagonal) point where the U(1)^2 torus orbit collapses, so
it has no flat directions: its constrained tangential Hessian T^T (H - mu I) T
has 8 positive eigenvalues (0.130149, 0.130149, 0.350011, 0.350011, 0.426522,
0.426522, 1.452805, 2.702429), a strict local minimum on the sphere.

Route 2, sparse lifts (new example z3_sparse_lift.rs). The 9-term Ts support
admits no positive-definite critical point at u_j (best lmin7 = 0.000000 over
200000 directions), and the recorded 10-term u_j support fails the iterative
lift at round 1 (round-0 candidate margin 0.091705 gives 116/200 deeper flows,
min -0.543293; no PD+margin candidate survives the added representative). But
parsimony does not forbid globality: three sparse cubic potentials with u_j as
sampled-flow global minimum are found and verified (3 seeds x 200 flows each,
0 deeper in 600 flows; Hessian 0 negative / 2 structural zeros / 7 positive;
positive margins against the 4 deep-minimum representatives):
- 14 terms, V(u_j) = -0.522246003, lmin7 0.005175, max 3.017947, margins
  1.180671/1.181871/1.302068/1.227200, 546/600 flows within 1e-4;
- 15 terms, V(u_j) = -0.501897218, lmin7 0.009600, max 2.660171, margins
  0.320426/0.266391/0.338029/0.901031, 582/600 within 1e-4 (18 at -0.361684);
- 16 terms, V(u_j) = -0.677477424, lmin7 0.003896, max 3.645744, margins
  0.385341/0.412670/0.714934/0.935306, 488/600 within 1e-4, 599/600 within 1e-3.
The Rust survey (400 random supports for k=8..12, 150 for k=13..16) finds 12
PD supports of 2600 (k=8..10 none; k=11..16: 1, 2, 2, 1, 4, 2).

Seed-1: H(1620) = -103.864690370, the steady-descent band [-105.0,-102.5) hit
(easing/accelerating/strong-easing/turn/plunge all missed). The slope eased to
-0.0515 per unit then re-steepened to -0.1063: bins -0.0515, -0.0610, -0.0612,
-0.0704, -0.0854, -0.0969, -0.1003, -0.0990, -0.1063; last-3 -0.1039, mean
-0.0830; drop 455.80% of the crest, H/peak2 -3.5580. S1 (-3.450) is the only
large negative driver; S4 (+0.526), S30+ (+0.248), S2 (+0.247) and S5 (+0.082)
offset; mid (-0.156) drags. Aux: Z3w 0.997990785, E 730.960 (gamma 5.7093e-7),
wall 0.5881, d0 0.076767 all hit.

Seed-3: H(582) = -40.714013572, the rebound-continues band [-41.2,-39.4) hit;
the rebound decelerated across the three 3-unit bins (+0.3923, +0.3576,
+0.3208; last-3 +0.3128; mean +0.3483); drop 179.90% of crest 2, H/crest2
-0.7990. S1 (+1.612), S3 (+0.781), S2 (+0.681), S4 (+0.386) and mid (+0.394)
drive the rise. Aux: Z3w 0.995742979, E 1435.441 (gamma 9.1555e-7), wall
0.6151, d0ex 0.014267 hit.

## Update 2026-12-27: sparse cubic lifts at u_j exist down to 11 terms; seed-1 eases to -105.23 with a turn up; seed-3 rebound re-accelerates to -36.55 (ADR-414)

Route 2, the sparse-lift frontier (new example z3_min_support.rs, fixture
z3_min_support_coeffs.txt). ADR-413 recorded sparse lifts at 14, 15 and 16
terms and found no positive-definite critical support at k=8..10. Pushing
down: the independent survey (3000 random supports per k, 512 Gaussian
directions each) finds 0 PD supports at k=8, 9, 10 (9000 supports, 1.536M
directions), and 8, 9, 33 PD supports at k=11, 12, 13 (best lmin7 0.022187,
0.025487, 0.020109). The numpy prototype (same design) found 4, 17, 20 PD
supports and lift attempts on all 41 PD supports gave six new global lifts:
k=11 x1, k=12 x3, k=13 x2 (33 ended with no PD+margin candidate, 2 exhausted
four rounds). All six candidates are verified (3 seeds x 200 flows, ITERS
3000, 0 deeper / 600 flows each; 9x9 Hessian 0 negative / 2 structural zeros
/ 7 positive; margins positive against the 4 representatives):
- k11 [0,2,9,10,11,14,19,21,25,31,32]: V(u_j) = -0.761643307, lmin7 0.000108,
  max 4.452750, margins 0.550280/0.443431/0.889119/0.973405, n_lt_1e4
  120/120/118, competing minimum +0.088138 (4/3/4 flows);
- k12a [2,3,6,8,9,10,11,15,18,27,31,32]: V(u_j) = -0.492289272, lmin7 0.005361,
  max 2.607937, margins 0.501130/0.467609/0.851918/1.265336, n_lt_1e4
  192/191/190;
- k12b [1,2,6,10,14,15,18,21,27,28,31,32]: V(u_j) = -0.716265292, lmin7
  0.000529, max 4.146943, margins 0.615105/1.161762/0.816064/0.891394,
  n_lt_1e4 87/80/75, competing minimum +0.047343;
- k12c [1,2,8,10,14,19,24,25,27,28,31,32]: V(u_j) = -0.606167499, lmin7
  0.001857, max 2.963468, margins 0.420885/0.414577/0.882896/1.629227,
  n_lt_1e4 140/134/128;
- k13a [2,3,4,7,8,9,19,22,25,26,27,31,32]: V(u_j) = -0.570360981, lmin7
  0.000714, max 2.859299, margins 0.597116/0.333517/1.036471/1.590608,
  n_lt_1e4 130/126/118;
- k13b [0,1,2,3,6,7,8,10,12,25,30,31,32]: V(u_j) = -0.504108812, lmin7
  0.004051, max 2.663239, margins 1.363331/1.401860/1.359383/1.417958,
  n_lt_1e4 169/172/162.
Over sampled supports the smallest sparse cubic potential with u_j as
sampled-flow global minimum has 11 terms; together with ADR-413 sparse lifts
now span support sizes 11..16.

Seed-1: H(1650) = -105.233896108, the easing band [-105.5,-103.0) hit (steady,
accelerating, strong-easing, turn and plunge all missed). The descent eased to
a local minimum at chunk 5486 (t=1645.8, H=-105.246527587; quadratic refine
t=1645.9315, H=-105.246553473), the new all-time record, and turned up: last-3
slope +0.003646, mean -0.045640; bins -0.0952, -0.0872, -0.0854, -0.0751,
-0.0603, -0.0323, -0.0110, -0.0031, -0.0001. Drop 460.49% of the crest,
H/peak2 -3.6049. S1 (-2.830) is the only large negative driver and its rate
halved to -0.0731; S4 (+0.743), S2 (+0.492), S6 (+0.156), S30+ (+0.123)
offset; the total rate fell to -0.0097 over the last 50 units. Aux: Z3w
0.998005686 HIT, E 721.715 HIT (gamma 5.8415e-7), d0 0.077267 HIT, wall 0.5889
MISS high by 0.0003.

Seed-3: H(594) = -36.550096533, the rebound-continues band [-38.0,-36.2) hit;
the rebound re-accelerated within the window (+0.3246, +0.3336, +0.3517;
last-3 +0.3829; mean +0.3470); drop 171.73% of crest 2, H/crest2 -0.7173. S1
(+2.157) leads and re-accelerated, S3 (+0.513), S2 (+0.489) and mid (+0.405)
follow. Aux: Z3w 0.995828453, E 1411.811 (gamma 9.7165e-7), wall 0.6158, d0ex
0.014367 all hit.

## Update 2026-12-27: sparse cubic lifts at the leptonic orientation Ts exist down to 10 terms; seed-1 turns up to -104.95; seed-3 rebound held pace to -31.89 (ADR-415)

Route 2, sparse lifts at Ts (new example z3_ts_sparse_lift.rs, fixtures
z3_ts_global_lift_reps.txt and z3_ts_sparse_lift_coeffs.txt). The ADR-412..414
programme at the joint orientation u_j gave a 33-term lift cubic (sampled-flow
global minimum, robust at 10x budget) and sparse lifts at support sizes 11..16.
The same iterative lift at the leptonic PMNS orientation Ts (23 representatives:
the deep minimum of the recorded 9-term ts9 sparse cubic plus 22 deep endpoints
added while lifting) yields four sparse candidates whose sampled-flow global
minimum is Ts (3 seeds x 200 flows, ITERS 3000, 0 deeper / 600 flows each;
9x9 Hessian 0 negative / 2 structural zeros / 7 positive; positive margins
against the 23 representatives):
- ts10 [2,3,6,9,11,20,21,29,31,32]: V(Ts) = -0.750847514, lmin7 0.000515,
  max 4.338232, margins 0.000843/0.049030/1.004512, n_lt_1e4 65/59/53,
  competing minimum +0.083146;
- ts11 [2,3,6,7,9,21,28,29,30,31,32]: V(Ts) = -0.773062396, lmin7 0.000678,
  max 4.434474, margins 0.001007/0.049612/0.956879, n_lt_1e4 67/59/59,
  competing minimum +0.116274;
- ts12 [1,2,3,10,13,19,20,21,25,30,31,32]: V(Ts) = -0.775323406, lmin7 0.000658,
  max 4.445472, margins 0.001005/0.046553/0.954980, n_lt_1e4 67/54/55,
  competing minimum +0.118662;
- ts13 [1,2,3,9,12,17,19,21,23,29,30,31,32]: V(Ts) = -0.352494284, lmin7
  0.023262, max 2.351983, margins 0.025713/0.083577/1.044205, n_lt_1e4
  195/192/197, competing minimum -0.289918.

The recorded 9-term ts9 support is already a strict local minimum at Ts
(lmin7 0.004757) but its critical family (dim 3; 12421/400000 sampled directions
PD, best lmin7 0.004959) has no PD direction with positive margin against the
representatives (best PD margin -0.005557), so it does not lift; the degenerate
9-term family from nominal support [5,7,13,19,21,26,27,28,31,32] (effective
support [7,13,19,21,26,27,28,31,32], dim 3; best lmin7 0.002390) likewise has
best PD margin -0.017233 and does not lift. The Ts survey (Rust xorshift seed
0x5EED_2026_4608+k; 3000 supports x 512 directions for k=8..13, 1000 for
k=14..16) finds no PD support at k=8..10, a first degenerate PD support at
k=11 (min effective size 10) and PD supports at k=12..16 (10/19/6/22/37, many
degenerate). Forced-zero coordinates mean a nominal support can hide a smaller
effective support; three of the four Ts lifts came from degenerate nominal
supports, so the recorded candidates are quoted by their effective supports
(10, 11, 12, 13 terms). At u_j the numpy survey's 41 PD supports were all
non-degenerate and the nine lifts have supports 11..16.

Both optimal orientations now have explicit sparse cubic Z3-invariant
trace-ring potentials whose sampled-flow global minimum is the target: u_j at
11..16 terms, Ts at 10..13 terms (Ts's smallest, 10 terms, is one below u_j's
smallest, 11).

Seed-1: H(1680) = -104.948797408, the flat-stall band [-106.0,-104.5) hit
(descent-resumes, rebound, strong-rebound, very-strong and plunge all missed).
The window is not a new record: its most negative sample is -105.232862 at
chunk 5501 (t=1650.3), 0.0137 above the all-time record -105.246553 at
t=1645.93. After a local max at t=1655.33 (H=-105.216517) and a local min at
t=1659.61 (H=-105.223355) the chain rose steadily: bins +0.0043, +0.0010,
-0.0020, +0.0030, +0.0051, +0.0098, +0.0139, +0.0170, +0.0234; last-3 +0.0216,
mean +0.0095; drop 459.51% of the crest, H/peak2 -3.5951. S1 (-1.486) kept
falling with its rate eased to -0.0405; S4 (+1.068) and S2 (+0.759) drove the
rise; all four aux hit (Z3w 0.998030590, E 711.623, gamma 6.5502e-7, wall
0.5895, d0 0.077867).

Seed-3: H(606) = -31.890131155, the rebound-continues band [-33.6,-31.8) hit
by 0.090 (accelerating, very-strong, easing, stalling and plunge all missed).
The rebound wobbled and re-accelerated: bins +0.3933, +0.3536, +0.3786; last-3
+0.4288; mean +0.3883; drop 162.58% of crest 2, H/crest2 -0.6258. S1 (+2.528)
stayed the largest driver at a steady rate, S2 (+0.893) and S3 (+0.878)
accelerated; all four aux hit (Z3w 0.995910665, E 1390.227, gamma 9.1640e-7,
wall 0.6166, d0ex 0.014467).

## Update 2026-12-28: u_j keeps a minimum sparse lift of 11 terms under effective-support bookkeeping; seed-1 resumes its descent to -106.92 (new record); seed-3 rebound accelerates to -25.39 (ADR-416)

Route 2, effective-support bookkeeping at u_j (new example z3_uj_survey_eff.rs,
fixtures z3_uj_k10_coeffs.txt, z3_uj_k10_reps6.txt). ADR-415 showed at Ts that
a nominal support can hide a smaller effective support (forced-zero family
coordinates) and that the smallest sparse lift there is 10 terms. At u_j the
Rust survey with the same design and effective-support bookkeeping (xorshift
seed 0x5EED_2026_4708+k; 3000 supports per k for k<=13, 1000 for k>=14, 512
directions) finds: 0 PD supports at k=8, 9, 10 (best lmin7 0.000014 at k=10);
3 PD supports at k=11 (23 PD directions, min effective size 11, best lmin7
0.010113), 10 at k=12, 23 at k=13, 17 at k=14, 27 at k=15, 39 at k=16; no
degenerate PD support at u_j in 18000 sampled supports. A separate fresh numpy
survey (rng 41010, 3000 supports at k=10, 512 directions) found one PD
support, non-degenerate: UJ10 = [7, 9, 14, 16, 19, 20, 29, 30, 31, 32], family
dim 3, best lmin7 0.002504 - the first 10-term PD support at u_j (6800 k=10
supports in four earlier surveys had none). The Rust example tests it: the
UJ10 family (200000 directions) has 4414 PD directions, 46 of them with
positive margin against the 4 ADR-412 representatives (best lmin7 0.002757,
best PD margin 0.001485, best unrestricted 0.099512). The recorded best
candidate (fixture z3_uj_k10_coeffs.txt) has V(u_j) = -0.265432113, lmin7
0.000393, max 2.581433, margins 0.001604/0.071829/0.152593 vs the 4 reps, and
flows to deeper minima: 114/121/120 of 200 endpoints per seed (n_lt_1e4
22/16/15), with new deep minima at V = -1.254074 (87/92/84 flows) and
-0.567791 (27/29/36); margins of the candidate vs 6 reps min -0.988641. After
adding those two endpoints as representatives the 6-rep scan (200000
directions) finds 4425 PD directions, n_ok 0, best PD margin -0.740409, best
unrestricted -0.002053. The prototype's attempts on the 3 newly sampled k=11
PD supports also failed. So the minimum sparse lift at u_j remains 11 terms
(nine lifts at 11..16, ADR-413/414) and at Ts 10 terms (four lifts at 10..13,
ADR-415); the lift frontier is now mapped at both orientations.

Seed-1: H(1710) = -106.917396006, the descent-resumes band [-108.0,-106.0)
hit (stall, rebound-continues, accelerating, strong, very-strong and plunge
all missed). The rebound peaked at chunk 5606 (t=1681.69, H=-104.931133) and
the chain descended steadily: bins -0.0003, -0.0333, -0.0652, -0.0842,
-0.0833, -0.0890, -0.0820, -0.0784, -0.0797; last-3 -0.0704, mean -0.0656;
H(1710) is the new all-time record by 1.671 over -105.246553; drop 466.25% of
the crest, H/peak2 -3.6625. S1 (-2.738) is the only large negative driver;
S3 (-0.268), S5 (-0.234) also fall; S2 (+1.021) and S4 (+0.379) offset. Aux:
Z3w 0.998049764, E 701.418 (gamma 6.8148e-7), wall 0.5902, d0 0.078267 all
hit.

Seed-3: H(618) = -25.393584190, the accelerating-rebound band [-26.0,-24.0)
hit (rebound-continues, strong, very-strong, easing, stalling and plunge all
missed). The rebound accelerated: bins +0.4541, +0.5305, +0.5988; last-3
+0.5989; mean +0.5414; drop 149.83% of crest 2, H/crest2 -0.4983. S1 (+2.661),
S2 (+1.720), S3 (+1.364), S5 (+0.435) and S4 (+0.298) all accelerate. Aux:
Z3w 0.995970257, E 1370.489 (gamma 8.6332e-7), wall 0.6174, d0ex 0.014567 all
hit.

## Update 2026-12-28: the recorded sparse lifts reduce by one term, and the two smallest are one-term irreducible; seed-1 eases to a new record at -107.46 then turns up; seed-3 rebound holds pace to -18.74 (ADR-417)

Route 2, the sparse-lift lattice (new example z3_drop_reduce.rs, fixture
z3_drop_candidates.txt). ADR-413..416 recorded nine sparse lifts at u_j
(sizes 11..16) and four at Ts (10..13) with minimum sizes 11 and 10. Testing
one-term reductions (drop each monomial of a recorded support, rescan and lift
on the drop support): the two smallest lifts are one-term irreducible. Every
drop support of u_j k11 (11 drops) and Ts ts10 (10 drops) is a 3-dim critical
family with no positive-definite direction (best lmin7 0 over 8192 sampled
directions each in the Rust scan and 100000 in the prototype), although their
unrestricted margins reach +0.4447 (u_j) and +0.0254 (Ts). Every larger lift
has 2..9 drop supports with PD directions and positive margins (Rust scan:
n_ok_drops k12a 4, k12b 3, k12c 2, k13a 5, k13b 6, k14 8, k15 8, k16 9,
ts11 3, ts12 4, ts13 3; best PD margins 0.0083..1.2923), and the prototype
lift on them yields 41 one-term reductions that are globally minimized at the
target in sampled flows: 33 at u_j (effective sizes 11 (4), 12 (8), 13 (7),
14 (6), 15 (8)) and 8 at Ts (10 (2), 11 (5), 12 (1)). Two ts13 drops land on a
shared degenerate 11-term support [1,2,3,9,12,19,21,29,30,31,32]. All 41
candidates are recorded and verified in the Rust example (||G b|| ~1e-12..3e-11,
Hessian 0/2/7, margins positive, 0 deeper in the seed-s1 200-flow test each).
The six minimum-size reductions are flow-verified with three seeds (0 deeper
in 600 flows each):
- u_j 11 terms: k12a_d18 V(u_j) = -0.409564966, k12b_d18 -0.715669838
  (competing minimum +0.047133), k12c_d25 -0.598096855, k12c_d28 -0.604419701;
- Ts 10 terms: ts11_d9 V(Ts) = -0.328143309, ts11_d28 -0.300203158.
So the minimum sparse supports stay at 11 (u_j) and 10 (Ts); the recorded
lifts sit atop a set of reduced lifts down to those sizes, and the drop scan
brackets the minimum from both sides.

Seed-1: H(1740) = -107.051495540, the easing band [-108.5,-106.5) hit
(accelerating, steady, strong-easing, turn and plunge all missed). The
descent slowed to a local minimum at chunk 5755 (t=1726.616, H=-107.460824),
the new all-time record by 0.543 over -106.917396, and then turned up: bins
-0.0570, -0.0481, -0.0355, -0.0191, -0.0133, +0.0016, +0.0205, +0.0290,
+0.0406; last-3 +0.0474, mean -0.0045; H(1740) sits 0.409 above the record;
every sample is below the old record; drop 466.71% of the crest, H/peak2
-3.6671. S1 (-1.972) is the only large negative driver and its rate halved;
S2 (+1.411) and S4 (+0.608) drive the rise after 1725. Aux: Z3w 0.998080993,
E 691.125 (gamma 7.0777e-7), wall 0.5912, d0 0.078767 all hit.

Seed-3: H(630) = -18.743361899, the rebound-continues band [-20.4,-18.4) hit
at its upper edge (all other bands missed). The rebound held pace: bins
+0.5717, +0.5379, +0.5450; last-3 +0.5593; mean +0.5542; drop 136.78% of crest
2, H/crest2 -0.3678. S1 (+3.071), S2 (+1.747), S3 (+1.547) lead; mid (-0.226)
drags. Aux: Z3w 0.996032962, E 1351.649 (gamma 8.4755e-7), wall 0.6183, d0ex
0.014667 all hit.

## Update 2026-12-28: the reduction lattice continues (140 second-generation reductions, 24 at the minimum sizes); the 11-term u_j reductions are one-term irreducible and two new 9-term PD families at Ts do not lift; seed-1 rebound accelerates to -104.07; seed-3 rebound decelerates to -12.87 (ADR-418)

Route 2, second-generation reductions (new example z3_drop2.rs, fixture
z3_drop2_candidates.txt). ADR-417 reduced the recorded sparse lifts by one
term (41 first-generation reductions) with the two smallest lifts irreducible.
Dropping one more term from each of the 41 reductions: 522 drop supports were
scanned in the prototype (u_j 435, Ts 87) and 140 lifted globally (u_j 132,
Ts 8). By effective size: u_j 11 (16), 12 (28), 13 (29), 14 (59); Ts 10 (8).
The 24 minimum-size second-generation candidates (16 at u_j with 11 terms,
8 at Ts with 10 terms) are two-term reductions of the recorded lifts, e.g.
k13a_d4_d9 V(u_j) = -0.590552753, k13b_d12_d1 -0.424766883, ts12_d1_d13
V(Ts) = -0.491373688, ts13_d23_d12 -0.306757285. All 140 are recorded and
verified in the Rust example (||G b|| 1.35e-12..3.37e-11, Hessian 0/2/7, lmin7
0.000101..0.016613, max 1.844847..5.193211, margins 0.003056..2.367751, 0
deeper in the seed-s1 200-flow test each); the 24 minimum-size ones are
flow-verified with 3 seeds (0 deeper in 600 flows each; the weakest are
k13b_d12_d2 and k13b_d2_d12 with n_lt_1e4 12/10/6 and 21/16/15 of 200).

The Rust drop scan of the six minimum-size first-generation reductions (64
drop supports, 8192 directions each) shows: all 44 drop supports of the four
u_j 11-term reductions have no PD direction (best lmin7 0, unrestricted
margins 0.166..0.767) - they are one-term irreducible at u_j, joining u_j k11.
At Ts the 10-term reductions ts11_d9 and ts11_d28 each have one drop support
with PD directions (drop 2, 9-term families [3,6,7,21,28,29,30,31,32] and
[3,6,7,9,21,29,30,31,32]; Rust n_pd 78 and 146, best lmin7 0.001729 / 0.002760,
best PD margins 0.003654 / 0.005329; prototype 953 / 1542 of 100000, margins
0.003689 / 0.005504), but neither lifts (no PD+margin candidate at round 1).
Four 9-term PD families are now known at Ts (ts9, eff9, these two) and none
is liftable. The minimum sparse support stands at 11 terms (u_j) and 10 terms
(Ts), now bracketed from both sides at both orientations.

Seed-1: H(1770) = -104.072507082, the accelerating-rebound band [-104.5,-101.5)
hit (all other bands missed). The rebound from the 1726.62 minimum accelerated
throughout the window: bins +0.0537, +0.0656, +0.0762, +0.0889, +0.1059,
+0.1116, +0.1207, +0.1202, +0.1267; last-3 +0.1322, mean +0.0993; lands almost
exactly on the re-acceleration parent (-104.05). No new record: the window's
most negative sample is -107.036514 at chunk 5801, 0.424 above -107.460824.
Drop 456.51% of the crest, H/peak2 -3.5651. S2 (+3.371) is now the largest
driver of the rise, S4 (+0.612), S1 (+0.336, turned positive), mid (+0.218);
S3 (-1.455) the only large negative driver. Aux: Z3w 0.998109810, E 681.689
(gamma 6.6762e-7), wall 0.5920, d0 0.079167 all hit.

Seed-3: H(642) = -12.870696740, the rebound-continues band [-12.9,-11.1) hit
by 0.029 above the easing edge (all other bands missed). The rebound
decelerated: bins +0.5441, +0.4933, +0.4698; last-3 +0.4404; mean +0.4894;
drop 125.26% of crest 2, H/crest2 -0.2526. S1 (+2.671) remains the largest
driver, S3 (+1.827) second, S2 (+1.261) third; mid (-0.377) and S30+ (-0.210)
drag. Aux: Z3w 0.996084820, E 1334.222 (gamma 8.0526e-7), wall 0.6195, d0ex
0.014667 (flat) all hit.

## Update 2026-12-28: the third-generation drop scan lifts nothing and the reduction lattice is saturated; six 10-term PD supports at u_j, four 9-term PD families at Ts, none liftable; seed-1 rebound decelerates to -101.71; seed-3 rebound holds pace to -7.47 (ADR-419)

Route 2, third-generation drop scan (new example z3_drop3.rs). ADR-418
recorded 140 second-generation reductions (two-term reductions of the recorded
sparse lifts), 24 at the minimum sizes (16 u_j 11-term, 8 Ts 10-term). Dropping
one more term from each (256 drop supports: 176 at u_j, 80 at Ts; prototype
100000 directions per drop support): 0 lifts. Ten drop supports have
positive-definite directions with positive margins against the target
representatives - all at u_j, all at drop 2 of the ten k13a_* reductions - and
they define five distinct 10-term supports:
[3,7,8,19,22,25,26,27,31,32], [3,7,8,9,19,22,26,27,31,32],
[3,4,7,8,19,25,26,27,31,32], [3,4,7,8,19,22,26,27,31,32],
[3,4,7,8,9,19,26,27,31,32].
The Rust scan (8192 directions per drop support) gives n_pd 33..679, best
lmin7 0.000426..0.002970, best PD margins 0.075..0.148 for these ten drops;
the prototype (100000 directions) gives n_pd 473..7953 and margins
0.0749..0.1478, and every one fails at lift round 1 (after the deep endpoints
of the round-0 candidate are added, no PD direction with positive margin
remains). With UJ10 (ADR-416) there are six recorded 10-term PD supports at
u_j, all positive-margin and none liftable. The six k13b_* u_j 11-term
reductions are one-term irreducible (all 66 drops n_pd 0), and at Ts none of
the 80 drops of the eight second-generation 10-term reductions has a PD
direction (the four known 9-term PD families remain ts9, eff9 and the two
drops of the first-generation ts11_* reductions). The minimum sparse support
stands at 11 terms at u_j and 10 at Ts; the reduction counts across three
generations (41/164, 140/522, 0/256) show the lattice saturated at the minimum
sizes and the PD frontier mapped from below.

Seed-1: H(1800) = -101.709762071, the rebound-continues band [-103.5,-101.0)
hit (all other bands missed). The rebound decelerated steadily through the
window: bins +0.1344, +0.1375, +0.1220, +0.1002, +0.0816, +0.0639, +0.0547,
+0.0402, +0.0205; last-3 +0.0215, mean +0.0788; it stalls near +0.021 per
unit at the end. No new record: the most negative sample is -104.033794 at
chunk 5901, 3.427 above -107.460824. Drop 448.41% of the crest, H/peak2
-3.4841. S2 (+2.176) remains the largest driver but its rate fell by two
thirds (+0.1096 to +0.0355); S1 (+0.787), S4 (+0.430); S3 (-1.468) eases;
mid (+0.070) turns slightly positive. Aux: Z3w 0.998126109, E 673.228 (gamma
6.1456e-7), wall 0.5928, d0 0.079567 all hit.

Seed-3: H(654) = -7.465960128, the rebound-continues band [-8.9,-7.1) hit
(all other bands missed; 0.366 short of the accelerating band). The rebound
held a near-constant pace: bins +0.4498, +0.4750, +0.4522; last-3 +0.4242;
mean +0.4504; drop 114.65% of crest 2, H/crest2 -0.1465. S1 (+2.437) has
re-accelerated to the largest driver (rate +0.2054), S3 (+2.018) second, S2
(+1.014) third and slowing; S5 (-0.175) turned negative; mid (-0.426) is the
main negative. Aux: Z3w 0.996141819, wall 0.6205, d0ex 0.014767 hit; E
1317.639 misses its band low by 0.361 (gamma 7.8608e-7).

## Update 2026-12-29: no candidate-choice lift at the positive-definite frontier (all 96 frontier candidates have 114..188 deeper endpoints of 200; 23 of 24 control candidates clean; ts9 and eff9 have no PD positive-margin direction); seed-1 rebound re-accelerates to -100.30; seed-3 rebound eases to -3.16 (ADR-420)

Route 2, candidate-choice flow scan (new example z3_frontier_flow.rs; new
fixtures z3_frontier_families.txt and z3_frontier_coeffs.txt; results 275
lines; 1 unit test; 68.2 s). ADR-419 left open whether the failure of the
positive-definite frontier families at lift round 1 is a property of the
family or only of the single candidate that the iterative representative
protocol samples. The scan tests that directly: 12 families (6 u_j 10-term
frontier supports uj10, uj10a..e; 4 Ts 9-term families ts9, eff9, ts9a, ts9b;
controls ctl_k11 k=11 and ctl_ts10 k=10), 120 candidates selected from 200000
Gaussian directions per family in the critical cone (lambda_min7 > 1e-4,
positive margin against the target representatives; 12 per family: 6 top by
margin + 6 quantiles; ts9 and eff9 have no PD positive-margin direction at
all, n_ok 0, best PD margins -0.005650 and -0.017881). Flow test
(seed 0x5EED_2026_1244, N=200, ITERS=3000, lr=0.05): every one of the 96
frontier candidates has 114..188 deeper endpoints (min V -1.254..-0.276),
while the two controls contain 23 clean candidates of 24 (ctl_k11 11 of 12,
ctl_ts10 12 of 12). The prototype (numpy/jax) matches the Rust run on all 8
fields per candidate (0 mismatches). So there is no candidate-choice lift at
the frontier: the failure belongs to the family, the flow criterion detects
the recorded lifts (ctl_k11, ctl_ts10), and the minimum sparse support stays
11 terms at u_j and 10 at Ts (six 10-term PD supports at u_j, four 9-term PD
families at Ts, all positive-margin and none liftable under either protocol so
far). The remaining Route-2 route is the constrained optimisation over the PD
cone with the accumulated representatives already included (ADR-419 open step
c), or an analytic selection criterion for b; the J_PMNS -27% fit tension
remains fit-level.

Seed-1: H(1830) = -100.299702081, the rebound-continues band [-100.8,-99.0)
hit (all other bands missed). After the stall at +0.021 per unit at 1800 the
rebound re-accelerated across the window: bins +0.0291, +0.0328, +0.0360,
+0.0473, +0.0500, +0.0493, +0.0531, +0.0572, +0.0596; last-3 +0.0591, mean
+0.0470. No new record: the most negative sample is -101.701954 at chunk 6001,
4.241 above -107.460824. Drop 443.58% of the crest, H/peak2 -3.4358. S1
(+1.140) became the largest driver with its rate doubled (+0.0503), S2
(+0.525) fell to +0.0117, S3 (-0.540) eased, S4 +0.362, S5 -0.074, mid -0.185.
Aux: Z3w 0.998140267, E 666.046 (gamma 5.3390e-7), wall 0.5938, d0 0.080067
all hit.

Seed-3: H(666) = -3.157943909, the rebound-continues band [-3.7,-1.9) hit
(all other bands missed). The rebound decelerated but stayed positive: bins
+0.4015, +0.3691, +0.3467; last-3 +0.3111, mean +0.3590; drop 106.20% of
crest 2, H/crest2 -0.0620. S3 (+1.975) became the largest driver (+0.1619),
S1 (+1.832) slowed (+0.1341), S2 +0.759, S4 +0.368, S5 -0.310, mid -0.425.
Aux: Z3w 0.996186561, E 1301.851 (gamma 7.6701e-7), wall 0.6215, d0ex 0.014967
all hit; backbone vs seed 1 at 660/666: dZ3 -0.000132/-0.000143, dE -6.02%/
-5.98%, dwall +0.0440/+0.0448, dd0 -0.034700/-0.034600.

## Update 2026-12-30: no lift at the positive-definite frontier under constrained margin optimisation either (both controls lift round 0; all 8 frontier families with a PD positive-margin direction fail round 0 and turn no_positive_margin round 1; minimum stays 11 / 10); seed-1 rebound decelerates to -98.78; seed-3 rebound crosses zero to +0.16 (ADR-421)

Route 2, constrained margin optimisation over the positive-definite cone with
accumulated representatives (new example z3_frontier_opt.rs; results 115
lines; 1 unit test; 25.8 s). ADR-420 left open the constrained optimisation
over the PD cone with the accumulated representatives already included
(ADR-419/420 open step c). The 12 families, the same accumulated
representatives (4 at u_j, 23 at Ts) and the same round-0 candidate flow test
were reused, with the PD constraint lambda_min7 >= 1e-4 imposed inside the
search: b = B z on the unit sphere of the family's critical space, margin
m(z) = min over reps of b.(M(d_r) - M(u_target)), 100000 Fibonacci directions
(d=3) or 36x56x56 Hopf grid (d=4), pattern-search refinement from up to 8
diverse PD scan points (180 circle / 160 S^2 directions, h0 0.05 halving 24
times, max 80 accepted moves per scale), then round 1 adding up to 300 deep
endpoints as new reps. Controls lift at round 0 (ctl_k11 0.444564, ctl_ts10
0.025409, n_deeper 0). All 8 frontier families with a positive-margin PD
direction fail round 0 (113..180 deeper endpoints of 200, min V -1.254..
-0.295) and have no positive-margin PD direction at round 1 once the deep
endpoints are added (margins -0.737741, -0.064564, -0.059684, -0.063540,
-0.540304, -0.447134, -0.002693, -0.001650; reps added 2 each u_j family, 20
ts9a, 14 ts9b); ts9 and eff9 are no_positive_margin at round 0 (margins
-0.004113, -0.013125). Prototype matches within 1e-6 on all 20 round records
(0 mismatches); 9/9 bands HIT. So no lift exists at the positive-definite
frontier below the minimum sparse support under all three tested protocols
(iterative representative accumulation, candidate-choice flow scan,
constrained margin optimisation); the minimum sparse support stays 11 terms
at u_j and 10 at Ts. Remaining: an analytic selection criterion for b and an
analytic proof that the frontier families admit no positive-margin PD
direction against the full orbit; the J_PMNS -27% fit tension remains
fit-level.

Seed-1: H(1860) = -98.782936241, the rebound-continues band [-99.5,-98.0)
hit (all other bands missed). The rebound continued at a slowing pace: the
slope peaked at +0.062103 in 1842.3-1845.3 then fell through +0.054927,
+0.043179, +0.025919 and the last 3 units +0.016578; mean +0.050559. No new
record: the most negative sample is -100.282308 at chunk 6101, 7.179 above
-107.460824. Drop 438.39% of the crest, H/peak2 -3.3839. S1 (+1.754) remained
the largest driver with rate easing from +0.0615 to +0.0554, S2 +0.402
steady, S3 -0.712 turned more negative, mid -0.044, S30+ +0.042. Aux: Z3w
0.998154588, E 658.617 (gamma 5.6448e-7), wall 0.5949, d0 0.080667 all hit.

Seed-3: H(678) = +0.161620747, the rebound-continues band [-1.5,+0.2) hit
(all other bands missed; the accelerating band [+0.2,+2.2) missed below by
only 0.038). The rebound held a near-constant pace: bins +0.2757, +0.2637,
+0.2759; last-3 +0.2914, mean +0.2766; crossed zero at t=677.4464 between
chunks 2258 and 2259, the first zero crossing since the descent from crest 2
(H back above its starting value); drop 99.68% of crest 2, H/crest2 +0.0032.
S3 (+1.728) the largest driver (+0.1390), S2 +1.069 (rate rose to +0.1054),
S1 +0.842 (rate eased to +0.0601), S4 +0.301, S5 -0.455, mid -0.398. Aux:
Z3w 0.996206601, E 1287.632 (gamma 7.0687e-7), wall 0.6222, d0ex 0.015167 all
hit; backbone vs seed 1 at 672/678: dZ3 -0.00016/-0.00017, dE -5.92%/-5.85%,
dwall +0.0452/+0.0456, dd0 -0.034500/-0.034300.

## Update 2026-12-31: exact frontier certificate (all 10 frontier families certified over the whole critical sphere, 0 counterexample, controls positive; minimum stays 11 / 10); seed-1 near-stall then re-accelerates to -98.24; seed-3 accelerates to +3.92 (ADR-422)

Route 2, interval branch-and-bound certificate at the positive-definite
frontier (new example z3_frontier_cert.rs; results 87 lines; 1 unit test;
16.9 s). ADR-421 left open whether the lift failure at the frontier was a
finite-scan artefact. The certificate answers that: H(z) = H0 + sum_k z_k Hk
on the critical unit sphere S^2, M = H0^2 + sum_k Hk^2, its two smallest
eigenvectors span the common kernel V0 of H0 and the family Hessians (2-dim;
sv_gap > 7e7, kern_res < 7.3e-10), W its 7-dim orthonormal complement,
K(z) = W^T H(z) W; ev[2](H(z)) >= 1e-4 holds iff lambda_min(K(z)) >= 1e-4 on
the PD cone. Each family is split over the six cube-map faces of S^2 and
branch-and-bound prunes a box when the interval margin upper bound U <= 0 or
when ev0(K(zc)) + sum_k rad_k |v^T Kk v| + 1e-12 < 1e-4 - safety (safety
1.0e-7); a centre with m(zc) > 0 and exact ev[2](H(zc)) >= 1e-4 would be a
counterexample. Round-0 optimiser + flow test reproduced wave 52 exactly
(reps added 2 each u_j family, 20 ts9a, 14 ts9b; finals
6/6/6/6/6/6/23/23/43/37). Result: all 10 frontier families certified (1348
boxes, 0 leaf, 0 counterexample, depths 4..13; uj10 22, uj10a 78, uj10b 186,
uj10c 158, uj10d 130, uj10e 150, ts9 138, eff9 290, ts9a 98, ts9b 98); both
controls remain positive checks (ctl_k11 0.444564, ctl_ts10 0.025409, boxes
0); 10/10 bands HIT; prototype matches box/prune/depth counts exactly.
Together with ADR-421 the frontier lift failure holds on the whole critical
sphere against the accumulated representatives, and the minimum sparse
support stays 11 terms (u_j) / 10 terms (Ts). Remaining: an analytic
selection criterion for b and a proof against the full orbit; the J_PMNS
-27% fit tension remains fit-level.

Seed-1: H(1890) = -98.240633112, the stall/oscillation band [-99.5,-98.0)
hit (all other bands missed). The rebound decelerated to a near-stall then
re-accelerated: bins +0.011760, +0.006983, +0.004161, +0.011245, +0.015740,
+0.018478, +0.027692, +0.031226, +0.027152; last-3 +0.027753, mean +0.018077.
No new record (window min -98.779254 at chunk 6201, 8.682 above -107.460824).
Drop 436.53% of the crest, H/peak2 -3.3653. S1 (+0.288, rate eased to
+0.0055), S2 +0.302 steady, S3 -0.735, S4 +0.370, S30+ +0.155, mid +0.089.
Aux: Z3w 0.998174172, E 650.322 (gamma 6.4554e-7), wall 0.5959, d0 0.081267
all hit; the parenthetical gamma band missed (gamma rose).

Seed-3: H(690) = +3.920548950, the re-acceleration band [+3.2,+4.5) hit (all
other bands missed). Bins +0.295882, +0.315215, +0.324464; last-3 +0.320839,
mean +0.313244; drop 92.31% of crest 2, H/crest2 +0.0769. S2 (+1.644) is now
the largest driver (rate rose to +0.1448), S3 +1.366, S1 +0.647, S4 +0.402,
S30+ +0.220, S5 -0.371, mid -0.216. Aux: Z3w 0.996252580, E 1273.493 (gamma
7.2083e-7), wall 0.6230, d0ex 0.015267 all hit and gamma band hit; backbone
vs seed 1 at 684/690: dZ3 -0.00018/-0.00019, dE -5.80%/-5.76%, dwall
+0.0460/+0.0461, dd0 -0.034300/-0.034100.

## Update 2026-12-31: chain wave 54 (seed-1 continues to -97.58; seed-3 decelerates slightly to +7.32; Route-2 frontier certificate unchanged) (ADR-423)

No new Route-2 computation this wave: ADR-422 closed the frontier lift question
computationally (all 10 frontier families certified, 1348 boxes, 0
counterexample) and the remaining routes (analytic selection criterion for b,
proof against the full orbit) need theory construction. The two chains ran
strictly sequentially.

Seed-1: H(1920) = -97.577498184, the rebound-continues band [-98.0,-96.0) hit
(all other bands missed). The rebound decelerated to a trough bin +0.013523
(1908.3-1911.3) then revived: bins +0.028401, +0.030069, +0.024272, +0.018845,
+0.017828, +0.017379, +0.013523, +0.015510, +0.023732; last-3 +0.031532, mean
+0.022104. No new record (window min -98.232257 at chunk 6301, 9.229 above
-107.460824; H(1920) 9.883 above it). Drop 434.26% of the crest, H/peak2
-3.3426. S4 (+0.429) is now the largest driver, mid +0.265, S5 +0.184, S1
+0.030; S3 -0.249, S2 -0.017. Aux: Z3w 0.998185147, E 642.644 (gamma
6.1238e-7; dE -7.6779), wall 0.5971, d0 0.081867 all hit, and the gamma band
5.5-7.0e-7 hit.

Seed-3: H(702) = +7.321830019, the re-acceleration band [+7.0,+8.5) hit (all
other bands missed). Bins +0.303107, +0.280295, +0.279162; last-3 +0.266642,
mean +0.283440; the rebound slopes down slightly but stays positive. Drop
85.63% of crest 2, H/crest2 +0.1437. S2 (+1.525) still the largest driver, S3
+1.016, S1 +0.519, S4 +0.408, S30+ +0.288; S5 -0.347, mid -0.074. Aux: Z3w
0.996285315, E 1260.534 (gamma 6.7269e-7; dE -12.9582), wall 0.6241 hit;
d0ex 0.015267 (pre-registered 0.0154-0.0160) and gamma (pre-registered
7.0-7.6e-7) miss. Backbone vs seed 1 at 696/702: dZ3 -0.00019/-0.00019, dE
-5.74%/-5.71%, dwall +0.0467/+0.0474, dd0 -0.034000/-0.034000.

## Update 2026-12-31: chain wave 55 (seed-1 accelerates to -96.17; seed-3 decelerates to +10.22; Route-2 frontier certificate unchanged) (ADR-424)

No new Route-2 computation this wave: ADR-422 closed the frontier lift question
computationally (all 10 frontier families certified, 1348 boxes, 0
counterexample) and the remaining routes (analytic selection criterion for b,
proof against the full orbit) need theory construction. The two chains ran
strictly sequentially.

Seed-1: H(1950) = -96.169041026, the rebound-continues band [-98.0,-96.0) hit
(all other bands missed). The rebound accelerated bin by bin: bins +0.029265,
+0.020121, +0.022816, +0.030678, +0.048504, +0.053275, +0.054740, +0.064184,
+0.073542; last-3 +0.076522, mean +0.046949. No new record (window min
-97.567221 at chunk 6401, 9.894 above -107.460824; H(1950) 11.292 above it).
Drop 429.43% of the crest, H/peak2 -3.2943. S1 (+0.750) is now the largest
driver, S4 +0.520, S5 +0.313, mid +0.154, S6 +0.022; S30+ -0.144, S3 -0.129,
S2 -0.078. Aux: Z3w 0.998190142, E 635.662 (gamma 5.6974e-7; dE -6.9820),
wall 0.5982, d0 0.082267 all hit, and the gamma band 5.2-6.8e-7 hit.

Seed-3: H(714) = +10.224574523, the re-acceleration band [+10.2,+11.8) hit by
0.025 (all other bands missed). Bins +0.270528, +0.253621, +0.226774; last-3
+0.211406, mean +0.241895; the rebound decelerates for a fourth window. Drop
79.93% of crest 2, H/crest2 +0.2007. S2 (+1.911) still the largest driver, S3
+0.591, S4 +0.432, S30+ +0.196, S6 +0.098, S1 +0.093; S5 -0.340, mid -0.077.
Aux: Z3w 0.996318603, E 1248.284 (gamma 6.4878e-7; dE -12.2507), wall 0.6250,
d0ex 0.015367 all hit, and the gamma band 6.2-7.4e-7 hit. Backbone vs seed 1
at 708/714: dZ3 -0.00020/-0.00019, dE -5.66%/-5.62%, dwall +0.0475/+0.0481,
dd0 -0.033800/-0.033700.

## Update 2026-12-31: chain wave 56 (seed-1 accelerates to -93.22; seed-3 decelerates to +12.66; Route-2 frontier certificate unchanged) (ADR-425)

No new Route-2 computation this wave: ADR-422 closed the frontier lift question
computationally (all 10 frontier families certified, 1348 boxes, 0
counterexample) and the remaining routes (analytic selection criterion for b,
proof against the full orbit) need theory construction. The two chains ran
strictly sequentially.

Seed-1: H(1980) = -93.223861428, the accelerating-rebound band [-93.5,-91.0)
hit (all other bands missed). The rebound accelerated from +0.080116 to
+0.111347 then eased slightly: bins +0.080116, +0.081094, +0.084891, +0.092641,
+0.104139, +0.111347, +0.111291, +0.106958, +0.106892; last-3 +0.105274, mean
+0.098173. No new record (window min -96.145801 at chunk 6501, 11.315 above
-107.460824; H(1980) 14.237 above it). Drop 419.34% of the crest, H/peak2
-3.1934. S1 (+1.326) remains the largest driver, S3 +0.553, S4 +0.479, S2
+0.294, S5 +0.234, mid +0.163; S30+ -0.055, S6 -0.048. Aux: Z3w 0.998214923, E
628.025 (gamma 6.3769e-7; dE -7.6372), wall 0.5995, d0 0.082667 all hit, and the
gamma band 5.4-6.8e-7 hit.

Seed-3: H(726) = +12.656753504, the re-acceleration band [+11.5,+13.0) hit (all
other bands missed). Bins +0.197150, +0.220275, +0.214414; last-3 +0.178983,
mean +0.202682; the rebound decelerates for a fifth window on average. Drop
75.16% of crest 2, H/crest2 +0.2484. S2 (+1.858) still the largest driver, S3
+0.411, S1 +0.234, S30+ +0.199, S4 +0.132, S6 +0.066; S5 -0.305, mid -0.162.
Aux: Z3w 0.996369958, E 1235.396 (gamma 6.9642e-7; dE -12.8876), wall 0.6260,
d0ex 0.015367 all hit, and the gamma band 6.1-7.3e-7 hit. Backbone vs seed 1
at 720/726: dZ3 -0.00019/-0.00017, dE -5.59%/-5.59%, dwall +0.0484/+0.0488,
dd0 -0.033700/-0.033700.

## Update 2026-12-31: chain wave 57 (seed-1 eases to -90.42; seed-3 decelerates to +14.45; Route-2 frontier certificate unchanged) (ADR-426)

No new Route-2 computation this wave: ADR-422 closed the frontier lift question
computationally (all 10 frontier families certified, 1348 boxes, 0
counterexample) and the remaining routes (analytic selection criterion for b,
proof against the full orbit) need theory construction. The two chains ran
strictly sequentially.

Seed-1: H(2010) = -90.421644196, the accelerating-rebound band [-91.0,-89.0)
hit (all other bands missed). The rebound's slope eased slightly on average
(mean +0.0934 vs +0.0982; last-3 +0.0918) while the level kept rising: bins
+0.099312, +0.089867, +0.081916, +0.084269, +0.091574, +0.101864, +0.101180,
+0.095757, +0.095730; last-3 +0.091755. No new record (window min -93.192949 at
chunk 6601, 14.268 above -107.460823; H(2010) 17.039 above it). Drop 409.75% of
the crest, H/peak2 -3.0975. S1 (+0.698) remains the largest driver, S3 +0.684,
S4 +0.633, S2 +0.471, mid +0.128, S5 +0.124, S30+ +0.073; S6 -0.008. Aux: Z3w
0.998236677, E 620.352 (gamma 6.5651e-7; dE -7.6733), wall 0.6005, d0 0.083067
all hit, and the gamma band 5.9-7.3e-7 hit (last-3 6.0304e-7).

Seed-3: H(738) = +14.451404320, the easing-rebound band [+13.8,+14.5) hit (0.049
below the [+14.5,+15.5) rebound-continues band; all other bands missed). Bins
+0.186122, +0.160891, +0.127458; last-3 +0.118838, mean +0.149554; the rebound
decelerates for a sixth window on average. Drop 71.64% of crest 2, H/crest2
+0.2836. S2 (+1.521) still the largest driver, S1 +0.292, S3 +0.249, S30+ +0.168,
S4 +0.166; S5 -0.343, mid -0.232, S6 -0.026. Aux: Z3w 0.996397241 borderline
(2.759e-6 below the 0.99640 lower edge; 0.99640 in the 5-decimal metric), E
1223.987 (gamma 6.2875e-7; dE -11.4088), wall 0.6270, d0ex 0.015367 hit; the
gamma band 6.5-7.8e-7 missed (6.29e-7; second-6 6.05e-7). Backbone vs seed 1 at
732/738: dZ3 -0.00018/-0.00019, dE -5.53%/-5.45%, dwall +0.0492/+0.0495, dd0
-0.033700/-0.033700.

## Update 2027-01-01: chain wave 58 (seed-1 accelerates to -87.53; seed-3 decelerates to +15.69; Route-2 frontier certificate unchanged) (ADR-427)

No new Route-2 computation this wave: ADR-422 closed the frontier lift question
computationally (all 10 frontier families certified, 1348 boxes, 0
counterexample) and the remaining routes (analytic selection criterion for b,
proof against the full orbit) need theory construction. The two chains ran
strictly sequentially.

Seed-1: H(2040) = -87.529173712, the continuing-rebound band [-89.0,-87.0) hit
(all other bands missed). The rebound accelerated from +0.087077 to +0.108424
(mean +0.0964 vs +0.0934; last-3 +0.1186): bins +0.087077, +0.085099, +0.088653,
+0.094245, +0.094629, +0.096064, +0.096398, +0.097482, +0.108424; last-3
+0.118570. No new record (window min -90.395071 at chunk 6701, 17.066 above
-107.460823; H(2040) 19.932 above it). Drop 399.84% of the crest, H/peak2
-2.9984. S3 (+0.828) is now the largest driver, S1 +0.614, S4 +0.530, S2 +0.484,
S30+ +0.299, S5 +0.105, mid +0.040; S6 -0.008. Aux: Z3w 0.998246175, E 613.508
(gamma 5.9944e-7; dE -6.8443), wall 0.6013, d0 0.083767 all hit, and the gamma
band 5.7-7.2e-7 hit (last-3 6.4042e-7).

Seed-3: H(750) = +15.691226272, the rebound-continues band [+15.0,+16.0) hit
(all other bands missed). Bins +0.101610, +0.089852, +0.097641; last-3 +0.124020,
mean +0.103318; the rebound decelerates for a seventh window on average though
the last-3 slope rose. Drop 69.21% of crest 2, H/crest2 +0.3079. S2 (+0.928)
still the largest driver, S1 +0.345, S3 +0.242, S4 +0.139, S30+ +0.119, S6
+0.065; S5 -0.348, mid -0.251. Aux: Z3w 0.996420658, E 1213.152 (gamma 6.0805e-7;
dE -10.8347), wall 0.6278, d0ex 0.015267 all hit, and the gamma band 6.0-7.5e-7
hit. Backbone vs seed 1 at 744/750: dZ3 -0.00019/-0.00020, dE -5.37%/-5.30%,
dwall +0.0496/+0.0498, dd0 -0.033900/-0.033900.

## Update 2027-01-01: chain wave 59 (seed-1 accelerates to -83.98; seed-3 re-accelerates to +17.59; Route-2 frontier certificate unchanged) (ADR-428)

No new Route-2 computation this wave: ADR-422 closed the frontier lift question
computationally (all 10 frontier families certified, 1348 boxes, 0
counterexample) and the remaining routes (analytic selection criterion for b,
proof against the full orbit) need theory construction. The two chains ran
strictly sequentially.

Seed-1: H(2070) = -83.982693085, the accelerating-rebound band [-84.0,-83.0)
hit, landing 0.017 above the rebound-continues edge (all other bands missed).
The rebound accelerated on average (mean +0.1182 vs +0.0964; last-3 +0.1089)
while its 3-unit slope eased from peak +0.126698 to +0.106416: bins +0.126195,
+0.126698, +0.123042, +0.116631, +0.117191, +0.116461, +0.120639, +0.118042,
+0.106416; last-3 +0.108906. No new record (window min -87.491980 at chunk 6801,
19.969 above -107.460823; H(2070) 23.478 above it). Drop 387.69% of the crest,
H/peak2 -2.8769. S3 (+1.256) is the largest driver, S2 +0.812, S4 +0.594, S1
+0.452, S30+ +0.246, S5 +0.115, mid +0.066, S6 +0.006. Aux: Z3w 0.998258785, E
606.170 (gamma 6.5768e-7; dE -7.3375), wall 0.6020, d0 0.084367 all hit, and
the gamma band 5.5-7.2e-7 hit.

Seed-3: H(762) = +17.592737150, the re-acceleration band [+17.3,+18.3) hit (all
other bands missed). The rebound re-accelerated after seven decelerating
windows: bins +0.142845, +0.161081, +0.176175; last-3 +0.157233, mean +0.158459;
drop 65.48% of crest 2, H/crest2 +0.3452. S2 (+1.215) still the largest driver,
S1 +0.913, S3 +0.188, S6 +0.098, S30+ +0.057; S4 -0.063, S5 -0.194, mid -0.313.
Aux: Z3w 0.996447759, E 1201.870 (gamma 6.4482e-7; dE -11.2821), wall 0.6286 hit;
d0ex 0.015167 borderline (3.33e-5 below the 0.0152 lower edge; 0.0152 in the
4-decimal metric); gamma band 6.0-7.5e-7 hit. Backbone vs seed 1 at 756/762:
dZ3 -0.00021/-0.00022, dE -5.21%/-5.12%, dwall +0.0501/+0.0503, dd0
-0.034100/-0.034200.

## Update 2027-01-01: chain wave 60 (seed-1 accelerates to -79.38; seed-3 re-accelerates to +19.92; Route-2 frontier certificate unchanged) (ADR-429)

No new Route-2 computation this wave: ADR-422 closed the frontier lift question
computationally (all 10 frontier families certified, 1348 boxes, 0
counterexample) and the remaining routes (analytic selection criterion for b,
proof against the full orbit) need theory construction. The two chains ran
strictly sequentially.

Seed-1: H(2100) = -79.380372397, the strong-rebound band >-80.0 hit (all other
bands missed). The rebound accelerated bin by bin through the window from
+0.118570 to +0.189603 (mean +0.1534 vs +0.1182; last-3 +0.1946): bins +0.118570,
+0.122502, +0.125762, +0.135902, +0.148802, +0.158370, +0.168257, +0.179580,
+0.189603; last-3 +0.194600. No new record (window min -83.948483 at chunk 6901,
23.512 above -107.460823; H(2100) 28.080 above it). Drop 371.92% of the crest,
H/peak2 -2.7192. S3 (+1.455) remains the largest driver, S1 +0.992, S2 +0.955,
S4 +0.782, S30+ +0.196, mid +0.130, S5 +0.103, S6 -0.012. Aux: Z3w 0.998273387,
E 598.426 (gamma 7.1156e-7; dE -7.7435), wall 0.6026, d0 0.084867 all hit, and
the gamma band 5.8-7.5e-7 hit (last-3 7.55e-7 above the upper edge).

Seed-3: H(774) = +19.924220149, the re-acceleration band [+19.8,+20.8) hit
(0.124 above the accelerating-rebound boundary; all other bands missed). The
rebound accelerated again: bins +0.144379, +0.158978, +0.217032; last-3 +0.266511,
mean +0.194290; drop 60.90% of crest 2, H/crest2 +0.3910. S2 (+1.367) still the
largest driver, S1 +1.058, S3 +0.166, S30+ +0.047, S6 +0.041; S4 -0.093, S5
-0.086, mid -0.170. Aux: Z3w 0.996480554, E 1190.535 (gamma 6.6013e-7; dE
-11.3347), wall 0.6294, d0ex 0.015067 all hit, and the gamma band 6.0-7.6e-7 hit.
Backbone vs seed 1 at 768/774: dZ3 -0.00023/-0.00024, dE -5.02%/-4.94%, dwall
+0.0505/+0.0509, dd0 -0.034300/-0.034400.

## Update 2027-01-01: chain wave 61 (seed-1 eases to -74.71; seed-3 accelerates to +24.31; Route-2 frontier certificate unchanged) (ADR-430)

No new Route-2 computation this wave: ADR-422 closed the frontier lift question
computationally (all 10 frontier families certified, 1348 boxes, 0
counterexample) and the remaining routes (analytic selection criterion for b,
proof against the full orbit) need theory construction. The two chains ran
strictly sequentially.

Seed-1: H(2130) = -74.707661204, the accelerating-rebound band [-76.0,-74.0)
hit, 0.708 below the strong-rebound boundary (all other bands missed). The
rebound's slope peaked early at +0.198382 and eased monotonically to +0.112221
(mean +0.1558 vs +0.1534; last-3 +0.1093): bins +0.198382, +0.198030, +0.193071,
+0.182688, +0.163063, +0.145524, +0.128032, +0.118608, +0.112221; last-3
+0.109275. No new record (window min -79.321221 at chunk 7001, 28.140 above
-107.460823; H(2130) 32.753 above it). Drop 355.92% of the crest, H/peak2 -2.5592.
S1 (+1.520) is now the largest driver, S3 +1.239, S4 +0.874, S2 +0.437, mid
+0.275, S30+ +0.209, S5 +0.153; S6 -0.035. Aux: Z3w 0.998284872, E 591.003
(gamma 6.9962e-7; dE -7.4231), wall 0.6034, d0 0.085367 all hit, and the gamma
band 6.0-7.8e-7 hit (last-3 5.6154e-7, below the lower edge as the quench cooled).

Seed-3: H(786) = +24.308302685, the strong-rebound band >+23.5 hit (0.808 above
the re-acceleration boundary; all other bands missed). The rebound accelerated
for a third consecutive window: bins +0.317969, +0.352606, +0.385720; last-3
+0.415513, mean +0.365340; drop 52.30% of crest 2, H/crest2 +0.4770. S1 (+1.995)
is now the largest driver, S2 +1.661, S3 +0.532, S30+ +0.247, S5 +0.082, S6
+0.019; S4 -0.102, mid -0.050. Aux: Z3w 0.996509417, E 1180.056 (gamma 6.2157e-7;
dE -10.4790), wall 0.6301, d0ex 0.014967 all hit, and the gamma band 6.0-7.8e-7
hit. Backbone vs seed 1 at 780/786: dZ3 -0.00023/-0.00024, dE -4.85%/-4.76%,
dwall +0.0512/+0.0511, dd0 -0.034500/-0.034500.

## Update 2027-01-01: chain wave 62 (seed-1 steadies at ~+0.10 to -71.70; seed-3 accelerates to +29.62; Route-2 frontier certificate unchanged) (ADR-431)

No new Route-2 computation this wave: ADR-422 closed the frontier lift question
computationally (all 10 frontier families certified, 1348 boxes, 0
counterexample) and the remaining routes (analytic selection criterion for b,
proof against the full orbit) need theory construction. The two chains ran
strictly sequentially.

Seed-1: H(2160) = -71.696496208, the rebound-continues band [-73.5,-71.5) hit,
0.196 below the accelerating-rebound band (all other bands missed). The
rebound's slope slowed to a near-constant +0.10 (mean +0.1004 vs +0.1558;
last-3 +0.0986): bins +0.105847, +0.102321, +0.102075, +0.102562, +0.100147,
+0.098035, +0.098374, +0.097046, +0.097774; last-3 +0.098636. No new record
(window min -74.675400 at chunk 7101, 32.785 above -107.460823; H(2160) 35.764
above it). Drop 345.60% of the crest, H/peak2 -2.4560. S1 (+1.584) is the largest
driver, S4 +0.700, S3 +0.452, S30+ +0.280, mid +0.180, S5 +0.157; S2 -0.316 is
now declining throughout, S6 -0.025. Aux: Z3w 0.998289574, E 585.149 (gamma
5.6423e-7; dE -5.8537), wall 0.6039, d0 0.085767 all hit, and the gamma band
5.5-7.5e-7 hit. Passes ran slowly under host load (15 chunks over 40 s) but all
stayed under the 900 s gate with no retry.

Seed-3: H(798) = +29.619635092, the strong-rebound band >+26.5 hit (3.120 above
the re-acceleration band; all other bands missed). The rebound accelerated for a
fourth consecutive window: bins +0.426772, +0.444323, +0.457199; last-3
+0.445434, mean +0.442611; drop 41.87% of crest 2, H/crest2 +0.5813. S1 (+2.388)
and S2 (+2.301) are nearly equal largest drivers, S3 +0.421, S30+ +0.226, S6
+0.021, S5 +0.019, S4 +0.018; mid -0.084. Aux: Z3w 0.996556616, E 1169.230 (gamma
6.5385e-7; dE -10.8260), wall 0.6308, d0ex 0.014867 all hit, and the gamma band
5.5-7.5e-7 hit. Chunk 2624 failed on first attempt (exit -1073740791) and
succeeded on immediate retry with a continuous trajectory. Backbone vs seed 1 at
792/798: dZ3 -0.00024/-0.00022, dE -4.70%/-4.65%, dwall +0.0511/+0.0513, dd0
-0.034700/-0.034800.

## Update 2027-01-01: chain wave 63 (seed-1 re-accelerates to -68.25; seed-3 holds +0.44 to +34.93; Route-2 frontier certificate unchanged) (ADR-432)

Wave-63 chain tasks (ADR-431 pre-registration): seed-1 fluid-t2190 (chunks 7201-7300, CHUNKS
7300) re-accelerated to H(2190)=-68.252960640 (accelerating-rebound band [-69.0,-68.2) hit,
0.047 below the strong band; mean +0.1148 from +0.1004, last-3 +0.1092, bins peaked +0.1270
then eased to +0.1134; no extrema; no zero crossings; no new record, 39.208 above
-107.460823771; drop 333.80%; S1 +2.293 the largest driver (avg +0.0765, sped up to +0.0809),
S2 -0.267 still declining but less negatively; all four aux and gamma band hit). Seed-3
fluid-s3ext57 (chunks 2661-2700) held ~+0.44 for a fifth window to H(810)=+34.928796885
(re-acceleration band [+34.8,+35.8) hit; bins +0.4397, +0.4304, +0.4493; last-3 +0.4513, mean
+0.4424 flat; no extrema; no zero crossings; drop 31.45% of crest 2, H/crest2 +0.6855; S2
+2.889 now the largest driver, S1 +1.893; all four aux and gamma band hit; backbone vs seed 1
at 804/810: dZ3 -0.00022/-0.00021, dE -4.61%/-4.56%, dwall +0.0518/+0.0521, dd0
-0.034900/-0.035000). Host notes: two transient 0xC0000409 fail-fast chunks in seed-1 pass 3
(7251 runner-retried, 7254 rerun directly after a double failure; trajectories continuous) and
one app-server restart that orphaned pass 4 after chunk 7261 (resumed at 7262); the
orphaned-background-process gap is filed upstream (pingdotgg/t3code#70964). Route 2: unchanged
- the ADR-422 frontier certificate stands; the remaining routes are the analytic selection
criterion for b and the full-orbit proof. Data: results/z3_hopf_ext2190.csv,
results/z3_seed3_hopf_rebound58.csv.

## Update 2027-01-01: rigorous re-enclosure of the ADR-422 frontier certificate (uni-front-rigorous) (ADR-433)

The ADR-422 certificate (10 frontier families certified, 0 counterexample, controls positive;
minimum sparse support 11 at u_j / 10 at Ts) carried three heuristic constants: a 1e-12
relative z padding, a 1e-12 lambda slop, and CERT_SAFE = max(1e-7, 4 kern_res). The new task
uni-front-rigorous re-proves the certificate with all three removed:
examples/z3_frontier_rigorous.rs (derived from z3_frontier_cert.rs, original untouched)
computes every prune bound in directed outward interval arithmetic - padding-free face
enclosures by directed sqrt/div; the margin prune with directed products; the PD prune via the
Rayleigh quotient of the fixed centre eigenvector (u* = W^T v, u*^T H(z) u* = v^T K(z) v
exactly, box corners by interval products, no eigensolver accuracy assumed); and a rigorous
block-perturbation safety 8 max_j rho_j + 4 gdef (||H||+||K||) asserted < 1e-5, where rho_j
bounds ||H(z) v_j|| over the box by interval evaluation of the signed product (preserving the
cancellation that makes H v_j ~ 1e-9; the naive |H| |v| bound overestimates by nine orders and
was caught by the safety assertion at 54.4 on the first run). Result
(results/z3_frontier_rigorous.csv, 87 lines, 32.8 s record run): all 10 frontier families
certified (980 boxes total vs 1348 in ADR-422, max_depth <= 13, 0 leaves), 0 candidate_witness,
0 unresolved, per-family safety 2.0e-9..4.1e-9; controls ctl_k11 / ctl_ts10 reproduce their
ADR-422 witnesses (0.444564116 / 0.025408864). Pre-registered kill test passed on all three
arms (no counterexample or unresolved family; controls witness; three independent
byte-identical runs matching the ADR-422 verdict). Route 2 status unchanged: the frontier lift
question is closed rigorously; remaining routes are the analytic selection criterion for b and
the full-orbit proof.

## Update 2027-01-02: chain wave 64 (both backbones decelerate in the same window; seed-1 gamma below band; Route-2 certificate unchanged) (ADR-434)

Wave-64 chain tasks (ADR-432 pre-registration), run strictly sequentially and alone: seed-1
fluid-t2220 (chunks 7301-7400, CHUNKS 7400, five 20-chunk passes, 100/100 chunks, zero
failures, nine slow chunks under host load) decelerated monotonically to H(2220)=-65.733172179
(decelerating-rebound band [-66.0,-65.5) hit; mean +0.083993 from +0.114785, last-3 +0.075791;
no extrema; no zero crossings; no new record, 41.728 above -107.460823771; drop 325.17 percent;
S1 +1.554 the largest driver at half its former rate, S2 -0.116 the only decline; Z3w/E/wall/d0
all hit; gamma band 5.5-7.5e-7 MISS at 4.66e-7 - second cooling signal, recorded honestly).
Seed-3 fluid-s3ext58 (chunks 2701-2740, one 40-chunk pass, no failures) decelerated for a
second window to H(822)=+39.904776835 (rebound-continues band [+39.5,+40.3) hit; mean +0.414665
from +0.442430; drop 21.69 percent of crest 2, H/crest2 +0.7831; S2 +2.376 largest, S1 +1.915;
all four aux and gamma band hit; backbone vs seed 1 at 816/822: dZ3 -0.00020/-0.00022, dE
-4.49%/-4.40 percent, dwall +0.0522/+0.0526, dd0 -0.035300/-0.035400). Route 2: unchanged - the
ADR-433 rigorous re-enclosure of the ADR-422 frontier certificate stands (10/10 families
certified, no fudge constants); the remaining routes are the analytic selection criterion for b
and the full-orbit proof. Wave 65 pre-registered in ADR-434 (seed-1 t=2250, seed-3 t=834).
Data: results/z3_hopf_ext2220.csv, results/z3_seed3_hopf_rebound59.csv.

## Update 2027-01-02: chain wave 65 (second synchronized fade; seed-1 slope floor hint, seed-3 past all hold parents; Route-2 certificate unchanged) (ADR-435)

Wave-65 chain tasks (ADR-434 pre-registration), run strictly sequentially and alone: seed-1
fluid-t2250 (chunks 7401-7500, CHUNKS 7500, five 20-chunk passes, 100/100 chunks, zero
failures) eased to H(2250)=-63.739299871 (easing-rebound band [-64.0,-63.4) hit; mean +0.066462
from +0.083993, last-3 +0.064552; slope flattened and ticked up in the final third; no extrema;
no zero crossings; no new record; drop 318.34 percent; S1 +1.328 largest with a steady
~+0.044/unit rate, S3 +0.382 accelerating, S2 -0.292 draining faster; all four aux HIT and the
lowered gamma band 3.4-5.2e-7 HIT at 4.43e-7). Seed-3 fluid-s3ext59 (chunks 2741-2780, one
40-chunk pass, zero failures) faded for a third window to H(834)=+43.812972967 (fading-rebound
band [+43.0,+44.2) hit, below every hold parent; mean +0.325683 from +0.414665; drop 14.02
percent of crest 2, H/crest2 +0.8598; S2 +1.705 largest with rate eased to +0.1207; all four
aux and gamma HIT; backbone vs seed 1 at 828/834: dZ3 -0.00022/-0.00021, dE -4.31%/-4.21
percent, dwall +0.0528/+0.0528, dd0 -0.035500/-0.035600). Route 2: unchanged - the ADR-433
rigorous re-enclosure of the ADR-422 frontier certificate stands (10/10 families certified, no
fudge constants); the remaining routes are the analytic selection criterion for b and the
full-orbit proof. Wave 66 pre-registered in ADR-435 (seed-1 t=2280, seed-3 t=846). Data:
results/z3_hopf_ext2250.csv, results/z3_seed3_hopf_rebound60.csv.

## Update 2027-01-02: chain wave 66 (seed-1 second easing window on a possible +0.053 slope floor; seed-3 bin-level re-acceleration onto the steady parent; Route-2 certificate unchanged) (ADR-436)

Wave-66 chain tasks (ADR-435 pre-registration), run strictly sequentially and alone: seed-1
fluid-t2280 (chunks 7501-7600, CHUNKS 7600, five 20-chunk passes, 100/100 chunks, zero
failures) eased for a second consecutive window to H(2280)=-61.974331612 (easing band
[-62.6,-61.95) hit; mean +0.058832 from +0.066462, last-3 +0.052989; slope floor near +0.053 in
the final third; no extrema; no zero crossings; no new record; drop 312.30 percent; S1 +0.835
largest with its rate cooling to +0.0230, S2 -0.389 draining faster; all four aux HIT and the
gamma band 3.6-5.4e-7 HIT at 4.742e-7). Seed-3 fluid-s3ext60 (chunks 2781-2820, one 40-chunk
pass, zero failures) turned back up after three fading windows to H(846)=47.448677384
(decelerating-hold band [+47.0,+47.6) hit; bins +0.279658 -> +0.301471 -> +0.321690; within
0.001 of the steady parent; drop 6.88 percent of crest 2, H/crest2 +0.9312; S2 +1.532 largest
with rate re-accelerating to +0.1388; all four aux and gamma HIT; backbone vs seed 1 at
840/846: dZ3 -0.00021/-0.00022, dE -4.13/-4.08 percent, dwall +0.0531/+0.0532, dd0
-0.035800/-0.036000). Route 2: unchanged - the ADR-433 rigorous re-enclosure of the ADR-422
frontier certificate stands; the remaining routes are the analytic selection criterion for b
and the full-orbit proof. Wave 67 pre-registered in ADR-436 (seed-1 t=2310, seed-3 t=858).
Data: results/z3_hopf_ext2280.csv, results/z3_seed3_hopf_rebound61.csv.

## Update 2027-01-02: chain wave 67 (seed-1 below every positive parent with a V-shaped slope and an S1->S3/S4 driver rotation; seed-3 fade resumes at 98.7 percent of crest 2; Route-2 certificate unchanged) (ADR-437)

Wave-67 chain tasks (ADR-436 pre-registration), run strictly sequentially and alone: seed-1
fluid-t2310 (chunks 7601-7700, CHUNKS 7700, five 20-chunk passes, 100/100 chunks, zero
failures) decelerated past the easing parent to H(2310)=-60.990053765 (easing band
[-61.3,-60.6) hit; mean +0.032809 from +0.058832, last-3 +0.034903; V-shaped bins trough
+0.024630 then rising to +0.033259; no extrema; no zero crossings; no new record; drop 308.93
percent; S3 +0.575 and S4 +0.457 now the largest positive changes, S1 +0.354 with its rate
collapsed to +0.0100, S2 -0.872 draining at -0.0320/unit; all four aux HIT and the gamma band
3.7-5.5e-7 HIT at 4.820e-7; wall 0.6060 at the band edge). Seed-3 fluid-s3ext61 (chunks
2821-2860, one 40-chunk pass, zero failures) faded again to H(858)=50.295326237
(decelerating-hold band [+49.9,+51.15) hit; mean +0.237221 from +0.302975; the wave-66
re-acceleration was a one-window event; drop 1.30 percent of crest 2, H/crest2 +0.9870 - 98.7
percent recovered; S2 +1.334 largest with rate eased to +0.0971; all four aux and gamma HIT;
backbone vs seed 1 at 852/858: dZ3 -0.00021/-0.00020, dE -4.06/-4.03 percent, dwall
+0.0532/+0.0533, dd0 -0.036300/-0.036600). Route 2: unchanged - the ADR-433 rigorous
re-enclosure of the ADR-422 frontier certificate stands; the remaining routes are the analytic
selection criterion for b and the full-orbit proof. Wave 68 pre-registered in ADR-437 (seed-1
t=2340, seed-3 t=870). Data: results/z3_hopf_ext2310.csv, results/z3_seed3_hopf_rebound62.csv.

## Update 2027-01-02: chain wave 68 (seed-1 V resolves upward into monotonic re-acceleration; seed-3 exceeds crest 2 with a near-stall slope and first negative S1 change; Route-2 certificate unchanged) (ADR-438)

Wave-68 chain tasks (ADR-437 pre-registration), run strictly sequentially and alone: seed-1
fluid-t2340 (chunks 7701-7800, CHUNKS 7800, five 20-chunk passes, 100/100 chunks, zero
failures) resolved the wave-67 V upward to H(2340)=-59.296024915 (re-acceleration band
[-59.7,-58.2) hit; mean +0.056468 from +0.032809, last-3 +0.071279; all nine bins accelerate
monotonically +0.040219 -> +0.067009; no extrema; no zero crossings; no new record; drop 303.12
percent; S3 +0.651 largest positive, S1 +0.690 recovering, S4 +0.422 turning positive, S2
-0.499 drain easing; all four aux HIT and the gamma band 3.8-5.6e-7 HIT at 4.722e-7). Seed-3
fluid-s3ext62 (chunks 2861-2900, one 40-chunk pass, zero failures) exceeded crest 2 for the
first time at H(870)=51.667946277 (fading band [+51.5,+52.65) hit; H/crest2 +1.0140; mean
+0.114385 from +0.237221, last-3 +0.026293 near-stall; first negative S1 change this phase; S2
+0.925 largest; all four aux and gamma HIT; backbone vs seed 1 at 864/870: dZ3
-0.00019/-0.00021, dE -3.99/-4.03 percent, dwall +0.0533/+0.0536, dd0 -0.036800/-0.037100).
Route 2: unchanged - the ADR-433 rigorous re-enclosure of the ADR-422 frontier certificate
stands; the remaining routes are the analytic selection criterion for b and the full-orbit
proof. Wave 69 pre-registered in ADR-438 (seed-1 t=2370, seed-3 t=882). Data:
results/z3_hopf_ext2340.csv, results/z3_seed3_hopf_rebound63.csv.

## Update 2027-01-02: chain wave 69 (seed-1 re-acceleration extends with an arch-shaped bin profile and S1 dominant again; seed-3 stalls on the mean with bins re-accelerating and a first local minimum; Route-2 certificate unchanged) (ADR-439)

Wave-69 chain tasks (ADR-438 pre-registration), run strictly sequentially and alone: seed-1
fluid-t2370 (chunks 7801-7900, CHUNKS 7900, five 20-chunk passes, 100/100 chunks, zero
failures) accelerated to H(2370)=-56.872522437 (re-acceleration band [-57.1,-56.5) hit; mean
+0.080783 from +0.056468, last-3 +0.045239; arch-shaped bins peak +0.095423 then decelerate to
+0.056023; no extrema; no zero crossings; no new record; drop 294.82 percent; S1 +1.540
dominant again (rate recovered to +0.0544), S3 +0.398, S4 +0.393, S2 -0.350; all four aux HIT
and the gamma band 3.9-5.7e-7 HIT at 4.995e-7). Seed-3 fluid-s3ext63 (chunks 2901-2940, one
40-chunk pass, zero failures) stalled on the mean at H(882)=52.082925232 (fade-at-last-3-rate
band [+51.4,+52.2) hit; mean +0.034582 from +0.114381; last-3 +0.057375 re-accelerating; bins
+0.014397/+0.029733/+0.041852; first local minimum of the rebound at t=870.9; crest-2 margin
+1.0221; ge30 now largest driver; all four aux and gamma HIT; backbone vs seed 1 at 876/882:
dZ3 -0.00021/-0.00021, dE -3.90/-3.88 percent, dwall +0.0538/+0.0538, dd0 -0.037400/-0.037600).
Route 2: unchanged - the ADR-433 rigorous re-enclosure of the ADR-422 frontier certificate
stands; the remaining routes are the analytic selection criterion for b and the full-orbit
proof. Wave 70 pre-registered in ADR-439 (seed-1 t=2400, seed-3 t=894). Data:
results/z3_hopf_ext2370.csv, results/z3_seed3_hopf_rebound64.csv.

## Update 2027-01-02: chain wave 70 (seed-1 arch falls to a U-shaped floor below every positive parent; seed-3 re-accelerates a second window past crest 2; wall/d0ex borderline aux misses noted; Route-2 certificate unchanged) (ADR-440)

Wave-70 chain tasks (ADR-439 pre-registration), run strictly sequentially and alone: seed-1
fluid-t2400 (chunks 7901-8000, CHUNKS 8000, five 20-chunk passes, 100/100 chunks, zero
failures) decelerated below every positive parent to H(2400)=-55.776636783 (easing band
[-55.8,-55.55) hit, decelerating missed by 0.023; mean +0.036530 from +0.080783, last-3
+0.040683; U-shaped bins floor +0.0311 re-rising to +0.0402; no extrema; no zero crossings; no
new record; drop 291.07 percent; S1 +1.475 steady-dominant, S2 -1.003 steady drain, S3 +0.128
nearly stalled; all four aux HIT and the gamma band 4.0-5.8e-7 HIT at 4.912e-7). Seed-3
fluid-s3ext64 (chunks 2941-2980, one 40-chunk pass, zero failures) re-accelerated for a second
window to H(894)=53.855179867 (easing-recovery band [+53.2,+54.9) hit; mean +0.147688 from
+0.034581; last-3 +0.187559; bins accelerate all three +0.103707 -> +0.168648; crest-2 margin
+1.0569; S2 +0.929 largest, S3 recovered to +0.0525 accelerating; Z3w/E/gamma HIT with wall
0.6354 and d0ex 0.013267 borderline misses 1e-4/3.3e-5 below band edges noted honestly;
backbone vs seed 1 at 888/894: dZ3 -0.00021/-0.00017, dE -3.90/-3.98 percent, dwall
+0.0536/+0.0534, dd0 -0.038000/-0.038300). Route 2: unchanged - the ADR-433 rigorous
re-enclosure of the ADR-422 frontier certificate stands; the remaining routes are the analytic
selection criterion for b and the full-orbit proof. Wave 71 pre-registered in ADR-440 (seed-1
t=2430, seed-3 t=906). Data: results/z3_hopf_ext2400.csv, results/z3_seed3_hopf_rebound65.csv.

## Update 2027-01-02: uni-b-criterion registered - the analytic selection criterion for b (first theory-route task since ADR-433); chain wave 71 substrate (seed-1 V deepens into the hold band; seed-3 steady past crest 2) (ADR-441)

Route 2 status: the computational closure (ADR-422 frontier certificate, rigorously re-enclosed
by ADR-433) stands - minimum sparse support stays 11 terms at u_j / 10 at Ts and no
candidate-choice lift is possible. The first theory-route task is now registered:
**uni-b-criterion** (phase 2, plan paper/uni-b-criterion-plan.md). Hook: all recorded
admissibility conditions are linear or spectrahedral in the coefficient vector b (33 monomials,
||b||=1) - criticality at u_j is a 9x33 linear kernel, Hessian PD is an SDP constraint
(lambda_min7 > 1e-4, H affine in b), and positive margins vs representatives are linear for
fixed reps - so the admissible set A(u_j) is a convex SDP-representable patch of the sphere and
any analytic criterion is an exact optimization over A. Candidate criteria: C1 max-lambda_min7
(conditioning), C2 max-margin, C3 depth-ratio, C4 min-support, C5 symmetry-equalization; M1
formalizes the cone in examples/z3_b_cone.rs (fixtures present), M2 solves exactly, M3
confronts the recorded b (33-dim distances, Ts support, u_j-global flow test), M4 writes the
ADR - the criterion, or the sharpened negative that none of C1..C5 selects it. Falsifiable
predictions are registered in the plan before M2. Non-goals: no new chain scans, no relaxation
of ADR-433, no fit-level J_PMNS work. Chain substrate (wave 71): seed-1 fluid-t2430 (chunks
8001-8100, five 20-chunk passes, 100/100 chunks, zero failures) re-accelerated into the hold
band, H(2430)=-54.744798494 (mean +0.034395; V deepened - trough +0.0269 then four re-rising
bins to +0.0434; S1 accelerating-dominant; all aux hit). Seed-3 fluid-s3ext65 (chunks
2981-3020, one 40-chunk pass, zero failures) held steady past crest 2, H(906)=55.80878154 (mean
+0.162800, a third accelerating mean window; crest-2 margin +1.0952; S3 largest driver; d0ex
borderline miss noted honestly; core aux hit; backbone vs seed 1 at 900/906: dZ3
-0.00016/-0.00016, dE -4.04/-4.09 percent, dwall +0.0534/+0.0535, dd0 -0.0386/-0.0389). Wave 72
pre-registered in ADR-441 (seed-1 t=2460, seed-3 t=918). Data: results/z3_hopf_ext2430.csv,
results/z3_seed3_hopf_rebound66.csv.

## Update 2027-01-02: uni-b-criterion M1 complete - the admissible cone at u_j formalized in-code (rank-7 criticality kernel, Hessian affinity, recorded b strictly interior); chain wave 72 substrate (seed-1 V resolves upward into the re-acceleration band; seed-3 fourth accelerating window) (ADR-442)

Route 2 status: the computational closure (ADR-422 frontier certificate, rigorously re-enclosed
by ADR-433) stands. **uni-b-criterion M1 is complete** (plan paper/uni-b-criterion-plan.md):
the admissible cone of coefficient vectors at u_j is now formalized in examples/z3_b_cone.rs
(results/z3_b_cone.csv, 3 unit tests). The three admissibility conditions are implemented
exactly as registered: criticality as the 9x33 FD gradient matrix G at u_j (kernel = rank 7 at
tolerance 1.5e-9, dimension 26 - exactly the recorded cubic critical family of ADR-411/412; the
recorded b satisfies it to 7.1e-12); Hessian positive definiteness through the AFFINE
representation H(b) = sum_j b_j H_j + 2 u_j u_j^T (exact identity at 1.1e-16; agreement with
the finite-difference Hessian of vtotal at 1.4e-8; eigenstructure at the recorded b: 0 negative
/ 2 zero / 7 positive with lambda_min7 = 0.003036 matching ADR-412); margins as linear
half-spaces c_k . b > 0 with c_k = M(d_k) - M(u_j) (the four ADR-412 margins reproduced to 6
decimals: 1.467597 / 0.662426 / 1.114904 / 0.709318; the binding wave-47 constraint at rep 5:
0.067066; the 23-rep Ts set parsed for M3). The admissible set A(u_j) is thereby confirmed as a
convex SDP-representable patch of the unit sphere with the recorded b strictly interior - so
the selection criteria C1 max-lambda_min7, C2 max-margin, C3 depth-ratio, C4 min-support and C5
symmetry-equalization are exact optimization problems over it (M2, next), followed by the
confrontation with the recorded b (M3). Chain substrate (wave 72): seed-1 fluid-t2460 (chunks
8101-8200, five 20-chunk passes, 100/100 chunks, zero failures, three slow chunks under host
load recorded honestly) saw the V resolve UPWARD: H(2460)=-52.763792363 (re-acceleration band
hit; mean +0.066034, nearly doubled; S1 dominant, S2 drain eased; all aux hit). Seed-3
fluid-s3ext66 (chunks 3021-3060, one 40-chunk pass, zero failures) accelerated for a fourth
window: H(918)=57.992976022 (mean-rate band hit by 0.007; mean +0.182016; crest-2 margin
+1.1381; S3 largest driver, S1 turned positive; ALL aux hit including the re-centered d0ex
band; backbone vs seed 1 at 912/918: dZ3 -0.00014/-0.00013, dE -4.12/-4.12 percent, dwall
+0.0536/+0.0535, dd0 -0.0392/-0.0394). Wave 73 pre-registered in ADR-442 (seed-1 t=2490, seed-3
t=930). Data: results/z3_hopf_ext2460.csv, results/z3_seed3_hopf_rebound67.csv,
results/z3_b_cone.csv.

## Update 2027-01-02: uni-b-criterion M2 complete - no criterion selects the recorded b (the optima sit at distance 1.0-1.4 and the criteria are mutually anti-correlated inside the cone); chain wave 73 substrate (seed-1 second re-acceleration window; seed-3 fifth accelerating window, three-shell climb) (ADR-443)

Route 2 status: the computational closure (ADR-422 frontier certificate, rigorously re-enclosed
by ADR-433) stands. **uni-b-criterion M2 is complete** (M1: examples/z3_b_cone.rs
formalization; M2: results/z3_b_criterion_m2.csv - exact solves of the selection criteria over
the admissible cone A(u_j) = {b : ||b||=1, G b = 0 (rank 7), H(b) PD on the 7-dim rest space,
margins c_k.b >= 0}, m2_solve.py on the z3_b_cone emit system, LPs by deterministic HiGHS).
Solves with the sphere relaxed to the L1 ball and the SDP constraint lambda_min7 > 1e-4 dropped
(relaxed optima - upper bounds on the objectives; no SDP dependency is declared, PRINCIPLE-003;
noted honestly): C2 max-margin optimum at |b - b_recorded| = 1.007 with sphere-normalized min
margin 1.388 (recorded 0.067) and lambda_min7 = 0 (PD-degenerate); C4 min-support optimum at
distance 1.005, margin 1.391, L1 1.518 (recorded 4.439 - the sparsest-per-margin direction),
lambda_min7 = 0 (PD-degenerate); C5 symmetry (isotropic Hessian diagonal) optimum at distance
1.390 on the margin boundary with lambda_min7 = -2.189 (H INDEFINITE - u_j a saddle for b_C5);
C1 max-conditioning by deterministic projected gradient INSIDE the cone reaches lambda_min7 =
0.032162 - 10.6x the recorded 0.003036 - at distance 1.269 with min margin 0.036 (strictly
interior). **Verdict on the registered predictions (ADR-441 item 3): (a) the recorded b is NOT
criterion-unique - every solvable criterion selects a finite-distance point; (b) the C2 optimum
is NOT at b_recorded (1.007, not < 1e-6) - the ADR-412 lift protocol did not unknowingly solve
the margin-SDP; (c) not all candidates lose u_j locally (C1 keeps a clean local minimum; C2/C4
are PD-degenerate - status marginal; C5 loses it outright) - the frontier-supports fallback is
not yet forced.** Structural finding: the criteria are mutually anti-correlated inside the cone
- max-margin/max-depth optima are PD-degenerate, the max-conditioning optimum has small
margins, the symmetry optimum is H-indefinite - so the recorded b (margin 0.067, lambda_min7
0.003, L1 4.44) is a balance point of the ADR-412 lift protocol, not an optimum of any single
criterion. M3 next: flow tests of b_C1, b_C2, b_C4 (does each keep u_j GLOBAL; Ts-cone
distances; verdict table), then M4 ADR/paper. Chain substrate (wave 73): seed-1 fluid-t2490
(chunks 8201-8300, five 20-chunk passes, 100/100 chunks, zero failures) re-accelerated for a
second window, H(2490)=-50.25971863 (mean +0.083469; bins accelerate all nine; S2 turned
positive and mid flipped positive; all core aux hit with two honest borderline notes - Z3w
2.6e-6 over its upper edge and E 0.282 under its band as dE steepened to -5.304). Seed-3
fluid-s3ext67 (chunks 3061-3100, one 40-chunk pass, zero failures) accelerated for a FIFTH
window, H(930)=61.443304836 (re-acceleration band hit 0.243 over its edge; mean +0.287527;
crest-2 margin +1.2059; ALL THREE major shells positive and accelerating; all aux hit with one
borderline note; backbone vs seed 1 at 924/930: dZ3 -0.00013/-0.00012, dE -4.12/-4.15 percent,
dwall +0.0536/+0.0536, dd0 -0.0396/-0.0398). Wave 74 pre-registered in ADR-443 (seed-1 t=2520,
seed-3 t=942). Data: results/z3_hopf_ext2490.csv, results/z3_seed3_hopf_rebound68.csv,
results/z3_b_criterion_m2.csv.

## Update 2027-01-02: uni-b-criterion M3 flow tests complete - the recorded b is the only M2 candidate keeping u_j GLOBAL AND ISOLATED (c1 loses globality; c2/c4 are exactly flat through u_j; c5 is a saddle); chain wave 74 substrate (first synchronized easing of both backbones; seed-3 strong band hit on a stale registration, audit recorded) (ADR-444)

Route 2 status: the computational closure (ADR-422 frontier certificate, rigorously re-enclosed
by ADR-433) stands; uni-b-criterion M1 (cone formalization) and M2 (exact solves - no criterion
selects the recorded b; the criteria are mutually anti-correlated) are complete.
**uni-b-criterion M3 is complete** (examples/z3_b_criterion_flows.rs,
results/z3_b_criterion_flows.csv, one unit test): the ADR-411/412 gradient-flow protocol (3
fixed seeds x 200 xorshift starts, ITERS=3000, lr=0.05, FD tangential gradient h=1e-6, stop
|g_t| < 1e-12, endpoints clustered greedily at 5e-4) run on the four M2 candidates (recorded
control, c1 max-lambda_min, c2 max-margin, c4 min-support; C5 excluded - H indefinite at u_j,
settled analytically). Verdict table: RECORDED control - n_deeper = 0/0/0, min_v = V(u_j) =
-0.401352713 on all three seeds, an endpoint reaches the u_j generator ring on every seed
(gd_lt_1e4 = 1), 147/145/138 of 200 endpoints within 1e-4 of V(u_j): u_j GLOBAL AND ISOLATED
(the ADR-412 record reproduced). c1_max_lambda_min - FAILS GLOBAL: n_deeper = 49/41/43 of 200;
a deeper minimum at v = -0.308862 (deeper than V(u_j) = -0.299101 by 0.009761) captures 41-49
flows per seed; u_j stays a clean local minimum (lambda_min7 = 0.032162) but not the global one
- the max-conditioning optimum destabilizes the global order. c2_max_margin and c4_min_support
- n_deeper = 0 and min_v = max_v = V(u_j) to 9 decimals on ALL 600 flows per candidate
(-0.473610859 and -0.467446450), yet NO endpoint reaches the u_j ring (gd_lt_1e4 = 0),
consistent with the M2 lambda_min7 = 0 degeneracy: b_C2/b_C4 put u_j on an EXACTLY FLAT
direction - V is constant along it and every flow slides off u_j at equal potential; u_j is a
NON-ISOLATED minimum (the criteria pass the letter of the registered rule but fail isolation).
**Verdict on prediction (c) (ADR-441 item 3): RESOLVED - not all candidates lose u_j globally
(c2/c4 preserve the value) but every single-criterion optimum destroys either globality (c1) or
isolation (c2/c4), and c5 destroys both; the recorded b is the only M2 candidate keeping u_j
both global and isolated - the ADR-412 lift protocol implicitly selected for a property no
single criterion encodes.** Remaining: M3b (Ts-cone distances - the Ts point is built
analytically via build_target() in examples/z3_frontier_cert.rs with 23 reps in
examples/z3_ts_global_lift_reps.txt) and M4 (ADR + paper section). Chain substrate (wave 74):
seed-1 fluid-t2520 (chunks 8301-8400, five 20-chunk passes, 100/100 chunks, zero failures)
continued its rebound with a second-half easing, H(2520)=-47.416876277 (mean +0.094761, bins
peaked +0.108 then eased to +0.080; last-3/steady band HIT, strong missed by 0.157; S1 +1.997
dominant; gamma/d0 honest aux misses). Seed-3 fluid-s3ext68 (chunks 3101-3140, zero failures)
hit the registered strong band, H(942)=64.70026678, with the honest audit that the registered
seed-3 band table was one window stale (from H(918) = +57.993) - against the corrected parents
the rate EASED for the first time (mean +0.271413 from +0.287527; H/crest2 1.2697; all aux
hit). The ADR-443 registration audit is recorded (p1_stale/p3_stale in wave74_figures.json);
the compute74 next-window loop projects from the current endpoints and the wave-75 registration
is clean. Wave 75 pre-registered in ADR-444 (seed-1 t=2550, seed-3 t=954). Data:
results/z3_hopf_ext2520.csv, results/z3_seed3_hopf_rebound69.csv,
results/z3_b_criterion_flows.csv.
