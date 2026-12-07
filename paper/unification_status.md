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

- **Joint uniqueness.** Among about 2.8 million canonical rational functions
  (pn+q)/(rn+s), |coeff| <= 20, exactly one matches all three measured Koide
  ratios simultaneously; 200 independently shifted triples produce zero
  matches (p < 0.005). (`examples/d3_joint_null.rs`.)
- **Common-scale consistency.** At M_Z all three sectors are within 0.26%:
  lepton +0.174%, down -0.258%, up -0.149%.
- **Scale specificity.** At 2 GeV the errors grow to 2.5% and 4.5%; the
  illustrative quark RGE moves Q_down from 0.7336 at M_Z to 0.7217 at 1e16 GeV
  (about 3.8% below 3/4). The relation is an electroweak-scale statement.
- **Generation counting.** Positivity gives Q <= 1, so the rule admits n <= 3
  (Q(4) = 7/6); the remaining slot n = 0 gives 11/18 = 0.611, excluded by the
  measured neutrino maximum 0.5856. The rule therefore admits exactly the
  three observed charged-fermion sectors.
- **Honest counterweight.** The individual closed-form constant matches
  (sin^2 theta_W = 3/13, alpha_s = sqrt2/12, m_p/m_e = 6 pi^5, ...) are
  numerologically ordinary: a 144k-formula null shows each hit count within
  ~1.7x of a shifted-target null, and three of the "seven predictions" use
  measured inputs (`paper/d3_prediction_audit.md`).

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

## Layer 3: dynamics and simulations (falsifications, not support)

- The 3D FN+Z3 simulations do not reach coexistence: at N=64 H falls to 0.788
  with Z3=0.607 but the field is under-resolved; at N=96 and N=128, H and
  resolution can pass at t=6.0 while Z3 lags (0.285) and drift fails; longer
  runs worsen H (t=9: H natively 0.510). Claims 14b/15 remain UNVERIFIED or
  FALSIFIED; the evidence chain is Rust-reproduced.
- The scale-stationary Hopfion candidate is a saddle: independent tangent
  Lanczos gives min eigenvalue -5.799300 (recorded -5.799863) at N=64, and the
  analytic H=1 field gives -2.59755 (claim 14e recorded -2.600799). No stable
  Hopfion is exhibited.
- The widened Guerra-Morato trial does not re-select the Gaussian: dense
  Newton stalls at K=2 with J - bank = -1.74e-5 and a negative Hessian mode;
  K=4/K=6 stall above the bank (claim 59, UNVERIFIED structurally).

## What a unified theory would still have to derive

1. **Q(n) itself.** The rule is a three-point interpolation with no dynamics.
   A derivation must produce 10/(6-n) from a d=3 structure, not fit it.
2. **The phase rules** delta = 2/9, 1/10, 2/39. The repository has three
   separate d=3 constructions and no single natural rule (a rational
   interpolant exists but is not d=3-natural).
3. **Why the electroweak scale.** The relation holds at M_Z and degrades
   elsewhere; a theory must explain the scale where the d=3 geometry acts.
4. **The gauge sector.** The WZW hosts cannot embed the Standard Model gauge
   algebra (c > 12, three weight-one currents vs twelve); a decoupled product
   supplies current algebra only. The matter content is not derived.
5. **Dynamics.** No simulation in this repository produces a stable,
  coexistence-satisfying soliton; the variational selection is a saddle.

## Epistemic verdict

The exact algebra and the WZW realizability results are publishable as
mathematics. The d=3 Q(n) relation is a genuine, non-generic numerical lead at
the electroweak scale, but it is not a derivation and its per-constant
companions are numerology. The dynamical sector falsifies the concrete models
tested. A unified theory of physics is **not established** here; what exists is
a precisely delimited programme with one sharp numerical target and a set of
exact results it must eventually explain.
