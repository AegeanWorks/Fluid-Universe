# Changelog

Append-only. Corrections and retractions are recorded with the reason and the evidence path. Do not silently edit an earlier entry.

## 2026-10-25 — Project scaffold and first falsification pass

**Added**

- Claim ledger (`claims.md`), scorecard, formula registry, literature notes.
- Symbolic/numeric circulant core and its tests (claims 1-2).
- PDG pole-mass fit with Monte Carlo uncertainty propagation.
- One-loop Standard Model lepton RGE from \(M_Z\) to \(10^{16}\,\mathrm{GeV}\), with a published-running cross-check.

**Falsified / corrected**

- **1b:** The Z3/circulant structure alone does not force \(Q=2/3\). The map has three parameters for three masses; Koide is the independent condition \(|c|/a=1/\sqrt2\). The earlier framing ("forcing a Hermitian circulant whose eigenvalues give \(\sqrt{m_k}\)") is a reparametrisation, not a prediction.
- **1d:** The identity \(Q=1/3+2c^2/(3a^2)\) uses signed eigenvalues. Physical masses use \(|\lambda_k|\); the identity fails when an eigenvalue is negative. Counterexample recorded in the tests.
- **3b:** \(Q=2/3\) is a **pole-mass** statement. MS-bar charged-lepton masses at \(M_Z\) give \(Q\approx0.6678\), about \(0.18\%\) high. The difference is dominantly a scheme/threshold conversion, not RG drift.
- **4a:** "\(|c|/a\) is RG-invariant at one loop" is false as an exact statement. The \(y_k^2\) term is generation-dependent. The numerical drift is about \(3\times10^{-6}\) over 16 decades, so 4b is recorded as a numerical stability result, not an invariance theorem.

**Retracted**

- **4c:** The earlier claim of a "two-loop drift \(\sim4\times10^{-9}\)/decade" is retracted. No script, derivation, or output existed in this repository. No two-loop number is used in any result.

**Not used**

- The lost 3D-run values (\(|H|\sim0.16\), \(Z_3\sim0.72\) at \(N=36\)) are not cited. There is no simulation result in this release.

**Open**

- Claims 5-16: rotor, dimensional reduction, neutrinos, quarks, $\delta$, Frank-Oseen modes, Lorentz bounds, nematic topology, Derrick, 3D simulation, and the search for a new prediction.
- No genuinely new prediction beyond the built-in Koide relation has been found (claim 16).

## 2026-10-25 — Second pass: rotor, sector degeneracy, domain wall

**Added**

- Exact diagonalisation of the quantum rotor in the Fourier sectors \(n=k+3j\), with truncation convergence and a finite-difference cross-check.
- Verification of the domain-wall tension \(T=(8/3)\sqrt{\mu}\) analytically and by quadrature.

**Falsified / corrected**

- **5c:** The naive rotor-to-circulant map cannot give three lepton masses. The real \(\cos3\phi\) potential makes the \(k=1\) and \(k=2\) sectors exactly degenerate (\(E_1-E_2=0\) at \(I=\mu=1\)); the map yields roots \((1.45898,1.03314,1.03314)\), only two distinct.
- **5d:** The bound \(c/a\le1/2\) is false; positive roots \((10,1,1)\) give \(c/a=0.75\), \(Q=0.7083\). The general bound is \(c/a\le1\).

**Status changes**

- 5a and 5b become PROVEN (numeric and exact free-rotor limit, respectively).
- 6a becomes PROVEN. 6b (exact dimensional reduction / finite effective moment of inertia) remains UNVERIFIED.

**Open**

- Claims 6b, 7-16 unchanged. No simulation result exists.

## 2026-10-25 — Third pass: independent verification

**Method**

- Added `verification/audit.py`, which re-derives every PROVEN, VERIFIED, or NUMERIC claim without importing `theory` or `phenomenology`: sympy for the algebra and the domain wall, `numpy.linalg.eigvalsh` for the circulant, a linear solve for the fit, a separate `solve_ivp` RGE implementation, and an independently assembled rotor matrix.
- Added a regression test for the gauge-coupling RHS, the bug found in this pass.

**Corrected (numbers changed)**

- **Gauge-coupling RGE bug.** The integrated state is logarithmic, but the gauge derivatives were returned as `dg/dt` instead of `d ln g/dt`. Corrected to `d ln g/dt = c g^2`. Consequence: the one-loop drift changes from `Delta Q = +2.903e-6`, `Delta r = +3.073e-6` to `Delta Q = +2.888e-6`, `Delta r = +3.058e-6`; `Q(1e16)` becomes `0.667826882` and `r(1e16)` becomes `0.708336306`. All prose and tables updated.
- **The old "full RHS vs ratio-only" check was mislabelled.** Dropping the common gauge/T factor is not an exact equivalence: the generation-dependent `(3/2)y_k^2` term scales with the absolute Yukawa normalisation, so the approximation misses about 4-5% of the drift. It is now `shape_only_approximation` and is explicitly not a cross-check.
- **Paper abstract.** The abstract attributed `Q(M_Z) = 0.6678240` to the pole-to-MSbar conversion. That value is the full-SM matching result; the one-pass QED conversion gives `0.6679160`. Both are now stated separately.
- **Registry F9/F10 downgraded.** F9 is REPRODUCED at the `2e-4` level, not VERIFIED. F10 is CITED + partial cross-check: the absolute high-scale masses agree with the three-loop literature only at 3-5%, while Q agrees to about `4e-5`.
- **Stale summary text.** The summary claimed no rotor spectrum existed; it now reports the rotor result.
- **Dead test references** in `theory/formulas.md` (F8, F11) corrected.

**Verification result**

- `python -m verification.audit`: 66/66 checks pass. Project rule G-001: every claim in `claims.md` is verified twice in separate processes, and the per-claim results must match; the rule does not apply to the pytest suite. `make verify` wrote `results/verification_run1.json`, `verification_run2.json`, and the combined `verification.json`; the two runs agree per claim.

**Open**

- Claims 6b, 7-16 remain unverified. No simulation result exists. The one-loop absolute high-scale masses are truncation-limited and are not used for any claim.

## 2026-10-25 — Fourth pass: change audit and harness hardening

**Guideline conflict fixed**

- G-001 and G-002 overlapped: G-001 said "every independent verification", G-002 narrowed it to claims. G-002 is merged into a single scoped G-001 that explicitly applies to `claims.md`, not to pytest. The ID G-002 is retired, not reused.

**Harness gaps closed**

- **Stale-run rejection.** Both runs now record a source fingerprint (code, tests, docs, paper) and a physics-results fingerprint. `verification.compare` rejects the pair if either fingerprint differs between runs or from the current files. Editing any of those after a run forces both runs to be repeated.
- **Single-run overwrite.** A bare `python -m verification.audit` no longer writes the canonical `results/verification.json`; it writes `verification_single.{json,md}` and prints NOT ACCEPTED. Only `verification.compare` writes the canonical file.
- **Fresh physics.** `make verify` now depends on `make results`, so the audits always run against regenerated numbers.
- **Integrator cross-check.** The audit now also integrates the RGE with DOP853 and compares it to RK45, rather than relying on one algorithm.
- **Rotor cross-check tightened.** The Fourier-vs-grid test tolerance is now `1e-5` relative (observed ~`1e-6`), instead of the vacuous `5e-3`.
- **Naming and prose.** `pauli_obstruction` renamed to `parity_obstruction` (the argument is parity); the naive map docstring now states the sign convention and that the opposite sign, not the prompt's sign, reproduces `(l0,l1,l1)`; F11's drift text corrected from `<1e-6` to `~3.06e-6`.
- **Dead code removed.** The unused `MSBAR_MZ_SIGMA` and the hard-coded `verdict.pole_Q` were removed.
- **Cross-platform workflow.** `python -m verification.verify` now orchestrates results regeneration, two separate audit processes, and the comparison; `make verify` delegates to it. This matters because `make` is not installed on the test machine.
- **Documentation integrity.** Unescaped `|` characters inside Markdown table cells were replaced with `\lvert ... \rvert` in `claims.md`, `SCORECARD.md`, `README.md`, and the F12 row of `theory/formulas.md`; table column counts are now uniform. A dead `theory/circulant.py:free_parameters` reference and a stale `make`-only workflow were removed.

**Verification result**

- Two separate runs, 66/66 checks each, per-claim agreement and matching fingerprints; `results/verification.md` records both runs.

## 2026-10-25 — Fifth pass: neutrino and quark checks

**Added**

- NuFit 5.2 neutrino scan: both orderings, lightest mass 0 to 0.2 eV, plus the 3-sigma splitting corners.
- Quark Koide ratios at six full-SM MS-bar scales from Huang & Zhou (2021, Table II).
- Minimal circulant PMNS branches: same-basis (no mixing) and neutrino-only (trimaximal).

**Results**

- **7a NUMERIC (negative):** no scanned neutrino point reaches `Q=2/3`. Maximum `Q_nu=0.585612` (NO), `0.500007` (IO); 3-sigma corner maximum `0.590606`.
- **7b FALSIFIED (ill-posed):** the original "circulant PMNS ruled out by theta13" does not specify which sector is circulant. The same-basis branch predicts `(0,0,0)`; the neutrino-only branch predicts `(45,35.26,45)`; measured `(33.41,8.58,42.20)`. Both are excluded, but only the second is a theta13 statement.
- **8 FALSIFIED:** at `M_Z`, `Q_U=0.887569`, `Q_D=0.748065`; over six scales `Q_U in [0.887569,0.892554]`, `Q_D in [0.738535,0.748065]`. The original `0.85/0.73` values were scale-dependent estimates; the direct extension is falsified.

**Open**

- No new prediction beyond Koide. Claims 6b, 9-16 remain unverified. No simulation result.

- Verification: two separate runs, 87/87 checks each, per-claim agreement; `results/verification.md` records both.

## 2026-10-25 — Sixth pass: delta, Frank-Oseen, Derrick

**Added**

- Post-hoc delta closed-form search with an explicit candidate prior and look-elsewhere penalty.
- Frank-Oseen linearised mode analysis, symbolic Hessian check, and polarisation/photon counting.
- Derrick scaling for the exact FN+Skyrme+Z3 energy, with symbolic virial check and parameter region.

**Results**

- **9 UNVERIFIED (null):** 2/9 is the closest candidate at 0.407 sigma, but the look-elsewhere p over the stated prior is 7.93e-4 and the search is post-hoc. Not promoted.
- **10 PROVEN (equal K only):** the 2x2 elastic matrix gives two degenerate transverse modes with omega^2=(K/rho)k^2 when K1=K2=K3. No longitudinal mode, no gauge field, no photon. The background selects a preferred frame; emergent Lorentz invariance is not claimed.
- **14a PROVEN:** d=3 exponents (1,-1,3) and virial E2-E4+3V=0; second derivative 2(E4+3V)>0.
- **14b UNVERIFIED:** kappa>0 is necessary for a stable scaling soliton, but Derrick scaling is not an existence proof. No Hopfion solution is claimed.
- **11/12/13/16** remain unverified and are now explicitly scoped: no metric/RG flow, no physical calibration for Lorentz bounds, no topological derivation of Z3, and no new prediction.

**Open**

- Numerical Hopfion existence, Lorentz-violation bounds, and the 3D simulation remain undone.

- Verification after the 9/10/14 pass: two separate runs, 101/101 checks each, per-claim agreement; `results/verification.md` records both.

## 2026-10-25 — Seventh pass: topology, reduction, new-prediction audit

**Added**

- Nematic topology audit: `RP^2` homotopy groups, the direct Z3 claim, and three standard extensions.
- Dimensional-reduction audit: trivial 2D lower bound and the effective moment of inertia for power-law tails.
- Seven-class new-prediction audit.

**Results**

- **13a FALSIFIED:** `RP^2` has `pi1=Z2`, `pi2=Z`, `pi3=Z`; no Z3 factor. `cos(3 phi)` is inserted by hand.
- **13b UNVERIFIED (null):** rank-3 order parameter, three coupled nematics, and a 3-fold lattice all require an explicit three-fold structure.
- **6b PROVEN (trivial):** `E_2D >= T L_y`, with equality only for a y-independent wall.
- **6c FALSIFIED:** exact dimensional reduction fails; `I_eff = 2*pi int rho r^3 dr` is log-divergent for a `1/r^4` tail (finite only for a tail steeper than `r^-4`).
- **16 UNVERIFIED (none found):** no extra mass relation, viable minimal mixing branch, calibrated dispersion, validated defect count, or testable RG signature.

**Open**

- Numerical Hopfion existence, Lorentz-violation bounds, and the 3D simulation remain undone. No new prediction beyond Koide.

- Verification after the topology/reduction/prediction pass: two separate runs, 115/115 checks each, per-claim agreement.

## 2026-10-25 — Eighth pass: residual anisotropy and LV bounds

**Added**

- Residual anisotropy `xi` of the two transverse director modes, sampled over 4000 directions.
- A table of experimental Lorentz-violation limits with explicit applicability flags.
- A conditional photon-coupling check (equal K vs O(1) anisotropy).

**Results**

- **11a FALSIFIED:** no emergent metric at tree level; the background selects a preferred frame. `K=(1,2,3)` gives `xi=1.00348`; equal K gives `xi=0` but still no metric.
- **11b UNVERIFIED:** no one-loop anisotropy/RG calculation exists.
- **12a UNVERIFIED (not applicable):** the director modes are neutral, so photon birefringence, GRB, CMB, and clock/cavity bounds do not directly apply.
- **12b PROVEN (conditional):** if the director modes were photons with O(1) coupling, equal K would pass all `Delta c/c` bounds and an O(1) anisotropy would be excluded by many orders.

**Open**

- No numerical Hopfion, no 3D simulation, no physical calibration of the director sector.

- Verification after the 11/12 pass: two separate runs, 125/125 checks each, per-claim agreement.

## 2026-10-25 — Ninth pass: validated 1D simulation core

**Added**

- `sims/core.py`: 1D sine-Gordon energy, analytic kink, discrete force, gradient flow, Hessian, L-BFGS relaxation, rotor cross-check.
- `phenomenology/sim_report.py`: reproducible 1D baseline payload and markdown.
- `tests/test_sim_core.py`.

**Results**

- Kink energy converges to `T=(8/3)sqrt(mu)` at observed order ~2.
- Analytic force matches finite differences below `1e-6`.
- Energy decreases monotonically under gradient flow.
- Rotor Fourier and finite-difference spectra agree below `1e-3`.
- Hessian is symmetric and stable; the translation mode is lifted by Dirichlet boundaries, so zero-mode counting is partial.
- **No 3D lattice, Hopf charge, or Z3 order run. Claim 15 remains UNVERIFIED / NOT ACHIEVED.**

## 2026-10-25 — Tenth pass: Hopf estimator validation

**Added**

- Preimage linking estimator for the analytic H=1 Hopf map.
- Grid Chern-Simons integral estimator as a second, independent method.
- `tests/test_hopf.py` and `results/hopf.{json,md}`.

**Results**

- **Preimage linking PASSES:** H = 0.999331 / 0.999833 / 0.999958 at 100/200/400 samples; reflection gives -0.999833; rotation and shear preserve the value.
- **Grid Chern-Simons estimator FAILS:** H = -2.462 / -3.184 / -3.499 at N=32/48/64, not converging to ±1. This is a documented estimator bug, not a physical result.
- **Baseline 4 FAILS** because the two independent methods do not agree. No 3D run or Hopfion claim; claim 15 remains NOT ACHIEVED.

- Verification after the Hopf-baseline pass: two separate runs, 133/133 checks each, per-claim agreement.

**Correction (same pass).** The earlier statement that the grid estimator "fails" was wrong: it used finite-difference derivatives and an unconverged normalization. With spectral derivatives, a smooth vacuum compactification, and the documented convention `-1/(16*pi^2)`, it gives `1.000141`, `0.9999998`, and `1.00000004` at N=32/48/64 and agrees with the preimage estimator. Baseline 4 passes. The earlier failure statement is superseded; claim 15 is still NOT ACHIEVED because no 3D run exists.

- Verification after the Hopf normalization correction: two separate runs, 137/137 checks each, per-claim agreement.

- Verification after the change audit: two separate runs, 141/141 checks each, per-claim agreement.

## 2026-10-25 — Eleventh pass: static finite-energy H=1 configuration

**Added**

- `theory/hopfion.py`: Faddeev-Niemi E2 and Skyrme E4 on the analytic H=1 map, with vacuum compactification.
- `phenomenology/hopfion_report.py` and `tests/test_hopfion.py`.
- `results/hopfion.{json,md}`.

**Results**

- At N=64: E2=233.635, E4=159.262, H=1.000000.
- Scaling virial can be satisfied at lambda*=0.82563; E_min=385.79.
- This is a static finite-energy configuration, not a stationary solution under non-scale deformations. No full stability proof; no Z3 order measured.
- Claim 14b remains UNVERIFIED; claim 15 remains NOT ACHIEVED.

## 2026-10-25 — Twelfth pass: 3D E2+E4+Z3 pilot

**Added**

- `sims/core3d.py`: JAX gradient flow for E2 + Skyrme E4 + a Z3 azimuthal potential.
- `phenomenology/hopfion3d_report.py` and `tests/test_hopfion3d.py`.
- `results/hopfion3d.{json,md}`.

**Results**

- Single-seed N=32 pilot, 300 steps: for mu=0,1,5,20, H=0.99714,0.99727,0.98949,0.85298 and Z3=0,0.0234,0.1170,0.4432.
- No tested mu reaches both |H|>=1 and Z3>=0.5. The potential raises Z3 while lowering H.
- Single seed only; no spontaneous-order or production claim. Claim 15 remains UNVERIFIED.

**Note**

- JAX is now a declared dependency for the 3D core.

- Verification after the 3D pilot: two separate runs, 147/147 checks each, per-claim agreement.

**Correction (3D pilot).** The 300-step N=32 values were transient and under-resolved. At 1200 steps the force RMS is still 0.10, H/Z3 continue to change with step count, and an N=64 spot check differs materially. The pilot is now recorded as resolution-limited with no coexistence conclusion. The earlier "max Z3=0.443 at H=0.853" statement is superseded; claim 15 remains UNVERIFIED.

## 2026-10-26 — Hopf grid resolution

- Added a resolution study of the grid Chern-Simons estimator on the analytic H=1 map.
- N=16: H=0.801800; N=24: 0.994054; N=32: 1.000141; N=48: 0.9999998; N=64: 1.00000004.
- N>=32 is within 1e-3 of the preimage value; N=16/24 are under-resolved. This substantiates the 3D pilot's resolution caveat.

- Verification after the Hopf resolution study: two separate runs, 150/150 checks each.

## 2026-10-26 — Targeted N=64 3D diagnostic

- Fixed the fixed-boundary flow to constrain the gradient at the boundary instead of resetting nodes after each step; monotone energy now holds.
- N=64, dt=5e-4, fixed vacuum boundaries: H=1.00000,0.99891,0.98274,0.78800 and Z3=0,0.23083,0.43840,0.60743 at steps 1200 (mu=0,20), 2400, 3600.
- Force RMS at 3600 is 0.037, so the run is not converged. No coexistence; supplementary diagnostic, not part of make results.

- Verification after the N=64 diagnostic: two separate runs, 153/153 checks each.

- 2026-10-26: N=64 pure-FN mu=0 reaches a near-stationary H=1 candidate (H=0.99999993, force RMS 0.00315 at 1200 steps). Recorded as a candidate for 14b, not a stability proof; Z3 still destroys H.

- 2026-10-26: damped scale iteration reaches a near-virial-free H=1 candidate (virial 0.00961, H=0.99730, RMS 0.0030) at N=64. Iteration 5 drifts; no Hessian stability. Added as 14c NUMERIC candidate; 14b remains UNVERIFIED.

- Verification after the scale-iteration candidate: two separate runs, 156/156 checks each.

- 2026-10-26: coarse N=64 Hessian of the scale-stationary candidate has minimum eigenvalue -5.80 and 8 negative modes. The candidate is a saddle; 14d FALSIFIED, 14b remains UNVERIFIED.

- Verification after the Hessian stability check: two separate runs, 160/160 checks each.

## 2026-10-26 — Retraction: 14d Hessian stability

The 14d FALSIFIED result and the `hopfion_stability` artifacts are retracted. The matrix-free Hessian operator failed a dense validation at N=8: the dense constrained Hessian has the expected null modes (minimum ~0), while the HVP operator returned 0.2197. The N=64 negative spectrum is therefore not trusted. Stability of the scale-stationary candidate is open (14d UNVERIFIED).

## 2026-10-26 - Validated tangent Hessian (14d)

**Added**

- `sims/stability.py`: matrix-free Hessian on the per-site two-dimensional tangent space, so radial normalization modes are removed.
- `phenomenology/stability_report.py`, `tests/test_stability.py`, `results/hopfion_stability.{json,md}`, and `make stability`.

**Results**

- Dense validation at N=8: maximum |dense - matrix-free| = 1.332e-15, symmetry error 6.661e-16.
- N=64 tangent dimension 476656: minimum eigenvalue -5.799863, 8 negative modes in the requested set.
- The scale-stationary candidate is a saddle; 14d FALSIFIED. This rules out that candidate, not every possible Hopfion; 14b remains UNVERIFIED.

- Verification after the validated Hessian: two separate runs, 163/163 checks each.

## 2026-10-26 - Claim 15 production scan and 15-minute wall-clock cap (G-003)

**Added**

- Project guideline `G-003`: every simulation, diagnostic, or verification run must complete within a hard 15-minute (900-second) wall-clock limit (`MAX_WALL_SECONDS = 900.0`).
- `sims/production.py`, `phenomenology/production_report.py`, `tests/test_production.py`, `results/hopfion3d_production.{json,md}`, and `make production`.

**Results**

- N=64, 3600 steps, fixed vacuum faces, \(\mu=20\), \(dt=5\times10^{-4}\) (completed in ~185 s): native \(H=0.787999784\), 2x spectrally upsampled (\(N=128\)) \(H=0.989238052\), \(Z_3=0.607430\), force RMS \(3.716\times10^{-2}\), max bond difference \(1.480\), minimum pre-normalization norm \(1.000000\).
- `dt` check at N=48 (\(5\times10^{-4}\) vs \(2.5\times10^{-4}\) at physical time 0.15): \(\Delta H = 1.660\times10^{-6}\), \(\Delta Z_3 = 4.076\times10^{-6}\).
- Historical interpretation, superseded by ADR-104: the smooth topology was claimed preserved (minimum pre-norm 1.000000; upsampled \(H\approx0.9892\)), showing that the native \(H\) drop to 0.788 is a grid-scale estimator artifact rather than a topological transition. Because the field develops grid-scale gradients (max bond 1.480 > 0.50) and the force RMS is above \(10^{-2}\), claim 15 remains **UNVERIFIED (H estimator not converged; not converged; field under-resolved)**.

- Verification after the production scan: two separate runs, 168/168 checks each.

## 2026-10-30 - N=96 resolution check for claim 15 (ADR-002)

**Added**

- `sims/convergence.py`, `phenomenology/convergence_report.py`, `tests/test_convergence.py`, `results/hopfion3d_convergence.{json,md}`, and `make convergence`.
- ADR-002 pre-registers the five resolution criteria before the run.

**Results**

- N=64 (3000 steps): H=0.936964507, upsampled H=0.999520564, Z3=0.528226, force RMS \(3.988\times10^{-2}\), max bond 1.176.
- N=96 (3000 steps): H=0.999942144, upsampled H=1.000000000, Z3=0.172071, force RMS \(1.495\times10^{-2}\), max bond 0.418.
- Deltas: H +0.062978, upsampled H +0.000479, Z3 -0.356154, force \(-2.494\times10^{-2}\), max bond -0.758. The native H deficit and the smoothness improve with resolution, but Z3 does not agree (\(|dZ_3|=0.356>0.02\)), so `resolution_converged` is False.
- Claim 15 remains UNVERIFIED: at N=96 Z3 is below 0.5 and the force RMS is above \(10^{-2}\). The N=64 Z3 order at 3600 steps is resolution-dependent; the N=64 Z3-order reading does not survive the finer grid.
- The 3000-step check completed in 768.9 s, inside the 900 s G-003 cap. A separate 3600-step N=64 run reproduced the committed production values to the reported precision.

- Verification after the N=96 resolution check: two separate runs, 171/171 checks each.

## 2026-10-30 - N=64 timestep check for claim 15 (ADR-003)

**Added**

- `sims/convergence.py::compare_temporal`, `phenomenology/temporal_report.py`, `tests/test_convergence.py` cases, `results/hopfion3d_temporal.{json,md}`, and `make temporal`.

**Results**

- N=64, 3000 steps at \(dt=5\times10^{-4}\) versus 6000 at \(dt=2.5\times10^{-4}\), both at \(t=1.5\). Coarse: H=0.936964507, upsampled H=0.999520564, Z3=0.528226; fine: H=0.936857582, upsampled H=0.999518680, Z3=0.528221.
- Deltas: H \(-1.07\times10^{-4}\), upsampled H \(-1.9\times10^{-6}\), Z3 \(-4.6\times10^{-6}\), force \(+1.3\times10^{-6}\), max bond \(+3.9\times10^{-4}\). The pre-registered H (\(5\times10^{-3}\)) and Z3 (\(2\times10^{-2}\)) criteria pass, so the N=64 Z3 at \(t=1.5\) is temporally resolved.
- The N=96 Z3 gap is therefore spatial (or a longer-time effect), not a timestep artifact. Claim 15 remains UNVERIFIED.
- The check completed in 535.7 s, inside the 900 s G-003 cap.

- Verification after the N=64 dt check: two separate runs, 173/173 checks each.

## 2026-10-30 - Checkpointed N=96 extension for claim 15 (ADR-004)

**Added**

- `run_production(initial_field=..., return_field=...)` with a chunking-exactness test; `phenomenology/extension_report.py`; `make extend`; `tests/test_convergence.py::summarize_trend`; `results/hopfion3d_extension.{json,md}`; and a git-ignored 21 MB `.npy` checkpoint.

**Results**

| chunk | t | H | H upsampled | Z3 | force RMS | max bond | seconds |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.5 | 0.999942144 | 1.000000000 | 0.172071 | 1.495e-2 | 0.418 | 577.3 |
| 2 | 3.0 | 0.999484353 | 0.999999976 | 0.333942 | 1.368e-2 | 0.463 | 533.9 |
| 3 | 4.5 | 0.996350415 | 0.999998598 | 0.477792 | 1.224e-2 | 0.564 | 577.5 |
| 4 | 6.0 | 0.972623788 | 0.999903154 | 0.598690 | 1.075e-2 | 0.857 | 566.3 |

- Z3 rises monotonically and crosses 0.5, but the native H falls to 0.972624, the max bond rises to 0.857 and the force RMS is still \(1.075\times10^{-2}\). The final state fails the H, force and resolution criteria, so claim 15 remains **UNVERIFIED (H estimator not converged; not converged; field under-resolved)**.
- Linear projections from the four rows put Z3=0.5 at t=6.0 (reached) and the force RMS at \(10^{-2}\) around t=6.8, but the H and resolution criteria are already failing, so the projection cannot promote the claim.
- Every chunk completed between 533.9 and 577.5 s, inside the 900 s G-003 cap. The first chunk reproduces the N=96 \(t=1.5\) row of the resolution check.

- Verification after the N=96 extension: two separate runs, 176/176 checks each.

## 2026-10-30 - Pure-FN candidate Hessian (claims 14b/14e)

**Added**

- `sims.stability.classify_candidate`, `phenomenology/purefn_stability_report.py`, `make purefn`, `tests/test_purefn_stability.py`, and `results/hopfion_purefn_stability.{json,md}`.

**Results**

- Candidate: N=64, \(\mu=0\), 1200 steps; H=0.999999932, Z3=\(3.0\times10^{-6}\), force RMS \(3.154\times10^{-3}\), virial \(+78.18\).
- The tangent operator passes the N=8 dense check (maximum error \(1.3\times10^{-15}\)). At N=64 the spectrum has 8 negative modes; the minimum eigenvalue is \(-2.600799\).
- The pure-FN candidate is a saddle (14e **FALSIFIED**), so 14b remains **UNVERIFIED**; no stable Hopfion is demonstrated. A different candidate is not ruled out.
- The diagnostic completed in 111.7 s, inside the 900 s G-003 cap.

- Verification after the pure-FN Hessian: two separate runs, 178/178 checks each.

## 2026-10-30 - Saddle-escape search (claim 14b, ADR-006)

**Added**

- `sims.stability.hessian_modes`, `normalize_mode`, `perturb_along_mode` and `classify_escape`; `phenomenology/saddle_escape_report.py`; `make escape`; `tests/test_saddle_escape.py`; `results/hopfion_saddle_escape.{json,md}`.

**Results**

- Base pure-FN candidate: H=0.999999932, Z3=\(3.0\times10^{-6}\), force RMS \(3.154\times10^{-3}\); lowest tangent eigenvalue \(-2.600799\).
- Perturbing along that mode by 0.05 and 0.15 (unit interior RMS) and relaxing for 600 steps gives H=0.320365 and 0.237385, max bond 1.967 and 1.994, force RMS \(6.775\times10^{-3}\) and \(7.640\times10^{-3}\).
- Neither perturbed field passes the pre-registered H>0.9 acceptance test, so no Hessian was computed and no local minimum was found. Claim 14b remains **UNVERIFIED**.
- The search completed in 167.9 s, inside the 900 s G-003 cap.

- Verification after the saddle-escape search: two separate runs, 180/180 checks each.

## 2026-10-30 - Box-length scan (claim 14b, ADR-007)

**Added**

- `phenomenology/length_scan_report.py`, `make lengthscan`, `results/hopfion_length_scan.{json,md}`, and two audit checks.

**Results**

| length | H | force RMS | max bond | min eigenvalue | negative |
|---:|---:|---:|---:|---:|---:|
| 8 | 1.000000047 | 3.208e-3 | 0.475 | -1.469962 | 8 |
| 10 | 0.999999932 | 3.154e-3 | 0.586 | -2.600799 | 8 |
| 12 | 0.999966431 | 3.149e-3 | 0.703 | -4.223930 | 8 |
| 14 | 0.998468715 | 3.643e-3 | 0.844 | -6.669667 | 8 |

- Every length keeps H>0.9 and passes the acceptance gate, but every Hessian has 8 negative modes. The saddle is not a length-10 artifact; the larger boxes are more unstable.
- Claim 14b remains **UNVERIFIED**.
- The scan completed in 383.5 s, inside the 900 s G-003 cap.

- Verification after the box-length scan: two separate runs, 182/182 checks each.

## 2026-10-30 - Vortex-knot mass spectrum (claim 17, ADR-008)

**Added**

- `theory/vortex_particles.py`, `phenomenology/vortex_spectrum_report.py`, `make vortex`, `tests/test_vortex_particles.py`, and `results/vortex_knot_spectrum.{json,md}`.

**Results**

| knot | length | energy | energy ratio | observed ratio |
|---:|---:|---:|---:|---:|
| T(2,3) | 22.956185 | 392.166309 | 1.000000 | 1.000000 |
| T(2,5) | 34.078583 | 563.899493 | 1.437909 | 206.768283 |
| T(2,7) | 45.918809 | 761.854481 | 1.942682 | 3477.365267 |

- The Koide \(Q\) of the knot energies is 0.339340, against the observed 0.666664 and the target \(2/3\).
- Matching the charged-lepton hierarchy would need \(m\propto E^p\) with \(p=12.279\), or an exponentially small core.
- Claim 17 is **FALSIFIED**. This falsifies the simplest vortex assignment, not the general fluid-vortex idea; a viable model needs a hierarchy mechanism.

- Verification after the vortex-knot spectrum: two separate runs, 184/184 checks each.

## 2026-10-30 - One-parameter vortex hierarchy (claim 18, ADR-009)

**Added**

- `theory/vortex_cascade.py`, `phenomenology/vortex_cascade_report.py`, `make cascade`, `tests/test_vortex_cascade.py`, and `results/vortex_cascade.{json,md}`.

**Results**

| model | parameter | predicted tau ratio | observed | relative error | Q predicted |
|---|---:|---:|---:|---:|---:|
| geometric | 206.768283 | 42753.122850 | 3477.365267 | +11.294689 | 0.870542 |
| power law, muon fit | 7.691871 | 4676.868795 | 3477.365267 | +0.344946 | 0.696122 |
| power law, Q fit | 7.064301 | 2347.081108 | 3477.365267 | -0.325040 | 0.666667 |

- No one-parameter hierarchy matches both the tau ratio and \(Q\) within the pre-registered 10% / 0.01 tolerances.
- A two-parameter offset can fit the masses, but then \(Q\) is reproduced rather than predicted; the test therefore falsifies the one-parameter fluid hierarchy, not the general vortex idea.
- Claim 18 is **FALSIFIED**.

- Verification after the one-parameter hierarchy test: two separate runs, 186/186 checks each.

## 2026-10-30 - Real Z3 rotor potential scan (claim 19, ADR-010)

**Added**

- `theory/rotor_potential.py`, `phenomenology/rotor_potential_report.py`, `make rotorpotential`, `tests/test_rotor_potential.py`, and `results/rotor_potential.{json,md}`.

**Results**

- A real potential \(V=\mu(1-\cos3\phi)+\nu(1-\cos6\phi)\) keeps \(E_1=E_2\) at zero flux, as the antiunitary symmetry requires.
- Over \(\mu=1\), \(\nu=0,1,3,10\) and flux \(A=0\ldots1\), the maximum Koide \(Q\) of the three lowest sector energies is 0.337639, against \(2/3\); deep wells drive \(Q\to1/3\).
- The best point is converged in the Fourier cutoff (\(n_{\rm cut}\) 120 vs 240, delta \(9.4\times10^{-15}\)).
- Claim 19 is **FALSIFIED**. A real potential plus a fractional flux is not enough; a complex phase or a different mass mapping is required.

- Verification after the real Z3 rotor potential scan: two separate runs, 188/188 checks each.

## 2026-10-30 - Madelung fluid dictionary (claim 20, ADR-011)

**Added**

- `theory/madelung.py`, `theory/madelung.md`, `phenomenology/madelung_report.py`, `make madelung`, `tests/test_madelung.py`, and `results/madelung.{json,md}`.

**Results**

- The Madelung dictionary maps the Schrodinger equation exactly to continuity plus Euler with the quantum pressure \(Q=-\hbar^2\partial_x^2\sqrt{\rho}/(2m\sqrt{\rho})\).
- Free Gaussian density \(L^2\) error: \(8.8\times10^{-13}\); coherent state: \(1.2\times10^{-4}\); continuity residual: \(3.3\times10^{-7}\); exact-Gaussian Euler core residual: \(6.1\times10^{-3}\).
- Claim 20 is **NUMERIC (verified)**. This is an exact representation, not a microphysical derivation: \(Q\) is nonlocal and singular at nodes, and the Born rule and measurement are not explained.
- The next step is a microphysical model of \(Q\) (stochastic mechanics, pilot wave, walking droplets, or a superfluid vacuum) with a falsifiable correction.

- Verification after the Madelung dictionary: two separate runs, 190/190 checks each.

## 2026-10-30 - Nelson stochastic kinematics (claim 21, ADR-012)

**Added**

- `theory/nelson.py`, `phenomenology/nelson_report.py`, `make nelson`, `tests/test_nelson.py`, and `results/nelson.{json,md}`.

**Results**

- Harmonic-oscillator ground state: variance 0.500625 against 0.5; histogram \(L^1=0.0177\) with 50k particles and 80 bins.
- Free Gaussian packet at \(t=1\): histogram \(L^1=0.0195\).
- Claim 21 is **NUMERIC (verified)**. The drift uses the exact quantum density, so this validates the Nelson stochastic kinematics, not a self-consistent derivation of the density.
- A modified diffusion law or a mean-field closure is the next falsifiable step.

- Verification after the Nelson stochastic kinematics: two separate runs, 192/192 checks each.

## 2026-10-30 - Gaussian Madelung reduction (claim 22, ADR-013)

**Added**

- `theory/gaussian_fluid.py`, `phenomenology/gaussian_fluid_report.py`, `make gaussianfluid`, `tests/test_gaussian_fluid.py`, and `results/gaussian_fluid.{json,md}`.

**Results**

- With a Gaussian density and \(v=A(t)x\), the Madelung equations reduce to the Ermakov equation \(\ddot\sigma=-\omega^2\sigma+\hbar^2/(4m^2\sigma^3)\).
- The effective potential \(V(\sigma)=\frac12\omega^2\sigma^2+\hbar^2/(8m^2\sigma^2)\) has its minimum at \(\sigma^2=\hbar/(2m\omega)=0.5\).
- Integration from \(2\sigma_q\) gives \(\sigma\in[0.353553,1.414214]\) around \(0.707107\) with energy drift \(2.8\times10^{-12}\); small oscillations have period \(3.141600\) against \(\pi\) (relative error \(2.3\times10^{-6}\)).
- Claim 22 is **PROVEN (Ermakov reduction; numerics confirm)**. The ground-state width is derived from the fluid equations, not inserted from the wavefunction; the Born rule and measurement remain outside the reduction.

- Verification after the Gaussian Madelung reduction: two separate runs, 194/194 checks each.

## 2026-10-30 - Moving-center Gaussian reduction (claim 23, ADR-014)

**Added**

- Center functions in `theory/gaussian_fluid.py`, `phenomenology/coherent_fluid_report.py`, `make coherentfluid`, `tests/test_coherent_fluid.py`, and `results/coherent_fluid.{json,md}`.

**Results**

- The displaced Gaussian decouples into \(\ddot x_0=-\omega^2x_0\) and the Ermakov width.
- \(x_0(\pi)=-0.999999917\), \(x_0(2\pi)=0.999999983\); center period 6.284000 against \(2\pi\) (0.013%).
- Width error 0 and energy drift \(7.1\times10^{-15}\) for the fixed-width case; displaced width energy drift \(2.7\times10^{-12}\).
- Claim 23 is **PROVEN (moving-center reduction; numerics confirm)**. The first excited state still has a node singularity.

- Verification after the moving-center Gaussian reduction: two separate runs, 196/196 checks each.

## 2026-10-30 - First excited state and the node singularity (claim 24, ADR-015)

**Added**

- `theory/excited_fluid.py`, `phenomenology/excited_fluid_report.py`, `make excitednode`, `tests/test_excited_fluid.py`, and `results/excited_fluid.{json,md}`.

**Results**

- The first excited state has density \(\rho_1\propto x^2e^{-x^2/\sigma^2}\), with a node at \(x=0\): density 0, phase slip \(\pi\).
- The discrete phase-gradient maximum scales as \(dx^{-1}\): values 20.106, 40.212, 80.425 and 160.850 for \(N=256,512,1024,2048\); fitted slope \(-1.000000000\).
- The regular quantum pressure matches the analytic expression away from the node (relative error \(4.8\times10^{-13}\) at \(x=0.996\)).
- Claim 24 is **FALSIFIED**: the node is a phase slip, not a regular single-valued fluid point. A two-component or defect model is required.

- Verification after the first-excited-state node analysis: two separate runs, 198/198 checks each.

## 2026-10-30 - Hydrogen 1s Madelung reduction (claim 25, ADR-016)

**Added**

- `theory/hydrogen_fluid.py`, `phenomenology/hydrogen_fluid_report.py`, `make hydrogen`, `tests/test_hydrogen_fluid.py`, and `results/hydrogen_fluid.{json,md}`.

**Results**

- With \(\rho=(1/\pi a_0^3)e^{-2r/a_0}\), the \(1/r\) terms in \(V+Q=\mu\) cancel at \(a_0=\hbar^2/(me^2)=1\), leaving \(\mu=-0.5\).
- Density normalization 1.000000000000; force-balance residual 0 at \(r=0.5,1,2,5\); a wrong radius \(a=2\) gives a residual of \(-0.5\).
- SI values: \(a_0=5.291773369\times10^{-11}\) m and \(E=-13.605687\) eV.
- Claim 25 is **PROVEN (Coulomb-quantum pressure balance)**. The Bohr radius is derived from the fluid force balance, not inserted from the wavefunction; excited states remain node-singular.

- Verification after the hydrogen 1s reduction: two separate runs, 200/200 checks each.

## 2026-10-30 - Hydrogen 2p vortex identification (claim 26, ADR-017)

**Added**

- `theory/hydrogen_vortex.py`, `phenomenology/hydrogen_vortex_report.py`, `make hydrogenvortex`, `tests/test_hydrogen_vortex.py`, and `results/hydrogen_vortex.{json,md}`.

**Results**

- The \(2p_{m=\pm1}\) angular node at the origin is a quantized vortex: radial normalization 1.000000000000, most-probable radius 4.000000000 \(a_0\).
- Circulation \(2\pi\hbar m/m_e=6.283185307180\) (atomic units); the loop integral at \(r=2,\theta=\pi/2\) matches it.
- Azimuthal velocity 0.5; angular momentum \(\hbar m=1.000000000000\).
- Claim 26 is **NUMERIC (2p vortex identification)**. The \(m=0\) state has no vortex; this identifies the defect, not the 2p energy, and radial nodes still require a separate model.

- Verification after the hydrogen 2p vortex identification: two separate runs, 202/202 checks each.

## 2026-10-30 - Shallow-water acoustic horizon (claim 27, ADR-018)

**Added**

- `theory/water_analogue.py`, `phenomenology/water_analogue_report.py`, `make wateranalogue`, `tests/test_water_analogue.py`, and `results/water_analogue.{json,md}`.

**Results**

- Lab scales: \(h=0.1\) m, \(Q=10^{-3}\) m³/s. Sound speed \(c=\sqrt{gh}=0.990454441\) m/s; horizon \(r_H=Q/(2\pi hc)=1.606888076\times10^{-3}\) m.
- Surface gravity \(\kappa=c^2/r_H=610.496783\) m/s²; analogue temperature \(T_H=\hbar\kappa/(2\pi k_B)=7.421580\times10^{-10}\) K.
- At the horizon \(v/c=1\) and \(g_{tt}=0\); the metric sign changes across it.
- Claim 27 is **PROVEN (acoustic horizon; analogue)**. This is a long-wavelength acoustic analogy; capillary dispersion breaks the metric at short scales.

- Verification after the shallow-water acoustic horizon: two separate runs, 204/204 checks each.

## 2026-10-30 - Capillary validity of the shallow-water horizon (claim 28, ADR-019)

**Added**

- Validity functions in `theory/water_analogue.py`, `phenomenology/water_validity_report.py`, `make watervalidity`, `tests/test_water_validity.py`, and `results/water_validity.{json,md}`.

**Results**

- Water at 20 C: \(\ell_c=\sqrt{\gamma/(\rho g)}=2.726879\times10^{-3}\) m.
- Claim-27 lab example: \(r_H=1.606888\times10^{-3}\) m, \(r_H/\ell_c=0.589\), capillary ratio 2.8798 -> **not** long-wavelength.
- \(r_H\ge10\ell_c\) requires \(Q\ge1.696994\times10^{-2}\) m³/s. At \(Q=0.05\), \(r_H=8.03444\times10^{-2}\) m, capillary ratio \(1.152\times10^{-3}\), \(\kappa=12.209936\) m/s², \(T_H=1.484316\times10^{-11}\) K.
- Claim 28 is **PROVEN (capillary validity condition)**. Claim 27's formula remains exact in the long-wavelength limit; its lab example is flagged as capillary-dominated.

- Verification after the capillary validity check: two separate runs, 206/206 checks each.

## 2026-10-30 - Dispersive water horizon (claim 29, ADR-020)

**Added**

- `theory/water_dispersive.py`, `phenomenology/water_dispersive_report.py`, `make waterdispersive`, `tests/test_water_dispersive.py`, and `results/water_dispersive.{json,md}`.

**Results**

- Capillary frequency \(\omega_c=\sqrt{2g/\ell_c}=84.824\) rad/s (13.500 Hz).
- With \(\omega_f^2=(gk+\gamma k^3/\rho)\tanh(kh)\) and \(k c_g+\omega_f=\omega\), the horizon ratios to the long-wavelength value are 1.000013 at 0.1 rad/s, 1.001273 at 1, 1.151520 at 10, 5.192407 at 100 and 2.177367 at 1000.
- Claim 29 is **PROVEN (dispersive horizon correction)**. The acoustic metric is accurate below about 1 rad/s and fails above the capillary frequency.

- Verification after the dispersive water horizon: two separate runs, 208/208 checks each.

## 2026-10-30 - Radial rays at the water horizon (claim 30, ADR-021)

**Added**

- `theory/water_rays.py`, `phenomenology/water_rays_report.py`, `make waterrays`, `tests/test_water_rays.py`, and `results/water_rays.{json,md}`.

**Results**

- Outgoing speed changes sign at \(r_H\): \(-0.110050493\) m/s at 0.9\(r_H\), 0 at \(r_H\), \(+0.090041313\) m/s at 1.1\(r_H\); the ingoing speed is always negative.
- Ray times to \(2r_H\): 0.453873085 s (analytic) vs 0.453874000 s (numeric) from 1.01\(r_H\); 0.259789627 vs 0.259790000 from 1.1\(r_H\).
- Peeling rate 12.209936 1/s equals the surface gravity; \(T_H=1.484316\times10^{-11}\) K.
- Claim 30 is **PROVEN (radial ray separatrix)**. This is geometric optics; a wave-scattering test remains the next step.

- Verification after the radial ray analysis: two separate runs, 210/210 checks each.

## 2026-10-30 - 1D water-wave scattering (claim 31, ADR-022)

**Added**

- `sims/water_scattering.py`, `phenomenology/water_scattering_report.py`, `make waterscattering`, `tests/test_water_scattering.py`, and `results/water_scattering.{json,md}`.

**Results**

- 1D linearized shallow water with Riemann invariants, N=1200, t=15 s, dt=\(2\times10^{-4}\) s.
- Horizon case: transmitted energy fraction \(7.503\times10^{-6}\); final center -1.433333 m.
- Uniform-flow control: transmitted fraction 1.000000; final center 4.433333 m.
- Claim 31 is **NUMERIC (horizon blocking)**. The 1D flow is prescribed (kinematic analogue), not a consistent shallow-water equilibrium; a full radial simulation remains future work.

- Verification after the 1D water-wave scattering: two separate runs, 212/212 checks each.

## 2026-10-30 - Hydrated-electron cavity scale (claim 32, ADR-023)

**Added**

- `theory/water_electron.py`, `phenomenology/water_electron_report.py`, `make waterelectron`, `tests/test_water_electron.py`, and `results/water_electron.{json,md}`.
- The hydrated-electron absorption reference (about 1.7 eV) in `theory/literature.md`.

**Results**

- Screened hydrogen: \(a_0^*=\epsilon_r a_0=4.148749\times10^{-9}\) m, \(E^*=-2.214\times10^{-3}\) eV -> ruled out.
- Capillary cavity: \(R=2.858071\times10^{-10}\) m, \(E=0.932839\) eV; the observed 1.7 eV is a factor 1.8 higher.
- Infinite well at 2.5 Å: 6.016483 eV; radius for 1.7 eV: \(4.703129\times10^{-10}\) m.
- Claim 32 is **NUMERIC (cavity scale match; factor 1.8 in energy)**. A finite-well/polaron model is needed for the exact value.

- Verification after the hydrated-electron cavity scale: two separate runs, 214/214 checks each.

## 2026-10-30 - Finite spherical well for the hydrated electron (claim 33, ADR-024)

**Added**

- `theory/water_well.py`, `phenomenology/water_well_report.py`, `make waterwell`, `tests/test_water_well.py`, and `results/water_well.{json,md}`.

**Results**

- At \(R=2.858071\times10^{-10}\) m, \(V_0=2.486988\) eV, \(\kappa=2.309130\), \(u_{1s}=2.049533\), \(E_{1s}=-0.527753\) eV; no 1p.
- The 1p threshold is \(\kappa=\pi\) at \(R=5.290248\times10^{-10}\) m; the maximum Born-depth s->p gap is \(0.614820\) eV.
- A 1.7 eV gap requires \(V_0=3.715111\) eV at \(R=3.181453\times10^{-10}\) m (Born \(2.234196\) eV; excess \(1.480915\) eV).
- At \(R=3.2\times10^{-10}\) m, the required depth is \(3.715900\) eV (Born \(2.221246\) eV; excess \(1.494654\) eV).
- The infinite-well s->p spacing reaches 1.7 eV at \(R=4.809506\times10^{-10}\) m; the earlier \(4.703129\times10^{-10}\) m estimate is the ground-state energy scale.
- Claim 33 is **NUMERIC (negative: Born well cannot give 1.7 eV; required depth 3.715 eV)**. The missing depth is comparable to the optical-polarization reorganization energy (\(1.242517\) eV at the minimum); a polaron/band-offset correction is the next test.

- Verification after the finite spherical well: two separate runs, 216/216 checks each.

## 2026-10-30 - Bound-free absorption in the finite well (claim 34, ADR-025)

**Added**

- `theory/water_absorption.py`, `phenomenology/water_absorption_report.py`, `make waterabsorption`, `tests/test_water_absorption.py`, and `results/water_absorption.{json,md}`.

**Results**

- Born depth: 1s binding \(0.527753\) eV; bound-free continuum peak \(1.022658\) eV; TRK sum rule (to 5 Hartree) \(0.986301\).
- A 1.7 eV peak requires \(V_0=3.689281\) eV, an extra \(1.202293\) eV; the inverted peak is \(1.700070\) eV.
- Optical reorganization energy \(1.383104\) eV; extra/reorganization \(0.869272\).
- Claim 34 is **NUMERIC (bound-free peak 1.023 eV; extra depth 1.202 eV)**. The continuum is broad and qualitatively matches the observed band, but the Born depth is still too shallow; the extra depth is a target for a band-offset/polaron correction.

- Verification after the bound-free finite-well absorption: two separate runs, 218/218 checks each.

## 2026-10-30 - VDE and absorption constrain the finite well (claim 35, ADR-026)

**Added**

- `theory/water_vde.py`, `phenomenology/water_vde_report.py`, `make watervde`, `tests/test_water_vde.py`, `results/water_vde.{json,md}`, and the VDE reference in `theory/literature.md`.

**Results**

- VDE \(3.27\pm0.10\) eV (Tang et al., PCCP 12, 3653, 2010); \(1.7<3.27\), so the absorption is bound-bound.
- Central solution: \(R=3.732122844\times10^{-10}\) m, \(V_0=4.997522901\) eV, \(E_{1s}=-3.27\) eV, \(E_{1p}=-1.57\) eV, gap \(1.7\) eV; Born depth at this radius \(1.904542890\) eV (excess \(3.092980011\) eV).
- VDE band: \(R=3.714321\)-\(3.749021\times10^{-10}\) m, \(V_0=4.902845\)-\(5.092648\) eV.
- Capillary cavity: \(R=2.858071\times10^{-10}\) m, Born \(2.486988\) eV, binding \(0.527753\) eV, no 1p; required/capillary radius \(1.305819\), required/Born depth \(2.009468\).
- Claim 35 is **NUMERIC (two-observable inversion; R=3.732 Angstrom, V0=4.998 eV)**. The minimal cavity cannot satisfy both; the required excess is \(2.92\times\) the optical reorganization energy, so a soft-wall/polaron potential is the next test.

- Verification after the VDE/absorption finite-well inversion: two separate runs, 220/220 checks each.

## 2026-10-30 - Soft-wall cavity and the hard VDE depth bound (claim 36, ADR-027)

**Added**

- `theory/water_softwall.py`, `phenomenology/water_softwall_report.py`, `make watersoftwall`, `tests/test_water_softwall.py`, and `results/water_softwall.{json,md}`.

**Results**

- A bound state has \(E_b\le V_0\). VDE \(3.27\) eV minus Born depth \(2.486988\) eV is \(0.783012\) eV (ratio \(1.314844\)), independent of shape.
- Woods-Saxon scan: \(a=0.001\) Angstrom, \(R=3.729629\) Angstrom, \(V_0=4.997536\) eV; \(a=1.0\) Angstrom, \(R=3.686558\) Angstrom, \(V_0=5.919724\) eV; \(a=1.5\) Angstrom, \(R=3.078071\) Angstrom, \(V_0=6.643300\) eV.
- In every scan case \(E_{1s}=-3.27\) eV, \(E_{1p}=-1.57\) eV, gap \(1.7\) eV.
- The closest scan is \(R=3.078071\) Angstrom (\(1.076975\times\) capillary) but \(V_0=6.643300\) eV (\(2.671223\times\) Born). Softness does not lower the required depth.
- Claim 36 is **NUMERIC (hard depth bound; Woods-Saxon scan)**. Either the VDE-to-1s identification, the cavity model, or the 1.7 eV assignment must change.

- Verification after the soft-wall cavity: two separate runs, 222/222 checks each.

## 2026-10-30 - Self-consistent finite-well pressure balance (claim 37, ADR-028)

**Added**

- `theory/water_pressure.py`, `phenomenology/water_pressure_report.py`, `make waterpressure`, `tests/test_water_pressure.py`, and `results/water_pressure.{json,md}`.

**Results**

- At fixed \(V_0\), minimizing \(E_{1s}(R,V_0)+4\pi\gamma R^2\) at the Born depth gives \(R=3.973423200\times10^{-10}\) m, \(E_{1s}=-1.177350961\) eV, gap \(1.132993301\) eV, surface \(0.901489133\) eV, total \(-0.275861827\) eV.
- The crude fixed-radius total is \(-0.061333154\) eV; the pressure radius is \(1.390246\times\) the crude radius.
- VDE-matched depth \(V_0=4.610696625\) eV gives \(R=4.335877860\times10^{-10}\) m, \(E_{1s}=-3.27\) eV, \(E_{1p}=-1.925874926\) eV, gap \(1.344125074\) eV.
- Claim 37 is **NUMERIC (pressure-balance radius 3.973 Angstrom; VDE-matched gap 1.344 eV)**. The pressure balance makes the cavity larger and the gap smaller; the 1.7 eV gap is not matched.
- Adding the \(R\)-dependent Born energy separately double-counts the solvation and collapses the cavity; a self-consistent dielectric interface is the next test.

- Verification after the self-consistent pressure balance: two separate runs, 224/224 checks each.

## 2026-10-30 - Water reorganization and the VDE-optical difference (claim 38, ADR-029)

**Added**

- `theory/water_reorganization.py`, `phenomenology/water_reorganization_report.py`, `make waterreorganization`, `tests/test_water_reorganization.py`, and `results/water_reorganization.{json,md}`.

**Results**

- \(\epsilon_s=78.4\), \(\epsilon_\infty=1.78\); VDE \(3.27\pm0.10\) eV, optical \(1.70\) eV, difference \(1.57\) eV.
- At the capillary radius \(R=2.858071056\times10^{-10}\) m, \(\lambda=1.383104042\) eV; predicted VDE \(3.083104042\) eV; residual \(-0.186895958\) eV (\(11.9\%\), \(1.87\sigma\)).
- Required radius \(2.517840529\times10^{-10}\) m (\(0.880957989\times\) capillary).
- Pressure-balanced radius \(3.973423200\times10^{-10}\) m gives \(\lambda=0.994862473\) eV (\(0.633670365\times\) the difference), inconsistent.
- Claim 38 is **NUMERIC (reorganization relation; 11.9% residual, 1.87 sigma)**. The relation is approximate; a two-state Marcus model with the solvent coordinate is the next test.

- Verification after the water reorganization relation: two separate runs, 226/226 checks each.

## 2026-10-30 - Self-consistent Born cavity synthesis (claim 39, ADR-030)

**Added**

- `theory/water_born_cavity.py`, `phenomenology/water_born_cavity_report.py`, `make waterborncavity`, `tests/test_water_born_cavity.py`, and `results/water_born_cavity.{json,md}`.

**Results**

- Minimizing \(E_{1s}(R,\text{Born}(R))+4\pi\gamma R^2\) gives \(R=2.444456173\times10^{-10}\) m, \(V_0=2.907799333\) eV, \(E_{1s}=-0.436571724\) eV, no bound 1p, surface \(0.341189266\) eV, total \(-0.095382458\) eV.
- Water reorganization energy there is \(\lambda=1.617132544\) eV; predicted VDE \(3.317132544\) eV, residual \(0.047132544\) eV (\(0.47\sigma\)).
- Radius required by the observed VDE-optical difference is \(2.517840529\times10^{-10}\) m, \(1.030021\times\) the equilibrium; the crude capillary is \(1.169205\times\), the fixed-depth pressure radius \(1.625484\times\).
- Claim 39 is **NUMERIC (Born cavity R=2.444 Angstrom; lambda=1.617 eV; VDE 3.317 eV, 0.47 sigma)**. The 1.7 eV feature is a solvent reorganization transition, not a static 1s->1p gap; the next test is the Marcus band shape and width.

- Verification after the self-consistent Born cavity synthesis: two separate runs, 228/228 checks each.

## 2026-10-30 - Marcus band width from the water reorganization energy (claim 40, ADR-031)

**Added**

- `theory/water_marcus.py`, `phenomenology/water_marcus_report.py`, `make watermarcus`, `tests/test_water_marcus.py`, and `results/water_marcus.{json,md}`.

**Results**

- With \(\lambda=1.617132544\) eV, the classical Marcus FWHM is \(0.680915\) eV at 300 K, \(0.555964\) eV at 200 K, \(0.621587\) eV at 250 K, \(0.678641\) eV at 298 K and \(0.735472\) eV at 350 K.
- The 300 K value is \(0.964468\times\) the classical reference \(0.706\) eV and \(0.880873\times\) the quantized reference \(0.773\) eV (Turi et al., JCTC 20, 4265, 2024).
- The \(350/300\) ratio is \(1.080123=\sqrt{350/300}\).
- Claim 40 is **NUMERIC (Marcus FWHM 0.681 eV; reference 0.706-0.773 eV)**. The same water reorganization energy now accounts for the peak position, the VDE and the band width; the next test is the asymmetric line shape and its temperature dependence.

- Verification after the Marcus band-width test: two separate runs, 230/230 checks each.

## 2026-10-31 - Temperature-dependent Born cavity (claim 41, ADR-032)

**Added**

- `theory/water_temperature.py`, `phenomenology/water_temperature_report.py`, `make watertemperature`, `tests/test_water_temperature.py`, and `results/water_temperature.{json,md}`.

**Results**

- Using \(\epsilon_s(T)=87.740-0.40008T+9.398\times10^{-4}T^2-1.410\times10^{-6}T^3\) and \(\gamma(T)=0.07564-1.4\times10^{-4}T-3.0\times10^{-7}T^2\), the Born cavity moves from \(R=2.419922472\times10^{-10}\) m at 0 C to \(2.481377230\times10^{-10}\) m at 45 C.
- The reorganization energy falls from \(1.637567127\) to \(1.589505512\) eV, a slope of \(-1.068036\) meV/K.
- That is \(0.445015\times\) the lower observed shift 2.4 meV/K and \(0.381441\times\) the upper 2.8 meV/K.
- The Marcus FWHM broadens from \(0.653821691\) to \(0.695194215\) eV.
- Claim 41 is **NUMERIC (temperature slope -1.068 meV/K vs observed 2.4-2.8)**. The cavity is not temperature-independent, but it covers less than half of the observed shift; the residual points to a temperature-dependent bare gap or non-cavity structure, consistent with the Farr/Schwartz critique.

- Verification after the temperature-dependent Born cavity: two separate runs, 232/232 checks each.

## 2026-10-31 - Residual temperature shift (claim 42, ADR-033)

**Added**

- The residual analysis is recorded in the existing `theory/water_temperature.py`, `phenomenology/water_temperature_report.py`, `tests/test_water_temperature.py`, and `results/water_temperature.{json,md}`.

**Results**

- The geometric \((E/R)(dR/dT)\) slope is \(0.946817\) meV/K, covering \(0.394507\) of the lower observed shift and \(0.338149\) of the upper.
- The residual after the dielectric term is \(1.331964\)-\(1.731964\) meV/K; after the geometric term it is \(1.453183\)-\(1.853183\) meV/K.
- The two cavity terms have opposite signs and net only \(-0.121218\) meV/K, \(4.3\%\)-\(5.1\%\) of the observed \(2.4\)-\(2.8\) meV/K shift; the residual after both terms is \(2.52\)-\(2.92\) meV/K and \(1.45\)-\(1.85\) meV/K with the geometric term alone.
- Claim 42 is **NUMERIC (residual 1.33-1.85 meV/K)**. The residual is not a trivial geometric effect; it requires a temperature-dependent electronic gap or non-cavity structure.

## 2026-11-02 - Fixed-lambda line-shape prediction (claim 43, ADR-034)

**Added**

- `theory/water_lineshape.py`, `phenomenology/water_lineshape_report.py`, `make waterlineshape`, `tests/test_water_lineshape.py`, and `results/water_lineshape.{json,md}`.
- Three audit checks in `verification/audit.py` (Gaussian symmetry, fixed-lambda widths, UNVERIFIED status with thresholds); `water_lineshape.{json,md}` added to the results fingerprint and the `make clean` preserve lists.

**Results**

- With lambda fixed at 1.617132544 eV, the classical Marcus Gaussian predicts W(0 C)=0.653822 eV, W(45 C)=0.695194 eV, ratio 1.063278, with exact symmetry (skew 0, half-width ratio 1).
- The ratio matches sqrt((lambda45 x 318.15)/(lambda0 x 273.15)) to 1e-9; no parameter is fitted.
- No observed width-vs-T or shape comparator exists in this repository, so claim 43 is **UNVERIFIED (prediction; no comparator)**. Kill thresholds for a future comparator: |observed ratio - 1.0633| > 0.05 kills the sqrt(lambda T) scaling; |observed half-width ratio - 1| > 0.15 kills Gaussian-only shape.

- Verification after the fixed-lambda line-shape prediction: two separate runs, 238/238 checks each.

## 2026-11-03 - Observed comparator falsifies Gaussian-only band shape (claim 43, ADR-035)

**Added**

- `theory/water_observed_shape.py` (citable observed numbers only, no fit): Christensen & Sehested 1986 half-width slope 2e-4 eV/K; Jou & Freeman 1979 two-Gaussian-plus-tail decomposition (0.71 vs 0.37 eV, tail n=4.4); Bartels et al. 2005 Gaussian-low/Lorentzian-high split; Turi et al. 2024 "broad and highly asymmetric", max 1.72 eV.
- `run_water_lineshape_comparison()` in `phenomenology/water_lineshape_report.py` (additive; thresholds frozen from ADR-034); four new tests in `tests/test_water_lineshape.py`; two new independent audit checks in `verification/audit.py` (width-ratio and shape recomputation, no project imports).
- Comparator citations in `theory/literature.md`.

**Results**

- Width-ratio leg survives: observed 45 K change 0.009 eV (0.018 eV on the HWHM reading of the ambiguous "half-width") against predicted 0.04137 eV; ratio diff 0.0495 (HWHM 0.0357) vs tolerance 0.05. Predicted slope 9.19e-4 eV/K is 4.6x the observed 2e-4 eV/K, but on the pre-registered ratio criterion the scaling is not killed.
- Shape leg kills: component-width ratio 0.71/0.37 = 1.9189 differs from 1 by 0.9189 > 0.15; tail power n=4.4 is not Gaussian; every cited source describes the band as asymmetric.
- Claim 43 is **FALSIFIED (Gaussian-only shape; sqrt(lambda T) scaling survives)**. The single symmetric Gaussian cannot reproduce the observed band; a two-state/non-Gaussian line shape is required. This does not touch claims 39-42 (cavity scale, VDE, width magnitude, temperature slope), whose numbers are unchanged.

- Verification after the observed comparator: two separate runs, 240/240 checks each.

## 2026-11-03 - Shared-lambda two-state Marcus assignment falsified (claim 44, ADR-036)

**Added**

- `theory/two_state_marcus.py` (conditional equal-width theorem: shared lambda and T give identical FWHM, ratio exactly 1, T- and convention-independent); `phenomenology/two_state_report.py`, `make twostate`, `tests/test_two_state.py`, `results/two_state.{json,md}`; two new independent audit checks in `verification/audit.py` (equal-width and ratio-kill recomputation, no project imports); formulas F28.

**Results**

- Both predicted widths 0.680915 eV at 300 K (ratio 1.0, zero free parameters) against observed 0.71/0.37 eV (ratio 1.9189 +/- ~0.47); diff 0.9189 > 0.15, so the shared-lambda two-state assignment is FALSIFIED. Even the convention-confusion worst case (ratio 2) still kills (diff 1 > 0.15).
- This shares its shape fact with claim 43 and is not independent evidence. A state-dependent solvation (lambda1 != lambda2) would fit the two widths but predict nothing; claims 39-43 numbers are unchanged.

- Verification after the two-state falsification: two separate runs, 242/242 checks each.

## 2026-11-03 - Two-component Gaussian/tail join falsified on both legs (claim 45, ADR-037)

**Added**

- `theory/water_twocomponent.py` (zero-free-parameter join at Emax=1.72 eV: Gaussian red HWHM = Marcus FWHM/2 plus n=4.4 power-law blue tail, continuity definitional); `phenomenology/water_twocomponent_report.py`, `make watertwocomponent`, `tests/test_water_twocomponent.py`, `results/water_twocomponent.{json,md}`; three new independent audit checks in `verification/audit.py` (side-ratio, width-scale and FALSIFIED-status recomputation, no project imports); formulas F29; side-width comparator formulas in `theory/literature.md` (Jou-Freeman fits via the Coe review; Wb/Wr per Bartels).

**Results**

- Predicted R=0.8632, FWHM 0.6334 eV at 299.15 K against observed side widths R=1.5857 (diff 0.7225 > 0.15) and FWHM 0.7868 eV (rel diff 10.3% vs classical 0.706, 18.1% vs quantized 0.773) — the join is FALSIFIED on both legs. Shares tail/shape facts with claims 43-44 and is not independent evidence; claims 39-44 numbers are unchanged.
- Claim number deconflicted with the concurrent shared-lambda two-state work (claim 44, ADR-036); this model tests the tail-inclusive join that claim 44 explicitly left with claim 43.

- Verification after the two-component falsification: two separate runs, 245/245 checks each.

## 2026-11-03 - Two-branch defect representation verified (claim 46, ADR-038)

**Added**

- `theory/node_defect.py` (exact two-branch split psi_1 = s(x)·|psi_1|, zero parameters, no dynamics; Wallstrom quantization on loops excluding rho=0); `phenomenology/node_defect_report.py`, `make nodedefect`, `tests/test_node_defect.py`, `results/node_defect.{json,md}`; three new independent audit checks in `verification/audit.py` (branch identities, node-scaling and vortex-circulation recomputation, no project imports); formulas F30.

**Results**

- Identity residual 0.0, node density 0.0, phase slip pi; gradient maxima 20.106/40.212/80.425/160.850 at N=256/512/1024/2048, slope -1.0000000000000002 (gate 0.01); circulation 6.283185307180 with loop integral equal (gate rel 1e-6), velocity 0.5, momentum 1.0, most-probable radius 4.0, norm 1.0000000000000002 — NUMERIC with zero parameters. Q-match at x=0.996 is correspondence-only, never gated (2nd-order central gives ~6e-06, 8th-order ~8.6e-13; method-specific). Shares branch facts with claims 20/24/26 and is not independent evidence of dynamics; claims 20-26 numbers are unchanged; core-scale dynamics is the next span.

- Verification after the two-branch representation: two separate runs, 248/248 checks each.

## 2026-11-03 - Radial-node generality verified (claim 47, ADR-039)

**Added**

- `theory/hydrogen_radial_nodes.py` (exact split R_20 = s(r)·|R_20|, radius from derived `bohr_radius()`; shell slip pi, no circulation claimed, no dynamics); `phenomenology/radial_node_report.py`, `make radialnode`, `tests/test_radial_node.py`, `results/radial_node.{json,md}`; three new independent audit checks in `verification/audit.py` (branch identities, norm/overlap/peaks and 1s/2p preservation recomputation, no project imports); formulas F31.

**Results**

- Identity residual 0.0, node 2.0 exact, slip pi; norm 1.000000000000, overlap -2.36e-14 (gate 1e-6), peaks 0.7639320225/5.2360679775; 1s balance residuals 0 at r=0.5,1,2,5, 2p loop 6.283185307180 — NUMERIC with zero parameters. L5 shell-split doctrine (inner/outer no-crossing) labelled analogical/inferred, never sourced; Lamb ~1057.8 MHz kept as energy context only. Shares branch facts with claims 20/24/25/26/46 and is not independent evidence of dynamics; claims 20-26 and 43-46 numbers are unchanged.

- Verification after the radial-node generality: two separate runs, 251/251 checks each.

## 2026-11-03 - Osmotic-closure no-go demonstrated (claim 48, ADR-040)

**Added**

- `theory/nelson_closure.py` (stationary-map residual + frozen-drift sigma map, reusing `nelson.osmotic_velocity()`; no `fixed_point` keys); `phenomenology/nelson_closure_report.py`, `make nelsonclosure`, `tests/test_nelson_closure.py`, `results/nelson_closure.{json,md}`; three new independent audit checks in `verification/audit.py` (scaling, monotone-decrease and sigma-map recomputation, no project imports); formulas F32.

**Results**

- Slopes -1.976..-1.999 across 6 probes (gate +-0.1), monotone decrease everywhere, sigma-map identity 5/5 at N=2048 (worst 5.677e-11, gate 1e-9), OU/free-packet instances trivial — NUMERIC with zero parameters. The frozen absolute residual gate (<1e-6) failed on calibration (probe-dependent C in [0.018,18]) and was replaced by slope+monotone+universality gates with derivation; the mechanical FALSIFIED string was never ledgered. L6 explicit negative: the vacuity statement appears unrecorded. Shares kinematics with claim 21 and is not independent evidence of dynamics; claims 20-26 and 43-47 numbers are unchanged.

- Verification after the osmotic-closure no-go: two separate runs, 254/254 checks each.

## 2026-11-03 - Ritz width-selection demonstrated (claim 49, ADR-041)

**Added**

- `theory/variational_width.py` (G-M vs Yasui Gaussian Ritz actions, general (m,omega,hbar); Newton refinement; both curvature forms); `phenomenology/variational_width_report.py`, `make variationalwidth`, `tests/test_variational_width.py`, `results/variational_width.{json,md}`; three new independent audit checks in `verification/audit.py` (G-M extremum, Yasui no-extremum and scaling-law recomputation, no project imports); formulas F33.

**Results**

- G-M analytic extremum sigma^2 = nu/omega = 0.5; grid argmax and Newton refine exact 0.5; curvature d2J/d(s2)^2 = -2.0 (sigma-form -4.0 recorded); Yasui max derivative -0.53125 (no zero), J monotone; scalings omega=2 and mass=2 refined 0.25 exact with curvatures -16.0/-8.0; Ermakov argmin coincidence to grid resolution — NUMERIC with zero parameters. No width extremum anywhere in the surveyed literature (three explicit absences); the L-M parameter is excluded (no width selector). Shares the 0.5 fixed point with claims 21/22/48 and is not independent evidence of the full variation; claims 20-26 and 43-48 numbers are unchanged.

- Verification after the Ritz width-selection: two separate runs, 257/257 checks each.

## 2026-11-03 - Ritz saddle demonstrated (claim 50, ADR-042)

**Added**

- `theory/variational_saddle.py` (2D G-M/Yasui actions in (s, c), decoupled 1D Newton polish, conditional-slice extremum + box record, 1D-vs-2D firewall with 2x cross-check); `phenomenology/variational_saddle_report.py`, `make variationalsaddle`, `tests/test_variational_saddle.py`, `results/variational_saddle.{json,md}`; five new independent audit checks in `verification/audit.py` (location, conditional slices + box record, curvature split, Yasui contrast, scaling law — five checks, no project imports); formulas F34.

**Results**

- Stationary point (0.5, 0.0) exact, Newton-refined exact; mixed curvature (-4.0, +1.0) with zero mixed partial — saddle, not extremum; joint box argmax on boundary (2.0, -1.0) above saddle value (saddle fingerprint, record only); Yasui c = 0 with max derivative -1.0625, no finite-s extremum; scaling omega = 2 gives 0.25 with curvatures (-32.0, +0.5) — NUMERIC with zero parameters. Morato-Ugolini 1994 corroborates the unique ground-state fixed point with irrotational center manifold (no Ritz numbers there — absences recorded). The L-M mu parameter is excluded (principle-knob, not trial-knob). Shares the 0.5 fixed point with claims 21/22/48/49 and is not independent evidence of the full variation; claims 20-26 and 43-49 numbers are unchanged.

- Verification after the Ritz saddle: two separate runs, 262/262 checks each.

## 2026-11-03 - Variational dynamics reproduces Ermakov (claim 51, ADR-043)

**Added**

- `theory/variational_dynamics.py` (time-dependent Gaussian Ritz, discrete midpoint EL with Newton root-finding and pinned Dirichlet ends, Verlet release + zero-crossing period, term-by-term match vs `ermakov_rhs`); `phenomenology/variational_dynamics_report.py`, `make variationaldynamics`, `tests/test_variational_dynamics.py`, `results/variational_dynamics.{json,md}`; ten new independent audit checks in `verification/audit.py` (extremum, analytic + 3 release periods, 4 term rows, scaling law — G-001 two-run); formulas F35.

**Results**

- 4 starts (incl. +50%) converge to constant sigma_q exactly (residuals 2.2e-16); discrete EL residual at sigma_q <= 1e-12; Verlet release periods 3.14159212985/3.14159212985/3.14159212282 (gate 1e-3, full-period same-direction estimator); term match exact 0.0 rel; scaling omega = 2 gives pi/2 (err 1.0e-6) — NUMERIC with zero parameters. L1 explicit negative with teeth: exact free-particle G-M width-extremum unrecorded (pattern exists in GPE/BEC; Heller non-variational, Schuch substitution-only, H-M first-order). Shares the Ermakov fixed point and period with claim 22; not independent evidence of full-field dynamics; claims 20-26 and 43-50 numbers are unchanged.

- Verification after the variational dynamics: two separate runs, 272/272 checks each.

## 2026-11-03 - Yasui dynamical discriminator demonstrated (claim 52, ADR-044)

**Added**

- `theory/yasue_dynamics.py` (Yasui trial accel with minus sign, Verlet release with floor stop + upward-crossing count, u-substituted quadrature with analytic endpoint limit, G-M twin via span-51 `release_period` composition); `phenomenology/yasue_dynamics_report.py`, `make yasuedynamics`, `tests/test_yasue_dynamics.py`, `results/yasue_dynamics.{json,md}`; nine new independent audit checks in `verification/audit.py` (3 collapse + 3 twin + sign + quadrature + scaling — G-001 two-run); formulas F36. Spelling: Yasue is the literature name; spans 49-51 wrote "Yasui" for the same referent — new code uses Yasue, old modules untouched.

**Results**

- Monotone collapse to 0.05 floor (0.793/0.773/1.151, all < pi), zero upward crossings; G-M twin from identical code oscillates at pi (err <= 6.6e-7); analytic Yasui accel negative everywhere; quadrature-vs-Verlet mild match 3.49e-08 (gate 1e-3); scaling omega = 2 gives floor-hit 0.396 (< pi/4) with twin period pi/2 (err 1.0e-6) — NUMERIC with zero parameters. L1 explicit negative: the dynamical discriminator appears unasked (static equivalence well documented). Shares no full-field claims; does not touch claims 20-26 physics; claims 20-26 and 43-51 numbers are unchanged.

- Verification after the Yasui discriminator: two separate runs, 281/281 checks each.

## 2026-11-03 - Center-width co-emergence demonstrated (claim 53, ADR-045)

**Added**

- `theory/variational_center.py` (2-path Gaussian Ritz: discrete EL for (mu, sigma) with Dirichlet ends, joint Newton, Verlet with per-leg zero crossings, term match vs `ermakov_rhs`); `phenomenology/variational_center_report.py`, `make variationalcenter`, `tests/test_variational_center.py`, `results/variational_center.{json,md}`; five new independent audit checks in `verification/audit.py` (joint extremum, mu period, sg period, term match, scaling — G-001 two-run); formulas F37.

**Results**

- Constant (0, sigma_q) extremum from 5 starts incl. +-0.5 displaced mu (max dev 1.3e-21, residuals 2.2e-16); Verlet release oscillates with mu period 2pi (err 2.6e-7) and sigma period pi (err <= 6.6e-7) simultaneously; discrete EL is Ermakov term-by-term (match exact 0.0); mixed sector exactly decoupled; scaling omega = 2 gives pi and pi/2 (err <= 1.1e-6); S1 falsification probe converged instead of diverging — NUMERIC with zero parameters. Shares the Ermakov fixed point and period with claims 21/22/48/49/51; not independent evidence of full-field dynamics; claims 20-26 and 43-52 numbers are unchanged.

- Verification after the co-emergence: two separate runs, 286/286 checks each.

## 2026-11-04 - Fixed-endpoint Gaussian bridge demonstrated (claim 54, ADR-046)

**Added**

- `theory/gaussian_bridge.py` (pinned-endpoint discrete EL, 6-start Newton, Pinney two-branch solve, Jacobi zero search, analytic/discrete actions, omega=2 scaling bundle); `phenomenology/gaussian_bridge_report.py`, make gaussianbridge, `tests/test_gaussian_bridge.py`, `results/gaussian_bridge.json/md`; five new independent audit checks in `verification/audit.py` (Pinney coefficients, no-third-attractor, Jacobi, analytic action, scaling — G-001 two-run); formulas F38.

**Results**

- Pinney B_1=-0.0344345399 / B_2=-1.4055654601 from endpoint quadratic (disc=1.88); 6 starts converge (residuals <= 7.2e-10, gate 1e-9); attribution max-abs <= 8.2e-06 (gate 1e-4), both branches attained (vdip finds bounce); discrete-vs-analytic action -0.390634056 vs -0.390634083 (diff 2.7e-08, gate 1e-4); Jacobi primary none; scaling omega=2 gives 2 branches, jacobi none — NUMERIC with zero parameters. Shares the Ermakov fixed point and period with claims 21/22/48/49/51; not independent evidence of full-field dynamics; claims 20-26 and 43-53 numbers are unchanged.

- Verification after the bridge: two separate runs, 291/291 checks each.

## 2026-11-06 - Yasue center-width discriminator demonstrated (claim 55, ADR-047)

**Added**

- theory/yasue_center.py (shared center EL plus Yasue width accel, discrete Yasue EL, joint Verlet with analytic-cos center tracking and floor stop, bounded Newton arc solve, quadrature composition, omega=2 scaling bundle); phenomenology/yasue_center_report.py, make yasuecenter, tests/test_yasue_center.py, results/yasue_center.{json,md}; six new independent audit checks in verification/audit.py (static residual, single arc, center track, width collapse, twin control, scaling law - G-001 two-run); formulas F39.
- Swan waves: 4 literature clusters (classical limit, stochastic-variational prior art, Ermakov/variational-Gaussian, nodes/Wallstrom - one paper per subagent, figure-and-equation level) plus 3 fixed-seed compute batches (analytic split, discrete EL twin, S1-style joint probe); artifacts verified by sampling (R1 split exact to 0.0; joint probe re-run bit-identical).

**Results**

- Center tracks mu0*cos(omega*t) over the collapse window (max dev 2.3e-09/0.0/9.9e-09 vs 1e-4 gate); width collapses on all releases (hits 0.783/0.793/0.962 < pi, monotone, zero upward crossings); G-M twin co-oscillates (2pi err 2.6e-7, pi err 5.5e-7); quadrature mild match exact; scaling omega = 2 gives track plus floor-hit 0.396 (< pi/4) with twin pi/pi/2; floor 0.02 sensitivity holds - NUMERIC with zero parameters. The joint run ends at floor-hit before a full center period, so no full-period Yasue-center gate exists (2pi is analytic inference, flagged as such).
- The constant path is not stationary under Yasue (residual min 1.414214) but the BVP admits a single non-constant arc (min 0.7081204372, max 0.8072253635, residual <= 8.5e-11, identical across 5 starts) - recorded, not claimed; the Stage-2 no-root hypothesis was falsified by the solver and retired plainly. No analytic arc family or Jacobi exists (future work).
- Claim 55 is NUMERIC (discriminator demonstrated); it shares the Ermakov fixed point and period with claims 21/22/48/49/51 and is not independent evidence of full-field dynamics; claims 20-26 and 43-54 numbers are unchanged.

- Verification after the discriminator: two separate runs, 297/297 checks each.

## 2026-11-06 - Yasue-bridge analytic family demonstrated (claim 56, ADR-048)

**Added**

- theory/yasue_bridge.py (c<0 endpoint algebra, FD ODE identity, width-only Newton BVP, Yasue-Q Jacobi, nu-series, attribution); phenomenology/yasue_bridge_report.py, make yasuebridge, tests/test_yasue_bridge.py, results/yasue_bridge.{json,md}; six new independent audit checks in verification/audit.py (B-quadratic, ODE identity, attribution, killed sibling, Jacobi, nu-limit/scaling - G-001 two-run); formulas F40.
- Swarm waves: 4 literature clusters (negative-c Pinney absence - provisional, Lewis sign, Jacobi/dis Dave disconjugacy, oscillator BVP - closed form verified) plus 3 fixed-seed compute batches (ODE identity, branch map, Jacobi) with config hashes; artifacts verified by sampling (independent re-run: disc=3.0, B values exact, attribution 6.26e-08, nu=0 bridge to 10 digits; websearch quota exhausted so the c<0 absence stays provisional and carries no evidentiary weight).

**Results**

- Endpoint pinning gives disc=3: B_1=0.3660254038 (admissible, attains the recorded claim-55 arc to 6.3e-08 vs 1e-4 gate, ODE FD identity 5.503e-09 vs 1e-6 gate, constraint exact) and B_2=-1.3660254038 (inadmissible, min s^2=-0.0658, reported as killed sibling); Jacobi with Yasue Q uniformly negative (Q in [-2.0,-0.77] at omega=1, [-8.0,-3.07] at omega=2) is zero-free; scaling omega=2 preserves the structure (same B values, attribution, Jacobi none); nu->0 with fixed endpoints is the oscillator bridge (peak 1.0823922003*a matched to 1e-9) - NUMERIC with zero parameters.
- A Stage-3 implementation sign error in the endpoint elimination (qc +nu^2vT^2 instead of -nu^2vT^2, disc=1 garbage) was caught by the B_1/B_2 hand check and fixed before wiring; nothing downstream was affected.
- Claim 56 is NUMERIC (family demonstrated); it shares the Ermakov fixed point with claims 21/22/48/49/51 and is not independent evidence of full-field dynamics; claims 20-26 and 43-55 numbers are unchanged.

- Verification after the span: two separate runs, 303/303 checks each.

## 2026-11-06 - Yasue-bridge action stationarity demonstrated (claim 57, ADR-049)

**Added**

- theory/yasue_action.py (own Yasue midpoint/continuous densities, never the G-M functions; variation probe; closed-form nu=0 value), phenomenology/yasue_action_report.py, make yasueaction, tests/test_yasue_action.py, results/yasue_action.{json,md}; five new independent audit checks in verification/audit.py (action pair, probe slopes, classical closed form, scaling pair, killed sibling - G-001 two-run); formulas F41.
- Swarm waves: 3 literature clusters (Marsden-West DEL correspondence - forms verified, numbers pending sighting; Yasue/G-M static identity locus with provisional negative on pinned-arc action numbers; classical bridge closed form derived twice plus Feynman-Hibbs) plus 5 fixed-seed compute batches (nu-series/S1 actions, scaling pair, gradient identity, analytic quadrature, 2-shape probe) with config hashes; artifacts verified by sampling (independent re-run: discrete J to 4.4e-13, classical value triple-legged, nu=0 discrete 7.4e-08).

**Results**

- Midpoint discrete Yasue action on the Newton B_1 arc agrees with the continuous-action quadrature on the analytic path (diff 2.04e-07 vs 1e-4 gate); 2-shape variation probe flat (slopes <= 4.9e-08 vs 1e-6 residual-scaled gate with 100x bound check); nu = 0 discrete action (-0.20710671) matches the closed form (-0.20710678 vs 1e-4 gate) with quadrature cross-check at 6e-13; scaling omega = 2 preserves the pair (diff 2.04e-07); B_2 form structurally admits no action - NUMERIC with zero fitted parameters.
- The Stage-1 classical value -0.4142135624 (the a^2 = 1 value, from a dropped Lagrangian 1/2 in the hand integral) was caught by the swarm derivation (direct integration plus boundary-term route plus Feynman-Hibbs general formula, all agreeing) and corrected to -0.2071067812 before wiring; nothing downstream was affected.
- Claim 57 is NUMERIC (stationarity demonstrated); it shares the Ermakov fixed point with claims 21/22/48/49/51 and is not independent evidence of full-field dynamics; claims 20-26 and 43-56 numbers are unchanged.

- Verification after the span: two separate runs, 308/308 checks each.

## 2026-11-06 - Unstructured field variation falsifies Gaussian re-selection (claim 58, ADR-050)

**Added**

- theory/field_variation.py (rho-only exact 1D flux elimination, slice-normalized mass, exp-parameterized positivity with pinned gauge, analytic adjoint, L-BFGS-B driver, vacuum mask at 1e-12); phenomenology/field_variation_report.py, make fieldvariation, tests/test_field_variation.py, results/field_variation.{json,md}; four new independent audit checks in verification/audit.py (bridge action, independent escape optimization, classical bank, escape-record consistency - G-001 two-run); formulas F42.
- Swarm waves: 4 literature clusters (G-M control form, OT/Fisher convexity locus with displacement-vs-ordinary distinction, Schrodinger-bridge numerics prior art, Yasue field form - equation numbers honestly UNVERIFIED, search outage flagged, zero numeric weight) plus 6 fixed-seed compute batches (coarse starts, nu=0 run plus closed form, joint-EL gradient identity, resolution ladder, convexity segments, classical re-derivation) with config hashes; artifacts verified by sampling (gradient identities exact, ladder converging, classical bit-identical).

**Results**

- Every tier escapes far below the claim-54 bank (-0.3906340559): coarse gauss_linear -3.35 (still descending, grad 181), bump/wide to -1e10, bimodal escaped to J=-1.41e10 from +6.27; fine bridge-warm start -1.55 (still descending, grad 62.5); scaling runs escape too; attribution 16.6. The bridge Hessian has negative directions (51 on a tiny grid); the escape exploits near-vacuum cells (min rho 1e-16..1e-27, high-frequency content 31 percent). The nu = 0 control approaches the classical transport value (-0.23844 vs -0.23852813742385703, grad 4.2e-5), validating code and banks; the failure is specific to nu = 0.5 - FALSIFIED (no re-selection; trial-class global minimality dead).
- Three Stage-3 implementation bugs were caught and fixed before wiring (Yasue-sign osmotic term, phi gauge conversion corrupting the tail cell, floating-point vacuum amplification of the flux residue); the classical bank was corrected from the equal-endpoint value to the transport value -0.23852813742385703. The K1 convergence letter was superseded with stated reason (descent 8x below bank without stopping refutes re-selection as surely as a converged lower point).
- Claim 58 is FALSIFIED as a re-selection claim; claims 20-26 and 43-57 stand unchanged (stationarity needs no minimum); the defect-core span is untouched either way.

- Verification after the span: two separate runs, 312/312 checks each.

## 2026-11-06 - Ritz-widened trial UNVERIFIED (claim 59, ADR-051/052)

**Added**

- theory/widened_ritz.py (squared-Hermite Ritz BVP K=0,2,4,6, exact mass renormalization, pinned Gaussian ends, L-BFGS plus Newton polish, 1e-6 gradient gate); phenomenology/widened_ritz_report.py (R1 nu0 K=0 with gauss/wide_sigma, R2 max_ck plus attribution gates, R3 trimmed K6 single-start for G-003), make widenedritz, tests/test_widened_ritz.py, results/widened_ritz.{json,md}; five independent audit checks in verification/audit.py (bridge action, widened minimum, K0 attribution plus best_max_ck, classical bank, verdict-gate consistency - G-001 two-run); formulas F43.
- Swarm waves: 11 literature record notes (G-M static, Yasue field, OT/Fisher convexity with displacement-vs-ordinary distinction, SB numerics, Hermite trial, thawed Gaussian, Heller non-variational, Marsden-West DEL, Jacobi/disconjugacy, flux elimination, staggered-grid - equation numbers recorded, absences explicit, zero numeric weight) plus 4 fixed-seed compute re-derivations (K2 J-spot 7.56e-06, gradient 5.5e-10, classical exact, Hermite 4.9e-08) verified by sampling.

**Results**

- K0 gauss J=-0.3906473424 grad=4.652e-07 conv=True attrib=8.976e-06 best_max_ck=0.0 (bank -0.3906340559); K2 gauss/c2_bump J=-0.3906753678 grad~1e-11 conv=True attrib=0.005182 best_max_ck=0.054751; K2 wide_sigma/K4/K6 conv=False; analytic_J=-0.3906339742; NT201 K0 J=-0.3906476212 conv=True; nu0 K=0 both conv=True J=-0.23852652 vs closed -0.23852813742385703. No converged smooth below-bank (no escape); no per-rung at-bank plus shape-zero (no reversal). Stage-2 flat-valley correction applied (J-only match with c2 0.05 recorded, never promoted); nu0 K=6 over-parameterisation fixed; K6 trimmed to single start to hold G-003.
- Claim 59 is UNVERIFIED (ladder_attainment; path_match); claims 20-26 and 43-58 numbers unchanged (stationarity untouched; trial-class program undecided in smooth class); defect-core span untouched.

- Verification after the span: two separate runs, 317/317 checks each.

## 2026-11-06 - HO-1 finite-core node probe NUMERIC (claim 60, ADR-054)

**Added**

- theory/vortex_core.py (HO-1 complex-shift core psi_eps=A(x+i*eps)exp(-x^2/2s^2), pre-registered eps0=0.1*a0 from bohr_radius, v=-(h/m)eps/(x^2+eps^2), Q_eps(0)=-h^2/2m(1/eps^2-1/s^2)); phenomenology/vortex_core_report.py (grids 256/512/1024/2048 L=20, frozen gates slip pi+-0.05 plus monotone, Q finite plus N-convergence +-5%, singular slope -1+-0.01 apparatus, far Q soft), make vortexcore, tests/test_vortex_core.py, results/vortex_core.{json,md}; five independent audit checks in verification/audit.py (eps0, slope, slip, Q analytic, gate consistency - G-001 two-run); formulas F44.
- Swarm waves: 5 literature record notes (Wallstrom/Takabayasi/Bohm/blob/positivity, file artifacts results/swarm/core_*.md with config hashes, paywall absences explicit, zero numeric weight) plus 4 fixed compute baselines (N=256/512/1024/2048 singular HO-1) verified by sampling (slip pi, gmax pi/2dx 20.106/160.85, Q 1.003992, a0 1.0).

**Results**

- Singular slope -1.0000000000000002 (apparatus intact); slips 3.12151/3.12155/3.12157/3.12158 (2048 diff 0.0200<=0.05), monotone True all grids; Q analytic -49.5, FD -43.4388/-47.6890/-49.0226/-49.3790 (fine-vs-analytic 0.24%, step 0.73%, both <=5%); far Q(0.996)=1.003992; vmax 10.0=1/eps0; config 21bfe56d1de6. No winding break, no Q divergence.
- Claim 60 is NUMERIC (finite-core regularized defect demonstrated at eps0; HO-1 probe only, 2p loop and 2s shell queued); claims 20-26 and 43-59 numbers unchanged (representations plus stationarity stand; core survival does not claim full-field dynamics).

- Verification after the span: two separate runs, 322/322 checks each.

## 2026-11-07 - 2p core-threading loop probe FALSIFIED (claim 61, ADR-056)

**Added**

- theory/vortex_loop.py (blob u_th=G/2pi*r/(r^2+d^2), loop fraction r^2/(r^2+d^2), pre-registered delta0=0.1*a0 transferred claim-60 via local linearity, floor phase-exact with vmax=1/r_min rule, umax=G/4pidelta); phenomenology/vortex_loop_report.py (loops delta0/2delta0/2, theta=pi/2, samples=4000, grids 256-2048, frozen 2pi+-1e-6 gates plus singular control), make vortexloop, tests/test_vortex_loop.py, results/vortex_loop.{json,md}; five independent audit checks in verification/audit.py (delta0, singular loop, blob fractions, floor rule, gate consistency - G-001 two-run); formulas F45.
- Swarm waves: 7 literature record notes on file (Wallstrom/Takabayasi/circulation/Fetter/reconnection/Landau/Holland, artifacts results/swarm/loop_*.md with config hashes, paywall absences explicit, zero numeric weight; the 8th, healing-length conventions, returned chat-only with no file and is void per binding) plus 3 fixed compute batches (fractions, caps, far-field) verified by sampling (2pi, vphi=0.5, fractions 0.5/0.8/0.99750623, vmax N/10, norm 1.0).

**Results**

- Singular far-loop control 6.283185307179586 (apparatus intact); blob analytic fractions 0.5/0.8/0.99750623 with numeric quadrature match to 1e-9; blob umax 5.0 finite (grid 4.9984); floor loop r=2 holds 2pi but vmax 25.6/51.2/102.4/204.8 diverges; far vphi 1.0/0.5/0.25/0.125; norm 1.0000000000000002.
- Claim 61 is FALSIFIED (single-valued regularized 2p vortex insufficient: capping and exact quantization incompatible inside the core); singular-phase and multi-component routes open; claims 20-26 and 43-60 numbers unchanged (HO-1 core stands; representations plus stationarity stand); 2s shell queued.

- Verification after the span: two separate runs, 327/327 checks each.

## 2026-11-24 - HO-2 radial-shell finite-core probe NUMERIC (claim 62, ADR-058)

**Added**

- `src/radial_shell.rs`: dependency-free Rust implementation of the complex-shift hydrogen-2s radial shell, the reduced radial amplitude `u=r*R_eps`, physical grids N=250/500/1000/2000, analytic phase/velocity/Q/norm gates and a deterministic verdict.
- `tests/radial_shell.rs`: six failing-first integration tests for predicted scales, phase monotonicity and deficit bound, singular `dx^-1` control, finite/N-converged quantum pressure, raw norm and gate consistency.
- Five independent claim-62 rows in `src/audit.rs`; module wiring in `src/lib.rs`, `src/main.rs` and `src/reports.rs`; `results/rust_radial_shell.{json,md}` and regenerated Rust reports.

**Results**

- Singular slope -1.000000000000; regular phase slip 3.086078759467, deficit 0.055513894123 <= 0.105555555556; vmax 10.0; Q0=-49.875, FD fine=-49.749996890480, fine error 0.002506328 and step error 0.007446371; m=0 circulation 0; raw-norm relative error 2.678e-12.
- Claim 62 is NUMERIC for the local radial-shell core only. It does not claim exact finite-domain pi winding, an energy spectrum, vortex quantization or full-field dynamics. Claims 20-26 and 43-61 are unchanged.
- Full suite: 349 passing tests. G-001: two separate Rust processes agree on 524 checks, fingerprint `e390d30df6a4d0a3`.

## 2026-11-24 - HO-3 double-radial-shell finite-core probe NUMERIC (claim 63, ADR-059)

**Added**

- `src/multi_radial_shell.rs`: dependency-free Rust implementation of the hydrogen-3s double complex-shift core, exact associated-Laguerre node positions, full-domain product phase, node-local singular/FD grids, analytic velocity/Q/norm gates and a deterministic verdict.
- `tests/multi_radial_shell.rs`: seven failing-first integration tests for both predicted nodes, product-phase monotonicity and deficit bound, both singular controls, actual velocity, node-local quantum-pressure convergence, raw norm and gate consistency.
- Five independent claim-63 rows in `src/audit.rs`; module wiring in `src/lib.rs`, `src/main.rs` and `src/reports.rs`; `results/rust_multi_radial_shell.{json,md}` and regenerated Rust reports.

**Results**

- Nodes 1.901923788647/7.098076211353; both singular slopes -1.000000000000; product-phase slip 6.203291923082, deficit 0.079893384098 <= 0.146609564597; vmax 10.003702332469 at both nodes.
- Q1=-49.843277943473 and Q2=-49.971578003293; local FD fine errors 2.523e-5/2.504e-5 and step errors 7.570e-5/7.512e-5; m=0 circulation 0; raw-norm relative error 2.071e-10.
- Claim 63 is NUMERIC for the local double-shell core only. It does not claim exact finite-domain 2pi winding, an energy spectrum, vortex quantization or full-field dynamics. Claims 20-26 and 43-62 are unchanged.
- Full suite: 358 passing tests. G-001: two separate Rust processes agree on 545 checks, fingerprint `688c44f88c23ffb7`.

## 2026-11-24 - Single-WZW-model existence FALSIFIED in the bounded domain (claim 64, ADR-060)

**Added**

- Replaced the hardcoded `single_model_exists() -> false` with a cached exact-integer Rust enumeration over N=2..7, k=1..79 and integrable primaries with Dynkin labels 0..4.
- `tests/single_model_search.rs`: integration coverage for exact known singlet labels, 474 models, 1,337,784 primaries and zero hit models.
- Three independent audit rows re-derive coverage, known labels and the bounded existence verdict without importing the search module.

**Results**

- The exact Casimir/label arithmetic reproduces the independent Python pre-registration count: 474 models, 1,337,784 primaries, zero hits.
- Claim 64 is FALSIFIED only inside the stated domain. The natural phase assignments require SU(3)_9, SU(2)_13 and SU(3)_49; larger N, k or Dynkin labels remain open.
- Full suite: 361 passing tests. G-001: two separate Rust processes agree on 550 checks, fingerprint `ab7ba301c6e2f200`.

## 2026-11-24 - Explicit single-WZW-model hosts PROVEN (claim 65, ADR-062/ADR-063)

**Added**

- Exact SU(17)_1153 and SU(23)_1147 witness constants, integer label checks and integrability gates in `src/single_model_test.rs`.
- All-positive-level inverse search for N<=7 and Dynkin labels 0..4, covering 19,530 primaries and 694 models with any phase.
- Integration regressions for both witnesses, the retained bounded negative and the all-level small-domain negative; three independent audit rows.

**Results**

- SU(17)_1153 and SU(23)_1147 each host all three phases exactly with three integrable primaries. Claim 65 is PROVEN for existence and non-uniqueness.
- The N<=7 all-level inverse search has no all-phase host; claim 64's smaller bounded negative remains unchanged.
- No rule physically selects either large host, no sector-assignment dynamics is supplied, and this is not itself a unified field theory. The next bottleneck is model selection/naturalness.
- Full suite: 364 passing tests. G-001: two separate Rust processes agree on 564 checks, fingerprint `9b29f0d753327252`.

## 2026-11-24 - Lowest-rank SU(7)_1163 host PROVEN (claim 66, ADR-064)

**Added**

- Third exact witness registry entry for SU(7)_1163 and regression assertions for all three labels and integrability.
- Relaxed all-level inverse search over N<=7, Dynkin labels 0..6 and total label sum <=24.
- Independent SU(7) witness and relaxed-search audit rows.

**Results**

- SU(7)_1163 matches all three phases exactly with label sums 19/12/7 <=1163.
- The relaxed search examines 125,888 primaries and 1,259 any-phase models, finding only SU(7)_1163 as an all-phase host.
- Claim 66 is PROVEN for the lowest rank in this domain. Level 1163 and labels up to 6 remain post-hoc; no physical model selection, sector dynamics or unified field theory is claimed.
- Full suite: 365 passing tests. G-001: two separate Rust processes agree on 572 checks, fingerprint `acc3d2ad4e447832`.

## 2026-11-24 - Lower-rank single-WZW existence FALSIFIED in the widened domain (claim 67, ADR-065)

**Added**

- Cached all-level inverse search for N<=6 and Dynkin labels 0..20.
- Integration regression for 4,288,305 primaries, 5,499 any-phase models and zero all-phase hits.
- Independent lower-rank audit row.

**Results**

- No rank<=6 host exists in the stated label domain at any positive level.
- Claim 67 is FALSIFIED only inside that domain. Labels above 20 remain open, and SU(7)_1163 remains an explicit host rather than a physically selected theory.
- Full suite: 366 passing tests. G-001: two separate Rust processes agree on 576 checks, fingerprint `22e571695a54bbdc`.

## 2026-11-24 - SU(7)_1163 minimal-level host PROVEN in the widened domain (claim 68, ADR-066)

**Added**

- Cached SU(7) inverse search with Dynkin labels 0..20 and strict level cap k<1163.
- Integration regression for 85,766,121 primaries, 244 any-phase models and zero all-phase hits.
- Independent minimal-level audit row.

**Results**

- No SU(7) all-phase host exists below level 1163 in the stated label domain.
- Combined with claim 67, SU(7)_1163 is the lowest-rank/minimal-level host in the N<=7, labels<=20 domain.
- Claim 68 is PROVEN only inside that domain. Labels above 20, other ranks and physical model selection remain open; no unified field theory is claimed.
- Full suite: 367 passing tests. G-001: two separate Rust processes agree on 580 checks, fingerprint `be11880226be1f59`.

## 2026-11-24 - Minimal SU(7)_1163 witnesses PROVEN (claim 69, ADR-067)

**Added**

- Simpler SU(7)_1163 witnesses with Dynkin-label sums 16/10/6.
- Combined fixed-level minimal-witness and below-level search, sharing one 85,766,121-primary enumeration.
- Integration regression and independent audit for the minimum sums.

**Results**

- The fixed-level search proves minimum sums 16/10/6 for the three phases within labels<=20.
- Claim 69 is PROVEN for witness-complexity minimality at SU(7)_1163 only. This does not establish physical naturalness, sector dynamics or model selection.
- Full suite: 368 passing tests. G-001: two separate Rust processes agree on 585 checks, fingerprint `feeb1181129560d7`.

## 2026-11-24 - Canonical SU(7)_1163 witnesses PROVEN (claim 70, ADR-068)

**Added**

- Representative counts and lexicographic canonical vectors in the existing combined SU(7) minimal-domain search.
- Integration regression for family sizes 4/2/2 and exact registry equality.
- Independent canonical-witness audit row.

**Results**

- The three minimal-sum families contain 4, 2 and 2 representatives.
- The current SU(7)_1163 witnesses are exactly the lexicographically smallest minimum-sum vectors for each phase.
- Claim 70 is PROVEN for witness canonicalization only. It does not select the host physically or provide sector dynamics.
- Full suite: 369 passing tests. G-001: two separate Rust processes agree on 590 checks, fingerprint `200c4a753fd496e9`.

## 2026-11-24 - Canonical SU(7)_1163 conformal data NUMERIC (claim 71, ADR-069)

**Added**

- Exact conformal-weight and Weyl-product quantum-dimension functions for WZW primaries.
- Checks and integration regression for the three canonical SU(7)_1163 phase primaries.
- Independent exact-weight and numeric quantum-dimension audit rows.

**Results**

- Exact weights: 934/4095, 289/2730, 2/35.
- Quantum dimensions: 1.136464998628996e11, 4.072382134390699e8, 4.568658409657278e5, ordered lepton>down>up.
- Claim 71 is NUMERIC. No mass relation, sector dynamics or physical host selection is asserted.
- Full suite: 370 passing tests. G-001: two separate Rust processes agree on 599 checks, fingerprint `cb077d3bfe1b69dd`.

## 2026-11-24 - Direct SM conformal embedding FALSIFIED (claim 72, ADR-070)

**Added**

- Exact WZW central-charge functions and the strict SM gauge central-charge bound.
- Integration regression showing SU(7)_1163 is charge-incompatible with direct SM conformal embedding.
- Independent exact-inequality audit row.

**Results**

- Host central charges are SU(7)_1163: 9304/195≈47.7128, SU(17)_1153: 18448/65≈283.8154, SU(23)_1147: 100936/195≈517.6205.
- The SM gauge WZW algebra has c<8+3+1=12 at all positive levels.
- Claim 72 is FALSIFIED for direct conformal embedding only. Coset, subsector and non-conformal interpretations remain open, but any coset after removing an SM gauge subsector has c>=6964/195≈35.71.
- Dev/test builds now use `opt-level=2`; the 85,766,121-primary exact search test dropped from tens of seconds to about 2.1 seconds without changing assertions or domains.
- Full suite: 371 passing tests. G-001: two separate Rust processes agree on 609 checks, fingerprint `fa06647a67fd4b6d`.

## 2026-11-27 - SU(7) block subsector (claim 73, ADR-071)

- Calculated the central charges of a chosen SU(3)_1163 x SU(2)_1163 x U(1)^2 current-algebra subsector and its coset as 8812057/679195 and 920175833/26488605, respectively.
- Specified and checked two diagonal generators. The full block centralizer has three U(1) directions; the third remains in the coset. Hypercharge, global identifications, matter and dynamics are not established.
- Added an exact-rational audit and a regression for its verdict. The full Rust suite passes 372 tests; two processes agree on 612 checks with fingerprint `427085f9c85ad8f3`.

## 2026-11-27 - Correct SU(N) rank labels (ADR-072)

- Corrected SU(7) to rank 6 in claim 66 and its audit output. The earlier SU(17) and SU(23) hosts have ranks 16 and 22; the N<=6 search covers ranks 1 through 5.
- Clarified that the SU(7) minimality result is bounded to N<=7 and Dynkin entries<=20. Search inputs and numerical findings are unchanged.
- Regenerated the two-process report fingerprint: `8b67325e9175b32c` (612 checks).

## 2026-11-27 - Correct verification provenance (ADR-073)

- Report generation and selftest compare results within one process. Their output now identifies that limit and no longer presents the comparison as G-001 evidence; JSON audit objects include `mode: in_process`.
- The standalone verifier does launch two processes, but compares aggregate fingerprints rather than individual claim records. Explicit per-claim comparison remains outstanding under G-001.

## 2026-11-27 - Compare individual audit records (ADR-074)

- The verifier now compares identified audit records from two separate, time-bounded processes, including exact value bits and verdict detail; it rejects empty, malformed, duplicate or differing records.
- Both runs agree on 46 records. The audit has not been mapped to every accepted ledger claim, so complete G-001 coverage remains outstanding.

## 2026-11-27 - Audit coverage inventory

- Added `AUDIT_COVERAGE.md` to link examined audit records to 14 accepted claims as related evidence and list 43 other accepted claims awaiting coverage review. No claim is marked fully covered by this inventory.

## 2026-11-27 - Independent circulant matrix spot checks (ADR-076)

- Constructed the complex matrix independently and checked Hermiticity, generic nonsymmetry and the DFT eigenvalue equation at fixed parameter samples. A perturbation regression detects broken matrix structure.
- Two processes agree on 48 audit records. The matrix checks are numeric spot checks; symbolic proof and complete G-001 coverage remain open.

## 2026-11-27 - Require the complete audit record manifest (ADR-077)

- Separate-process comparison now rejects matching partial, missing or substituted records by requiring the fixed ordered audit ID manifest. A regression binds the manifest to the current audit registry.
- This checks that all expected audit records were emitted; it does not establish coverage of all accepted claims.

## 2026-11-27 - Measured pole-fit audit (ADR-078)

- Independently re-derived the measured pole-mass fit's a, c and Q and propagated the frozen independent mass errors to obtain linearized sigma_Q = 5.080958197e-6. A finite-difference regression checks the dominant tau-mass derivative.
- This is partial claim 3a evidence; the phase parameter, other uncertainties and original Monte Carlo remain to be reviewed. Two processes agree on 49 audit records.

## 2026-11-27 - Correct Rust report fingerprint schema (ADR-079)

- Rust report JSON schema 2 replaces `config_sha256` with `checks_fnv1a64`. The value is a 64-bit non-cryptographic FNV-1a fingerprint of the family name and rendered checks, not SHA-256 and not a configuration hash.
- All 11 regenerated report fingerprints match their schema 1 predecessors; historical non-Rust reports retain their original format. Consumers of Rust reports must migrate by schema version.

## 2026-11-27 - Pole-fit parameter uncertainty audit (ADR-080)

- Independently re-derived the measured-fit phase and ratio and propagated frozen independent mass errors to a, c, phase and ratio using an analytic Jacobian checked against finite differences.
- The linearized uncertainties are not the original Monte Carlo estimates, which remain to be reviewed. Two processes agree on 50 audit records.

## 2026-11-27 - Reject invalid circulant fit values (ADR-081)

- The fallible inverse DFT rejects non-finite roots and unrepresentable intermediate values. The mass fit rejects non-finite or nonpositive inputs and non-finite computed results, with rescaling guidance for arithmetic overflow or underflow.
- Existing finite reference fits remain unchanged; regressions cover NaN, infinities and extreme finite values.

## 2026-11-27 - Preserve inverse DFT phase at small scales (ADR-082)

- Removed the absolute amplitude cutoff that incorrectly zeroed nondegenerate small-scale phases. Exactly equal roots now return zero amplitude and phase; near degeneracy the phase is ill-conditioned.
- A regression verifies scaled fit reconstruction and the equal-root convention. Existing check fingerprints remain unchanged.

## 2026-11-27 - Correct witness N labels (ADR-083)

- The three `singlemodel.witness*_n` checks report the SU(N) parameter N, not rank; their descriptions now say so. The SU(7) search test name now correctly says rank six.
- Numeric witness values and search results are unchanged; regenerated report fingerprints reflect the corrected descriptions.

## 2026-11-27 - SU(7) hypercharge branching exercise (ADR-084)

- Enumerated integer hypercharges and block multiplicities for `21 + 3 anti-7` with `Y=diag(-2,-2,-2,3,3,0,0)/6`: one SU(5) `10 + anti-5`, two `5 + anti-5` pairs and seven singlets, totaling 42 states.
- This is representation bookkeeping only; physical states, anomaly cancellation, dynamics and any link to the WZW phase witnesses remain open. Independent audit is a separate pending milestone.

## 2026-11-27 - Independently audit the hypercharge census (claim 74)

- Independent block combinatorics reproduces the 42-weight integer hypercharge census in two processes. Claim 74 covers that census only; the nonabelian assignment requires further independent assessment.

## 2026-11-27 - Independently derive nonabelian branching (claim 75, ADR-086)

- The SU(5) exterior-product decomposition independently reproduces the nonabelian multiplicities in two processes. The representation contains one `10 + anti-5`, two `5 + anti-5` pairs and seven singlets.
- The result does not establish physical fermions, anomaly cancellation, dynamics, mass generation or WZW sector selection. The PDG GUT review uses twice the hypercharge convention used here.

## 2026-11-27 - Conditional SU(7) local cubic anomaly (claim 76, ADR-087)

- For hypothetical left-handed Weyl fields in `21 + 3 anti-7`, all 216 Cartan cubic coefficients vanish; a two-antifundamental control is nonzero. An independent exact polynomial expansion agrees in two processes.
- The result concerns the perturbative local SU(7) cubic gauge anomaly only; global anomalies, physical matter and WZW dynamics remain open.

## 2026-11-27 - Conditional SU(2) doublet parity (claim 77, ADR-088)

- The hypothetical `21 + 3 anti-7` assignment contains eight SU(2) Weyl doublets counting color multiplicity. An independent restriction gives the same result, while two anti-7s provide an odd seven-doublet control.
- This addresses the original SU(2) doublet parity obstruction only; other global anomalies, physical matter and WZW realization remain open.

## 2026-11-27 - Conditional local subgroup anomalies (claim 78, ADR-089)

- Five specified SU(3), SU(2), U(1) and mixed gauge-gravitational coefficients vanish for the hypothetical Weyl assignment. An independent calculation checks the generation and vectorlike pair separately, with a nonzero unpaired control.
- This does not establish complete global anomaly freedom, physical fermions or WZW dynamics.

## 2026-11-27 ? Fundamental-pair fusion selection correction

The single-model witnesses match Casimir expressions, but integrability does not establish a braiding channel. Conserved center charge excludes all nine canonical witnesses for pairs of fundamentals or antifundamentals. Claim 79 records the independently checked residues; claims 64?71 are scoped to arithmetic matching. Other external representations remain open. See ADR-090.

## 2026-11-28 ? SU(3) four-point field correction

Verlinde fusion gives no sphere block for four fundamentals, and two blocks for two fundamentals and two antifundamentals. The previously computed full-monodromy exponents apply to the latter mixed configuration. Claim 80 and ADR-091 record the corrected external fields and independent singlet count.

## 2026-11-28 ? Phase and correlated-observable clarification

Corrected legacy model descriptions: the Koide condition leaves the phase free, p=1/18 and the WZW identification are additional post-hoc choices, and the spacing ratio is a function of the two hierarchy ratios. Added a regression for the dependence and positive-root phase freedom. See ADR-092.

## 2026-11-28 ? SU(23) audit residue correction

The second SU(23) witness has 74 boxes, A=518, C2=3219/23 and center charge 5. The previous 73/509/3189/23 metadata and charge 4 were incorrect; its charge still excludes fundamental-pair channels. Added an audit-verdict regression because two matching UNVERIFIED records are not evidence of acceptance. See ADR-093.

## 2026-11-28 ? Legacy level-62 arithmetic correction

Corrected the SU(3)_62 adjoint weight difference to 1/195; the prior helper returned 2/195 while claiming 2/39. Corrected the SU(3)_3 pair channel to the antifundamental and qualified the three-model singlet assignments. Exact-arithmetic and Verlinde regressions cover the corrections. See ADR-094.

## 2026-11-28 ? All-rank fundamental-pair target obstruction

The fundamental/antifundamental pair Casimir numerators yield a symbolic all-rank obstruction to simultaneously matching 2/9 and 2/39 as the specified exponent magnitudes. Added exact Casimir cross-checks and an independent ratio-case audit; other representations and phase conventions remain open. See claim 81 and ADR-095.

## 2026-11-28 ? Modulo-one full-monodromy obstruction

Extended the fundamental-pair no-go to both target phases modulo one and either orientation. All four target/complement ratios exclude integer N; exact orientation matching and an independent symbolic audit cover the result. Other representations and single-braid conventions remain open. See claim 82 and ADR-096.

## 2026-11-28 ? Higher-spin SU(2) monodromy witness

Added exact SU(2) fusion and monodromy checks for a post-hoc level-2338 witness: external Dynkin label 558 and channels 1070, 1044 and 688 yield the three target phases under one common reversed orientation. An independent spin-based audit checks the construction; physical interpretation and minimality remain open. See claim 83 and ADR-097.

## 2026-11-28 ? Minimal SU(2) level within identical-field scope

A denominator argument reduces all lower levels to 583, 1168 and 1753. Exact external-label-first and independent channel-first enumerations exclude triple monodromy matches at all three, even with independently chosen orientations. The level-2338 witness is therefore minimal only in the stated SU(2) identical-field setting. See claim 84 and ADR-098.

## 2026-11-28 ? Minimal SU(2) external spin with common orientation

A level-7018, label-288 witness uses smaller spin than the minimal-level witness. A phase-derived level bound plus denominator divisibility makes the all-level search finite; independent traversals exclude every smaller external label under one common full-monodromy orientation. See claim 85 and ADR-099.

## 2026-11-28 ? Independent-orientation SU(2) spin minimum

If target orientations may be chosen separately, a level-2338 witness has spin 90 and exact all-level bounds exclude smaller spins. The common-orientation spin-144 result remains distinct. The lower-spin search return tuple now additionally reports the independent-orientation prefix counts; existing counts are preserved. See claim 86 and ADR-100.

## 2026-11-28 ? SU(2) host gauge central-charge limit

The SU(2) phase hosts cannot directly conformally embed the full positive-level Standard Model gauge current algebra: c_SU2<3 while c_SM>=4. Added exact witness charges and an independent inequality audit. Additional sectors and nonconformal interpretations remain open. See claim 87 and ADR-101.

## 2026-11-28 ? SU(2) weight-one current capacity

The unextended positive-level SU(2) affine vacuum has three weight-one currents; the full Standard Model gauge algebra requires twelve. This excludes even a nonconformal weight-one current embedding in the standalone host. Extensions and additional sectors remain open. See claim 88 and ADR-102.

## 2026-11-28 ? Decoupled gauge-current extension

Constructed SU(2)_2338 x SU(3)_1 x U(1) with vacuum added factors, preserving the SU(2) monodromies and giving central charge 2339/390. The witness transforms in a 559-dimensional weak representation; physical matter and dynamics remain unestablished. See claim 89 and ADR-103.

## 2026-11-28 ? Conservative sampled-grid homotopy guard

Added a periodic space-time hemisphere certificate for pairs of sampled vector fields, with invalid-input and inconclusive controls. The analytic N=32 field and a small rotation pass; no historical production trajectory was certified. Corrected claim 15 so a near-one upsampled estimator is evidence rather than proof of topology preservation. See claim 90 and ADR-104.

## 2026-11-28 ? Monitored short relaxation diagnostic

Added a guarded one-step relaxation monitor and the fixed `simulate topoguard` command with a 900-second watchdog. A recorded N=32, 20-step probe reports positive margins for all completed sampled-map transitions. The run is preliminary and is not an independent re-derivation, a continuum guarantee, or a certification of historical production. See claim 91 and ADR-105.

## 2026-11-28 ? Independent short-trajectory audit

Added an independent local-energy finite-difference reconstruction and a verifier that runs it twice in separate processes against the production probe. The predeclared margin and energy tolerances pass; claim 91 is NUMERIC for this short sampled path only. Historical production and continuum dynamics remain unverified. See ADR-106.

## 2026-11-28 - Longer guarded relaxation

A 200-step sampled trajectory passes the sufficient guard for its first 155 transitions and has 45 inconclusive transitions beginning at step 156. Two independent local-energy finite-difference processes agree within the predeclared tolerances. Inconclusive does not mean topology changed; historical and continuum trajectories remain unverified. See claim 92 and ADR-107.

## 2026-11-28 - Mean-direction sampled homotopy certificate

A cell-mean separating direction certifies all 200 sampled transitions, including those inconclusive under the initial-corner guard. Two independent processes reproduce the positive minimum margin within frozen tolerances. The certificate concerns the constructed sampled interpolation, not the historical run or continuum dynamics. See claim 93 and ADR-108.

## 2026-11-28 - Mean-direction certificate limit

A fixed 600-step sampled trajectory first becomes inconclusive under the mean-direction guard at transition 596, with five inconclusive transitions. Two independent finite-difference processes reproduce the result. This is a limitation of the sufficient test, not a finding of topology change. See claim 94 and ADR-109.

## 2026-11-28 - Adaptive sampled homotopy certificate

A bounded adaptive search finds and checks positive cell separators for all 800 sampled transitions. Two independent finite-difference processes with a separate search certify the same transitions. Search failure remains inconclusive; the certificate concerns constructed sampled maps, not continuum or historical dynamics. See claim 95 and ADR-110.

## 2026-11-28 - Signed Koide domain and audit status correction

Claims 1a and 1c now specify nonzero real a and are unverified pending independent universal proofs. The signed condition uses |c|/|a|; the previous |c|/a is false for negative a, and the ratio is undefined at a=0. The Rust audit now labels its finite samples NUMERIC and tests both signs; it does not present those samples as a proof.

## 2026-11-28 - Hypercharge normalization correction

The historical running calculation mixed SU(5)-normalized g1 with Yukawa coefficients for the unnormalized hypercharge coupling. The resulting numerical drift values are superseded and claim 4b is unverified pending independent recalculation. The initial-scale mass ratio is unaffected; the generation-dependent term still rules out exact invariance. The Rust audit uses consistent normalized coefficients. See the project decision register and https://arxiv.org/abs/1703.01523, Eqs. 5a-5d.

## 2026-11-28 - Corrected lepton drift cross-check

A separate log-state integration with SU(5)-normalized hypercharge reproduces the r drift from the linear-state audit and computes Q drift. The two-process audit agrees. Claim 4b is numerical only for the specified diagonal top/bottom truncation; historical mixed-normalization values remain superseded.

## 2026-11-28 - Independent free-rotor grid check

A periodic-grid kinetic quadratic form independently checks selected free-rotor modes and second-order convergence. Two audit processes agree. Claim 5b remains unverified as a universal all-mode, all-inertia statement; the removed Python test is no longer its evidence path.

## 2026-11-29 - Domain-wall equality correction

The old claim that y-independence alone saturates the wall bound is false. A narrower y-independent wall has energy 5/4 of the minimizing wall, reproduced by two separate audit processes. Equality also requires a minimizing profile; the general lower bound remains unverified pending a complete independent audit.

## 2026-11-29 - Correct downstream lepton-running diagnostics

The gauge-running Q and phase endpoints now come from the corrected diagonal top/bottom-truncated calculation instead of superseded mixed-normalization constants. The independently implemented linear-state audit also checks the phase drift, and the diagnostic states its actual scale interval.

## 2026-11-29 - Gauge crossing interpretation correction

The input-calibrated 3/13 gauge-curve crossing has a nonzero logarithmic slope; it is not a fixed point of that flow. The near-W-scale comparison has no derived relation to the W mass, and evaluating the same fitted curve at MZ is not an independent weak-angle prediction.

## 2026-11-29 - External weak-angle scheme correction

The Loginov comparison now distinguishes the noncanonical running angle, the on-shell mass-ratio angle and the 3/13 matching boundary. The former cross-scheme comparison was not a valid test of the source model or an independent validation of the d=3 framework.

## 2026-11-29 - Foot source attribution

The geometric Koide identity is attributed directly to Foot's 1994 preprint. The previous peer-review label was unsupported by the source record checked; the calculation is unchanged.

## 2026-12-01 - Claim-22 audit migration

The Gaussian Ermakov width minimum is now independently re-derived in the two-process audit: bisection gives sigma_q^2 = 0.5 exactly, the released width turns at 1/sqrt(8) and sqrt(2) with 2.4e-14 maximum energy drift, and the small-oscillation period is pi to 1.3e-12. The claim cites the Rust implementation and audit record instead of removed Python paths.

## 2026-12-01 - Claim-6a scaling audit

The wall-tension law now has a second, method-independent audit record: a Richardson-extrapolated trapezoid reproduces the shape integral to machine precision, and the T(mu) = (8/3)sqrt(mu) homogeneity is checked at mu = 0.25, 1, 4 and 9. The claim cites the Rust implementation and audit records instead of removed Python paths.

## 2026-12-01 - Claim-20 free-Gaussian audit

The Madelung equivalence now has a two-process audit record built on an actually propagated free Gaussian: the split-step Fourier density matches the exact spreading packet to 1.1e-12 in L2, the continuity and Euler residuals are 5.3e-5 and 3.0e-4 in the core, and both refine by about dx^2 when N doubles. The claim cites the Rust audit record instead of removed Python paths; the coherent-state leg remains uncovered.

## 2026-12-01 - Claim-27 horizon audit

The acoustic horizon now has a two-process audit record that bisects the flow profile instead of restating the closed form: r_H = 1.606888076e-3 m, the derivative surface gravity kappa = c|dv/dr| agrees with c^2/r_H to 8.9e-11, T_H = 7.421580e-10 K, and the acoustic g_tt vanishes and changes sign across the horizon. The claim cites the Rust implementation and audit record instead of removed Python paths.

## 2026-12-01 - Claim-30 ray separatrix audit and peeling-rate correction

The radial ray separatrix now has a two-process audit record: the outgoing speed changes sign at r_H, ingoing rays always move inward, and RK4 integration matches the analytic ray time to 2.0e-6 relative. The record also separates the coordinate-time peeling rate c/r_H = 12.327610 1/s (= kappa/c) from the surface gravity kappa = c^2/r_H = 12.209936 m/s^2; the earlier entry called kappa itself the peeling rate and asserted c/r_H = c^2/r_H, which is dimensionally false. The separatrix and ray-time parts are unchanged.

## 2026-12-01 - Claim-29 dispersive horizon audit

The capillary-gravity horizon shift now has a two-process audit record: the audit re-derives the dispersion, group velocity and horizon wavenumber from k c_g + omega_f = omega and reproduces all five recorded horizon ratios (1.000013, 1.001273, 1.151520, 5.192407, 2.177367) to 4.6e-7 with omega_c = 84.823569 rad/s. The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-01 - Claim-26 2p vortex audit

The hydrogen 2p angular-node vortex now has a two-process audit record: the local R_21 rebuild normalizes to 1.000000000000, the bisected probability maximum is exactly 4a0, the m=1 circulation and loop integral are 6.283185307180 (m=0 control exactly 0), azimuthal velocity is 0.5 and angular momentum is 1.000000000000. The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-01 - Claim-25 Coulomb balance audit

The hydrogen 1s Coulomb-quantum-pressure balance now has a two-process audit record: the local rebuild gives density normalization 1.000000000000, Q+V=-0.500000000000 at four radii with centred-difference force residual at most 2.8e-11, and the wrong-scale a=2 control returns the nonzero 1/r coefficient -0.5. The SI conversion is refreshed to CODATA-2018 (a0=5.291772103e-11 m, E=-13.605693 eV); the earlier pair differs at the 2.4e-7 and 6.1e-6 eV level. The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-02 - Claim-21 Nelson kinematics audit

The Nelson stochastic kinematics now have a two-process audit record built on the audit's own deterministic Euler-Maruyama sample: OU variance 0.499250 against 0.5 with histogram L1=0.02191, and free-packet variance 1.258012 against the exact 1.25 with L1=0.02320; both are inside the pre-registered 0.05/0.10 tolerances. The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-02 - Claim-23 coherent-state audit

The displaced-Gaussian moving-center reduction now has a two-process audit record: RK4 integration reproduces the cosine center at both ledger end times, the width stays pinned at 0.707106781187, interpolated zero crossings give the center period 6.283185307 against 2 pi (relative 1.2e-12, replacing the earlier coarse 6.284 grid value), and both energy drifts are below 1e-14. The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-02 - Claim-28 capillary validity audit

The capillary validity condition now has a two-process audit record: it recomputes l_c = 2.726879300973e-3 m, the lab horizon r_H = 1.606888076e-3 m with squared ratio (l_c/r_H)^2 = 2.879788 (the ledger's 'ratio' is squared), bisects the r_H = 10 l_c threshold at Q = 1.696993924e-2 m^3/s, and reproduces the Q = 0.05 values (r_H = 0.080344404 m, ratio 0.001152, kappa = 12.209936 m/s^2, T_H = 1.484316e-11 K). The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-02 - Claim-12b photon-bounds audit

The conditional photon-identification claim now has a two-process audit record: equal Frank constants give an exactly diagonal matrix at every sampled direction (zero off-diagonal coupling and diagonal gap), so xi=0 analytically and passes all three Delta c/c bounds; K=(1,2,3) gives Fibonacci-scan xi=0.999756 with exact sphere value 1.000 and ledger random-scan 1.00348, all far above the GRB/clock bounds, so an O(1) anisotropy is excluded. The claim cites the Rust audit record instead of the removed Python test.

## 2026-12-02 - Claim-14c record audit and hopfion estimator note

The recorded N=64 scale iteration now has a two-process audit record that re-derives lambda = sqrt(E4/E2), lambda_eff = sqrt(lambda), the virial and the monotone energy decrease from the six recorded rows to machine precision, and confirms the best-row selection (E2-E4 = 0.009610, 3.0e-5 of E), the H-within-0.01 statement and the iteration-5 drift. The 64^3 fixed-boundary relaxation is explicitly not re-run. Separately, the audit exploration found that simulation::hopf_charge_spectral uses finite-difference derivatives and a finite-difference curl with a spectral Poisson solve, giving 0.6233 at N=32 where the documented spectral method gives 1.000141; its absolute values are not yet corrected (the production uses mostly ratio cancellation), and this is recorded as an open defect.

## 2026-12-02 - Fix the spectral Hopf-charge estimator

simulation::hopf_charge_spectral now uses spectral derivatives and the direct Coulomb-gauge Biot-Savart solve A_hat = i k x B_hat / k^2. The previous hybrid (finite-difference derivatives, finite-difference curl B, then a wrong-signed 1/k^2 divide) returned 0.623315701 at N=32 where the documented estimator gives 1.000141490; the derivative scheme alone dropped the charge to 0.649 and the solve compounded it. The fixed estimator reproduces 1.000141490106 at N=32 and 1.000000038519 at N=64 (both faster than before, since the component spectra are reused), and the new regression test pins those documented values. No recorded per-module check value changed; only the global in-process fingerprint did, through the two-component ratio checks.

## 2026-12-02 - Claim-31 horizon-blocking audit

The horizon-blocking claim now has a two-process Rust audit record: the local first-order upwind RK4 Riemann-invariant solver at the recorded N=1200, t=15 s reproduces horizon transmission 2.436e-6 (center -2.066667 m) against uniform-control transmission 1.000000 (center 4.433333 m). Re-running the committed reference module reproduces the uniform leg bit-for-bit but the same horizon values as the audit, not the ledger's 7.503e-6/-1.433333 m, which therefore came from an uncommitted variant; the claim row now states the reproducible figures and the record carries the discrepancy.

## 2026-12-02 - Claim-32 hydrated-electron cavity audit

The cavity-scale claim now has a two-process audit record: from CODATA constants it re-derives R = 2.858071055585e-10 m (minimising quantum pressure plus surface energy, where both terms are equal), E = 0.932839417 eV and the 0.548729 ratio to the observed 1.7 eV, the screened hydrogen scales, the infinite-well ground scale 4.703128884401e-10 m, the s->p spacing radius 4.809506419720e-10 m (j11^2 - pi^2 coefficient) and the 4.603378007 eV cavity gap. The claim cites the Rust audit record instead of removed Python paths; it remains a scale match with a 1.8x energy deficit, not a derivation.

## 2026-12-03 - Claim-33 Born-well audit

The finite-well negative result now has a two-process audit record: the local l=0/l=1 matching-condition solver reproduces the capillary-depth roots (V0=2.486987864 eV, kappa=2.309130015, u_1s=2.049532545, E_1s=-0.527752862 eV, no 1p), the 1p-threshold radius 5.290247544086e-10 m where the maximum Born gap is 0.614819796 eV, and the minimum required depth 3.715110814 eV at 3.181452582965e-10 m, exceeding Born by 1.480915004 eV (1.19x the 1.242517224 eV optical-polarization energy). The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-03 - Claim-34 bound-free absorption audit

The bound-free 1s->p claim now has a two-process audit record: the local solver builds the normalized well state, matches the p-wave continuum with spherical Bessel functions, integrates the oscillator strength and reproduces the 1.022658 eV peak (strength 27.391), the 0.986301 TRK sum rule to 136 eV, and the inverse result that a 1.7 eV peak needs V0 = 3.689281 eV (extra 1.202293 eV, 0.869272 of the 1.383104 eV optical reorganization energy, inverted peak 1.700070 eV). The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-03 - Claim-35 VDE inversion audit

The two-observable inversion now has a two-process audit record: binding-matched depths re-solved by bisection give the well that satisfies both the 3.27 eV VDE and a 1.7 eV 1s->1p gap at R = 3.732122844264e-10 m with V0 = 4.997522901 eV (u_1s = 2.513080317, u_1p = 3.539848250, E_1s = -3.27 eV, E_1p = -1.57 eV). The VDE band gives R = 3.7143-3.7490e-10 m and V0 = 4.9028-5.0926 eV, and the required radius/depth are 1.305819x/2.009468x the capillary values with an excess 2.92x the optical reorganization energy. The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-03 - Claim-36 soft-wall depth-bound audit

The Woods-Saxon claim now has a two-process audit record: an independent 1600-point radial grid with Sturm-count bisection (one scan per trial depth instead of a full eigensolver) reproduces the shape-independent VDE deficit 0.783012136 eV (ratio 1.314844) and the three cited rows -- a=0.001 A R=3.729629380 A V0=4.997536302 eV, a=1.0 A R=3.686558477 A V0=5.919724237 eV, a=1.5 A R=3.078071000 A V0=6.643299894 eV -- each at E1s=-3.27 eV, E1p=-1.57 eV, gap 1.7 eV. The closest row is 1.076975x the capillary radius but 2.671223x the Born depth, so softness raises the required depth. The claim cites the Rust audit record instead of removed Python paths; three cited rows are checked, not the full seven-point scan.

## 2026-12-03 - Claim-37 pressure-balance audit

The pressure-balanced cavity claim now has a two-process audit record: a golden-section minimizer of E1s(R,V0)+4 pi gamma R^2 reproduces the energies and totals to 1e-5/1e-9 (Born-depth R=3.973436612e-10 m, E1s=-1.177357047 eV, gap=1.132991857 eV, total=-0.275861827 eV against the crude -0.061333154 eV; VDE-matched fixed depth gap=1.344123932 eV; self-consistent V0=4.610695340 eV, gap=1.344123849 eV). The 1.7 eV gap is not matched. Audit finding: the recorded radii are minimizer-tolerance artifacts on a very flat minimum -- they differ by 2.6e-6 relative while the energies agree to 1e-5 and the totals to 1e-9. The claim cites the Rust audit record instead of removed Python paths and now states that distinction.

## 2026-12-03 - Claim-38 reorganization audit

The dielectric reorganization claim now has a two-process audit record: the closed form lambda(R) gives 1.383104042 eV at the capillary radius, a predicted VDE 3.083104042 eV and residual -0.186895958 eV, which is 11.9% of the 1.57 eV difference (not of the VDE) and 1.87 sigma for sigma=0.10 eV; the required radius is 2.517840529e-10 m (0.880958x capillary) and the pressure-balanced radius gives only 0.994862473 eV (0.633670 of the difference), so the approximate relation favours the capillary radius and conflicts with the pressure balance. The claim cites the Rust audit record instead of removed Python paths and now names the residual denominator explicitly.

## 2026-12-03 - Claim-39 Born cavity audit and README water-table sync

The self-consistent Born cavity now has a two-process audit record: golden-section minimization gives R=2.444460940e-10 m, V0=2.907793662 eV, E1s=-0.436573055 eV, no bound 1p, and total -0.095382458 eV (matching the ledger to all printed digits); lambda(R)=1.617129390 eV predicts VDE 3.317129390 eV, residual 0.047129390 eV = 0.471294 sigma, and the required radius is 1.030019x equilibrium. The no-1p result completes the series: the 1.7 eV feature is a solvent reorganization transition, not a static 1s->1p gap. The README water table was also corrected and resynced: the audited rows now cite src/audit.rs plus results/rust_audit.json, the radial-ray row separates the peeling rate c/r_H=12.327610 1/s from kappa=c^2/r_H=12.209936 m/s^2, the scattering row carries the reproducible 2.436e-6/-2.066667 m figures, the 1s row carries the CODATA-2018 constants, and the moving-center/Ermakov rows carry the audit's tighter drift and period values.

## 2026-12-03 - Claim-41 temperature-dependence audit

The temperature-dependent Born cavity now has a two-process audit record: re-minimizing at 0 and 45 C gives R=2.419921088e-10 m and 2.481377935e-10 m, lambda 1.637568064 -> 1.589505061 eV, a slope of -1.068067 meV/K that is 44.5%/38.1% of the observed 2.4/2.8 meV/K shift, and a Marcus FWHM broadening 0.653821878 -> 0.695194116 eV. The cavity is genuinely temperature-dependent but covers under half the observed shift, so the residual requires a temperature-dependent bare gap or non-cavity structure. The claim cites the Rust audit record instead of removed Python paths and notes the flat-minimum radius artifact.

## 2026-12-03 - Claim-42 temperature-residual audit

The temperature-residual decomposition now has a two-process audit record: the dielectric slope -1.068067 meV/K and the 1/R geometric slope 0.946854 meV/K (at the 25 C mid-scan radius) oppose, so their net is -0.121213 meV/K, only 4.3-5.1% of the observed shift. The residual after the dielectric term is 1.331933-1.731933 meV/K and after the geometric term alone 1.453146-1.853146 meV/K, so the unexplained shift is not a trivial geometric effect and requires a temperature-dependent electronic gap or non-cavity structure. The claim cites the Rust audit record instead of removed Python paths and the README residual row is resynced.

## 2026-12-03 - Claim-48 osmotic-closure no-go audit

The vacuity no-go now has a two-process audit record: since rho d(ln rho)/dx = d rho/dx exactly, the self-consistent osmotic drift satisfies the stationary Fokker-Planck equation for every smooth positive rho. The reimplemented flux residual has log-log slopes -1.9761..-1.9985 across six probes (pure dx^2 discretization error), the frozen-drift sigma map returns the trial width to 5.6e-11, and the OU ground-state interior residual is 3.4e-6 on the finer grid. So osmotic data select no density; selection must live in the phase/HJ leg (claim 22). The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-03 - Claim-49 Ritz width-selection audit

The variational width-selection claim now has a two-process audit record: the Guerra-Morato action maximizes at s2 = nu/omega with grid argmax 0.500000 and Newton-refined extremum 0.500000000000, curvature -2.000000000 (sigma-form -4.000000000); the Yasui derivative is negative everywhere (worst -0.531250) so it has no finite extremum; and the nu/omega scaling gives 0.25 exactly at omega=2 and mass=2 with curvatures -16.000000/-8.000000. The audit caught and fixed a bug of its own (the mass-scaling curvature was evaluated with the base mass). The claim cites the Rust audit record instead of removed Python paths and keeps its Ritz-class scope caveat.

## 2026-12-04 - Claim-50 Ritz saddle audit

The 2D Ritz saddle now has a two-process audit record: the stationary point is exactly (0.5, 0) with mixed curvature (-4.0 in width, +1.0 in rotation), the c=0 slice equals twice the 1D action to 0.0 deviation (the 1D-vs-2D firewall), the joint box argmax sits on the boundary at (2.0, -1.0) with a higher action than the saddle (the saddle fingerprint, recorded not gated), the omega=2 scaling gives s=0.25 with curvatures (-32, +0.5), and the Yasui plane c=0 has dJ/ds negative everywhere (worst -1.0625). The audit caught a convention error of its own (the Yasui derivative must be evaluated on the selected c=0 plane, not scanned over c) and fixed it. The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-04 - Claim-51 variational dynamics audit

The variational-to-Ermakov claim now has a two-process audit record: the midpoint path action with Dirichlet ends reproduces the Ermakov equation term by term (0.0 absolute and relative error), Newton on the tridiagonal discrete EL system (analytic Jacobian, Thomas solve) converges from all four starts to sigma_q exactly (max deviation 0.0, residual 2.2e-16), the Verlet release periods are 3.14159212985/3.14159212985/3.14159212282 against pi (worst 5.3e-7), and the omega=2 release gives 1.570795279 against pi/2 (error 1.05e-6). The claim cites the Rust audit record instead of removed Python paths; the Yasui time-dependent case remains untested.

## 2026-12-04 - Claim-52 Yasui dynamics audit

The Yasui-vs-G-M dynamical discriminator now has a two-process audit record: the Yasue acceleration is negative on (0.05,2), releases from 1.01/0.99/1.5 collapse monotonically with zero upward crossings and hit the 0.05 floor at 0.793000/0.773000/1.151000 (all before pi), the mild sigma=0.5 passage matches the energy-integral quadrature to 7.63e-8, the identical G-M machinery gives twin periods 3.141592130/3.141592130/3.141591994 vs pi (worst 6.60e-7), and at omega=2 the Yasue floor hit is 0.396000 before pi/4 while the G-M twin gives 1.570795279 vs pi/2. The recorded JSON's per-probe quadrature values are reproduced; the claim's older 3.49e-8 figure is replaced by the worst-probe 7.63e-8. The claim cites the Rust audit record instead of removed Python paths; the sign of the osmotic term is the discriminator, with no full-field claim.

## 2026-12-05 - Conditional Koide hierarchy fit domain

The positive-root fit now handles the equal-root boundary and wide finite ordered ratios, and rejects nonfinite or unordered inputs. The previous truncated product search excluded valid endpoints and its Newton root deduplication could discard a double root. The conditional hierarchy prediction assumes Q=2/3; it is not an independent Z3 prediction. See `paper/koide_sign_branches.md` and `examples/koide_hierarchy_domain.rs`.

## 2026-12-05 - Exact signed Koide identities

Claims 1a and 1c now have a universal Fourier/trace derivation and an independent exact coefficient check reproduced in two processes, including negative-a and altered-coefficient controls. The paper's ratio condition now uses absolute values and its sign caveat includes all-negative roots. These statements concern signed roots; the physical mixed-sign caveat remains. See `paper/koide_sign_branches.md` and `examples/koide_exact_audit.rs`.

## 2026-12-05 - Exploratory two-loop flavor insertion

A source-traced, partial two-loop lepton flavor insertion on the existing one-loop truncation shifts the high-scale Q endpoint by about 1.9e-8 for an illustrative Higgs input. Two processes agree, the one-loop baseline matches the existing audit, and alternative Higgs proxies show input sensitivity. This is not a complete two-loop correction; the earlier unsupported estimate remains retracted. See `paper/koide_two_loop_insertion.md`.

## 2026-12-05 - Claim-53 center-width co-emergence audit

The joint center-width Gaussian Ritz claim now has a two-process audit record: joint Newton on the midpoint discrete EL system (n=401, T=pi/4, ends (0, sigma_q)) converges from 5 starts including mu0=+/-0.5 to the constant path (max dev mu 3.99e-27, sigma 0.0; residual 2.22e-16); one joint Verlet release (mu0=0.3, sigma factor 1.2) gives mu period 6.283185045 (err 2.62e-7 vs 2pi) and sigma period 3.141592104 (err 5.50e-7 vs pi) simultaneously, matching single-leg controls to 0.0/4.7e-11; at omega=2 the periods are 3.141592130 and 1.570795279. The additive split is confirmed inside the trial class; Yasui center dynamics remain untested and the result shares the Ermakov fixed point with claims 21/22/48/49/51. The claim cites the Rust audit record instead of removed Python paths. `AUDIT_COVERAGE.md` gains the claim-53 row (and loses 53, and the already-reviewed 14c, from its remaining list).

## 2026-12-05 - Claim-54 fixed-endpoint Gaussian bridge audit

The fixed-endpoint bridge now has a two-process audit record: the analytic Pinney branches (A=0.72; B1=-0.0344345400/C1=0.3488690799, B2=-1.4055654600/C2=3.0911309201) are reproduced exactly from the endpoint/quadratic-constraint algebra; discrete-EL Newton with distinct pinned ends (s0=1.2 sigma_q, T=pi/4) converges from all 6 recorded starts (worst residual 5.05e-11, gate 1e-9) and attributes 5x primary / 1x bounce with max deviation 8.19e-6 (gate 1e-4, no third attractor); the discrete-vs-analytic action diff is 2.72e-8 (gate 1e-4); the primary Jacobi leg is zero-free; at omega=2 both starts converge (worst residual 2.12e-10), attribute to 3.99e-8 and keep a zero-free Jacobi leg. The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-05 - Claim-55 Yasue center-width discriminator audit

The Yasue center-width discriminator now has a two-process audit record: the static Yasue residual at the constant (0, sigma_q) path is sqrt(2) = 1.414213562373 with a zero mu block, so the constant path is not Yasue-stationary; the pinned-endpoint Yasue BVP is attained from all 5 starts (worst residual 5.04e-11) on the single recorded arc (min 0.7081204372, max 0.8072253635, cross-start spread 0.0); joint Yasue releases track the Newtonian center to 9.86e-9 while the width collapses monotonically (0 upward crossings) hitting the 0.05 floor at 0.783/0.793/0.962, and the G-M twin co-oscillates at 2pi/pi to <=5.5e-7. The claim cites the Rust audit record instead of removed Python paths; the arc analytic family remains claim 56.

## 2026-12-05 - Claim-56 Yasue Pinney family audit

The Yasue c<0 Pinney family now has a two-process audit record: the endpoint algebra at (sigma_q, sigma_q, T=pi/4) gives disc=3 (err 4.4e-16) with B1=0.3660254038/C1=-0.2320508076 admissible (min s^2 = 0.5) and B2=-1.3660254038 as the killed sibling (min s^2 = -0.0658262488); the A*C-B^2=-nu^2 constraint is reproduced unfitted to 0.0e0; the 8th-order FD identity on B1 holds to 6.57e-9 (gate 1e-6); fresh width Newton attains from all 4 starts (worst residual 5.04e-11) attributing to B1 within 6.26e-8 (the claim-55 arc); the Yasue Jacobi leg is zero-free with Q max -0.766372; omega=2 preserves disc/B values and admissibility; the nu->0 oscillator-bridge peak ratio 1.0823922003 is matched to 7.6e-12 and attained discretely to 5.66e-8. The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-05 - Claim-57 Yasue action stationarity audit

The Yasue-bridge action-stationarity claim now has a two-process audit record: the midpoint discrete Yasue action on the Newton B1 arc (best residual 5.04e-11) matches the continuous-action quadrature on the analytic B1 path to 2.04e-7 (gate 1e-4); the two-shape variation probe is flat to 4.83e-8 (gate 1e-6); the nu=0 discrete action matches the closed form -m*w*a^2*alpha = -0.2071067812 to 7.39e-8 (gate 1e-4); at omega=2 the discrete-analytic pair matches to 2.04e-7; the B2 form admits no action (min s^2 = -0.0658262488, structural). The claim cites the Rust audit record instead of removed Python paths.

## 2026-12-05 - Claim-60 HO-1 finite-core audit

The HO-1 complex-shift finite core now has a two-process audit record at the pre-registered eps0 = 0.1 a0: the singular control keeps its dx^-1 blow-up (log-log slope -1.000000000000, gate 0.01) while the regularized core phase slips 3.12151/3.12155/3.12157/3.12158 at N=256/512/1024/2048 (finest within 0.0200 of pi, gate 0.05) with monotone phase on every grid; analytic Q(0) = -49.5 is finite and the FD values -43.4388/-47.6890/-49.0226/-49.3790 converge (fine-vs-analytic 0.24%, step 0.73%, gates 5%); far-field Q(0.996) = 1.003992 and the velocity cap 10.0 = 1/eps0 are reproduced. The claim cites the Rust audit record instead of removed Python paths; HO-1 probe only (2p is claim 61, 2s shell claim 62).

## 2026-12-05 - Claims 62/63 coverage review closure

The last two unreviewed IDs now have closure audit records and AUDIT_COVERAGE review rows. For claim 62 (HO-2 radial shell): r0=2 is bisected from L_1^1(y)=2-y, the singular slope is measured from the phase gradient itself (-1.000000000000), the radial velocity cap vmax=10 at r0 is gated (previously ungated), and the grid slip (3.086078759467) and FD Q (-49.749996890) match recorded values to <=1.6e-13/4.8e-13. For claim 63 (HO-3 double shell): singular slopes are now measured separately at each node from node-centred phase gradients (both -1.000000000000; the earlier record evaluated one helper twice), both-node velocity caps match 10.003702332469455 to 1.8e-15, and nodes/slip/Q1/Q2 match recorded values. AUDIT_COVERAGE.md's remaining-uncovered list is now empty: every accepted ID has been reviewed, with per-claim caveats retained in the table.

## 2026-12-05 - Exact signed-Koide records in verify (claims 1a/1c/2a/2b)

The exact Fourier/coefficient algebra for the signed Koide identities now lives in the two-process audit instead of only in the standalone example: exact integer arithmetic in Q(sqrt3, i) gives M v_k = lambda_k v_k for the delta-free Fourier columns and S=3a, N=Tr(M^2)=3a^2+6b^2+6d^2 as polynomials in (a,b,d) with zero mismatches and altered-coefficient controls detected (eigen 5, moment 3); 3N-2S^2=-9a^2+18b^2+18d^2 identically, with the negative-a threshold (-2,1,1) evaluating to exactly zero and the off-threshold control to -18; and M^dagger=M entrywise with M!=M^T through the sin(delta) entries (transpose mismatches 6, altered-entry control 2). The sampled records for 1a/1c/2a/2b remain as complementary numeric checks; AUDIT_COVERAGE rows 1a/1c/2a/2b now cite the exact records in verify.

## 2026-12-05 - Claim-7a full neutrino scan and corners audit

Claim 7a now has a directly-worded completion record: full 2001-point lightest-mass scans on [0, 0.2] eV for both orderings (NuFit 5.2 splittings) give Qmax NO = 0.585612009369 and IO = 0.500006739587, both at m_light = 0 and monotone decreasing; all 3-sigma splitting corners give maxima NO = 0.590606037134 at (6.82e-5, 2.590e-3) and IO = 0.500008420310 at (8.03e-5, -2.406e-3); the overall maximum stays below 2/3 with margin 0.076060629533. The older m0=0-point record (oppositely worded, FALSIFIED) remains as a complement.

## 2026-12-05 - Claim-3a Monte Carlo audit

The original pole-mass Monte Carlo now has an independent two-process record: a 100k-sample LCG/Box-Muller Gaussian MC over the PDG pole masses (sigma 1.5e-10 / 2.3e-6 / 0.09 MeV) reproduces the recorded MC stds (Q 5.063e-6, a 3.546e-4, c 3.459e-4, delta 6.238e-6, r 5.370e-6, tau-prediction 3.535e-5 MeV) within 0.31% and the means within 0.02 sigma of the point values, cross-checking the linearized sigmas within 3%. The sibling detail strings no longer say the Monte Carlo is unchecked.

## 2026-12-05 - Rotor spectrum strengthening (claims 5a/5b)

Two strengthening records: (5b) the periodic FD quadratic form is now evaluated for every mode |n|<=200 at I=0.5/1/2/7 on N=2048/4096 grids — relative errors obey the exact sinc^2 dispersion bound (pi n/N)^2/3 (worst ratio 1.0) with h^2 refinement 3.963, max rel err 7.819e-3 at N=4096; the first attempt was correctly UNVERIFIED because the 1% cap was mistakenly applied to the coarse grid too (max rel 3.1% there), caught and fixed before gating. (5a) sector levels at cutoff 320 match cutoff-160/recorded values to <1e-11 and N=4096 Rayleigh rel errors improve to 2.09e-7/2.47e-7. Verdicts stay NUMERIC with finite-range caveats; universal/continuum statements remain analytic.

## 2026-12-05 - Claim-14a Derrick scaling profiles audit

The Derrick scaling relation now has profile-level evidence beyond the single algebraic example: analytic hedgehog profiles (two widths) dilated by lambda in [0.7, 1.4] fit exponents (1, -1, 3) to 1.5e-14 (gate 0.01); at the stationary scale lambda* = 0.500014034587 the direct dilated integrals and the scaling algebra agree to 8.51e-15 relative (gate 1e-6), the virial residual is -4.26e-14 and the curvature is positive (scaling minimum); with kappa = 0 the derivative stays positive (no stationary point). Test-function prefactors K=kappa=mu=1 are absorbed into the functionals.

## 2026-12-05 - Claim-6b slice-bound audit legs

The general wall bound now has slice-Bogomolny numeric legs in two processes: slice energies computed from the wall profile itself match 4k/9+4/k to 1.90e-13 (k=1,3,6; minimum T=8/3 at k=3); the pointwise Bogomolny excess vanishes to 4.44e-16 on the k=3 BPS wall and equals exactly 2 at the k=6 centre (strict); y-shifted BPS families exceed T*L_y by exactly the shift-gradient excess, with direct 2D quadrature agreeing with the separable formula to 5.29e-15 relative. Ledger 6b remains UNVERIFIED as a universal statement; the slice argument is assessed on families.

## 2026-12-05 - Claims 10/40 audit completions

Claim 10 now carries the full dispersion statement: the elastic matrix is extracted from the Frank-Oseen quadratic form by basis evaluation (max entry error 1.78e-15), both eigenvalues equal K|k|^2 at equal constants (max rel err 1.82e-16), and an unequal-K control split of 0.572 is detected; no gauge field, so no photon, and the preferred frame is retained. Claim 40 now carries the reference comparison: ratios 0.964468x (0.706 eV classical) and 0.880873x (0.773 eV quantized) reproduced, temperature series matched to 7.0e-7 relative, sqrt(T) ratio exact.

## 2026-12-05 - Claim-14c scale-iteration re-run (standalone example)

The 64^3 damped scale iteration is now independently re-run in Rust (examples/hopfion_scale_rerun.rs, two identical processes, ~260 s each): rows match the recorded Python values to ~1e-4 relative (best virial 0.0161 at iteration 4 vs recorded 0.00961; H=0.99728 vs 0.99730), with the recorded verdict criteria met (|virial| < 0.1, |H-1| < 0.01, energy decreased). The first run exposed a definitional gap in force RMS: Python's through-normalize JAX gradient gives the tangential projection RMS, reproduced to 7e-7 (0.0030028 vs recorded 0.0030021); the raw Rust force RMS (0.0373) is dominated by the radial component. The rerun lives in a standalone example, not the audit manifest, because checks() must stay fast. Candidate only; stability remains falsified by 14d.

## 2026-12-05 - Claim-15 N=64 production re-run (standalone example)

The claim-15 N=64 production scan is now independently re-run in Rust (examples/hopfion_production_rerun.rs, mu=20, dt=5e-4, 3600 steps, tangential raw-dt updates mirroring the JAX through-normalize gradient, two identical processes at ~175 s each): every chunk row reproduces the recorded Python values essentially exactly (final native H=0.787999784 vs recorded 0.7879997839463242, H_upsampled=0.989238052 vs 0.989238051783456, Z3=0.607430343, E=1932.842060593 vs 1932.842060511498), and the recorded verdict pattern reproduces (H estimator not converged; not converged; field under-resolved; topology preserved via min_pre_norm=1.0). The N=96 convergence point and t=6.0 extension are deliberately not re-run: ~3.4x the sites puts a single process at the 900 s G-003 cap edge, so those recorded legs stand as-is. Claim 15 remains UNVERIFIED; AUDIT_COVERAGE gains its first row (15) under the corrected inventory convention.

## 2026-12-05 - Claim-15 N=96 convergence re-run (standalone example)

The deferred N=96 convergence leg is now re-run in Rust (examples/hopfion_convergence_rerun.rs, two identical processes at 708 s each, inside the 900 s G-003 cap): final H=0.999942144, H_upsampled=1.000000000, Z3=0.172071489, force_rms=0.014947251, max_bond=0.418177506, E=4011.516393942 — the recorded Python values essentially exactly, including comparison deltas dH=0.062977636 and dZ3=-0.356154332 (H converged across resolutions, Z3 not). Two implementation hurdles were caught by gates/self-checks: the crate spectral charge requires power-of-two grids (96 and 192 are not), solved with a mixed-radix generic FFT validated against the crate FFT and naive DFT (diffs <=6e-13); the first generic-FFT version took 1160 s (over cap) due to allocation churn, optimized to 708 s. The t=6.0 extension (4x3000 steps at N=96) remains recorded-only on runtime grounds. Claim 15 remains UNVERIFIED. This last clause is now superseded: the extension has been re-run as a chunked checkpointed example (below).

## 2026-12-06 - Claim-15 t=6.0 extension re-run (chunked example)

The final recorded-only leg of claim 15 is now independently re-run in Rust (examples/hopfion_extension_rerun.rs): four checkpointed 3000-step chunks at N=96 (binary field checkpoints between invocations, each chunk gated against its recorded row), two identical chains. Per-chunk finals match the recorded Python rows essentially exactly (t=6: H=0.972623788 vs 0.9726237881979717, H_upsampled=0.999903154 vs 0.9999031535422694, Z3=0.598689580, force_rms=0.010746473, max_bond=0.857268081, E=1996.602426182 vs 1996.602426063896); Z3 crosses 0.5 while native H falls to 0.9726 and the field under-resolves, exactly as recorded. Chunk wall times were load-dependent (612-1309 s; three chunks exceeded the 900 s G-003 guideline under load and printed warnings — the same chunk measured 647 s unloaded). Claim 15 remains UNVERIFIED; its full evidence chain (production, convergence, temporal pattern via production rows, extension) is now Rust-reproduced.

## 2026-12-08 - Claim-59 dense-Newton follow-up

A finite-difference-Hessian Newton polish with backtracking (examples/widened_newton_polish.rs) was applied to the widened squared-Hermite trial that the L-BFGS ladder left unconverged. It stalls at all three rungs from the Gaussian start: K=2 J-bank=-1.739e-5, grad 4.7e-4, max shape 0.021, min Hessian eigenvalue -0.0076; K=4 J-bank=+9.087e-4, grad 5.3e-3; K=6 J-bank=+5.523e-4, grad 3.6e-3 with a strongly negative (discretization-caveated) eigenvalue. A deterministic 16-direction saddle kick at eps 0.05 and 0.2 finds no descent at K=2. No converged below-bank minimizer and no Gaussian re-selection: claim 59 stays UNVERIFIED, but its non-attainment is now structural (saddle-like stationary points), not merely an L-BFGS budget limit.

## 2026-12-08 - Independent tangent-Hessian verification of the claim-14d saddle

The claim-14d falsification is now independently reproduced in Rust: a separate implementation (`examples/hopfion_hessian_lanczos.rs`) builds the constrained tangent Hessian of the pure-FN scale candidate from regenerated field data (Hopfion scale iteration, best-virial field saved by `examples/hopfion_scale_rerun.rs`), applies it matrix-free by central differences of the exact gradient with the Lagrange multiplier term, and runs Lanczos with full reorthogonalization. The minimum eigenvalue is -5.799299755 at both 40 and 80 Lanczos steps, matching the recorded Python value -5.799863 to 1e-4 relative. At least 41 negative Ritz values appear among the lowest 80, so the recorded count of 8 negative modes is basis/operator-dependent and is not reproduced; the saddle conclusion itself stands. Candidate only; no claim of a different stable Hopfion. Control run on the analytic H=1 field with the same operator gives min eigenvalue -2.597549933 (17 negative Ritz values in the lowest 40), close to the recorded claim-14e candidate value -2.600799, confirming the operator scale; exact negative multiplicities are not claimed.

## 2026-12-08 - Look-elsewhere audit of the d=3 closed-form predictions

A numerological null model (`examples/d3_prediction_audit.rs`, 144,711 distinct simple formulas from d=3 ingredients) tests the framework's seven closed-form constant matches at their quoted precisions and calibrates each count against 200 shifted targets. Every match is ordinary: alpha_em^-1 1 hit vs null 0.61, sin^2 theta_W 37 vs 21.4, alpha_s 12 vs 16.7, m_p/m_e 1 vs 0.17, m_H/v 2 vs 2.8, m_W 23 vs 21.9, m_Z 178 vs 157; three entries use measured inputs (v, 80.31, m_W). The note paper/d3_prediction_audit.md records the method, table, grammar caveat and the consequence for the unification programme: closed-form agreement is not evidence; only derivations and reproducible dynamics count.

## 2026-12-08 - Joint three-sector pattern is the surviving numerical lead

A joint look-elsewhere test (`examples/d3_joint_null.rs`) enumerates about 2.8 million canonical rational functions (pn+q)/(rn+s), |coeff| <= 20, and asks which match all three measured Koide ratios simultaneously. Exactly one does: the d=3 relation Q(n)=(11-n)/(18-3n), giving 2/3, 3/4 and 8/9 for lepton, down and up. Two hundred independently shifted target triples (up to +-5%) produce zero matches, so the null rate is below 0.005. Individual closed-form matches remain numerologically ordinary, but the three-sector relation is not; it is the framework's only non-generic numerical structure and a sharp target for a derivation, not itself a derivation.

## 2026-12-08 - Scale dependence of the joint d=3 relation

The joint Q(n)=(11-n)/(18-3n) relation is scale-specific: with M_Z masses the errors are -0.26% (down) and -0.15% (up), but with 2 GeV running masses they grow to -2.5% and -4.5% (`examples/d3_scale_dependence.rs`), and the illustrative quark RGE moves Q_down from 0.7336 at M_Z to 0.7217 at 1e16 GeV, about 3.8% below 3/4. The relation is therefore an electroweak-scale statement, and a GUT-scale derivation that predicts it at 1e16 GeV is disfavoured within this truncation.

At the common M_Z scale all three sectors satisfy the relation within 0.26%: lepton +0.174% (Q = 0.667824 from results/rg_run.json), down -0.258%, up -0.149%, removing the earlier pole-versus-M_Z mismatch.

A structural consequence of the same rule: positivity bounds Q by 1, so Q(n)=1/3+10/(6(6-n)) admits n<=3 (Q(3)=8/9, Q(4)=7/6>1), forbidding a fourth generation; the only remaining slot n=0 gives Q=11/18=0.611, excluded by the measured neutrino maximum 0.5856. The rule therefore admits exactly the three observed charged-fermion sectors (`examples/d3_joint_null.rs`).

## 2026-12-08 - Mass prediction and the near-cancellation mode

`examples/d3_mass_prediction.rs` extracts the Koide amplitude and phase from the measured masses and compares them with the d=3 rule. Amplitudes: lepton rho^2=0.999994 (-6.3e-6), down 1.244195 (-0.46%), up 1.662708 (-0.24%) against 5/(6-n); phases: 0.2222246 (+1.1e-5), 0.1000175 (+1.7e-4), 0.0518263 (+1.1e-2) against 2/9, 1/10, 2/39. Reconstructing all nine masses from the rule (per-sector scale from data only) gives leptons to 2.6e-5 and heavy quarks to 0.2-2%, but m_d to 5.3% and m_u to 8.9%. The lightest masses are near-cancellation modes (1+sqrt2 rho cos phi = 0.0087 in the up sector) with sensitivity dlnm/drho = -202 and dlnm/ddelta = +401, so the rule's sub-percent parameter deviations produce the whole 9% shift. The rule controls (rho, delta), not the light-quark masses.

## 2026-12-08 - The flavour sector predicts zero mixing; all six rule values agree within input errors

`examples/d3_circulant_mixing.rs` shows that the Koide mass matrix N=M^2 is circulant for every sector, so all sectors share one Fourier eigenbasis and the CKM matrix is exactly the identity (numerical off-diagonals 2e-16 against measured |V_us|=0.2243). Mixing requires Z3 breaking at 1.2e-3 m_t (V_us), 1.2e-2 m_t (V_ub) and 1.3e-1 m_t (V_cb) - strongly non-uniform and underived. The per-sector rule fixes (rho, delta), exactly the two mass ratios, so the intra-sector mass fit is a reparametrisation; the predictive content is the six rule values. Propagating input mass uncertainties onto (rho, delta): leptons -0.31/+0.29 sigma, down -0.94/+0.01, up -1.80/+1.40 - all consistent, with the lepton coincidence limited only by m_tau's 6.8e-5 uncertainty.

## 2026-12-08 - Minimal Z3-breaking completion is falsified

`examples/d3_z3_breaking_ckm.rs` diagonalises the up-type mass matrix with one real off-diagonal Z3-breaking entry exactly (3x3 Hermitian Jacobi; eps=0 gives the identity to 0, V unitary to 1e-16). Fitting |V_us|=0.2243 needs eps=0.23 GeV but then predicts |V_cb|=4.6e-4 (92x too small) and |V_ub|=4.5e-4 (8.7x too small); fitting |V_cb| needs eps=22.5 GeV and predicts |V_us|=0.70 (3x too large) and |V_ub|=0.0425 (11x too large). The single-entry completion therefore fails: the CKM needs at least two breaking structures whose sizes differ by about a factor 100, and the framework supplies neither.

## 2026-12-08 - Correction: the Q(n) relation is RGE-stable, not electroweak-specific

The earlier "degrades at 2 GeV" result was a scale mismatch: PDG's m_b(m_b)=4.18 GeV was used as m_b(2 GeV) while m_d and m_s were quoted at 2 GeV. Running m_b down (one loop, exponent 0.48) gives 4.85 GeV and Q_down(2 GeV)=0.745556 (-0.59% vs 3/4) against 0.748065 at M_Z (-0.26%); varying the exponent to 0.60 gives 0.748187 (-0.24%), bracketing the M_Z value. The GUT-scale falsification is withdrawn. This is expected: one-loop QCD running is flavour-universal, so Q is invariant, and `results/rg_run.json` drifts Q by 4e-6 and the lepton phase by 1.6e-5 over 32 e-folds. What remains scale-dependent is the lepton scheme: pole masses give rho^2=0.999994 and delta=0.222225 (1e-5 from the rule), MS-bar masses at M_Z give 1.003472 (+0.35%) and 0.221129 (-0.49%).

## 2026-12-08 - Joint uniqueness is scheme-robust; the n=0 slot is excluded by neutrino data

`examples/d3_joint_null.rs` now runs three lepton-scheme scenarios: pole Q with a 1e-5 window, MS-bar Q at M_Z with 2e-3, and with 5e-3. Each leaves exactly one rational function matching all three sectors, and it is the same one, (11-n)/(18-3n); the 200-triple null stays at zero. `examples/d3_generation_counting.rs` evaluates the neutrino Koide quotient from oscillation data: Q_nu = 0.5857 at m1=0 (normal ordering), 0.515 at 0.5 meV, 0.492 at 1 meV, 0.500 under inversion. The rule's n=0 slot, 11/18 = 0.6111, is therefore 4.2% above the largest value the data allow at its most favourable point, and further from it elsewhere; positivity already forbids n=4 (Q=7/6>1). Exactly three generations remain admissible.

## 2026-12-08 - The phase triple is not a low-complexity rule of n

`examples/d3_phase_rule_search.rs` searches the same rational family used for the joint Q test for a function of n matching the three measured Koide phases. At data precision (1e-5, 1e-3, 1e-3) there are no matches for |coeff| <= 20 or <= 40, whereas the Q relation is matched uniquely at complexity 33. The exact phase interpolant (46-8n)/(129n+42) has complexity 225; the simplest 1% match, (-2n+12)/(35n+10), has complexity 59 and misses the up-type phase by 1.7%. The flavour pattern is therefore asymmetric: one genuine rule in n (Q), plus three phase values of which only the lepton 2/9 is distinguished.

## 2026-12-08 - The amplitude rule is a pure d=3 dimension ratio

`examples/d3_traceless_fraction.rs` verifies that rho^2 = 2|c|^2/a^2 equals the ratio of the squared Frobenius norms of the traceless and trace parts of the Koide circulant mass matrix (2e-16 in all three sectors). The symmetric 3x3 matrices have dimension m=d(d+1)/2=6 = one trace plus five traceless, so the rule rho^2(n)=5/(6-n) is exactly (m-1)/(m-n): traceless content per remaining symmetric direction, with no fitted constant. The phases also have d=3 forms (2/d^2=2/9, 1/(d^2+1)=1/10, 2/(d(d^2+d+1))=2/39) but remain three separate expressions. The open step is why a sector carries n=1,2,3; the assignment is fixed only by the observed monotone ordering of Q.

## 2026-12-08 - The three Q values do not determine a unique form

`examples/d3_form_multiplicity.rs` repeats the joint uniqueness test in a wider family. Linear/linear (|coeff|<=20) gives exactly (11-n)/(18-3n); quadratic/linear (|coeff|<=8) gives exactly (n+1)^2/(6n), i.e. rho^2=(n+1/n)/2. Both reproduce the three measured ratios within their uncertainties and diverge outside n=1,2,3: at n=0 they give 11/18 and a singularity, at n=4 they give 7/6 and 25/24. So the values are highly non-generic but the functional form is underdetermined by three points, and the geometric dimension reading belongs to one of the two forms. The generation-counting statements were re-scoped: the n=4 exclusion holds for both forms, the n=0 neutrino exclusion only for (11-n)/(18-3n). Extending (11-n)/(18-3n) to n=-1 gives Q=4/7=0.5714, reached by a neutrino sector with m1=1.6e-5 eV, so the rule does not exclude a neutrino sector; it excludes only the n=0 assignment.

## 2026-12-08 - The closed-form gauge and mass matches are percent-level, not precision-level

`examples/d3_gauge_precision_check.rs` compares each quoted d=3 form with the measured value and its uncertainty. The exact ratio 3/13 is 11.3 sigma from sin^2 theta_W(M_Z)=0.23122+-0.00004 (the repository compares with the older 0.231453, which is 17 sigma away); 6 pi^5 misses m_p/m_e by 1.9e-5, i.e. 3.5e6 sigma at the 1e-11 precision of the ratio; m_W = 80.31 is 4.4 sigma off but is itself an input. Only alpha_s = sqrt2/12 is consistent (0.05 sigma), and m_H/v (1.1 sigma) uses v as an input. So of the parameter-free exact forms, one of three survives the precision comparison; the rest are numerical coincidences at the percent level.

## 2026-12-08 - A single-coupling 6-mode operator cannot derive the rule

A generic Z3-invariant two-orbital six-mode Hamiltonian has 12 real parameters (4 on-site, 8 hopping) against three Q conditions, leaving a nine-parameter family, so matching the values is not evidence. The simplest one-coupling case, H=(P+P^dag) x I_2 + r sigma_z with masses lambda^2, is overdetermined by two and its best scan leaves a 1.8% max miss; adding the Z3 flux phi reaches 1.4e-3 but still misses the lepton 2/3 by 1.3e-4 (13x its precision), and tuning r to Q=2/3 predicts delta=0.1975 against the measured 2/9 (11% off). `examples/d3_six_mode_test.rs` records the scan. The six-mode route is closed at its simplest level.

## 2026-12-08 - The negative eigenmode is a real descent direction (nonlinear check)

`examples/hopfion_saddle_profile.rs` runs Lanczos on the constrained tangent Hessian of the analytic H=1 pure-FN field, extracts the Ritz vector of the lowest eigenvalue and displaces the field along it. The Ritz value is -2.596447 (recorded control -2.597549), a second negative mode sits at -2.449721, and the nonlinear energy is a maximum at the candidate: E(eps)-E(0) = -5.19e-4 at eps=0.02 and -8.30e-3 at eps=0.08, symmetric in sign, with 2dE/eps^2 = -2.595 matching the Hessian. No nearby minimum appears up to eps=0.08, where the drop is 2.3e-5 of the total energy, so the landscape is very flat and the saddle is shallow.

## 2026-12-08 - The unstable mode does not divert the gradient flow at this timescale

`examples/hopfion_saddle_flow.rs` runs the tangential gradient flow from the field displaced by eps=0.02 along the negative Ritz mode. With the correct descent sign the energy falls monotonically from 361.66 to 359.93 over 400 steps (0.5%) while the Hopf charge is conserved to 1e-5; the unperturbed control follows within 4e-6 relative. The first version used the gradient sign and climbed (energy rising with step), which was caught and fixed. The saddle is shallow enough that the instability does not produce a distinguishable endpoint over this window; the dynamics is dominated by uniform relaxation.

## 2026-12-08 - No plateau in 2000 flow steps: the pure-FN Hopfion delocalizes

Extending `hopfion_saddle_flow` to 2000 steps, the perturbed run's energy falls monotonically from 361.66 to 353.58 (2.2%) with no plateau, ending 0.093 below the unperturbed control; its Hopf charge decays from 0.999993 to 0.998673 while the control stays at 0.999999, and Z3 stays at zero (2e-6). The steady, barely decelerating decrease is the Derrick behaviour expected when no stable soliton exists, and the perturbation seeds a slow topological decay rather than a transition to a second soliton.

## 2026-12-08 - The dynamical Z3 order is phase-locked at zero

`examples/hopfion_z3_phase.rs` tracks the complex Z3 order parameter under the mu=20 tangential flow. Its magnitude grows steadily from 0 to 0.193 over 2000 steps (consistent with the recorded 0.5 at longer runs) while its phase stays at zero within 2.2e-6; none of the Koide phases 2/9, 1/10, 2/39 is selected. The field dynamics therefore does not generate the flavour phases, leaving the flavour pattern and the soliton sector disconnected.

## 2026-12-08 - The Z3 order phase is an exact flat direction

`examples/hopfion_phase_zero_mode.rs` rotates the transverse field components by a global phase and recomputes the energy: it is unchanged to 1e-13 at mu=0 and 1e-11 at mu=20 for phi = 0.1, 2/9, pi/4 and pi/2. The Z3 order phase is therefore an exact symmetry direction, so the flow cannot select 2/9 (or 1/10, 2/39); the zero phase seen in the flow is inherited from the real seed. A dynamical origin for the flavour phases would require a boundary condition or vacuum alignment that the model does not have.

## 2026-12-08 - Correction: the Z3 phase is not a flat direction

The previous entry claimed an exact flat direction from a rotation test. That test was vacuous: the analytic seed has a=b=0, so the transverse phase is undefined and rotating it changes nothing. With a non-zero transverse component the potential V = mu rho^2 (1 - cos 3 phi) is explicitly U(1)-breaking and is minimised at phi = 0, 2pi/3, 4pi/3; the Koide phase 2/9 costs 1.07e3 relative to the vacuum and pi/6 costs 2.5e3 (`examples/hopfion_phase_landscape.rs`, which replaces the removed zero-mode example). The flow's phase lock at zero is vacuum alignment, so the dynamics selects 0 or +-2pi/3 and not the flavour phases.

## 2026-12-08 - A linear tilt cannot move the vacuum to 2/9

`examples/hopfion_phase_tilt.rs` deforms the potential to V = mu rho^2 (1-cos3phi) - c rho cos phi and scans c over [-120,120]. The minima stay at 0 or near +-pi (mod 2pi/3); none of the 2401 values puts a minimum within 2e-3 of 2/9, and the tilt that balances the cubic term at 2/9 (c=-84.2) makes 2/9 a maximum. A background field could place the vacuum at any chosen phase by construction, but that is an input rather than a prediction. The dynamical route to the flavour phases is therefore closed for this model.

## 2026-12-08 - Principled U(1)-breaking mechanisms do not produce the flavour phases

`examples/phase_mechanism_scan.rs` performs vacuum selection by gradient-descent dynamics for the natural deformations of V=mu rho^2(1-cos3phi). The charge-n cosine (b, psi; two parameters) gives best deviations of 7.4%, 5.5% and 7.7% (max 7.6%); the tilt c*n (one parameter) is overdetermined and misses by 0.22 rad; Z_(3m) potentials give at best 3.5%; and a phase-current term linear in d(phi) is a total derivative whose periodic integral is 2.5e-16, so it cannot shift a uniform vacuum. Fitting the three phases would require per-sector or higher-harmonic parameters, which is fitting rather than a principle. The dynamical route to the flavour phases is closed for principled two-parameter deformations.

## 2026-12-08 - Wide-box scan and the large-|b| argument

The charge-n cosine scan was extended from b in [-4,4] to [-20,20] with a finer psi grid; the best simultaneous angular deviation falls from 7.6% to 4.0% (at b=13.1, psi=0.3), still far from a fit, and the gradient-descent dynamics (adaptive step) reproduces the grid minima. The boundary optimum motivated an analytic check: as |b| grows the charge-n cosine dominates and the vacua go to (psi+2 pi k)/n, so a single psi would need 2/9, 1/5 and 2/13 to be congruent modulo 2 pi, which they are not (differences 1/45 and 3/65). The negative result is therefore structural, not a grid artefact.

## 2026-12-08 - Quantised (holonomy) mechanisms are also excluded

The phases are not rational multiples of 2 pi, so no holonomy or anomaly quantisation can produce them: for 2/9, 1/10 and 2/39 the best p/q with q<=50 misses by 2.2e-3, 2.6e-2 and 5.1e-2 rad (examples/phase_mechanism_scan.rs). Exactly, delta/(2pi) = 1/(9pi), 1/(20pi), 1/(39pi), all irrational. Only a continuous potential minimum can give these angles, and the principled potentials tested do not; fitting would require per-sector or higher-harmonic coefficients. A fifth variant that weights the breaking term by the amplitude rule, b rho^2(n), reaches only a 9.7% best deviation, so tying the phase mechanism to the amplitude rule does not help either.

## 2026-12-08 - Two-field variant also fails, with a structural reason

A secondary field with its own potential, V = (1-cos3phi) + lambda(sigma^2-rho^2(n))cos(phi-psi) + (kappa/4)(sigma^2-v^2)^2, was reduced exactly by minimising the quartic in sigma^2 (clamping at the sigma=0 boundary). The effective potential has harmonics 1, 2 and 3 with tied coefficients; scanning the three shared parameters (lambda, v, psi) and refining around the optimum leaves a best simultaneous deviation of 3.0% at lambda=-1.5, v=0.9, psi=3.5, with Z3 phases -0.205, +0.061, +0.079 against 0.222, 0.100, 0.051. A full 2D grid over (phi,sigma) reproduces these minima exactly. The obstruction is structural: b_n = lambda(v^2-rho_n^2) must be in the ratio 4.33:1.95:1, but matching the first ratio forces v^2=1.867 and then gives 1.41, not 1.95. Two bugs were found and fixed on the way (an unstable fixed-step 2D flow that ran sigma to the clamp, and an unclamped effective potential), and the measurement was corrected to use the global minimum and the phase modulo the Z3 copies.

## 2026-12-08 - The n=-1 neutrino extension is not predictive

Assigning neutrinos to n=-1 fixes Q=4/7 and hence rho^2=5/7, but the scale-free ratio dm2_31/dm2_21=33.92 then depends on the phase. The natural extrapolation delta=2/11 gives 177 (five times too large); matching the observed ratio requires delta=0.4129 rad, which the rule does not supply. So the rule makes no neutrino prediction: the n=-1 assignment either fails or needs an extra parameter (examples/d3_generation_counting.rs).

## 2026-12-08 - The Z3 decomposition does not produce the rule (correction to the dimension reading)

`examples/z3_representation_counting.rs` decomposes the relevant matrix spaces under the Z3 site permutation exactly (sigma^3 = I to 7e-16). sym(3) is 1+1+2+2 with a 2-dimensional invariant subspace, not 1+5; the Hermitian 3x3 space is 3+6 with a 3-dimensional invariant subspace (the circulants). The counting (m-1)/(m-n) matches (1, 5/4, 5/3) only for m=6, the total real-symmetric dimension, which is incompatible with a nonzero hopping phase; the Hermitian space gives (1, 8/7, 4/3), and the invariant subspaces give 1/(2-n) or 1/(3-n). Z3 eigenvalue phases are 0, +-2pi/3; delta/(2pi/3) = 0.106, 0.048, 0.024, not integers. This corrects the Layer 2d reading: the 5/(6-n) 'dimension ratio' is the SO(3)-type split of the real symmetric space, not a Z3 representation count. The reading is in fact excluded: real symmetric circulants have eigenvalues a+2c, a-c, a-c, so two square roots coincide exactly (checked to 1e-15), while the observed triples are non-degenerate; a complex hopping puts the matrix in the Hermitian space with invariant dimension 3.

## 2026-12-08 - The AM-GM form is a constrained value, not a variational minimum

`examples/am_gm_equipartition.rs` tests rho^2=(n+1/n)/2 on the Z3 isotypic space. With q=e^s, p=e^{-s} (normalisation qp=1) the equipartition amplitude is cosh(2s), whose unconstrained minimum is exactly 1 at s=0 for every n; the values 1, 5/4, 5/3 require the ratio q/p=n to be imposed, so n remains an input. The same configuration predicts a relative angle atan(1/n) = 0.785, 0.464, 0.322, far from the measured 0.222, 0.100, 0.051 (factors 3.5, 4.6, 6.3). Two numerical failures were fixed on the way: a penalty minimisation that diverged at penalty 1e6, and golden-section brackets that did not contain the minimum.

## 2026-12-08 - Structural diagnosis of why the derivation fails

The verdict now records the common cause of the negative results: the model treats the lepton, down and up sectors as independent fields. The Z3 site permutation acts inside each sector's mass matrix, and the sectors share no couplings, so no cross-sector relation can be derived from the model. A rule spanning the three triples needs a symmetry or a dynamical attractor linking the sectors; the model has neither. This explains why the dynamical, 6-mode, representation and variational routes all fail at the same point - each can constrain a single sector, none can relate three.

## 2026-12-08 - Cross-sector model: exact embedding, no prediction

A single Z3 family-symmetric operator M = I_f x A + T x B gives sectors M_k = A + omega^k B. Three models were tested: with B = bI (four shape parameters) the best max error is 9.0%; with A and B both circulants (six parameters) the fit is exact (residual 9.5e-14) reproducing all three amplitudes and all three phases, with b and d sharing phase -2.12; and with that phase fixed to -2pi/3 and c real (three parameters) the residual is 2.49. So a Z3 family structure can host the pattern, but only at the cost of as many parameters as data; natural reductions fail. The earlier diagnosis is refined rather than reversed: the current model has no sector-linking structure, and adding one post hoc does not predict the values (examples/family_symmetry_operator{,2,3}.rs). A five-parameter reduction (b and d sharing a phase, c free) was also tested: residual 2.0e-4 with amplitude errors of 0.4-0.6%, i.e. within quark precision but 400x the lepton precision, so the shared phase is accidental and the exact embedding needs six parameters for six numbers. Natural degeneracies were also tested: b=d gives a 23% amplitude error, c=d 4.1%, b=c 3.0%, and the single shared coupling b=c=d (two parameters) 83%. No reduction restores predictivity (examples/family_symmetry_operator5.rs). A uniqueness check shows the exact embedding is unique up to discrete choices: for a fixed mode assignment and phase orientation the optimiser converges to one parameter set, and the apparent multiplicity in a broad search comes from complex conjugation and mode relabelling (examples/family_symmetry_degeneracy.rs). The data fix the six couplings once the structure is assumed, but six couplings for six numbers is still a re-parametrisation.

## 2026-12-08 - A minimal family-breaking sector cannot generate the couplings

Three complex fields with a Z3-invariant potential (three masses, one quartic, one cubic) have VEV phases summing to 0 or pi; numerical minimisation for four parameter sets confirms 0, 2pi, pi, 0. The exact family fit requires couplings whose phases sum to -4.414 = 1.869 mod 2pi (4.414 under conjugation), neither 0 nor pi. So the minimal family-breaking sector is excluded: the VEV phase structure does not match. A richer potential with extra terms could fit but would add parameters, reducing predictivity (examples/family_breaking_sector.rs).

## 2026-12-08 - Minimum number of phase-breaking terms computed

At the required VEVs the stationarity conditions are linear in the parameters, so the term count is exact. With kappa=0 the phases are flat and a trivial solution always exists; requiring kappa!=0 gives: one term, no stationary point (best residual 0.32-0.44 vs gradient scale 3.07); two terms, rank 6 nullity 0 (only the trivial solution); three terms, a stationary point for 10 of 20 combinations but with a negative Hessian eigenvalue (-1.91, a saddle); four terms (eight parameters), a local minimum for Re(chi1^2 chi2*) + Re(chi1 chi2*) + Re(chi1^2 chi3*) + Re(chi1 chi2^2) with smallest Hessian eigenvalue +0.024. A genuine minimum needs four phase-breaking terms, i.e. eight parameters for six observables (examples/family_phase_terms.rs).

## 2026-12-08 - The parameter barrier is not beaten by symmetry-fixed content

Two attempts failed. A single complex order parameter cannot generate the couplings: (Phi,Phi^2,Phi^3), (Phi,Phi^2,conj(Phi)^3) and (Phi,conj(Phi),Phi^3) fit the required b,c,d with rms residuals 0.46, 0.54 and 0.67. A symmetry-fixed Z3 triplet also fails: the four-term potential (m^2, lambda, lambda', kappa) has rank 3 with the null direction at kappa=0 (flat phases), and the full symmetry-allowed content (three quadratic/quartic plus three cubic invariants, six parameters) has rank 6 with nullity 0, so no non-zero potential has the required VEVs stationary. The eight-parameter barrier stands without ad hoc terms (examples/family_power_hypothesis.rs).

## 2026-12-08 - The family embedding matches shapes, not sector scales

With a=1 and the fitted b, the sector scales |a_k|=|1+omega^k b| are 0.891, 1.781 and 0.930 (largest ratio 2.0), while the observed mean sqrt(m) scales 0.5519, 0.6558 and 4.5980 GeV^(1/2) have a largest ratio of 8.33. A single shared A and B therefore cannot describe the three sectors' overall mass scales; the exact embedding covers the scale-free shapes (rho^2, delta) only, and a hierarchy mechanism would be needed for the scales (examples/family_scale_check.rs). A one-parameter geometric flavon grading rho^k fails on the observed scale ratios (best rho=2.07, factors 3.48 and 0.54 off); a two-parameter grading rho1^k rho2^(k^2) fits them exactly (rho1=0.125, rho2=4.75) but is a re-parametrisation. With six shape parameters the total is 8 for 8 observables, so the hierarchy gives no prediction (examples/family_hierarchy.rs). The four-term minimum itself is a two-dimensional null-space family, not a unique point: sampling it gives 96 parameter sets with a positive Hessian, and the coupling ratios |g_i/g_0| range over [0.946,1.126], [0.000,0.213] and [0.144,0.399]. The single-point values (g=1.450,1.492,0.166,0.380) are not invariant, so no residual discrete symmetry or algebraic relation reduces the effective count below eight (examples/family_phase_terms.rs).

## 2026-12-08 - Discrete-charge flavons do not beat the barrier

Single-flavon scan: b=Phi^q1, c=Phi^q2, d=Phi^q3 with conjugates, q in [-5,5], fitting |Phi| and arg Phi. Best assignment q=(-2,-3,-5) gives residual 3.2e-2 with 5-10% errors. Two-flavon model built on the b,d near-alignment (b=Phi1^p, d=Phi1^r, c=Phi2^q): best p=5, r=11, |Phi1|=0.952, residual 1.4e-4, with b off by 0.19% in modulus and 0.012 rad in phase, about 1000x the lepton precision. Neither fits exactly, so discrete charges do not reduce the effective count below eight (examples/family_charge_flavon.rs).

## 2026-12-08 - Symmetry-fixed two-flavon charges do not produce the couplings

With field charges i_j and flavon charges (q1,q2), allowed exponents satisfy p q1 + r q2 + i_j = 0 mod 3, so Z3 fixes them only modulo 3. Enumerating all allowed assignments gives 5832 cases; solving each for the two flavon VEVs by linear least squares, the best (flavon charges (0,1), field charges [1,0,1], exponents [(1,2),(1,0),(2,2)]) misses by 3.3% in modulus and 0.055 rad in phase, thousands of times the lepton precision. Symmetry-fixed charges therefore do not produce the couplings (examples/family_two_flavon_charges.rs).

## 2026-12-08 - A single-spurion SU(3) family model is excluded

With one spurion chi and one Yukawa per sector, M_s = y_s chi, so the eigenvalues scale with y_s and all shape quantities are shared. A deterministic Hermitian spurion gives Q=0.4825 and delta=0.5337 for Yukawas 1, 0.5 and 0.1 alike, while the data require Q=2/3,3/4,8/9 (spread 0.222) and delta=2/9,1/10,2/39 (spread 0.171); the worst deviations are 0.41 in Q and 0.48 in delta. A single spurion therefore cannot produce three different sector shapes, and using several spurions returns to the parameter barrier (examples/su3_single_spurion.rs).

## 2026-12-08 - A d=3 dynamical spectrum does not produce the shapes

For three sites with two orbitals, a translation-invariant single-particle Hamiltonian has momentum modes k=0, 2pi/3, 4pi/3 and a free-fermion ground state fills them integrally, giving M=(1/3) sum n_k e^{ik(i-j)}. Enumerating fillings gives Q in {1/3, 0.36, 0.375, 0.5, 0.556, 1} and delta in {0, 0.262, 0.524, 1.047}, none of the required values (closest 0.11 in Q). A single-particle sector is pure (rho^2=2) for any interaction. Interactions make rho^2 continuous but require a per-sector coupling or filling, returning to the parameter barrier (examples/d3_dynamical_spectrum.rs).

## 2026-12-08 - The interacting Hubbard model does not reproduce the triple

The 3-site/6-mode Hubbard model was solved by exact diagonalization at fillings N=1,2,3 (6, 21, 56 Fock states) with flux and interaction U. The density-matrix shape varies continuously (rho^2 0.03-1.8 at N=2,3), so individual values are attainable, but no single (U,phi) gives the triple: N=1 is pure (rho^2=2) for every U, and the best simultaneous fit (phi=2pi/3, U=4) has residual 0.28 with rho^2=0.785,1.327,2.000 vs required 1,1.25,1.667 (deviations 21%,6%,20%) and phases of the wrong sign/size. Per-sector tuning returns to the parameter barrier. Two implementation bugs were found and fixed on the way: missing Re H blocks in the real 2N x 2N representation, and using <n_0> instead of the exact sum rule N/3 for the trace part (examples/hubbard_koide.rs).

## 2026-12-08 - The two-spurion SU(3) model does not reach the shapes

With chi in the 3bar and eta in the 6, M = eta + r S(chi chi). The group-fixed alignment chi=(1,1,1) makes S(chi chi)=J rank one, so M is a rank-one perturbation of a fixed eta spectrum. For five eta spectra the shape curve stays at Q~0.35-0.45, with closest distances of 0.39-0.72 in the (Q,delta) plane: a rank-one perturbation gives spiky spectra (Q<1/2) while the targets need Q=2/3..8/9. A circulant alignment gives a line at fixed delta, and the targets have different deltas, so it fails too (examples/su3_two_spurion.rs).

## 2026-12-08 - The phases arise in the WZW hosts but not uniquely

In SU(2)_2338 (h_j=j(j+1)/2340) the combinations h_a+h_b-h_c equal 2/9, 1/10 and 2/39 in 2929, 3374 and 3918 triples; in SU(7)_1163 with Dynkin labels up to 3 (4096 reps, max h=0.179) the counts are 6.3e5, 5.3e7 and 6.6e7. The phases are consistent with both minimal hosts but not selected by them, so this is a realizability check rather than a derivation (examples/wzw_monodromy_phases.rs, examples/su7_monodromy_phases.rs).

## 2026-12-08 - The 'non-rank-one' two-spurion variant does not exist

With chi in the 3bar, the 6 spurion built from it is chi_i chi_j, an outer product and hence rank one for every alignment (including (1, omega, omega^2)); its eigenvalues are (0,3,0). With eta a Hermitian circulant and M(r)=eta + r S(chi chi), the shape curve stays at Q~0.39-0.43 for four eta alignments (closest distances 0.24-0.50 from the targets) and approaches the rank-one spectrum (0,3,0) as r grows, so it cannot reach Q>2/3. No candidate minimum exists for a rank/nullity or Hessian analysis (examples/su3_circulant_spurion.rs).

## 2026-12-08 - The crossed-exponent selection principle excludes the phases

Requiring the three phases to be the crossed exponents of one four-point function fixes h=(59/780,16/117,29/180), i.e. SU(7)_1163 Casimirs 88.5, 160, 188.5. SU(7) Casimirs have fractional parts only in {0, 3/14, 5/14, 3/7}, never 1/2, so 88.5 and 188.5 are unachievable: over 117,649 representations there are zero exact matches (closest deviation exactly 1/14) and 82 for 160. The phases are not the crossed exponents of a single correlator (examples/su7_crossed_exponents.rs).

## 2026-12-08 - Fusion-channel selection leaves thousands of triples

Requiring c in a x b for SU(2)_2338 reduces the realizing triples only from 2929 to 2517, 3374 to 2895 and 3918 to 3414 (about 13%), leaving thousands; the SU(7)_1163 rules are classical tensor products at this level and are likewise unselective. No unique consistent set of weights is selected (examples/su2_fusion_selection.rs).

## 2026-12-08 - Anomaly-constrained family charges are incompatible with Koide

U(1)_F anomaly cancellation (sum q_i = 0, sum q_i^3 = 0) leaves only (a,-a,0) up to permutation (73 triples with |q|<=12, all of that form). Allowed mass entries require q_i+q_j+s=0, so a single spurion gives at most three nonzero entries and never a circulant. For s=0 the masses are (m^2,m^2,n^2): Q can be tuned to 2/3 at n/m=8.24 but the spectrum has a degenerate pair, while Koide requires three distinct masses and a nonzero phase. More spurions cost one parameter per entry (examples/anomaly_family_charges.rs).

## 2026-12-08 - Non-Abelian family symmetry: fits but does not predict

With SU(2)_F and generations in 2+1 the allowed mass matrix M=[[m1,0,v],[0,m1,0],[v*,0,m3]] has a non-degenerate spectrum for v!=0. Scanning (m1/m3,|v|/m3) gives Q in [1/3,0.998] and |delta| up to 1.047; all three required shapes are reachable (closest grid distances 0.035, 0.007, 0.012). But two shape parameters per sector against two shape observables makes the fit a re-parametrisation with no rank deficiency. The Abelian case failed on degeneracy; the non-Abelian case avoids it but costs as many parameters as it explains (examples/su2_family_mass_structure.rs).

## 2026-12-08 - The single-adjoint SU(3)_F spurion is excluded

With generations in the 3 and one Hermitian traceless adjoint, M=aI+bPhi+cPhi^2, so the masses are a quadratic function of an equally spaced spectrum. Scanning the three shape parameters gives Q in [1/3,0.502] only, capped below the required 2/3; the closest distances to the targets are 0.288, 0.374 and 0.514. A single adjoint spurion cannot produce the Koide shapes (examples/su3_adjoint_spurion.rs).

## 2026-12-08 - Two-spurion adjoint structure fits, but with six parameters for two observables

With an adjoint Phi and a 3bar chi, M = aI + bPhi + cPhi^2 + i e A. A Monte Carlo scan reaches Q in [1/3,0.851] and local refinement brings the distances to the three targets to 0.0001, 0.0001 and 0.0024, so the structure fits each sector. But it has six shape parameters per sector against two observables: the map is locally rank 2, the fit leaves four free parameters, and no prediction follows (examples/su3_two_spurion_adjoint.rs).

## 2026-12-08 - A potential fixes the VEVs, not the shape

The two-spurion adjoint mass matrix has four per-sector couplings (a,b,c,e); the shape Jacobian d(Q,delta)/d(a,b,c,e) has rank 2 (largest 2x2 minor 7.2e-2), so two directions are flat (the overall scale among them). A single potential can fix the shared VEVs Phi and chi, but the Yukawas are per-sector and free, so the shape still costs two parameters per sector against two observables. Dynamic VEV fixing does not reduce the count (examples/su3_two_spurion_potential.rs).

## 2026-12-08 - Coupling VEVs: the family symmetry forces equal sectors

If the per-sector Yukawas are VEVs, a Z3-symmetric potential has a minimum (a,-b,a): sectors 0 and 2 are forced equal, so at most two distinct shapes can appear while three are required. Numerically the minimum is (1.004,-1.088,1.004) and the equal sectors give Q=0.350, delta=0.322. Explicit symmetry breaking costs one parameter per independent coupling (twelve for six observables), and the rank/nullity at a shape-fitting point is unchanged (rank 2 of four couplings per sector). Couplings are fitted, not derived (examples/coupling_vev_dynamics.rs).

## 2026-12-08 - A scale-driven construction predicts the wrong trend

With M_s = a_s I + Phi (shared adjoint spectrum, a_s the observed scale) the shape is a function of lambda/a_s, so two shared parameters would predict six observables. The best fit gives Q=0.476, 0.434, 0.335 against 0.667, 0.750, 0.889 (worst error 0.554): the model predicts Q decreasing with scale while the data increase. Excluded (examples/scales_predict_shapes.rs).

## 2026-12-08 - An exact identity forbids the scale-driven trend

For M_s = a_s I + Phi (traceless spectrum) the Koide quotient is exactly Q = 1/3 + sum(lambda^2)/(9 a_s^2), verified to 1e-16 for both signs and invariant under permutations (which leave sum lambda^2 unchanged). Q therefore decreases monotonically with the sector scale for every lambda, while the data increase. The best single-constant fit gives Q=0.757, 0.634, 0.339 against 0.667, 0.750, 0.889 (worst error 0.55). The construction is structurally excluded, not misfitted (examples/scales_predict_shapes_signs.rs).

## 2026-12-08 - The exponential shape-scale map is excluded

For M_s = a_s exp(Phi/a_s) the sqrt-masses are a_s exp(lambda_i/a_s); the common factor a_s cancels from Q and delta, reducing the map to the scale-free exp(lambda_i/a_s). Scanning the shared spectrum gives best worst-error 0.40 with Q=0.9999, 0.9997, 0.4896 against 0.667, 0.750, 0.889 and delta=0, 0, 0.021 against 0.222, 0.100, 0.051: the fit pushes the first two sectors to near-degenerate masses and the third far below, the wrong pattern in both observables (examples/scales_predict_shapes_exp.rs).

## 2026-12-08 - The off-diagonal spurion also fails

With the scale through a fixed projector P = uu^dag and an off-diagonal spurion, M_s = cI + a_s P + Phi, a 400,000-point scan over four parameters gives best worst-error 0.408, with Q=0.4365, 0.4366, 0.4885 against the required 0.667, 0.750, 0.889. Q stays below 1/2 and the trend is flat, so the off-diagonal construction is excluded as well (examples/scales_predict_shapes_offdiag.rs).

## 2026-12-08 - The Koide shapes are not RG attractors

For a Hermitian mass matrix the one-loop RGE fixes the eigenvectors and drives the eigenvalues by (3/2)m^3/(16pi^2), which acts most strongly on the largest mass; toward the infrared the masses equalise. Eight runs from random triples give Q=0.334-0.382 (toward 1/3) against the required 2/3, 3/4, 8/9, and the phase wanders over 0.53-0.99 instead of converging. The Koide points are not infrared attractors (examples/rg_shape_attractor.rs).

## 2026-12-08 - Low-parameter operators and quantisation both fail

The four-parameter family M_s = diag(1,x,y) + lambda_s uu^dag (u = (1,e^{itheta},e^{iphi})/sqrt3) gives a best worst-shape error of 0.26 over a 300,000-point scan, so no point fits. Quantisation fails too: flux quantisation needs delta/(2pi) rational, and the best p/q with q<=200 miss by 8.9e-5, 2.6e-4 and 2.0e-4 rad; instanton-induced scales need the log ratios (0, 0.1725, 2.120) to be small-integer multiples of one action, but their ratio is 12.29 (examples/lowparam_operator_search.rs).

## 2026-12-08 - No joint algebraic relation beyond the rational approximations

Degree-one relations a1v1+a2v2+a3v3=integer with |a|<=12: at 1e-5 there are 2 hits for the Q values (null 0.2) and 6 for the phases (null 0.4); at 1e-3, 74 and 62 against nulls of 31. The relation Q1+Q2+Q3=83/36 (implied by the rational triple) holds only to 3.3e-3; pairwise difference ratios are 1.714 (Q) and 2.536 (phases). The excess simply reflects proximity to small rationals; no joint low-degree relation holds at lepton precision (examples/algebraic_relations.rs).

## 2026-12-08 - A 2HDM/SUSY completion neither constrains nor supplies a partner

In a 2HDM the charged-lepton masses scale by cos(beta), a common factor, so Q is tan(beta)-independent (deviation 2.2e-16 across tan(beta) 1-50). A partner matrix proportional to the charged-lepton matrix has the same shape, predicting Q=2/3 for the partner; the neutrino sector, the only experimental partner, has Q=0.5857, a difference of 0.081. The 2HDM partner route is excluded rather than constraining (examples/thdm_shape_constraint.rs).

## 2026-12-08 - The modular S matrix cannot supply the phases

The SU(N) modular S matrix is implemented and validated (SU(2)_1 closed form; SU(3)_3 Verlinde integers to 1e-15 with unit row norm). A first pass over low-lying SU(7)_1163 representations is numerically unusable: the Weyl sum cancels to |S| ~ 1e-24, at the double-precision floor, so those phases are noise. Over 2000 generic representations (labels 0..200) the median |S| is 8.1e-9, sixteen orders above the floor. No witness entry lies within 1e-4 rad of 2/9, 1/10 or 2/39 (0 hits, null 0.06); the best common-shift alignment of all three witness phases is 0.033 rad against an empirical null median of 0.043 rad (5th percentile 0.011; 75 of 200 random triples do as well); the closest approach to 2/9 falls from 5.4e-2 rad at 100 representations to 6.3e-4 at 1600, the look-elsewhere growth. Exactly no match is possible: S entries are algebraic, so S/|S| is algebraic, while e^(i delta) is transcendental for algebraic delta != 0 (Lindemann-Weierstrass) (examples/su7_modular_s_matrix.rs).

## 2026-12-08 - Quantum dimensions and fusion do not supply the quotients

The sine-product quantum dimension reproduces S_{0 lambda}/S_{00} to 8e-16 at three small levels. In SU(7)_1163 the witness dimensions (1.1365e11, 4.0724e8, 4.5687e5) are within 1e-3 of their classical integer dimensions, so tolerance scans are treacherous. Exact test: d_lambda lies in Q(zeta_2340), whose rationals are Q, so rationality is Galois invariance under sigma_a. Over 18,564 reps and three witnesses (55,692 ratios/products) there are 0 non-trivial rational ratios and 0 rational products (only 4 ratios equal to 1: two identities, two conjugates); the rank/nullity of B[a][i]=log|sigma_a(d_i)/d_i| is 3/0, so only c=0 gives a rational product. Tolerance scans: 18 hits at 1e-3 vs empirical null median 25; 0 at 1e-5 vs null 0. The closest ratio (d_1/d_mu at [0,9,0,2,0,1]) misses by 1.33e-5 but has Galois deviation 9.2, hence irrational. Fusion multiplicities are integers and give 0 pairs with 3N_a=2N_b at SU(3)_3, SU(4)_2, SU(5)_2. The nine tensor-product highest weights (label sums up to 32) give 54 witness ratios/products, none rational, closest 0.62 (examples/su7_quantum_dimensions.rs).

## 2026-12-08 - Q(n) is a compression, not a derivation, and cannot force the phases

Q(n)=(n+1)^2/(6n) is exactly equivalent, via Q=1/3+2|c|^2/(3a^2), to |c|^2/a^2=(n^2+1)/(4n) (1/2, 5/8, 5/6 for n=1,2,3). In that parametrisation Q depends only on |c|/a while delta=arg c is independent: scanning delta keeps Q fixed to 1e-15 and returns delta to 7e-16, so no function of Q can fix the phases. The quadratic-over-linear rule family has rank 3 in five coefficients (nullity 2, one scaling direction), so a one-parameter family fits, not a unique closed form. The phases need the unique bilinear rule (46-8n)/(129n+42) (3 effective parameters) or the unique 2/(4n^2-n+6); 2/(an+b) is inconsistent. Over 20,000 random triples a rational quadratic rule always exists, an integral one in 1.04% (examples/q_rule_derivation.rs).

## 2026-12-08 - The complex couplings are six independent numbers

The three complex couplings c_n=(|c|/a)exp(i delta_n) do not lie on a low-parameter complex rule. The complex quadratic (6 real parameters) interpolates exactly (residual 2e-33) but is one parameter per observable. Four-real-parameter families fail at the data precision: A+Bn misses by 2.2e-2, A+B/n by 5.4e-2, A q^n by 2.8e-2, the two-parameter A n^p by 11%, and delta=k(1-|c|/a)^m by 28%. The linear residual 4.7e-4 is in the 0.2% tail of 2000 random phase triples, but the second difference |c1-2c2+c3| is 6.6% of the mean modulus: the tail reflects smoothness of three nearby points, not a rule (examples/complex_coupling_rule.rs).

## 2026-12-08 - Q(n) makes no surviving out-of-sample prediction

For positive masses Q lies in [1/3,1] (verified on 20,000 random triples), so Q(n)=(n+1)^2/(6n) requires n in [2-sqrt3, 2+sqrt3] = [0.268,3.732]; the only integers there are 1, 2, 3, the fitted points. A fourth generation needs Q(4)=25/24>1, impossible for positive masses. The neutrino sector is below the rule's minimum 2/3: normal ordering Q=0.5857 and inverted Q=0.5000 both give a negative discriminant 12Q(3Q-2) (-1.71, -3.00), hence complex n (0.757+/-0.653i, 0.500+/-0.866i). The rule has zero out-of-sample integer domain: it is a three-point interpolation, not a falsifiable law (examples/q_rule_out_of_sample.rs).

## 2026-12-08 - A Kaehler potential with a discrete R-symmetry does not select the couplings

Four R-symmetric constructions solved: (A) canonical K, W=sum y Phi^2 gives V=sum 4|y|^2|Phi|^2, positive Hessian (1.96,4.84,10.24) and the only stationary point Phi=0; (B) shared spurion S, W=S sum Phi^2, at S=0 the potential |sum Phi^2|^2 has 6x6 Hessian eigenvalues (0,0,0,0,16,16), nullity 4, so magnitudes and phases are flat; (C) a permutation-symmetric potential gives equal moduli (spread 7e-10 over 20 minima) against the observed 0.256, excluded; (D) distinct R-charges give one complex parameter per sector, six for six observables. No parameter-free solution (examples/kahler_r_symmetry_selection.rs).

## 2026-12-08 - One CP-odd invariant cannot generate the phases

With charges (1,1,-1) the Jarlskog-like invariant Im(c1c2c3*)=0.136578 (u=0.270940) is one condition on three phases: the Hessian of (J-J_obs)^2 has eigenvalues (0,0,1.451), nullity 2, and the triples (0,0,-0.271), (1,0.5,1.229), (2.5,-1,1.229) all reproduce it. Adding the pairwise invariant lowers the nullity to 1 (0,0.281,2.788); no third independent invariant exists because the charge matrix has rank 1, so the zero-charge lattice has rank 2 and one phase direction is never fixed. The observed J is typical: 17.2% of 200,000 random triples give |J| below it (examples/cp_invariant_phases.rs).

## 2026-12-08 - Finite modular symmetry does not select the couplings

Assigning c_n=y Y_n(tau) to the weight-2 forms of level 2 or 3 leaves 4 real parameters for 6 observables, i.e. two constraints that are the exact ring identities. Level 2: |c1+c2+c3|=2.405 (2.99x mean |c|), with 0.2% of random triples worse. Level 3: the three assignments give |c_a^2+2c_bc_c|=1.927, 1.915, 1.940 (~2.95x mean |c|^2), 9.2% of random triples worse. Both identities are tau-independent, so no modulus rescues them; three free coefficients would be six parameters for six observables (examples/modular_form_selection.rs).

## 2026-12-08 - The label n is the data ordering, not a derived integer

The canonical witnesses give boxes (16,10,6), nonzero labels (4,3,1), max labels (11,6,6), T (3736,1734,936) and braid (3640,1638,840); none is (1,2,3) in the Q ordering, and 18 derived integer triples give 0 matches (only ceil(boxes/6) gives the reversed 3,2,1). The braid numerators reproduce the phases exactly (3640/16380=2/9 etc.), so the discrete data is the phase data, not an independent label. n=1,2,3 arises only as the rank of the sectors, which is automatic for any three objects. Even a derived n could not fix the phases: the best one-parameter rule A n^p misses by 7.9%, and 2/(4n^2-n+6) costs three parameters (examples/integer_label_derivation.rs).

## 2026-12-08 - Spectral-action selection on the 3-site lattice fails

One 3x3 spectrum gives one (Q, delta), so three quotients need three triples. Natural operators: ring adjacency Q=0.375, delta=0; path adjacency and ring Laplacian Q=0.5, delta=pi/3. The 9x9 product A(x)F gives identical Q (scale invariance); the sum A(x)I+I(x)F gives shifted copies, with 1,480 valid pairs and best joint error 0.254 (none within 1e-3; 0/2000 random targets matched). Exactly, integer spectra with rational Q must be perfect squares; roots up to 40 give 0 exact solutions for 2/3, 3/4, 8/9 (closest 1.4e-4 to 3.8e-4). Continuous spectra would need two parameters per sector (examples/spectral_action_selection.rs).

## 2026-12-08 - Fixed-coupling lattice dynamics does not select the numbers

Exact diagonalisation on the 3-site triangle: Heisenberg (J=1) spectrum -3/4 (x4), 3/4 (x4), matching the analytic result, gives Q=1/3 from the degenerate lowest triple; XY (J=1) spectrum -1,-1,0,0,1/2(x4) gives Q=3/8, with real bond order parameter <S0^+ S1^->=1/6. Real Hamiltonians give real eigenstates, so phases are 0 or pi; a quantised twist shifts the bond phase by 2 pi p/9, a rational multiple of 2 pi, while the targets 2/9 rad are irrational multiples of pi. Six discrete members, 0 matches (examples/lattice_dynamics_selection.rs).

## 2026-12-08 - The sector scales follow no parameter-free rule

Scales (0.5519, 0.6558, 4.5980) give log-ratios L1=0.1725, L2=2.1200, so L2/L1=12.29 is not a ratio of small integers. Two-parameter families fail by 6-7x: exp(Ak) predicts 0.656, k^p (p=0.249) predicts 0.725, against 4.598. Exact fits need three parameters (one per observable). Integer-charge search to m=40 finds (31,381) with L2 error 6e-5, but 11.2% of 20,000 random scale triples do as well under the same search (median 6e-4), and the best charges are not framework integers (examples/scale_rule_selection.rs).

## 2026-12-08 - Degree-two Diophantine search finds only arithmetic coincidences

474,552 templates a Q_iQ_j + b Q_i + c phi_k + d with |coeff|<=6: 10 hits at 1e-6, all involving only the lepton pair Q0, phi0 (whose values are precise to 1e-6); 108 at 1e-5; none at the quark precision. The rational targets satisfy 684 exact relations in the same family, and random small-denominator rational triples give a mean of 94 hits per trial (57% reach the observed 10). The count is uninformative: the space is dense with arithmetic coincidences (examples/diophantine_degree_two.rs).

## 2026-12-08 - The modular fixed points do not supply the couplings

PSL(2,Z) has three fixed points, i, rho and infinity, where lambda = 1/2, exp(i pi/3), 1 (verified to 1e-16 with theta series). The level-2 weight-2 forms there, e1=(2-lambda)/3, e2=(2 lambda-1)/3, e3=-(1+lambda)/3, give (Q,delta) = (1/2, pi/3), (1/3, 0) (degenerate), (3/8, 0). Best joint distance to the targets 0.367; a one-shot parameter-free prediction that fails (examples/modular_fixed_points.rs).

## 2026-12-08 - Braiding phases are rational multiples of pi; the host's match is numeric, not an angle equality

SU(3)_3 modular consistency verified (S^2=C to 4.9e-16, (ST)^3=S^2 to 6.9e-16, h(fund)=2/9); R unitarity 4.5e-16. Witness h = (0.228083, 0.105861, 0.057143); the 27 R phases lie on the grid pi m/16380 (spacing 1.9e-4). Closest to a target: R(1,1,0)=0.051401 vs 2/39=0.051282 (1.2e-4), a grid coincidence (0.9% per target). The host's known phase match uses the exponent (T-96)/16380 as a NUMBER equal to 2/9; the physical angle is 2 pi times that (0.1028 monodromy, 0.0514 R), so the match is numerical, not an equality of phase angles (examples/braiding_r_matrix.rs).

## 2026-12-08 - Claim 66 restated: Casimir ratios equal the phase numbers, not the phase angles

Exact identities 3640/16380=2/9, 1638/16380=1/10, 840/16380=2/39 confirmed. Under exp(2 pi i h) the physical angles are 1.396, 0.628, 0.322 rad, missing the targets by 0.92, 0.53, 0.27 rad (mod 2 pi/3). Exact angle equality is impossible (rational multiples of 2 pi versus irrational targets/2 pi), and approximate matches are ubiquitous (1891 of 2000 levels within 1e-3; best 8e-7 over k<=2000). Claim 66 survives as a statement about Casimir expressions and is restated as a numerical coincidence (examples/exponent_angle_check.rs).

## 2026-12-08 - The inverse problem is non-unique: phases are Goldstone directions

Most general U(1)^3-invariant potential with three complex fields has 9 parameters. The three observed moduli (Q = 2/3, 3/4, 8/9 via Q = 1/3 + 2r^2/3) give 3 stationarity equations, Jacobian rank 3/nullity 6: a six-parameter family of actions reproduces them (two lambda sets verified, residuals 1e-10). The 6x6 Hessian at the VEV is (0,0,0,3.94,4.98,6.75): the three phases are exact Goldstone directions, so no invariant potential fixes them. Fixing phases needs explicit breaking, one parameter each (examples/inverse_problem_uniqueness.rs).

## 2026-12-08 - One spurion cannot fix the phases: rank 1, nullity 2

A single invariant monomial gives one phase condition; the phase Hessian has rank 1 and nullity 2, so the minimum is a flat manifold. Three independent monomials give rank 3 (unique) but cost one parameter per phase. The observed phases satisfy 8 exact integer relations with |charges|<=20 (e.g. 3*(2/9)-13*(2/39)=0, 9*(2/9)-20*(1/10)=0), but random rational triples average 5.3 such relations (median 0, max 430), so the count is not special (examples/spurion_phase_breaking.rs).

## 2026-12-08 - A single breaking coupling with modulus-fixed weights does not select the phases

V(theta) = sum_{a+b+c=Q} r1^a r2^b r3^c cos(a theta1 + b theta2 + c theta3), moduli fixed, only Q free: at the observed phases |grad V| = 0.18 to 16.0 for Q=1..6 and the Hessian is negative definite (down to -86); global minima are at (pi,pi,pi) (odd Q) or (-pi/2,-pi/2,-pi/2) (Q=2,6), 2.9-5.7 away. One coupling does not select them even with the moduli fixing the weights (examples/monomial_sum_breaking.rs).

## 2026-12-08 - The quotients as prime powers: exact multiplicative identities

2/3=2^1 3^-1, 3/4=2^-2 3^1, 8/9=2^3 3^-2 give Q1=Q2Q3 (2/3=(3/4)(8/9)) and Q1Q2Q3=4/9=(2/3)^2 exactly for the rational targets; on the measured values both fail by 4.1e-3 (Q2Q3=0.66396 vs 0.66666). Exponents (1,-2,3) and (-1,1,-2) give |alpha-beta|=(2,3,5), a pattern found in 0.6% of random small rationals. A restatement of (n+1)^2/(6n), not a new constraint (examples/prime_power_form.rs).

















































## 2026-12-08 - Epistemic verdict updated

The status note's verdict now records the qualifiers established in this cycle: Q(n) is unique and scheme-robust but its functional form is underdetermined; the phases are three values, not a rule; the gauge companions fail a precision comparison (3/13 at 11.3 sigma); and the dynamics does not generate the flavour phases. The previous wording placed the Q relation "at the electroweak scale", which the RGE stability result showed to be wrong.
















## 2026-12-08 - Unification programme status map

paper/unification_status.md now states what the programme has established: the exact signed-Koide algebra, the affine denominator theorem, the WZW realizability/minimality results, the unique EW-scale Q(n) relation with its three-generation bound, and the falsified dynamics (saddle Hopfions, no coexistence, no Gaussian re-selection). It also lists the five things a real unified theory would still have to derive (Q(n), the phase rules, the EW scale, the gauge embedding, stable dynamics). No theory of everything is claimed.






## 2026-12-08 - Test budget raised to 1800 ms (ADR-196)

The 468-test suite costs 305-320 s on an idle host but 630 s under concurrent load, so the 1000 ms per-test gate failed twice without any code change. The cost is deliberate (exact single-model enumerations and the widened-trial ladder inside the audit). The project ceiling is now 1800 ms; no assertion or behaviour changed.



 The temporal (fine-dt) leg is now also re-run in Rust (examples/hopfion_temporal_rerun.rs, two identical processes), reproducing the recorded fine finals and deltas (dH=-1.069e-4, dZ3=-4.57e-6) essentially exactly, completing the claim-15 evidence chain in Rust.


## 2026-12-06 - Claim-6b proof assessment drafted (verdict unchanged)

A complete slice-Bogomolny proof assessment for the general wall bound is drafted in paper/wall_slice_bound_proof.md for explicit owner acceptance/rejection: per-slice adjacency hypothesis, y-gradient drop, pointwise AM-GM, substitution step, equality iff unshifted BPS wall, finite-box form, and regularity caveats. The ledger verdict remains UNVERIFIED pending that decision; no status change is made by this note.

## 2026-12-06 - Claim-5b universal-spectrum proof assessment drafted (verdict unchanged)

A complete proof assessment for the free-rotor universal spectrum is drafted in paper/free_rotor_spectrum_proof.md for explicit owner acceptance/rejection: periodic Sturm-Liouville argument (lambda >= 0 by integration by parts, lambda = 0 constant mode, k=sqrt(2I*lambda) forced integer by the 2-2cos(2 pi k) periodicity determinant, +/-n degeneracy, all-I scaling), with Fourier completeness flagged as the single cited standard theorem and the domain/regularity caveats stated. The ledger verdict remains UNVERIFIED pending that decision; no status change is made by this note.

## 2026-12-06 - Inventory row-23 cross-reference fix

AUDIT_COVERAGE row 23 stated the first excited state's node singularity remains outside the check; that predates the claim-46/60 records. The row now cross-references audit.two_branch_node_defect and audit.ho1_finite_core. Docs-only accuracy fix; no verdicts or records changed.




## 2026-12-06 - Claim-59 widened-ladder audit

Claim 59 now has a directly-worded audit record (audit.widened_ritz_ladder) confirming its UNVERIFIED status in two processes: the action/gradient is re-derived and FD-checked (err 2.26e-10); K0 calibrates at the bank (J=-0.390647342, grad 9.9e-7, attrib 8.5e-6); K2 J-matches the bank within 1.3e-5 but shape-fails (attrib 3.4e-3, max c2 0.0543 vs recorded 0.054751); K4/K6 do not attain grad<1e-6 under the audit L-BFGS budget (600 iterations, no dense Newton polish — non-attainment there is budget-diagnostic, as recorded); NT201 spot J=-0.390647621 matches recorded; nu0 Js match the classical closed form. No converged below-bank escape and no Gaussian re-selection: UNVERIFIED (ladder_attainment; path_match) stands with direct evidence.






## 2026-12-05 - Claims 46/47 split-identity records and coverage wording correction

A systematic ID diff (115 ledger IDs vs inventory rows) showed claims 46/47 were the only NUMERIC claims without audit records or coverage rows; they now have exact split-identity records (identity residuals exactly 0, node densities 0, slips pi, slope -1, preserved 1s/2p numbers; 2s norm err 2.7e-12, overlap 7.6e-12, peaks at (3-/+sqrt5)a0). The same diff showed the README/SCORECARD/AUDIT_COVERAGE completion wording overclaimed: FALSIFIED/UNVERIFIED/RETRACTED IDs (34 of the 36 row-less IDs) are outside the inventory by its PROVEN/NUMERIC/VERIFIED convention. All three documents now state that convention precisely.

## 2026-12-06 - Claim-15 exploratory continuation to t=9.0

The claim-15 trajectory is now continued exploratorily beyond t=6.0 to t=9.0 in Rust (examples/hopfion_extension_continue.rs, two chunked checkpointed chains, chunks 5-6 gated only on finiteness/topology with production criteria evaluated, not asserted): at t=7.5, H=0.809203819, H_upsampled=0.990997825, Z3=0.695260843, force_rms=0.009373624, max_bond=1.666736268; at t=9.0, H=0.509553836, H_upsampled=0.840412072, Z3=0.769175462, force_rms=0.008023308, max_bond=1.818198042. production_ready=false at both times: Z3 and force pass individually, but the native H estimator collapses and the field under-resolves worse with time (chunk wall times 485-1602 s load-dependent; several chunks printed 900 s guideline warnings). Claim 15 remains UNVERIFIED.

## 2026-12-06 - Claim-15 N=128 resolution leg re-run

An N=128 leg to t=1.5 is now run in Rust (examples/hopfion_n128_rerun.rs, chunked 3x1000 steps with binary checkpoints, two identical chains): final H=0.999998095, H_upsampled=1.000000000, Z3=0.073235123, force_rms=0.006578194, max_bond=0.306261197, E=4554.627135652. Vs the recorded N=96 finals at the same time: H and bond and force improve with resolution (dH=+5.6e-5, dforce=-0.00837, dbond=-0.11192) while Z3 ordering lags further (dZ3=-0.09884; less numerical diffusion). production_ready=false at N=128 too (Z3_ok and converged/drift fail). Chunk wall times were load-dependent (504-2622 s across both chains; several over the 900 s guideline under load, warnings printed, checkpoints intact). Claim 15 remains UNVERIFIED.

## 2026-12-07 - Claim-15 N=128 extension to t=6.0

The N=128 trajectory is now continued to t=6.0 (examples/hopfion_n128_extension.rs, twelve 1000-step checkpoints per chain, two identical chains; chunks 1-3 gated bit-for-bit against the earlier N=128 finals, chunks 4-12 exploratory). At t=6.0: H=0.999931623, H_upsampled=1.000000000, Z3=0.284741579, force_rms=0.005944437, max_bond=0.320597397, E=3439.780343137. Vs the recorded N=96 extension finals (H=0.972623788, Z3=0.598689580, force_rms=0.010746473, max_bond=0.857268081): resolution fixes H, force and bond (dH=+0.0273, dforce=-0.00480, dbond=-0.5367) but Z3 ordering is much slower (dZ3=-0.3139) and chunk drift stays 0.0317; production_ready=false at both resolutions. Chunk wall times 366-3467 s load-dependent (server restarts interrupted two chunks; checkpoints made the relaunches exact). Claim 15 remains UNVERIFIED.

## 2026-12-07 - Claim-96 denominator bound for affine monodromy hosts

A general level-divisor theorem is now recorded and audited in two processes: in the standard SU(N) normalization h = T/(4N(k+N)) with integer Casimir T, every affine four-point monodromy exponent has reduced denominator dividing 4N(k+N). Hosting the three targets {2/9, 1/10, 2/39} therefore requires 585 | N(k+N); for gcd(N,585)=1 this is 585 | k+N. The result explains the otherwise arbitrary witness levels: SU(2)_2338 has 4*2*2340=18720 and candidate levels below it are exactly {583,1168,1753}; SU(7)_1163 has 4*7*1170=32760 and the only smaller level is 578. The finite exhaustive searches (claims 84-86, 64-70) exclude those candidates; this theorem reduces each rank's infinite level search to a single divisor class.




















## 2026-12-08 - The d=3 joint-uniqueness count is recalibrated: the null was thousands of sigma away

`examples/d3_joint_null.rs` reported that exactly one of "about 2.8 million" canonical bilinear functions matches the three measured Koide ratios, with 200 triples shifted by up to +-5% giving zero matches (p < 0.005). A new example, `examples/joint_null_calibration.rs`, keeps that statistic and calibrates it. Three findings. (1) The family is 1,270,687 distinct functions, not 2.8 million: the scan skips r < 0 and the quoted figure counts (p,q,r,s) and (-p,-q,-r,-s), which are the same function. (2) The +-5% null shift is 4880, 18 and 61 measurement sigma (lepton, down, up) away from the data, so the null is excluded by the measurement rather than by the pattern and its zero rate carries no information about whether the observed match is accidental. At the measurement precision the same null accepts 33% of 1-sigma draws and 11% of 2-sigma draws (200 draws, seeds 987654322 and 987654323). (3) The count is a hard threshold on proximity to 2/3: it is one for every lepton window >= 3.1e-6 relative and zero at 2.5e-6, and moving the lepton target by +1.1e-5 (1.6 sigma) also makes it zero. The surviving evidence is the direct agreement of the six rule values with the data: z = (-0.306, +0.286, -0.938, +0.010, -1.796, +1.395), chi^2 = 6.23 for 6 dof (p = 0.40). The "unique among 2.8 million" framing is withdrawn as evidence in `paper/unification_status.md`, `paper/d3_prediction_audit.md` and the new note `paper/d3_joint_null_audit.md`; the rule, its form non-uniqueness and the phase non-rule are otherwise unchanged. No audit-manifest record is added (example plus internal note only); ADR-197.

## 2026-12-08 - The claim-15 Z3 order parameter scales as N^-2.85 at fixed time

The recorded claim-15 finals at matched physical time (N=64/96 at t=1.5, N=96/128 at t=6.0; mu=20, length 10, dt=5e-4, seed 20261026) give Z3 = 0.5282, 0.1721, 0.0732 at t=1.5. A least-squares fit of ln Z3 against ln N (examples/hopfion_z3_resolution_scaling.rs, two identical processes) gives Z3 ~ N^-2.845 with R^2 = 0.9996 (pairwise -2.766 and -2.969) at t=1.5 and N^-2.583 at t=6.0, extrapolating to Z3(N=256) = 0.0103 and Z3(N=512) = 0.0014 at t=1.5. The Hopf estimator moves the other way (0.936964, 0.999942, 0.999998), so topology improves with resolution while the Z3 order shrinks. The 96/128 ratio is 2.350 at t=1.5 and 2.103 at t=6.0, against 2.270 for the pure power, so the suppression is nearly time-independent. N=96 crosses Z3=0.5 at t=4.776 by linear interpolation and N=128 does not cross it in the recorded window (last-segment rates 0.0806 vs 0.0470 per unit t). Under this fit the Z3 signal has no demonstrated continuum limit at fixed time and is at least partly a discretisation effect; three and two grid points at one seed cannot separate diffusion from a slower continuum growth, so claim 15 stays UNVERIFIED. The claim-15 evidence cell and paper/unification_status.md record the result; ADR-198.

## 2026-12-08 - Only the lepton phase is sharply selected by the data

A discriminating-power audit of the three d=3 phase values (examples/d3_phase_precision_audit.rs, two identical processes) enumerates reduced rationals inside k sigma of each measured phase. Relative precisions from the propagated PDG inputs are 3.78e-5 (lepton), 1.78e-2 (down) and 7.53e-3 (up). For the lepton, 2/9 is the unique rational with denominator up to 200 inside 2 sigma (z = +0.28). For the down sector, 1/10 is the lowest-denominator value inside 1 sigma, but 43 rationals with denominator up to 200 are compatible at 1 sigma (86 at 2 sigma). For the up sector, 2/39 lies at 1.40 sigma, outside 1 sigma; at denominator up to 50 it is the only value inside 2 sigma, but at 1 sigma the lowest-denominator compatible value is 3/58 (z = +0.26) and ten rationals are compatible. The three phases agree with the rule at chi^2 = 2.027 for 3 dof (p = 0.567), so the phase half of the six-value evidence is consistent but only the lepton value is pinned. paper/unification_status.md records the numbers; ADR-199. No claim or audit-manifest record changes.

## 2026-12-08 - The claim-15 residuals converge at different orders, and the N=128 failure is the Z3 order

At the common physical time t=1.5 (mu=20, length 10, dt=5e-4, seed 20261026) the recorded N=64/96/128 finals give 1-H = 6.3035e-2, 5.7856e-5, 1.905e-6; Z3 = 0.52823, 0.17207, 0.07324; force_rms = 3.9884e-2, 1.4947e-2, 6.5782e-3; max_bond = 1.17625, 0.41818, 0.30626. examples/hopfion_resolution_convergence.rs fits each against N (two identical processes): 1-H as roughly N^-15.16 (R^2=0.990 but not a power law; pairwise -17.25 and -11.87, i.e. faster than geometric tails), Z3 as N^-2.845 (R^2=0.9996, pairwise -2.77 and -2.97), force_rms as N^-2.588 (R^2=0.998, pairwise -2.42 and -2.85), and max_bond only near N^-1.98 (R^2=0.959, pairwise -2.55 and -1.08, saturating). The order spread is 13.2, so no single discretisation order governs the set. From the fitted powers the production thresholds need N=109 for force<=0.01 and N=99 for bond<=0.5, both met at N=128; the remaining N=128 failure is the Z3 order (0.073 < 0.5). Claim 15 stays UNVERIFIED; paper/unification_status.md and the claim-15 evidence cell record the convergence table. ADR-200.

## 2026-12-08 - Of the six rule values only the lepton amplitude and phase are sharply selected

The amplitude counterpart of the phase audit completes the discriminating-power table (examples/d3_amplitude_precision_audit.rs, two identical processes). Measured rho^2 = 0.999994, 1.244195, 1.662708 with sigma_rho2 = 2.05e-5, 6.19e-3, 2.20e-3 (relative precisions 2.05e-5, 4.98e-3, 1.32e-3). Lepton: 1/1 is the unique denominator-200 rational inside 2 sigma (z=+0.29). Down: 5/4 is the lowest-denominator value inside 1 sigma (z=+0.94) but 10 rationals with denominator up to 50 are compatible (147 up to 200). Up: 5/3 sits at 1.80 sigma, outside 1 sigma; the lowest-denominator compatible value at 1 sigma is 93/56 (z=+0.91) and 69 rationals up to denominator 200 are compatible. The amplitude fit is chi^2 = 4.203 for 3 dof (p = 0.240). Together with the phase audit this says: of the six d=3 values only the lepton amplitude and the lepton phase are sharply selected; 5/4, 1/10, 5/3 and 2/39 are consistency checks at 0.9-1.8 sigma, and the up sector is the weak side of both halves. paper/unification_status.md records the table; ADR-201. No claim status or audit-manifest record changes.

## 2026-12-08 - PDG mass uncertainties replace the assumed spreads; the up sector is m_t-convention dependent

The z-scores and the discriminating-power table rested on assumed scheme spreads (30% on m_u, 0.12% on m_t, 4.7% on m_d). examples/d3_pdg_uncertainty_audit.rs propagates the published PDG-2024 relative uncertainties instead, symmetrised as sigma=(|+d|+|-d|)/2 and carried to M_Z because the shape observables are RGE-stable: u 0.1737, d 0.0696, s 0.0643, c 0.00361, b 0.00167, t 0.0110 (MS-bar 162.5 +2.1/-1.5 GeV). The propagated widths are sigma_rho2 = 2.05e-5, 1.48e-2, 2.08e-3 and sigma_delta = 8.41e-6, 4.46e-3, 3.71e-4 for lepton, down and up. The z-scores become (-0.31, +0.29, -0.39, +0.00, -1.90, +1.47) for (rho^2, delta) per sector: the six-value fit is chi^2 = 6.09 for 6 dof (p = 0.41), the amplitude fit chi^2 = 3.86/3 dof (p = 0.28) and the phase fit chi^2 = 2.23/3 dof (p = 0.53). The up sector's 1.80 sigma and 1.40 sigma move to 1.90 sigma and 1.47 sigma, so they survive at the PDG point but sit closer to the 2 sigma edge; bisecting the m_t width at the PDG m_u value puts |z_rho2| = 2 at a 1.01% m_t half-width, so a 0.12-0.3% m_t uncertainty (as previously assumed) would give 3.1-4.6 sigma instead. The down sector relaxes (0.94 -> 0.39 sigma amplitude, 1.78% -> 4.5% phase precision) and its 5/4 now has 21 compatible rationals at 1 sigma within denominator 50 (362 within 200), while 1/10 has 7 (111 within 200). The lepton results are unchanged. examples/d3_mass_prediction.rs and the two precision audits now carry the PDG widths; this supersedes the assumed-spread numbers in the two earlier 2026-12-08 entries without changing any claim status. ADR-202.

## 2026-12-08 - The d=3 agreement holds for every sourced uncertainty set, but only the lepton values are selected

The repository already records Huang-Zhou-propagated widths (A^2 = 2.00000 +/- 0.00010, 2.48999 +/- 0.04005, 3.32550 +/- 0.00830 in src/amplitude_seesaw.rs; delta_down = 0.0999 +/- 0.0060 and delta_up = 0.0518 +/- 0.0008 in src/fibonacci_phase.rs) that are 1.7-3.5 times larger than the PDG-2 GeV propagation. examples/d3_pdg_uncertainty_audit.rs now carries three sets side by side. Deviations z(rho^2, delta): assumed (-0.31, +0.29, -0.94, +0.01, -1.80, +1.40), PDG (-0.31, +0.29, -0.39, +0.00, -1.90, +1.47), recorded Huang-Zhou (-0.31, +0.29, -0.15, +0.00, -0.48, +0.68). Six-value chi^2 = 6.226, 6.105 and 0.887 for 6 dof (p = 0.400, 0.410 and 0.989): all six values are consistent under every set, and the Huang-Zhou widths are conservative enough that the fit is almost perfect. The discriminating power falls as the width grows: compatible rationals at 1 sigma within denominator 50 are 10/21/65 for the down amplitude, 0/0/9 for the up amplitude, 1/7/9 for the down phase and 0/0/1 for the up phase (assumed/PDG/Huang-Zhou), reproducing the separate precision audits for the first two columns. The lepton amplitude and phase stay unique in every set. The up amplitude reaches 2 sigma only if the m_t half-width falls below 1.01%, which the MS-bar value (1.1%) does not. paper/unification_status.md records the three-set table; ADR-203. No claim status or audit-manifest record changes.

## 2026-12-08 - The recorded Huang-Zhou widths need the A^2=2*rho^2 halving, and are a conservative envelope rather than a reproduction

The three-set table used the recorded Huang-Zhou widths sigma(A^2) = [1.0e-4, 4.005e-2, 8.30e-3] directly as sigma(rho^2). Their generating script (scratch/index_uncertainty.py) is absent, so examples/d3_hz_width_provenance.rs re-derives what they imply. First, A = sqrt(6(Q-1/3)) = sqrt2 rho (src/mass_convention.rs::amplitude), so sigma(A^2) = 2 sigma(rho^2) and the amplitude widths must be halved. Second, for independent per-mass errors the pair (sigma_rho2, sigma_delta) is a weighted average of the per-mass ratios |c_ri/c_di|, so it must lie between their extremes: down [3.275, 5.140], up [5.101, 5.771]. The raw recorded ratios are 6.675 and 10.375, infeasible for any independent-error model; after the halving they are 3.337 and 5.188, feasible. The factor-2 reading is therefore forced by an internal consistency test, not assumed. The converted widths are 1.35x (down) and 2.0-2.2x (up) the PDG-2024 propagation, so they cannot be reproduced from the published inputs and are recorded as a conservative envelope whose provenance is missing. Re-running examples/d3_pdg_uncertainty_audit.rs with the halved row gives z = (-0.13, +0.29, -0.29, +0.00, -0.95, +0.68) for the Huang-Zhou set, chi^2 = 1.554 for 6 dof (p = 0.956), and compatible-rational counts at 1 sigma within denominator 50 of 32 (down amplitude), 4 (up amplitude), 9 (down phase) and 1 (up phase). The assumed and PDG rows are unchanged (chi^2 6.226 and 6.105; counts 10/0/1/0 and 21/0/7/0), so the robustness conclusion stands on two reproducible sets plus one envelope. paper/unification_status.md is corrected; ADR-204. No claim status or audit-manifest record changes.

## 2026-12-08 - A fourth grid point (N=144) confirms the Z3 resolution law

The three-point Z3 law (N=64/96/128, p=-2.845, extrapolated Z3(256)=0.0103) was tested with a fourth point. examples/hopfion_n160_rerun.rs was written first (N=160=5*32, radix-5 FFT validated against a naive twiddle DFT to 1.4e-14, analytic-field Hopf 1.000000002); its first 500-step chunk took 1275 s, over the 900 s G-003 cap, with every metric finite (H=0.999999997, Z3=0.006269172). Release was no faster than dev (108.5 s vs 109.7 s smoke), so the limit is memory bandwidth, not the compiler. The documented fallback was taken: examples/hopfion_n144_rerun.rs (N=144=3^2*2^4, ten 300-step chunks = t 0.15 per chunk, mu=20, L=10, dt=5e-4, seed 20261026, native spectral Hopf, 288^3 upsampling omitted for memory). Two identical chains ran; all ten chunk rows are bit-identical except elapsed_s (378-522 s per chunk, inside the cap). At t=1.5: H=0.999999461, Z3=0.051497912, force_rms=0.004659748, max_bond=0.272551577, chunk_drift=0.006209180; H, force, bond and drift pass and Z3 fails, the same pattern as N=128. examples/hopfion_z3_resolution_refit.rs gives a four-point fit Z3 ~ N^-2.8708 with R^2=0.999628 (three-point -2.8450), pairwise exponents -2.7662, -2.9694 and -2.9897 (steepening), and a three-point prediction of Z3(144)=0.053079162 against the observed 0.051497912, a -2.98% miss. The extrapolation moves to 0.010013 at N=256 and 0.001369 at N=512. The fourth point therefore confirms the absence of a continuum limit rather than rescuing it. One reporting bug: the chunk row printed t=chunk*0.5, copied from the N=128 driver whose chunks are 1000 steps; at 300 steps the advance is 0.15, so chunk 10 is t=1.5 and the row times were relabelled. paper/unification_status.md and the claim-15 evidence cell record the result; ADR-205. No claim status or audit-manifest record changes.

## 2026-12-08 - The Z3 resolution law is not an estimator artifact: a scale-split control

`simulation::z3_order` averages the cubic invariant (a+ib)^3/|a+ib|^3 over sites, so for a fixed physical configuration sampled on a finer grid it could report less order purely by resolving more short-wavelength structure. That alternative was never excluded. examples/z3_scale_split.rs measures the same invariant after block-averaging the (a,b) components on fixed physical scales ell = b*L/N, using the production relaxation (mu=20, K=kappa=1, dt=5e-4, fixed vacuum faces), and reproduces the native anchors exactly: 0.528225821 at N=64 and 0.172071489 at N=96. Results at t=1.5: N=64 native 0.528225821, block2 (ell=0.3125) 0.525391498, block4 (ell=0.6250) 0.515268457; N=96 native 0.172071489, block3 (ell=0.3125) 0.170948527, block6 (ell=0.6250) 0.167709969. Coarse-graining changes Z3 by under 3% at both grids, so the estimator is not resolving lattice noise. At the same ell the order still drops by 3.073 (ell=0.3125) and 3.072 (ell=0.625) between the grids, matching the native ratio 3.070 (pairwise exponent 2.769). The resolution dependence is therefore a property of the field at scales up to 6% of the box, not of the measurement, and the four-point law stands with the estimator-artifact explanation excluded. The claim-15 evidence cell and paper/unification_status.md record the control; ADR-206. No claim status or audit-manifest record changes.

## 2026-12-08 - A Kabbalah-motif seed creates a resolution-stable Z3 core, with no bulk effect

Following the user's direction to run simulations based on the Kabbalah analogies, examples/tzimtzum_seed.rs maps the Lurianic picture onto an initial condition for the FN+Z3 dynamics: a central void r<1.5 with the transverse order parameter suppressed (tzimtzum), a phase-carrying residue shell 1.5<=r<2.0 (reshimu), and an axial tube rho_z<0.5 (kav). The mapping is a heuristic about shape, stated as such; it supplies no numbers. Production dynamics (mu=20, K=kappa=1, dt=5e-4, 3000 steps to t=1.5, fixed faces). Region-resolved order parameter and rho^2. Results at t=1.5: N=64 seeded z3_all=0.52809 z3_core=1.00000 z3_void=0.99952 z3_shell=0.91015 z3_out=0.52183, control z3_all=0.52823 z3_core=0.31592; N=96 seeded z3_all=0.17020 z3_core=1.000000000 z3_void=0.99974 z3_shell=0.91959 z3_out=0.15996, control z3_all=0.17207 z3_core=0.12126. The seeded core is resolution-independent while the control's core decays (0.31592 -> 0.12126) like the bulk, so the seed creates a genuinely resolution-stable phase-coherent core that the dynamics does not produce on its own; the twist variant (residue phase rotating once along z) still reaches 0.95619 at N=64, so the alignment is not purely inherited. It changes no bulk quantity (z3_all within 2% of control), and at t=6 the unseeded field orders to 0.97074 against 0.97850 for the seeded one, so the apparent late-time "tikkun" is ordinary N=64 evolution (N=96 gives 0.599 at t=6). The core is a weakly magnetised domain (rho^2 core 0.090 vs 0.596 in the control) bounded by a phase wall (max_bond 2.0), not a soliton. paper/tzimtzum_seed_test.md records the mapping, the seed, all six runs and the verdict; ADR-207. This is exploratory: no claim is promoted and no audit-manifest record is added.

## 2026-12-08 - The firmament motif succeeds as a phase membrane and fails as a density membrane

Following the further reading of Genesis 1:6-8 and Job 38:8-11 (the *raqia* is a sheet beaten out under tension, an interface; the sea is confined by doors and bars), examples/raqia_interface.rs tests whether the FN+Z3 energy can hold an amplitude interface as well as a phase interface. The potential `mu rho^2 (1 - cos 3 phi)` vanishes for every `rho` at `phi = 0 (mod 2pi/3)`, so `rho` is a flat direction and an amplitude step should equalise while a phase wall is stable. Two 1-D profiles in a 48^3 box (uniform in y,z; mu=20, K=kappa=1, dt=5e-4, 2000 steps to t=1) with the 10-90% width and the level contrast at the mid-slice. Amplitude variant (rho 0.9 -> 0.3): levels move 0.300018 -> 0.334420 and 0.899992 -> 0.883589, contrast 0.599974 -> 0.549169 (-8.5% in t=1) and still falling; the width shrinks only because the levels converge, the signature of a decaying step. Phase variant (phi 0 -> 2pi/3 at rho=0.8): levels stay at the vacua (0.000023/2.094373 -> 0.022465/2.071930, a near-uniform rotation of both), contrast preserved, width 0.613570 -> 0.358044 converging to the equilibrium wall. So in this energy the firmament can separate two phases of one order parameter, not two densities; a literal density membrane would require a rho-potential, which would also change the vacuum and Z3 sector. paper/firmament_interface_test.md records the method, the four series and the verdict; ADR-208. Exploratory: no claim promoted.

## 2026-12-08 - The vessel potential does not fix the Z3 decay: the flat amplitude was not the defect

Pre-registered before the runs (task fluid-vessel-potential): add a potential in the amplitude `rho^2 = a^2+b^2` to the FN+Z3 energy and test whether (a) a density interface becomes a stable membrane and (b) the bulk Z3 order becomes resolution-stable. Success criteria: wall contrast decay < 2%, and `Z3(96)/Z3(64) > 0.6`. examples/vessel_potential.rs adds the analytic force of `V_rho` on top of `force_field`: mode `anchor` `(lambda/4)(rho^2-0.8^2)^2` and mode `double` `(lambda/4)(rho^2-0.81)^2(rho^2-0.09)^2`, lambda=20, production dynamics, fixed faces. Bulk, anchor, analytic seed, 3000 steps: N=64 Z3=0.4711, N=96 Z3=0.1542, ratio 0.327, against the standard control 0.5282/0.1721 = 0.326. **The hypothesis is falsified**: anchoring the amplitude reproduces the resolution ratio to three digits, far below 0.6, so the N^-2.87 decay is in the phase dynamics, not an effect of the flat rho direction. Wall, double, N=48: levels 0.3000/0.9000 -> 0.3937/0.8033, contrast 0.6000 -> 0.4096 (-31.7%, seven times the flat case) and width 0.614 -> 0.985 still growing at t=1; the 10-90% metric mixes wall broadening with the finite-box interpolation next to the fixed ends, so the wall test is inconclusive rather than a refutation. paper/vessel_potential_test.md records the pre-registration, both data sets and the verdict; ADR-209. Exploratory: no claim promoted.

## 2026-12-08 - The Z3 decay is not a defect gas; it is a global phase arrangement

Pre-registered (task fluid-z3-defect-scaling): after the vessel test ruled out the flat amplitude, decide between a defect gas and a finite-box effect. examples/phase_defects.rs relaxes the analytic seed to t=1.5 (mu=20, K=kappa=1, dt=5e-4, L=10, fixed faces) and measures Z3, the vortex-line density (interior plaquettes with non-zero 2pi/3 winding) and the 3phi correlation length in the same run. N=64: Z3=0.528225821, 130 defects in 680,943 plaquettes (density 1.909e-4), xi=5.91, C(0.5)=0.9478, C(1.0)=0.8898. N=96: Z3=0.172071489, 186 defects in 2,413,071 plaquettes (density 7.708e-5), xi=6.59, C(0.5)=0.9657, C(1.0)=0.9130. The Z3 anchors are reproduced exactly. Results: the defect density falls 2.5x while Z3 falls 3.1x, and the local 3phi correlation rises with N, so the decay is neither a proliferating vortex gas nor local decorrelation; xi is box-saturated (xi~6 with L=10 and fits only to r<=2.5) and is a lower bound. The remaining carrier is a large-scale phase twist: for a uniform gradient, Z3=|sinc(Theta/2)| inverts to Theta~3.76 rad at N=64 and 5.74 rad at N=96, a testable growth. The correlation metric was blind to Z3 walls by construction (cos 3(Delta phi) is invariant under phi -> phi + 2pi/3). Next test: the low-k spectrum of e^{i3phi} and one larger box at fixed N. paper/z3_defect_scaling_test.md records the method, data, outcome and caveats; ADR-210. Exploratory: no claim promoted.

## 2026-12-08 - The Z3 decay is not a global twist either: no mode is singled out

The defect-scaling run left a global-twist hypothesis with a numerical prediction. examples/phase_defects.rs was extended with the mean wrapped gradient of `3 phi` (total twist `Theta = grad*L`, immune to `2pi/3` jumps) and the first four Fourier amplitudes of `rho^2 e^{i3phi}`. N=64: Theta_x=1.3151, A0=0.5282, A1=0.3165, A2=0.0349, A3=0.0224. N=96: Theta_x=1.2795, A0=0.1721, A1=0.1000, A2=0.0075, A3=0.0074. The prediction is falsified: Theta is constant to 3% instead of growing 3.76->5.74 as the |sinc| inversion required. No spatial mode carries the loss either: A1 falls by 0.316, the same factor as A0 (0.326), and A1/A0 is constant (0.599 vs 0.581); A2 and A3 fall faster (0.21, 0.33), so the spectrum does not keep its shape. After four failed explanations (flat amplitude, vortex gas, local decorrelation, global twist) the decay is a uniform reduction of the phase contrast at every spatial mode, with no single mode, defect population or coherent ramp responsible. The sharp next question is the weight: Z3 is weighted by rho^2, so the unweighted mean and the rho^2-cos3phi correlation on the same runs would say whether the loss sits in the weighting or in the phase field. paper/z3_defect_scaling_test.md records the table and the falsification; ADR-211. Exploratory: no claim promoted.

## 2026-12-08 - The approved motif suite: boundaries innocent, no quench defects, and only Z3 is unstable

Three approved simulations were run (the two-phase dukhan model was excluded by user direction). (a) Boundary: periodic runs at N=64/96 give Z3=0.528235660/0.172072089 against the fixed-face 0.528225821/0.172071489, differences 9.8e-6 and 6.0e-7. The walls are innocent; the N^-2.87 law is intrinsic, and the decay has now survived every testable alternative (estimator, amplitude, vortex gas, decorrelation, twist, boundary). (b) Kun quench: bias -b rho^2 cos(3phi-psi), b=40, hash-noise IC. Design 1 (bias on during settle) gave identical results at tau=0/200/800 with zero defects, because a uniform bias pre-aligns the field and the switch is a Goldstone rotation; design 2 (bias off during settle, then ramped on) settled to order 0.637639 with zero 2pi/3 windings and ended at order 0.907187 with zero windings at every tau. The model shows no quench defect production, so there is no Kibble-Zurek power law here. (c) Vacua ladder: cos(n phi) with the exact analytic substitution F_base-F_pot(3)+F_pot(n); the n=3 control reproduces 0.528225821 exactly. Order at N=64 -> N=96: n=3 0.528226 -> 0.172071 (ratio 0.326), n=4 0.828794 -> 0.835341 (1.008), n=6 0.874045 -> 0.874718 (1.001), n=7 0.950581 -> 0.952150 (1.002), n=9 0.964561 -> 0.965221 (1.001). Only n=3 decays; the 3-6-9 hypothesis (multiples of three inherit the instability) is falsified, and the order rises monotonically with n. This is the first result isolating the threefold sector as dynamically special - and it makes the order fragile, not favoured. The mechanism is not identified; defect counts for n!=3 are not measured. paper/motif_sim_suite_test.md records everything; ADR-212. Exploratory: no claim promoted.

## 2026-12-09 - ES programme: first two experiments implemented; ES-07 exponent inconclusive

The esoteric cosmology programme was started as a separate module tree (`src/esoteric/`) with its own register, specifications, protocol and results format (`paper/esoteric_programme.md`). Two experiments are implemented with nulls, unit tests and runs. (1) ES-07 primordial waters: conserved Cahn-Hilliard on a periodic grid with a semi-implicit spectral scheme; mass conserved to 9.0e-17, free energy monotone 0.3144->0.0974, the linear-diffusion null suppressed by six orders (variance 1.3e-7 vs 0.69). The fitted growth exponent is 0.260 at N=128/L=100 and 0.2615 over a 5x longer window, but the controls move it: N=256 gives 0.2778, L=200 gives 0.2296, kappa=0.5 gives 0.2580. The programme's falsifier is therefore met and ES-07 is **inconclusive for the t^(1/3) law** in this implementation; the grid trend toward 1/3 is a hypothesis for N=512, not a result. (2) ES-05 dependent origination: label-propagation communities matched between samples by Jaccard overlap >= 0.5. At N=512, 5000 steps: static mean age 251 (= window/sample), random 2.78, degree-preserving swap 8.20, preferential model 9.00 (median 14 vs 1). Persistent communities exist (3.2x the random null), but the swap null is within 10% of the model, so the persistence is carried mostly by near-conserved degree, not by preferential attachment; classified **illustrative**. Eight unit tests pass (four per experiment). `paper/esoteric_results.md` records both results and the caveats; ADR-213. Exploratory: no claim about any tradition, no audit-manifest record.

## 2026-12-09 - ES programme: ES-01 and ES-11 implemented; the cycle exists but is fine-tuned

Two more esoteric experiments are implemented with tests, controls and runs. (1) ES-01 primordial potential: the spectral dimension from the graph-Laplacian heat kernel, `d_s = -2 dlnP/dlns`. The estimator recovers the lattice values (1-D ring 1.0241, 2-D torus 2.0483 at N=256), so it is calibrated before being applied to a relational graph; Erdos-Renyi (p=0.05) gives 2.7075, above 2 as expected for a small-world graph. The state space has no embedding; the only geometry is the Laplacian. (2) ES-11 cyclic creation: a closed FLRW toy with a scalar in a periodic potential and a negative-energy bounce term, integrated in second-order form so the bounce is regular. A first implementation had the wrong bounce coefficient (`B/3a^3` instead of `B/a^3`, a constraint drift of 5e-3); after the fix the constraint is conserved to 1.2e-10. The phase scan gives 3/12 bouncing, 5/12 with no valid start (H^2 < 0) and 4/12 numerical failures, and the clean phase (phi0 = 4.60) yields 6 bounces with a_min = 0.9813192629, identical at dt and dt/2, constraint 1.2e-10 -> 7.6e-12. The cycle is real and step-converged for that phase but not generic, so the "requires fine-tuning" falsifier is met; classified mathematical. paper/esoteric_results.md and the programme status table updated; ADR-214. Exploratory: no claim about any tradition.

## 2026-12-09 - ES-08 light/darkness calibrated to 0.02% on the Nagumo front speed

ES-08 implements the Nagumo reaction-diffusion equation `u_t = D u_xx + u(1-u)(u-a)` as the "separation of two stable phases". The travelling front speed is measured at -0.353465 against the analytic -0.353553 (relative error 0.02%), with the linear-diffusion null at -6e-6. The first measurement gave -0.376 at every resolution because the front was settled for only 0.2 time units while its shape relaxes on a timescale ~1/(1-2a)^2 ~ 4; the 6% gap was a transient, not discretisation. Two bugs were found and fixed on the way: `front_position` was finding the periodic seam (a falling crossing) instead of the front, and the 2-D "mixed state separates" test asserted coexistence where the non-conserved mean drives a global invasion. In two dimensions a half-box interface shows the stable phase invading the other. Classification: mathematical (standard RD; the front speed is the strongest quantitative control in the ES track). paper/esoteric_results.md and the programme status table updated; ADR-215. Exploratory: no claim about any tradition.

## 2026-12-09 - The Z3 contrast loss is in the phase field, not in the rho^2 weighting

A weighting control closes the last alternative explanation of the Z3 resolution decay. examples/z3_weighting_test.rs measures, in the same run, the weighted coherence (the recorded estimator), the unweighted coherence |sum e^{3i phi}|/N, the anti-aligned weight fraction and their ratio at t=1.5. N=64: z3_weighted=0.528225821, z3_unweighted=0.370992969, anti-aligned weight 0.188247, ratio 1.4238. N=96: z3_weighted=0.172071489, z3_unweighted=0.109626434, anti-aligned weight 0.391123, ratio 1.5696. The unweighted coherence decays by the same factor as the weighted one (0.296 vs 0.326), so the phase field itself broadens; the rho^2 weighting does not carry the loss - the weighted value is 1.42-1.57x the unweighted, i.e. the high-amplitude regions are more aligned, so the weighting partly masks the decay - and the anti-aligned weight fraction doubles. After six controls (estimator, flat amplitude, vortex gas, local decorrelation, global twist, boundary) the decay is a genuine broadening of the phase distribution. The claim-15 evidence cell and paper/unification_status.md record the control; the ES programme's survival report is also added to paper/esoteric_results.md. ADR-216. Exploratory: no claim promoted.

## 2026-12-09 - Z3 negative consolidated into a closure note with reopening conditions

paper/z3_negative_closure.md consolidates the claim-15 resolution study: the four-point law (p=-2.8708, R^2=0.9996, extrapolations 0.0100 at N=256 and 0.0014 at N=512), the six controls that failed to explain it (estimator <3%, amplitude ratio 0.327 vs 0.326, defect density falling 2.5x, C(1.0) rising, Theta constant, boundary 1e-5/1e-6, unweighted decay 0.296 vs 0.326 with the weighting masking it), the surviving statement (a uniform broadening of the 3phi distribution at fixed time, with the rho^2 weighting selecting the more coherent regions), and four specific mechanisms that would reopen it: a conserved phase charge, a topological order parameter, a box-size scan at fixed resolution, and a different seed class. Claim 15 remains UNVERIFIED for a precise reason: the order parameter is absent in the continuum limit under every control while the topology estimator converges. ADR-217. No claim or audit record changes.

## 2026-12-09 - ES programme: ES-10 log-gas and ES-04 percolation calibrated

Two more esoteric experiments are implemented, both with analytic controls. (1) ES-10 cosmic measure: a one-dimensional log-gas `E = sum x^2/2 - sum log|x_i-x_j|` under gradient descent; the equilibrium is the Wigner semicircle. Measured variance/N = 0.498575 against the analytic 0.5 (0.3%), and max|x|/sqrt(2N) = 0.9789 (support 2% inside the ideal radius from finite-N and softening); the energy falls from 62330.03 to -152701.53. (2) ES-04 vessel fragmentation: an Erdos-Renyi network (mean degree 4) with random edge removal and repair. The giant component follows the analytic `S = 1 - exp(-c(1-f)S)` to a worst absolute difference of 0.0268 (at f = 0.70); 80% removal takes the giant from 0.982750 to 0.022250 and repair restores it exactly to 0.982750. Both are classified mathematical; the *mizan* and *shevirah/tikkun* readings are illustrative. The survival table in paper/esoteric_results.md now lists seven experiments. ADR-218. Exploratory: no claim about any tradition.

## 2026-12-09 - ES-09 cosmic command: rule 184 reproduces its fundamental diagram

ES-09 implements elementary cellular automaton rule 184 (a particle moves one cell right when empty) as the *kun* "generative command". The rule conserves the particle number and has the exact current J(rho) = min(rho, 1-rho); over rho = 0.1..0.9 at N=2000 the measured current matches the analytic curve to a worst absolute difference of 0.0175 (at rho = 0.3), the particle number is conserved exactly, and J(0.3) equals J(0.7) within 0.02. Three unit tests. Classification: mathematical (the rule and its diagram are standard; the *kun* reading is illustrative). The survival table and programme status in paper/esoteric_results.md list eight experiments. ADR-219. Exploratory: no claim about any tradition.

## 2026-12-09 - ES-02 emanation cascade: the multifractal estimator calibrated (with a stated caveat)

ES-02 implements the binomial multiplicative cascade (p=0.6, 14 levels, 16 384 leaf masses) as the "emanation" hierarchy of scales, with the exact spectrum tau(q) = -log2(p^q + (1-p)^q). Box counting at scale 2^-7 reproduces the analytic spectrum to 0.000000 across q in [-1.5, 3], and to 0.006278 with 5% multiplicative noise on the splits; tau(1)=0 and tau(0)=-1 to 0.01. Four unit tests. The note states the caveat plainly: for an exact cascade the estimator recovers the construction essentially by definition, so the experiment calibrates the estimator rather than testing a dynamical mechanism; the noisy variant is the non-trivial part. Classification: mathematical/estimator. The survival table and programme status now list nine experiments. ADR-220. Exploratory: no claim about any tradition.

## 2026-12-09 - ES-03 primordial contraction: the constraint forces a kink pair to 0.01%

ES-03 implements the 1-D phi^4 model with the total charge fixed at zero as the *tzimtzum* "contraction that makes room". The uniform vacuum has zero energy; the zero-mean state necessarily contains a kink-antikink pair, whose exact energy is 4 sqrt2 / 3 = 1.885618. At N=512, L=40 the relaxed wall energy is 1.885426, a relative error of -0.0102%, with mean 0.001953, vacuum energy 0, and a constraint cost of 1.885426. The first measurement was exactly twice the single-kink value 2 sqrt2 / 3: a zero-mean periodic field must have an even number of walls, so that factor was a box diagnostic, not a physics error. Three unit tests. Classification: mathematical. The survival table and programme status now list ten experiments. ADR-221. Exploratory: no claim about any tradition.

## 2026-12-09 - ES cross-tradition comparisons: one exact relation, four illustrative

paper/esoteric_cross_tradition.md answers ES-13..ES-17 from the ten implemented experiments. ES-13 (tzimtzum/contraction vs separation) is exact: the phi^4 kink and the Cahn-Hilliard interface are the same functional, with `E_CH = sqrt(kappa) * 4 sqrt2/3`, so a constraint and an instability produce the same object with one closed-form energy. ES-14 (emptiness/Ein Sof): both models produce measurable structure without a substrate, but none that is not implied by the construction. ES-15 (emanation/hierarchy): the cascade gives a compact spectrum, but a dynamical generation of a hierarchy is left open (ES-12). ES-16 (shevirah): both fragment, but percolation repair is exact only because the restoration rule is, while CH coarsening is irreversible. ES-17 (local rules/global order): rule 184 fixes a global current to 0.0175, the stronger case. The programme status table now marks the cross-tradition block compared. ADR-222. No claim about any tradition; no audit record changes.

## 2026-12-09 - Seed-class test closes the fourth reopening mechanism of the Z3 negative

The Z3 closure note (paper/z3_negative_closure.md) listed four mechanisms that could reopen the resolution negative; the fourth was a different seed class. examples/z3_seed_class.rs tests the base analytic Hopfion, its mirror (reflect) and a deterministic random transverse-phase seed (15% amplitude) at t=1.5 for N=64/96. The mirror gives 0.528225821/0.172071489, identical to the base by symmetry; the noise seed gives 0.522232256/0.170256878, a ratio of 0.3260 against the base 0.3258, with values within 1.1% at both grids. The decay is therefore universal across these seed classes and reopening mechanism 4 is closed; a wider seed family remains possible. The closure note's control table and reopening list, and the status note, record the result. ADR-223. Exploratory: no claim promoted.

## 2026-12-09 - Box-size scan at matched resolution: the Z3 negative survives a 2x box

examples/z3_seed_class.rs gained an optional box length and was run at N=192, L=20 (dx = 0.104), the same spacing as the recorded N=96, L=10 point, so the pair isolates box size from resolution. The doubled box gives Z3 = 0.192257395 against 0.172071489: +11.7%, an effective Z3 ~ L^0.16 over one doubling, versus the factor 3.07 lost per resolution step. Reopening mechanism 3 of the closure note is therefore closed for one doubling: the box is a ~10% systematic on the absolute value, not the cause of the decay, and extrapolating the measured slope to a 4x box (L=40, dx=0.104) would still give only 0.215. The closure note gains the matched-resolution table, a box-size row in the control table (nine controls), and a stated box systematic; the status note and the example's usage comment are updated. ADR-224. Exploratory: no claim promoted; claim 15 remains UNVERIFIED.


## 2026-12-09 - Z3 fifth point: the resolution law holds out of sample

The four-point Z3 law (p = -2.8708 over N = 64..144) was tested outside its fitted window. The prediction was registered in the task ledger before the run: Z3(192) = 0.022868 with an acceptance band of 0.017-0.029. The run (base analytic seed, N=192, L=10, dx=0.052, 3000 steps, t=1.5) gives Z3 = 0.021754580, a -4.87% miss, inside the band. The five-point fit is p = -2.9063 (R^2 = 0.9996), the pairwise exponents steepen monotonically (-2.766, -2.969, -2.990, -2.995), and the extrapolations to N=256/512 become 0.0096/0.0013, i.e. within 10% of the four-point values. The closure note gains the out-of-sample table, the five-point fit and an updated consequences paragraph; the status note carries the new exponents. ADR-225. Claim 15 remains UNVERIFIED, now with the decay law tested beyond its fit.


## 2026-12-09 - ES-06 emptiness: a KdV soliton as a pattern with no substrate, calibrated to 0.001%

ES-06 implements the KdV equation (u_t + u u_x + delta u_xxx = 0) as the Buddhist 'persistent pattern without substrate': the medium has no preferred rest state and small disturbances disperse, yet the one-soliton u = A sech^2(sqrt(A/12 delta)(x - (A/3)t)) persists with an exact speed-amplitude law. Spectral integration-factor RK4 at N=512, L=100, delta=1, A=1 gives measured speed 0.333338 against the exact A/3 = 0.333333 (ratio 1.000013), a profile error of 6e-6 of the amplitude, amplitude 0.999308 at t=20, mass drift -8.9e-16 and energy drift -1.1e-12; the width scales as sqrt(delta) (ratio 2.00 for delta = 4). The null is decisive: with the nonlinear term off, the same data disperses to 0.649 of its peak by t=40 while the soliton holds 0.999647. Five unit tests; ES-06 spec and status row added to the programme, which also loses a stale 'not started' row covering experiments that are implemented. Classification: mathematical. ADR-226. Exploratory: no claim about any tradition.


## 2026-12-09 - ES-12 seven-level emergence: the ascent is collective, not graded

ES-12 implements seven identical Kuramoto layers in a chain (K within a layer, gamma between neighbours, no per-level parameters) as the seven-heavens / seven-sefirot ladder. The single-layer curve follows the exact self-consistent mean-field solution: r(K=2) = 0.741 against 0.715 and r(K=4) = 0.971 against 0.964, with the exact threshold sqrt(8/pi) = 1.5958. Using the near-threshold formula sqrt(1-Kc/K) instead would have been 20% low at K=4 and made a correct simulation look wrong. The ascent is collective rather than a graded ladder: at K=0.5 an isolated layer is incoherent (0.115) while the chain interior reaches 0.451, and the crossing scan puts the interior at K=0.8 and the ends at 1.1 against an isolated 1.596, so the only level structure is an edge correction. A prediction that repulsive coupling would invert that edge order failed and is recorded as failed: the two end means (0.228) equal the interior's (0.228), and what the sign changes is total coherence (0.233 against 0.372). Four unit tests; ES-12 spec and status row added, ES-15 in the cross-tradition note sharpened. Classification: mathematical. ADR-227. Exploratory: no claim about any tradition.


## 2026-12-09 - Z3 closure note: three of the four reopening mechanisms now settled

paper/z3_negative_closure.md is consolidated against the data already recorded. Reopening mechanism 2 (a different order parameter) is partly settled: the Hopf estimator is exactly such a measure and is resolution-stable (0.937, 0.99994, 0.999998 at N=64/96/128), but it is a quantized charge, so its stability is that of a defect count rather than a coexistence signal; the non-quantized measure that exists, the 2pi/3 plaquette-winding density, falls 1.909e-4 -> 7.708e-5 with resolution just as Z3 does, so it tracks the decay instead of escaping it. The untested remainder is the linking number of the phase field's preimage loops. With the seed class closed, the box size closed for a doubling, and mechanism 2 partly settled, the only genuinely open reopening path is a dynamics with a conserved phase charge; the consequences paragraph and the status note now say so. ADR-228. No claim promoted.


## 2026-12-09 - ES-07: the interface-resolution repair fails, and the cost of measuring 1/3 becomes explicit

ES-07's growth exponent was inconclusive at 0.260-0.278 and moved with N and L. The proposed cheap repair was to thicken the interface (kappa = 4, then 16, at N=128 L=100, 30000 steps, with a late-window fit added to the example) so that it is resolved (3.6 and 7.2 cells instead of ~1.8). The repair fails: the exponent is 0.221 (late 0.2655) at kappa=4 and 0.127 (late 0.2170) at kappa=16, both below the kappa=1 value. The mechanism is visible in the final domain size: a thicker interface coarsens more slowly in absolute terms, so the same box saturates sooner (L reaches 50 in a box of 100 at kappa=16, two domains). Interface resolution and box capacity trade against each other at fixed N, which also explains the earlier N=256 improvement. The requirement is therefore a bound rather than a fit: about 8-10 domains with a >=4-cell interface throughout the window, i.e. N ~ 700-1000 in two dimensions, which costs about 20 hours per run at the measured 36 ms/step and N^2 scaling. The ES-07 verdict and survival row now say this, with the measured cost. ADR-229. Exploratory: no claim about any tradition.


## 2026-12-09 - ES programme: textual scholarship added, and it supports the no-modern-physics rule

The programme's literature section cited only physics; it had no scholarly sources for the texts themselves. Searching the online editions and the secondary literature added section 3 (textual scholarship per tradition, physics literature, emanation note, sources consulted) and a caveat under the register. The findings constrain the track rather than flattering it: the raqia of Gen 1:6-8 is a solid dome in the standard ancient-Near-Eastern reading (Routledge, Tyndale Bulletin 61, 2010, on tohu wabohu); the Qur'anic mizan of 55:7 is glossed by al-Zajjaj and al-Tabari as justice, not a variational principle; ratq/fatq in 21:30 is a broad lexical pair meaning closure and opening, not a cosmogonic process ("From Ratq to Fatq", 2025); and the popular 51:47 = expanding universe reading is rejected by traditional authorities, e.g. Mufti Ebrahim Salejee: "This verse does not speak about expanding... many modernists have transformed the book of Allah into a science book". Scholem's Major Trends and Kaplan's four recensions of Sefer Yetzirah, Garfield's Mulamadhyamakakarika, and Gruenwald on the seven-heaven tradition fill in the rest. The physics list gains Bray (Adv. Phys. 43, 1994), Garcke (2003), the 1994 large-scale 2-D Cahn-Hilliard simulations, Zabusky-Kruskal and Kuramoto. Consequence recorded: every physics reading in the programme is a construction imposed on the text, so the rule is the position the sources support, not modesty. ADR-230. No result changes.


## 2026-12-09 - ES programme: primary texts quoted and verified, with the translation variance exposed

Section 3.1 of paper/esoteric_programme.md now quotes the primary loci rather than only citing them: Q 21:30, 55:7-9, 41:11, 67:3, 71:15 and 51:47 in Saheeh International, and Gen 1:2 in the World English Bible, all retrieved through the alquran.cloud and bible-api.com services on 2026-12-09. The quotations make a point the bare citations could not: Q 51:47 is rendered 'expander' by Saheeh International while other translations give 'bountiful' or 'with power', so the expanding-universe claim rests on the chosen rendering, which is why the traditional authority quoted in 3.2 rejects it; and ratqan becomes 'a joined entity' here and 'closed/joined' in the lexical study. A programme quarrying these verses for physics would be selecting translations to fit the model, which is the failure mode the section exists to block. Sefer Yetzirah and the Mulamadhyamakakarika are cited only through secondary works because the online editions were blocked, and that limit is recorded. Sections renumbered 3.1-3.5 and cross-references updated. ADR-231. No result changes.


## 2026-12-09 - ES programme: Hindu sources added, and the NasadIya hymn states its own limit

The register had four traditions and no Hinduism, although ES-11 (cyclic creation) and ES-07 (primordial waters) already used Vedic motifs without a source. A fifth row now covers Rgveda 10.129 (Nasadiya), 10.90 (Purusha), 10.121 (Hiranyagarbha), Chandogya 3.14/6.8, Brihadaranyaka 2.3, Taittiriya 2.1, the Samkhya Karika and Vishnu Purana 1.3, with the caution that brahman is not a field, rta is not a conservation law and a kalpa is not a bounce solution. Section 3.1 quotes the texts: 10.129.1-3 and .6 in Griffith (1889-97), the closing clause of .7 (so anga veda yadi va na veda, 'he verily knows it, or perhaps he knows not'), 10.90.1, Chandogya 6.8.7 (Muller, SBE I) and Brihadaranyaka 2.3.6 (neti neti). Section 3.2 adds Larson on Samkhya, Brereton and Jamison and Doniger on the Rgveda, and the Puranic chronology (kalpa = 4.32 billion years, 1000 yuga cycles). The sharpest point is textual: 10.129 ends by admitting the account may not be known, so quoting verses 1-3 as a cosmology while dropping 6-7 is precisely the operation the section exists to expose. Section 3.4 now names the Taittiriya and Samkhya hierarchies alongside the sefirotic chain. ADR-232. No result changes.


## 2026-12-09 - ES programme: Zoroastrian sources added, with the Gathas' interrogative form

A sixth register row covers Zoroastrianism: the Gathas (Yasna 30, 44, 45), the Younger Avesta, the Bundahishn and the Denkard, with concepts asha/druj, the two primal spirits, the seven Amesha Spentas, zurvan, the 12,000-year scheme and Frashokereti. Section 3.1 quotes Yasna 30.3 (the twin spirits 'in thought and in word, in action... the good and the bad'), 30.4 (the two together creating life and death), 44.3 ('This I ask Thee. Tell me truly, Lord') and 44.5 ('Which craftsman created the luminous bodies and the dark spaces?') in Insler's translation, plus the Pahlavi 12,000-year scheme as a scheme rather than a quotation. Scholarship rows record that the twin spirits are two ethical choices rather than two fields, that Yasna 44 is a list of questions, and that the elaborate cosmogony is Pahlavi and centuries later than the Gathas; the Amesha Spentas are counted six with Ahura Mazda as seventh or as seven, the same one-and-seven ambiguity as the sefirot. A new subsection 3.2b lists what the material would suggest and states plainly that none of it is implemented, and the consequence paragraph now notes that asha, rta and mizan are all order-versus-disorder principles, a comparative textual point rather than a physical one. Cautions extended (asha is not a potential, the Amesha Spentas are not layers, zurvan is not a time coordinate). ADR-233. No result changes.


## 2026-12-09 - ES programme: Mesopotamian, Greek and kalam sources, and the two that matter for modelling

Three register rows were added after reading the texts the last note recommended. (1) Mesopotamia: Enuma elis IV-VI, Atrahasis, Eridu Genesis - Tiamat split, the firmament as her half, the Deep. The verified line is IV.137-140 in King's 1902 translation: 'He split her up like a flat fish into two halves; One half of her he stablished as a covering for heaven... And bade them not to let her waters come forth'. That gives Genesis' raqia its background, so the dome is a demythologised partition rather than a phase boundary - a corrective, recorded in the consequence paragraph. (2) Greek philosophy: Hesiod's Theogony, Anaximander's apeiron producing opposites by separation, Empedocles' four roots with Love and Strife, atomists' atoms and void, Plato's Timaeus (49a: 'a third kind is required, which I shall call the receptacle or nurse of generation'; 'a universal nature out of which all things are made, and which is like none of them'), and the Stoic ekpyrosis with its exact recurrence. (3) Islamic kalam: atoms and accidents with occasionalism (SEP: 'an occasionalist worldview that reserved causal agency for God alone'; Wolfson; al-Ghazali's seventeenth discussion), where no state persists between moments. Section 3.2b now records that two of these are genuinely new and simulable - the chora (a field carrying relations but no substance) and kalam atomism (a lattice resampled each step, with the autocorrelation decay as its control) - and that the Enuma elis partition is a variant of ES-07/ES-04 with mass conservation as its control. Cautions extended (chora is not a mesh, the apeiron is not a field, kalam atoms are not lattice sites). ADR-234. No result changes.


## 2026-12-09 - Simulation plan written, ordered shortest to longest, and not started

paper/simulation_plan.md orders every candidate run by total time to a result and states the basis for each estimate (Z3 scales as N^3 from the measured 10-12 min at N=96 and 57-115 min at N=192; the 2-D Cahn-Hilliard harness runs at 36 ms/step at N=128 and scales as N^2). Band A (under 5 min): ES regression, ES-18 kalam re-creation (about 1 h to build, 2 min to run), ES-02 at 18 levels, ES-09 at N=8192, ES-12 with 15 layers. Band B (5-60 min): ES-06 at N=1024, ES-10 at N=800, ES-04 near threshold at N=20000, ES-01 ensembles, ES-03 with a non-zero mean charge, the ES-11 bounce boundary, ES-05 at 10^4 nodes, Z3(t) at N=96, Z3 at N=160 (predicted 0.0378 from the five-point fit). Band C (1-2 h): the preimage-linking estimator and ES-07 at N=256 L=200. Band D (2-8 h): the conserved-charge scan and Z3 at N=256 (predicted 0.0096). Band E (over 8 h): ES-07 at N=1024 and Hopfion production at N=256. The plan records what each band would change, why three obvious runs are deliberately excluded, and that nothing in Bands C-E should start without authorisation. No simulation was started. ADR-235.


## 2026-12-12 - N=160 closes the resolved-window test: ordering time and window hit, saturation amplitude at the band edge after a reciprocal correction

The pre-registered N=160 run finished all 60 chunks to t=30. `Z3` crosses 0.5 at `t_ord = 22.054` against the registered 22.0 (band [20,24]), and `max_bond` at t=30 is 0.383393 with no 0.5 crossing inside the window (registered 37-44): both HIT. The saturation amplitude is a correction. The first-39-point fit gives `A = 1.00022` as `A * Z3_160 = Z3_128(0.512t)`, i.e. `Z3_160 = 0.999780 * Z3_128(0.512t)`; the pre-registered formula wrote `A` on the wrong side, overpredicting by `A^2 = 1.00044`. Against the written 0.6314, `Z3(30) = 0.630932` is -0.0741%; against the internally consistent 0.631122 it is -0.0301%, at the edge of the 0.03% band. The written-law late residuals are chunks 40-60 RMS 0.0672% / max 0.0745% and saturation RMS 0.0726% / max 0.0745%; with the corrected amplitude they are RMS 0.0237% / max 0.0305% and RMS 0.0287% / max 0.0305%, so the amplitude is stable at 0.02-0.03% with a small real late drift (~0.023%). A free log-space fit gives gamma=2.994, amplitude 0.998518, RMS 0.0061% / max 0.0254%. The first 0.6 crossing is 27.934 (registered 27.7), and the t=30 exponent is -1.452 (registered -1.448). The low-passed final checkpoint gives `H = 1.000000` at kc=4..64 (full band 0.995327). At fixed L=10 the `t/N^3` collapse is cell count, not physical volume: the fixed-time N=160/N=128 gap is 47.7-48.7%, meeting S1's >10% continuum kill. `t_ord(256) = 90.3` and the [85,95] band are unchanged and untested; claim 15 stays UNVERIFIED (one process). ADR-297.

## 2026-12-12 - H2 and H4: a single perturbation does not fit; the ES-19 rate law is a tau artifact

H2: a single perturbation gives `eps=+0.0486` with RMS residual 0.109 vs the universal-r 0.1115, so one `eps`/angle set is excluded (the mixing is sector-specific). H4: in `tau=t(10/N)^3` the ES-19 rate rises `226.7` (N=48) -> `2238.4` (N=128), ~N^2.3, instead of falling as `N^-2.76`; the rate law is a coordinate artifact and only `A=1.30-1.35` survives. ADR-321.

## 2026-12-12 - The corrected quench to t=20 matches the old curve; the vacua are symmetric

Extending the isotropic-generator quench to t=20: `Z3w=0.8867` (old 0.8867), wall `0.6290` (old 0.6308), weighted vacua `0.3378/0.3312/0.3310` (old biased `0.3594/0.3299/0.3107`). The residual asymmetry is 0.6% vs the old 8%; `Z3w`/wall are generator-independent. ADR-320.

## 2026-12-12 - The corrected-generator long quench stays Z3-symmetric; the old vacuum columns are retracted

Extending the isotropic-generator quench to t=9.6: `Z3w=0.7982` (old 0.7977), wall `0.6394` (old 0.6412), weighted vacua `0.3354/0.3316/0.3330` (old `0.3483/0.3321/0.3195`), unweighted `0.3348/0.3317/0.3335`. The vacua stay ~1/3 at every checkpoint; the residual asymmetry is 0.6% vs the old 8.7%. The old vacuum columns are retracted as generator-biased; the `Z3w`/wall/`xi` results stand. ADR-319.

## 2026-12-12 - The vacuum-0 excess is a random-field generator artifact; the initial texture is frozen

The t=0 random field already has `0.3554/0.3248/0.3199` and wall `0.665 ~ 2/3`: the vacuum-0 excess is seeded, not dynamical. Independent uniform `[-1,1]` components give an azimuth biased to the square diagonals, and the vacuum-0 bin captures two diagonal peaks. An isotropic Gaussian direction (Box-Muller) gives `0.3338/0.3322/0.3340` at t=0, and a fresh quench stays `0.3340/0.3318/0.3342` through t=1.8 with the same `Z3w=0.366` and wall `0.648`. The dynamics is Z3-symmetric. The smooth analytic seed reaches `Z3w=0.9945` at t=9.6 with the wall pinned at `0.032`. ADR-318.

## 2026-12-12 - The ordering curve, label texture and vacuum-0 excess are seed-independent

Extending seed 2 to t=9.6: `Z3w=0.7982` (seed 1 0.7977), weighted wall 0.2707 (0.2722), `Z3u=0.6513` (0.6520), label wall 0.6392 (0.6412), `xi=0.63`, vacua `0.3460/0.3359/0.3181` (seed 1 `0.3483/0.3321/0.3195`). Both seeds order `vac0 > vac1 > vac2`; ADR-318 later traced this to the random-field generator, not the lattice. ADR-317, corrected by ADR-318.

## 2026-12-12 - The fixed-generator seed 2 matches seed 1; the smooth seed reaches Z3w=0.9956

Seed 2 (isotropic generator) at t=1.8: `Z3w=0.3675` (seed 1 0.3664), wall `0.6476` (0.6479), weighted vacua `0.3352/0.3330/0.3318`; the texture and ordering are seed-independent and the vacua symmetric. The smooth analytic seed extended to t=10.8: `Z3w 0.9945 -> 0.9956`, wall pinned at `0.0320`, weighted vacua `0.3328/0.3337/0.3335`. ADR-322.

## 2026-12-12 - The random texture sits ~60-70x above the smooth texture in energy density

Exact per-site energy density (E2+E4+potential, mu=20, k=kappa=1): the analytic seed at t=9.6 is 1.30e-3 (E2 1.16e-3), the quench 9.53e-2 (E2 8.22e-2), 73x higher and dominated by the gradient term. At t=20.1 the quench is 7.42e-2 (59x the analytic t=10.8); the quench energy fell from 1.48e-1 at t=1.8, a factor 2, without coarsening. The smooth state is a deep basin; the random texture is a high-energy lattice-scale state that relaxes slowly. ADR-323.

## 2026-12-12 - The Z3 sector is closed and separate from the ratio sector

The corrected Z3 sector is Z3-symmetric (vacua 1/3 to 0.6%), seed/N-independent, with Z3w=0.887 at t=20.1 (quench) and 0.996 (analytic t=10.8). The texture is frozen (wall 0.63-0.65 quench, 0.032 analytic; components 3-4; label correlation 2-3 vs 8-10 cells). The energy density gap is 60-73x, E2-dominated, relaxing a factor 2 over t=20. The gap has no relation to the sector Q values or circulant shapes: the texture is a hidden-sector scale, not the mass generator. This supports H5 and sharpens H1. ADR-324.

## 2026-12-12 - The N=112 fixed-generator texture is lattice-scale and symmetric

The fixed-generator N=112 field at t=0.3: wall 0.6539, weighted vacua 0.3331/0.3335/0.3334, unweighted 0.3332/0.3334/0.3334, Z3w=0.0155 (vs 0.0925 at N=64, the volume-time ratio). The wall is generator/N-independent and the vacua are symmetric; the old biased-generator N=112 had wall 0.6502 and vacua 0.3394/0.3302/0.3305. ADR-325.

## 2026-12-12 - The corrected quench passes Z3w=0.9 at t=24; a single-exponential asymptote is rejected

Extending the corrected quench to t=24: Z3w=0.8905 (21.0), 0.8951 (22.2), 0.8983 (23.1), 0.9013 (24.0), walls 0.6282->0.6261, weighted vacua 0.3382/0.3315/0.3302. The late points exceed the t<=20.1 single-exponential fit (A=0.885) and still rise ~0.003/unit; a refit to t<=24 gives A=0.8941, still systematically below the measured t=24 point. The single-exponential form is rejected and the asymptote is a lower bound (~0.92+ at t=30). ADR-326.

## 2026-12-12 - The Z3 phase is a relabelling symmetry and cannot set the sector shapes

For the circulant m_k=(1+2r cos(2 pi k/3 + phi))^2, Q is exactly invariant under phi -> phi+2pi/3 (|dQ|<=1e-15 for r=0.5..1.2), so the Z3 phase/charge is a generation relabelling and cannot distinguish the sectors. A continuous phi reaches all four measured Qs at r=1 (range 0.36-1.0), but needs a sector-specific angle, not a discrete Z3 label. The naive Z3-phase H1 assignment is excluded; the sector differences need a non-Z3 discrete structure the model lacks. ADR-327.

## 2026-12-12 - The sector shapes organize by the SM doublets, but the charge fit is a parametrization

A linear assignment r=a+bY+cQ fits the four required shapes with a=0.8030, b=0.1340, c=0.0156 (RMS 0.0537). The residual is structured: +0.0537 for the charged lepton and up quark, -0.0537 for the neutrino and down quark, so the four sectors separate into the SM doublets (nu,e) and (d,u) with the heavier member at larger r. Adding a doublet term fits exactly, but that is four parameters for four sectors: the SM quantum numbers organize the shapes without predicting them. H1 remains a parametrization. ADR-328.

## 2026-12-12 - The H1 charge coefficients are numerically close to 2/15 and 1/64

The free 4-parameter SM-charge fit is exact by construction; its coefficients are close to b=2/15 (0.5% off) and c=1/64 (0.16% off). Fixing those gives a=0.8028, delta=0.0537 and reproduces the four sector shapes to RMS 0.00044. This is a post-hoc numerical coincidence, not a derivation.

## 2026-12-12 - Programme status: the two-tier structure and the open problems

Consolidated status in `paper/programme_status.md`: the corpus numbers, the two-tier picture, the closed Z3 sector (symmetric, frozen lattice-scale texture, Z3w=0.9080 at t=26.1, 60-73x energy gap), the ratio-sector tests (H2 negative, H4 a tau artifact, H1 a parametrization), and the honest conclusion (scale/ratio split, no single-field unification, H5). The t=30 quench run stopped at t=26.1 with a host panic (exit 101). ADR-329.

## 2026-12-12 - The corrected data yield four hypotheses (DH-1..DH-4)

DH-1 two-time-scale ordering (a fast phase alignment plus a slow texture tail; fit and test tau_s against the wall). DH-2 frozen-texture basins (the smooth and random textures are metastable, 60-73x apart; perturb the smooth seed and find the critical noise). DH-3 doublet-organized sector shapes (one function of the SM doublet quantum numbers; a one-parameter predictive relation). DH-4 hidden-sector texture (an explicit texture-to-ratio coupling would predict texture-dependent masses). None changes a claim status; claim 15 UNVERIFIED. ADR-330.

## 2026-12-12 - The quench's lattice-scale texture is N-independent (wall 0.65 at N=64 and N=112)

A splitmix periodic quench at N=112 to t=1.8 has label wall 0.6502 (vs 0.6476 at N=64), label C/C0=0.02 at r=1 and integral 0.034 (vs 0.02/0.036), and three percolating components. The lattice-scale three-color texture is N-independent, not a box artifact. The weighted Z3 at t=1.8 is 0.064 at N=112 vs 0.367 at N=64, consistent with the volume-time law. ADR-316.

## 2026-12-12 - The quench's label texture is lattice-scale; the analytic seed's is large-domain

The vacuum-label autocorrelation `C(r)=P(same label at distance r)-1/3`: at N=64 the splitmix quench is nearly uncorrelated by r=1-2 (`C/C0=0.02` at r=1 at t=1.8, `0.04-0.06` at t=20, integral 0.04-0.20), while the analytic states keep `C/C0=0.93-0.97` at r=1 and `0.48-0.77` at r=12 (integral 8.3-10.4 at N=64/112/160). The quench texture is a lattice-scale percolating structure, not a large-domain labyrinth; the complex Z3 is real (`|Im|<=1.4e-3`), no chiral twist. ADR-315.

## 2026-12-12 - The t=20 quench keeps rising (Z3w=0.887); the vacuum-0 excess grows to 7.8%

Extending the splitmix seed-1 run to t=20: `Z3w 0.858 -> 0.887`, still rising (0.0014 per 0.3), asymptote ~0.91; no plateau. The label wall stays pinned (0.636 -> 0.631), the components go 3 -> 4 (vacuum 2 splits) and xi is 0.62. The vacua drift to 0.359/0.330/0.311 (vacuum-0 excess 7.8%). The quench keeps sharpening inside the pinned labyrinth; the vac0 excess is a slow drift, not a selection. Also replace the paper's stale "vacuum selection" time-series paragraph with the symmetric-coherence reading. ADR-314.

## 2026-12-12 - The long quench keeps sharpening; no saturation by t=15

Extending the splitmix seed-1 run to t=15: `Z3w 0.798 -> 0.858`, still rising (0.0028 per 0.3), estimated asymptote ~0.9. The label wall stays pinned (0.641 -> 0.636), the components return to 3 and xi is 0.62 cells. The vacua are 0.354/0.331/0.315 (the vacuum-0 excess grows to 6.1%, a drift not a selection). The quench keeps sharpening the phase inside the pinned labyrinth; the analytic Z3w=0.63 is not a ceiling. ADR-313.

## 2026-12-12 - The splitmix quench orders by phase sharpening inside a pinned three-color labyrinth

Extending the splitmix seed-1 run to t=9.6: `Z3w 0.604 -> 0.798`, weighted phase wall `0.460 -> 0.272`, but the vacuum-label wall stays `0.645 -> 0.641`, the 26-connected components go 3 -> 4 and `xi` stays 0.63 cells. The order grows by sharpening the phase at the vacuum values inside a pinned labyrinth; there is no domain coarsening. The vacua stay `0.348/0.332/0.320`. ADR-312.

## 2026-12-12 - The Z3 order is a percolating three-color labyrinth

With the corrected vacuum labels, the N=160, N=112 and analytic-N64 states each have exactly three 26-connected components (one per vacuum) of volume ~1/3, with wall fractions 0.0130/0.0187/0.0318. The splitmix quench has three percolating components but a wall fraction of 0.644-0.648, nearly constant from t=1.8 to 4.2 while Z3w grows 0.367->0.604: the phase coherence sharpens without domain coarsening. The Z3 order is a percolating three-color labyrinth, not compact domains. ADR-311.

## 2026-12-12 - Vacuum-binning correction: the Z3 order is symmetric phase coherence, not vacuum selection

The vacuum index used `3phi`; the three vacua differ by `phi -> phi+2pi/3`, under which `3phi` is invariant, so the per-vacuum fractions were mislabeled. With the correct index `k=floor(mod(phi+pi/3,2pi)/(2pi/3))%3`, the N=160 field has weighted vacua `0.3333/0.3333/0.3333` (N=112 `0.3334/0.3333/0.3333`), the analytic run `0.3334/0.3332/0.3335`, and the splitmix quench `0.34/0.33/0.32`. There is no vacuum selection: the Z3 magnitude grows by phase coherence (0.607 analytic, 0.604 splitmix at t=4.2) with equipopulated vacua. The earlier "dominant vacuum", "seeded amplification" and "two-vacuum" readings are retracted; the Z3 magnitudes, xi, wall fractions and density weighting stand. ADR-310.

## 2026-12-12 - Quench corrected: the LCG field was correlated and the round-bin label favored vacuum 0

The LCG `t=0` field has `Z3w=0.429` and vacua `0.504/0.083/0.412` (3D-correlated triplets), so the rapid quench ordering was initial-bias amplification. Splitmix64 gives `Z3w=0.002` and vacua ~1/3; the three-seed periodic quench is seed-independent to ~1% and orders slowly (`Z3w=0.367`, vacua `0.42/0.16/0.42`, wall `0.59`, `xi=0.63` cells at t=1.8). The round-bin vacuum label gives the wrap-around bin to vacuum 0; use equal bins. ADR-309.

## 2026-12-12 - The fixed-boundary random quench coarsens to the boundary vacuum

White-noise interior with `[0,0,1]` faces, two seeds x 6 chunks: `Z3w 0.649 -> 0.966`, dominant vacuum `0.663 -> 0.983`, wall fraction `0.424 -> 0.016`, `xi 0.66 -> 0.89` cells; weighted ~ unweighted. The seeds are identical because the boundary selects vacuum 0; this tests coarsening to a boundary vacuum, not spontaneity. Periodic control next. ADR-308.

## 2026-12-12 - Synthesis: the corpus supports a scale/ratio split, not single-field unification

116 claims: 22 PROVEN, 27 FALSIFIED, 56 NUMERIC, 10 UNVERIFIED, 1 RETRACTED. Surviving patterns: scale/ratio split (geometry sets scales, the circulant algebra sets ratios; only leptons at r=1/sqrt2); sector non-universality (r 0.615-0.912, universal-fit RMS Q 0.1115); the Z3 order is seeded classical amplification with a fixed xi=1.26-1.30 and the t/N^3 law is the volume element; the N-scaling laws are unit artifacts; the WZW route is closed. The equal-spacing Q pattern does not survive scale evolution (down-lepton 0.0814->0.0719 from MZ to 1e12). Hypotheses: two-tier model, mixing perturbation, random quench, unit audit, no single-field unification. ADR-307.

## 2026-12-12 - One circulant geometry cannot build all particle sectors

The joint shape fit requires `r=c/a=0.707104` (leptons), `0.911786` (up), `0.788732` (down) and `0.615259` (neutrinos); a universal-r fit gives `0.763543` with RMS Q residual `0.111505` and maximum `0.165571`. The required shapes span `0.296527`, so one geometry cannot match all sectors; the field spectra (rotor Q=0.336, real Z3 rotor 0.3376, confinement 0.50-0.58) also fail. ADR-306.

## 2026-12-12 - Power-law confinement raises Q to 0.577 but not 2/3

Scanning `V=-A/r+lambda*r^p` (`p=0.5..4`, `lambda=0.01..100`, N=50) gives Q from 0.501 to 0.577 (max at p=4, lambda=100). Q increases with both p and lambda but stays below 2/3. The next test is larger p with a convergence check. ADR-305.

## 2026-12-12 - The Cornell confinement spectrum gives Q~1/2, not 2/3

The confining geometry `V=-A/r+sigma*r` was scanned (`lambda=sigma/A^2=0..4`, N=50, three lowest s-wave levels). `Q` rises from 0.50099 to 0.50902 (0.50852 at lambda=1; N=60 checks 0.500967/0.508583) and never approaches 2/3. Confinement supplies a mass scale but not the Koide ratio; the parameter-free premise is falsified in the scanned range. ADR-304.

## 2026-12-12 - The Z3 order is seeded amplification: the analytic seed sets the direction and the length

The analytic N=64 seed has weighted `Z3=0.000000000` and symmetric weighted vacua (`0.3329/0.3335/0.3337`), but an unweighted phase count of `0.4051/0.3014/0.2935`. The first checkpoint's weighted vacua (`0.4019/0.2989/0.2992`) match that bias to ~1%, and the seed's connected-correlation length is already 8.19 cells = 1.28 physical units, the value the ordered state keeps. The order is seeded amplification within a seed-set correlation length, not spontaneous symmetry breaking or coarsening. ADR-303.

## 2026-12-12 - The Z3 order grows by vacuum selection within a fixed correlation length

Six chunked N=64 checkpoints (`t=0.3..1.8`; the weighted Z3 reproduces the recorded production rows exactly) give a constant connected-correlation 1/e length of 8.1-8.3 cells = 1.26-1.30 physical units across `tau=1.14e-3..6.87e-3`, while the dominant-vacuum fraction grows `0.402->0.744` and the unweighted order `0.074->0.435`. The order grows by aligning to one vacuum, not by coarsening. The N=128 late point (`xi=1.88` at `tau=1.43e-2`) is later and under-resolved. ADR-302.

## 2026-12-12 - The Z3 order is density-weighted and finite-range, not a bulk condensate

Dissecting the final N=160 checkpoint: weighted `Z3=0.630932` (matches the record), unweighted phase order `0.444966`; one vacuum holds 76.3% of the weighted density (63.3% unweighted); the weighted nearest-neighbour wall fraction is `2e-5`; the connected-correlation 1/e length is 20.9 cells = 1.31 physical units (0.13 L). The order is a density-weighted, finite-range smooth alignment, not a bulk condensate or a sharp domain mosaic. ADR-301.

## 2026-12-12 - The N=64 production crossing confirms the volume-time law out of sample

The recorded N=64 production scan predates the `tau` analysis and uses the Python driver. Its Z3 crossing is at `t_ord=1.4057` (between `0.438402` at `t=1.2` and `0.528226` at `t=1.5`), 0.43% below the `1.4118` predicted from the four-grid `tau_ord=5.38573e-3`. `tau_ord(64)=5.3624e-3`; the five-grid mean is `5.3811e-3` with a 0.66% spread (four Rust grids 0.35%; 112/128/160 0.099%). ADR-300.

## 2026-12-12 - In physical time the Z3 curve is grid-independent over the common resolved range

Rescaling the recorded N=112/128/160 series by `tau=t*(10/N)^3` makes the continuum statement direct: over `tau=1e-3..6e-3` the three curves agree to 0.02-0.09% (`0.102168/0.102160/0.102145` at `1e-3`; `0.500073/0.499859/0.499673` at the ordering time; `0.545508/0.545293/0.545039` at `6e-3`). The resolved `tau` maxima (`max_bond<=0.5`) are `5.694e-3/6.676e-3/7.324e-3` at N=112/128/160; the late N=128 points beyond `6.914e-3` are outside its resolved window. ADR-299.

## 2026-12-12 - The t/N^3 ordering law is the volume element; the physical ordering time is grid-independent

The long-run drivers update `n -= DT*force_field(...)`, and `force_field` is dE/dn of `energy_terms`, which carries the cell volume `dx^3`; the nominal time is therefore volume-weighted, `tau = t*(L/N)^3` (for the `DT*force` drivers; `relax` normalizes by `||force||`, so its `dt` is a step length). The apparent `t_ord ~ N^3` law and the `Z3(N,t)=F(t/N^3)` collapse follow from this unit conversion, and the fixed-time `Z3 ~ N^-2.87` is its small-tau limit. In physical time the ordering time is constant: `tau_ord = 5.3977e-3/5.3790e-3/5.3819e-3/5.3843e-3` at N=96/112/128/160, mean `5.386e-3`, spread 0.35% (the three Rust grids alone 0.099%). Two recorded signatures agree: `t_ord(160)/t_ord(96)=4.618` against `(160/96)^3=4.630` (0.25%), and the first-chunk drift ratio `1.944` against `1.953` (0.44%). `t_ord(256)=90.3` is not an independent prediction; the resolved-window law remains a genuine resolution statement. A committed `dx != 1` test (`simulation::tests::volume_factor_scales_energy_and_force_with_dx`) now pins the factor. ADR-298.

## 2026-12-11 - The whole Z3 curve collapses onto F(t/N^gamma), gamma=3 within 0.2%

Not just the crossing: rescaling time maps the entire N=112 series onto the
N=128 series. At gamma=2.99 all 18 points differ by +0.15..+0.17% (a constant
amplitude factor 1.00162, RMS residual 0.006%); at gamma=3.000 exactly the
amplitude is 1.00041 with RMS 0.010%. So Z3(N,t) is a single-variable function
of t/N^3 (volume scaling) to within ~0.2% over the measured range, and the
in-flight N=160 run's t=15.5 point (Z3=0.368671) matches its collapse
prediction to 0.3%. The saturation region (Z3>0.6) remains untested by the
collapse. At gamma=3, t_ord(256)=90.3, inside the registered [85,95] band.

## 2026-12-11 - The resolved-window exponent at a third grid, from recorded data

No new run was needed: the recorded N=96 extension rows (`max_bond` 0.418178,
0.462797, 0.563835, 0.857268 at t = 1.5/3/4.5/6) give `t(bond = 0.5) = 3.552` by
linear interpolation and 3.896 by a quadratic through the three points (bond
growth is convex, so the linear value is a lower bound). With 8.074 at N=112 and
14.348 at N=128, the pairwise window exponents are 4.73-5.33 (96->112), 4.306
(112->128) and 4.53-4.85 (96->128); a three-point fit gives `N^4.865` with
residuals within 5%. The grid keeping `max_bond < 0.5` to `t = 30` is therefore
N ≈ 148-152 by every variant - call it N=160 with margin, at roughly 15-17 h.

## 2026-12-11 - At the ordering grids the exact-window relaxation rate plateaus

Extending the ES-19 protocol (steps 40->320) to the grids where the ordering time
is measured gives `lambda = 1.071432` at N=96, `1.346935` at N=112 and `1.067375`
at N=128, against 0.293/0.192/0.133 predicted from the N=24..48 fit - factors
3.65, 7.03 and 8.05. From N=64 to 128 the rate stays within 1.07-1.54 while N
doubles (pairwise exponents -0.897, +1.484, -1.742): on this window definition it
has plateaued, non-monotonically. With measured rates, `t_ord * lambda = 5.117`,
`10.179`, `12.051` at N=96/112/128 - not constant. `A` remains 1.337-1.343. The
rate-scaling question on the ES-19 protocol is closed: there is no power law to
extrapolate, and the horizon growth saturates over the measured range.

## 2026-12-11 - The relaxation-rate exponent breaks at N=64, withdrawing the t_ord*lambda identity

The programme's only derivation - that the ordering time is set by the relaxation
rate, `t_ord * lambda = const` - rested on extrapolating ES-19's `lambda ~ N^-2.76`
(fitted at N=24..48) to the ordering grids. Measured at N=64 it fails. On the
identical ES-19 protocol the N=48 control reproduces the record exactly
(`lambda = 2.049818`, `A = 1.3498` against `2.050/1.350`), and N=64 gives
`lambda = 1.541354` against 0.899 predicted from the fit - a factor 1.71 high,
with pairwise exponent -0.991 rather than -2.76. The longer window (steps
100->1200) inflates both rates (x1.31 at N=48, x1.18 at N=64) but flattens
identically: 48->64 pairwise -1.357. So lambda is a window-defined finite-time
rate and its scaling exponent's magnitude falls with N; a 24..64 power law fits
only to 23%. The amplitude A remains 1.30-1.35 everywhere, so the ES-19
decomposition (A resolution-independent, lambda not) stands, while
`lambda ~ N^-2.76`, `T* ~ N^2.76` and the `t_ord*lambda` identity are withdrawn
as extrapolations. The ordering-time law is unaffected: it is a direct
four-grid measurement.

## 2026-12-11 - The ordering-time law survives a fourth grid, and the charge was being measured by its own solver

The pre-registered N=112 test ran to completion (18 chunks, t = 0.5..9). `Z3` crosses 0.5 between t=7.5 (0.496959) and t=8.0 (0.523565), so `t_ord(112) = 7.557` against the registered 7.6 - a 0.54% hit - and against 7.572 from the 96/128 exponent, a 0.19% hit. The pairwise exponents are 2.977 and 3.006 around the unchanged 2.991. This is an interpolation test, not an extrapolation: N=112 lies between the grids the exponent came from, so `t_ord(256) = 89.5-89.7` and its [85, 95] band are unchanged and the 256 point remains untested.

Two controls were run on the result rather than after it. The crossing occurs inside the resolved window on both grids (`max_bond` 0.4715 at N=112, 0.3899 at N=128), so it is not measured in the debris. And the proposal that `Z3` is really a function of `max_bond` is refuted by the two series directly: at equal bond the grids disagree by up to 0.33, so the ordering is not a relabelling of the resolution diagnostic.

A defect was found in the measurement chain and fixed. The N=112 run reported `H = 0.6168` at t=0.5, which is not what the N=128 record gives for the same physical seed. Measuring both estimators on the analytic field, whose charge is exactly 1, shows `hopf_charge_grid` returning 0.6358/0.8887/0.9706 at N=32/64/128 - an O(h^2) scheme whose error shrank as the field relaxed, i.e. it flattered exactly the measurements that mattered. Its 260 Jacobi sweeps converge at 1-O(1/n^2) and left the k=1 mode at 93% on 128^3; optimal over-relaxation moves that grid from 0.557 to 0.971. `fft3d` now accepts any grid (mixed radix 2/3/5, naive DFT for the remaining prime), so `hopf_charge_spectral` no longer panics off power-of-two grids and reads 1.000000006 at N=112.

The two-series data also qualifies the programme's one surviving law. Measuring `d ln Z3 / d ln N` at fixed time gives -2.981 at t=1.5 and -2.467 at t=9, a linear drift `= -3.138 + 0.0693 t` (maximum residual 0.053), so `Z3 ~ N^-2.87` is a statement about t=1.5 rather than an invariant - and the ordering-time exponent stays near 3 because this drift and the falling `p(t)` cancel in the ratio. "Re-measuring the surviving t=9 checkpoint with the exact estimator: full-band H = 0.991661, and exactly 1.000000 for every cutoff from kc=6 to kc=32. Claim 15's coexistence of order and topology therefore holds at N=112 as well, and the apparent 0.617 was an instrument.

## 2026-12-10 - Band A of the simulation plan: five runs, two of them changing the record

Band A of paper/simulation_plan.md was executed. A1: all twelve ES experiments reproduce their recorded values (ES-05 251.00/2.78/8.20/9.00; ES-07 at 6000 steps 0.2643 against 0.260, the difference being the sample density). A2: ES-18 is implemented - a Glauber chain read as kalam occasionalism - and its decay rates match the closed form 1 - tanh(2J/T) to 6.8% at K = 0.35/0.5/0.7, the overlap after one free sweep is 0.369000 against 1/e = 0.367879 (0.3%), nine sweeps leave 0.0065, and two equilibrium states five sweeps apart share 0.069 of their signs, so the persistence is in the rule and not in a carrier. Two methodological findings are recorded: a left-to-right sweep doubles the measured rate, and the closed form applies to the polarised decay rather than to the equilibrium overlap; the first version of the test failed on both. A3: at 18 levels the cascade still matches to 0.000000, so the exactness is not a 14-level artefact. A4: the plan's stated control was wrong - the 0.0175 residual in ES-09 is the binomial initial density (64/8192 = 0.0078 exactly), not finite size; with exact particle placement the diagram is reproduced to 0.000000 at N=2000 and 0.000049 at N=8192, with the remaining larger-N error falling as t^-1/2. A5: with 15 layers the crossing K orders by distance from the edge (ends 1.1, near-edge 0.8, centre 0.5), so the ES-12 effect is a boundary effect rather than a seven-layer accident. ES-18 has a spec and a status row; the results note and the plan carry the outcomes. ADR-236.


## 2026-12-10 - Band B, part one: three records change and the linking core lands

B1: ES-06 at N=1024, L=200, t=60 gives speed ratio 1.000006 (was 1.000013) and profile error 1.5e-5. B2: ES-10 at N=800 gives variance/N 0.499203. B3: ES-04 at c=2, N=20000 gives 0.0599, outside the planned 0.05 - a genuine near-critical finite-size limit. B4: twenty Erdos graphs give 2.6874 +/- 0.0320, so the single 2.7075 is an ordinary draw. B5: ES-03's constraint was never enforced - at mean 0.8 the walls annihilate and the energy falls to 0 with the mean at 1.0; relax_constrained now pins the mean and gives 1.885426/1.885418/1.837297 at q=0.3/0.5/0.8. B6: the 40-point ES-11 scan flags 6 bouncing phases but only phi0=3.40 is converged (residual 1.2e-10); two graze and three diverge (residual up to 5e139), so the clean fraction is 1/40. B7: ES-05 at N=10000 gives preferential 66.85 against random 62.37, a 1.07x margin where N=512 gave 3.2x - the advantage was a small-graph effect. B8's first point reproduces the recorded N=96 t=1.5 value exactly (0.172071489); its t=3 and t=6 points and B9 (N=160) are still running. Separately, Band C1's core landed: src/linking.rs computes the Gauss linking number with linked/unlinked/orientation/symmetry tests, and paper/z3_preimage_linking_spec.md fixes the estimator's controls. ADR-237.


## 2026-12-10 - Band C: C2 measured, C1 built and inconclusive on its own check

C2: ES-07 at N=256, L=200, kappa=1, 30000 steps gives exponent 0.2686 (late 0.2760) with L_final 28.2 in a box of 200, against 0.260-0.264 at N=128/L=100 (same dx) and 0.2296 at N=128/L=200. Doubling box and resolution together moves the exponent 1.6%, so the box is not the binding constraint and the N ~ 700-1000 bound stands. C1: the preimage-linking estimator was implemented (src/linking.rs, src/vortex_lines.rs, examples/z3_linking.rs plus a psi dump in z3_seed_class) and passed its unit controls - Hopf link 1, separated 0, orientation flip, symmetry, and vortex-pair closure with two loops of length n and zero discarded chains. On the N=64 Hopfion phase field (which reproduces the recorded Z3 = 0.528225821) it fails its own topology check: 11631 segments, 95 loops, 5551 discarded open chains (48%), net winding 1.046e4 where a closed surface requires zero. The linking integral is not at fault; the phase is singular wherever the transverse field vanishes. Per the specification's pre-registered rule, a failed topology check means no conclusion is drawn, so reopening mechanism 2 remains untested and a different field representation (stereographic or a smoothed phase away from the cores) is required. ADR-238.


## 2026-12-10 - Band B completed: the Z3 decay softens with time, which reframes the negative

B9: Z3(160) = 0.037567 against the pre-registered 0.037789, a 0.6% miss - the second out-of-sample point after N=192 (-4.9%), so the six-point law p = -2.9082 (R^2 = 0.99965) holds two octaves beyond its fitted window, with extrapolations 0.0096 at N=256 and 0.0013 at N=512. B8: Z3(t) at N=96 is 0.172071, 0.333942 and 0.598690 at t = 1.5, 3 and 6, so the field is still ordering and crosses the 0.5 threshold by t=6. The recorded t=6 pair (N=96/128) is consistent and supplies the key number: the N-decay is N^-2.58 at t=6 against N^-2.91 at t=1.5. A softening exponent is the signature of a transient rather than a stationary decay, since larger systems order more slowly and an early snapshot therefore shows a steeper law. The negative is established for early times only; the late-time exponent is unmeasured, and if the softening continues Z3 becomes N-independent at late times and claim 15 would reopen. The closure note and the status note now carry this caveat, and the deciding run is named: Z3(t) at N=128 and 192 for t up to 12, measuring the exponent at fixed late time across grids. ADR-239.


## 2026-12-10 - Analog gravity added to the plan as D4, with its limits fixed in advance

paper/analog_gravity_spec.md records the one gravity claim the programme can legitimately make: an effective metric for perturbations, not the origin of gravity. The acoustic metric ds^2 = -(c_s^2 - v^2) dt^2 - 2 v.dx dt + dx.dx is a derived correspondence realised in Bose-Einstein condensates, including a horizon where |v| = c_s. The tests are A1 dispersion omega = c_s k in a uniform background, A2 the Doppler shift with flow, A3 amplitude independence of the metric over a factor 10, A4 the horizon position predicted from the measured v and c_s rather than fitted, and A5 the surface gravity kappa against the flow gradient. The spec states what is excluded: no back-reaction, no equivalence principle for arbitrary matter, G a medium parameter, Weinberg-Witten obstructing a Lorentz-invariant composite graviton, no area law so the thermodynamic derivations of Einstein's equations remain unavailable, and the low-entropy initial condition untouched. It also excludes the analog Hawking temperature T = hbar kappa / (2 pi k_B) by construction, because a classical lattice has no hbar and can only measure kappa; quoting T would be numerology. The item sits in Band D by time-to-result (3-4 h to build, minutes to run). ADR-240.


## 2026-12-10 - Plan priority recorded: measure H with Z3 before deciding the Z3 programme

paper/simulation_plan.md gains a Priority section that states the judgement behind the ordering so a later session can disagree with it explicitly. It records what is real (the harness, the ledger and the negative results, with the two pre-registered out-of-sample predictions and the 11.7% box systematic) and what is theatre (most of the ES track: twelve textbook calibrations that say nothing about any account), and it lists the eight corrections found along the way - the periodic-box factor 2, the 20%-wrong mean-field formula, the tautological multifractal match, the wrong 1/N test expectations, the binomial initial density, the unenforced charge constraint, the inflated bounce count and the small-graph advantage - as the most valuable output of the programme because each was a silent error that would have produced a confident wrong number. The live question is claim 15: Z3 grows 0.172/0.334/0.599 at N=96 while the exponent softens from -2.91 to -2.58, estimated at roughly 65/35 in favour of a transient. The ranked next steps are B10 (H alongside Z3, already instrumented), then a decision between the conserved-charge scan and a late-time N-series depending on whether H holds, and explicit statements that D4 must not be sold as physics, that adding traditions should stop, and that the local commits need authorisation to push. ADR-241.


## 2026-12-10 - Black-hole interior, irreversibility and mirror accounting added to the plan

Three items enter Band D, each with a specification and a pre-registered control. D5 (paper/bh_interior_spec.md, src/bh_interior.rs): the interior of a Schwarzschild black hole as a Kantowski-Sachs cosmology, with shear s, expansion theta and dust plus Lambda integrated in e-folds. The shear equation is exact in N - s(N) = s0 exp(-N) - so sixty e-folds suppress the anisotropy by 1e-26 regardless of a Planckian start. That contradicts an objection made earlier in the conversation, that a Kantowski-Sachs interior would be too anisotropic to look like our universe; it would not, and the note says so explicitly. What the model does not rescue is the singularity, the absence of an accessible signature (a parent of the observable universe's mass radiates near 1e-30 K) and the cosmological-constant problem one level up. The first constructor violated the Hamiltonian constraint by picking rho independently; the density is now set by the constraint. D6 (paper/time_reversal_spec.md): the irreversibility of the core gradient flow, measured as the precision exp(-lambda T) needed to reverse it, with an exact eps=0 control, a linearity check and a rate identity against the forward relaxation rate. D7 (optional, low value): mirror-sector N_eff accounting, marked as arithmetic rather than simulation. Wormholes, time machines and closed timelike curves are explicitly excluded: they need general relativity, exotic matter violating the null energy condition and a resolution of chronology protection, none of which this harness has, so a result would be an analogy to an analogy. ADR-242.


## 2026-12-10 - D4 and D5 measured; the black-hole interior is constrained by shear, not by anisotropy

D4 (paper/analog_gravity_spec.md, src/analog_metric.rs + examples/d4_analog_gravity.rs): the acoustic metric is implemented and the dispersion is exact - speeds 1.000000 at rest, 1.300000/ -0.700000 at flow 0.3, 1.500000/ -0.500000 at flow 0.5, all matching v +/- c_s to six decimals - and a ramp crossing -c_s puts the horizon where g_tt = 0. The first version of the packet used the rest-frame relation psi = -c_s dphi, which excites both modes and gave 1.31 instead of 1.5; it now uses psi = -(v +/- c_s) dphi. D5 (paper/bh_interior_spec.md, src/bh_interior.rs + examples/d5_bh_interior.rs): the Kantowski-Sachs interior is implemented with theta derived from the Hamiltonian constraint (integrating theta and b independently let the constraint drift to 0.44, outside the pre-registered 5e-3). Results at Lambda = 0.3: sixty e-folds give theta = 0.948683 = sqrt(3 Lambda) exactly, anisotropy 1.1e-27 at shear fraction 0.2 and 5.3e-30 at 0.001. The constraint that matters is survival: shear fraction 0.314 is the largest that reaches de Sitter, while 0.5 and 1.0 collapse; at Lambda = 0.075 nothing survives above 0.001 and at 1.2 the threshold is 1.151, and no single power law fits the three points. So a Planckian start with order-unity shear collapses at Lambda = 0.3, and the earlier statement that anisotropy is no obstacle stands while the real obstacle is the (Lambda, shear) coexistence. D6 and D7 remain specified only. ADR-243.


## 2026-12-10 - D6 measured, D8 measured, and D9/D10/D11 specified

D6 (src/reversibility.rs, examples/d6_irreversibility.rs) measures the numerical arrow of the core dynamics. With an Euler step the eps=0 control could not be met (a 5.5e-4 recovery floor from the scheme's own irreversibility), so the step is now RK4; the measured recovery at eps=0 is 3.6e-14, the mismatch is linear in the perturbation (1.89e-4, 1.89e-3, 1.89e-2 for eps 1e-4..1e-2) and the backward growth matches the forward decay to a ratio of 1.10. So time reversal costs initial precision exp(-lambda T) with lambda the relaxation rate the forward dynamics already has. D8 (src/flatness.rs, examples/d8_flatness.rs) evaluates the curvature deviation in closed form with three exact slope controls: +2 in the radiation era (measured 1.9967), +1 in matter (1.0291), -2 once Lambda dominates (-1.9987); normalising |Omega-1| to 1% today requires 1.12e-58 at a=1e-30, which is the flatness problem as a number. D9 (paper/nested_vortices_spec.md), D10 and D11 (paper/quantum_fluid_spec.md) are specified: a winding-2 vortex that splits into two, tunnelling against the exact transmission formula, and two-slit interference against the wave prediction. The quantum-fluid spec records the honest boundary - the Madelung mapping is exact only where the density is non-zero, which is the same singularity problem that stopped the preimage-linking estimator, and it cannot reproduce entanglement or Bell violation. ADR-244.


## 2026-12-10 - B10 complete: Z3 grows as t^0.98 with the Hopf charge intact

The t=6 point at N=128 closes B10: Z3 = 0.073235, 0.145548 and 0.284742 at t = 1.5, 3 and 6, with H = 0.999998, 0.999991 and 0.999932. The growth is Z3 ~ t^0.98 over a factor 4 in time, and the t=6 value reproduces the recorded 0.285 exactly. So the order parameter is not stationary: the field is ordering while the topology survives, which excludes the reading in which Z3 rises because the texture unwinds into a uniform phase. Combined with the fixed-time decay N^-2.9, the ordering time scales as t_ord ~ N^2.9, so the negative is a statement about timescales - no finite time reaches order in the continuum limit - rather than an absence of order. The closure note and the status note say this. ADR-245.


## 2026-12-10 - D17 calibrated, D12 attempted and not converged

D17 (Lamb-Oseen, the same radial vorticity solver at alpha = 0): circulation is conserved to 1e-6 over a crossing time and the azimuthal velocity matches the exact profile (Gamma/2 pi r)[1 - exp(-r^2/(4 nu t))] to within 10%. Two solver bugs were found and fixed on the way: the inner-cell Laplacian used a coefficient of 4 where finite volume gives 2 (which halved the circulation in one crossing time), and the velocity integral was rewritten as a cumulative trapezoid after the first draft came out garbled. D12 (Burgers, alpha > 0) is not converged: seeded from a delta the circulation grows as exp(alpha t) - 1 to 4000 in eight stretching times - under both centred and upwind advection, and adding the radial advection term and a Robin outer boundary did not change it. The exact steady profile is also not preserved by the discrete operator: it drifts 20% in 0.2 time units. The diagnosis is that the core-scale balance between advection, stretching and diffusion is unresolved by an explicit scheme, so an implicit or conservative formulation is required. The test is marked ignored rather than deleted, and the spec and plan say so. ADR-246.


## 2026-12-10 - D2: Z3(256) = 0.009182 against the predicted 0.009618

The N=256 run (100 minutes) gives Z3 = 0.009182084 with H = 0.999999999, against the 0.009618 predicted from the six-point fit: a -4.5% miss, the third out-of-sample point after N=192 (-4.9%) and N=160 (-0.6%). The seven-point fit is p = -2.9317 (R^2 = 0.99967) and the extrapolation to N=512 is 0.0012, so the law holds three octaves beyond its fitted window and the extrapolation has moved by less than 10% across the three additions. The Hopf charge at N=256 is 0.999999999, so the topology is intact where the order parameter has fallen below 1%: the separation between topology and order that the negative rests on is now measured at the largest grid. ADR-247.


## 2026-12-10 - D10 attempted: norm conserved, transmission 55% high

src/quantum.rs implements a split-step Schrodinger solver (kinetic exact in Fourier, potential exact in real space) with the exact barrier transmission as its control. The norm is conserved to 1e-8 and the thin-versus-wide ordering is right, but at E=2, V0=4, a=2 the measured transmission is 0.0216 against the exact 0.0139, 55% high; inverting the formula gives an effective barrier width of 1.84 against the specified 2.0. Three geometry errors were fixed on the way: the reflected packet wrapped around the box and doubled the counted transmission; a later version stopped before the packet had reached the barrier (250 + 226 < 750); and the spectrum-weighted prediction omitted above-barrier components. With those ruled out the gap is a calibration question - the discretised barrier and the packet's energy width need a plane-wave comparison - so the test is ignored with the diagnosis rather than tuned. ADR-248.


## 2026-12-10 - D18 calibrated: the winding is an exact, conserved integer

src/superfluid.rs implements the Ginzburg-Landau order parameter with gradient-flow relaxation, a contour winding and a plaquette defect counter. Seeded vortices of charge +1, +2 and -1 give contour windings of exactly +1, +2 and -1, unchanged after 4000 relaxation steps, with the energy falling from 1686 to 125 (q=1) and 1276 to 190 (q=2). The winding is therefore quantised and topologically conserved while the field relaxes, which is the one fluid quantity in this programme that discretisation cannot fake. D9 is blocked on the defect counter rather than on the winding: the counter reports four plaquettes for a single core at every charge and at both lattice placements, so a split cannot be detected; a core locator based on local minima of |psi| is required. The spec and plan record both. ADR-249.


## 2026-12-10 - D9 instrumented: core locator added, split still undecided

A core locator (local minima of |psi|, merged when adjacent) and a per-core winding measurement were added to src/superfluid.rs, with two tests: a single core is located and carries winding +1 on a radius-8 contour, and for the charge-2 seed the per-core windings do NOT sum to the conserved total, which bounds the instrument. Measurement on a charge-2 seed at N=256: the total winding stays 2 throughout, the core count rises from 2 to 4 between 4000 and 5000 relaxation steps, and the energy falls monotonically from 221 to 162; but the per-core windings are [0,-1] before and [0,1,1,-1] after, which do not sum to 2, so the small contours are not enclosing the structure faithfully. Whether the change is the predicted split into two unit vortices or a core-ring instability cannot be decided with this instrument; a larger contour or a core-separation measurement is required. The spec and plan record this as instrumented-but-inconclusive rather than either closed or blocked. ADR-250.


## 2026-12-10 - D7 done: a thermal mirror sector is excluded by 7-780x

src/mirror.rs converts 'maybe there is a mirror universe' into a number. With N_eff defined by rho_extra = (7/8)(4/11)^{4/3} Delta N_eff rho_gamma, a mirror sector at the same temperature contributes Delta N_eff = 2.198 g_b (T'/T)^4, so one scalar gives 2.20, a mirror photon 4.40 and a full mirror Standard Model 235 - all far above the big-bang bound of 0.3. A thermal mirror sector is therefore excluded, and the largest temperature ratio that survives is 0.511 for a mirror photon and 0.189 for the full mirror SM. The first version of the module dropped a factor 2 and a reciprocal and returned 0.455 for the mirror photon, a factor 9.7 low; the corrected normalisation is derived in the module doc and pinned by three tests. This is accounting rather than a simulation, and is labelled as such. ADR-251.


## 2026-12-10 - D16 calibrated: Rossby dispersion exact to six decimals

src/rossby.rs implements the linear quasi-geostrophic equation with a spectral Poisson solve and RK4 time stepping. A single Fourier mode rotates at omega = -0.400000, -0.500000 and -0.230769 for (kx,ky) = (2,1), (1,1) and (3,2) against beta = 1, matching -beta k_x/(k_x^2+k_y^2) to six decimals, and the sign inverts when k_x changes sign. Two errors were found and fixed: the right-hand side had both signs inverted (the measured frequency came out +0.4 where the exact value is -0.4), and the 1/k^2 from psi_hat was applied twice (giving -0.08 instead of -0.4). A third error was in the measurement rather than the solver: at t = 8 the (2,1) mode's phase is -3.2 rad, which wraps past pi and loses its sign, so the window is now chosen to keep |omega t| < pi. ADR-252.


## 2026-12-10 - D13 calibrated: Kelvin-Helmholtz law holds in its limit and fails outside it

src/navier_stokes.rs implements a spectral 2-D vorticity-streamfunction solver (Poisson and gradients in Fourier space, RK4, 2/3 de-aliasing) with two shear layers at y = +/- L/4 so the profile is periodic. The perturbation enstrophy grows as exp(2 gamma t) and the fitted rate is halved. Measured against gamma = k DeltaU/2 at DeltaU = 1: ratio 0.956 at k delta = 0.1, 0.840 at 0.2 and 0.501 at 0.4. So the thin-layer law is recovered to 4% as k delta -> 0 and fails by half at 0.4, which is exactly where the approximation stops holding - the control is a calibration of the law plus a measurement of its validity range rather than a single pass/fail. Two build errors were fixed first (borrow conflicts from self.idx inside a mutable index, and a diffusion block that wrote zeros into the imaginary part). ADR-253.


## 2026-12-10 - D14 calibrated: Rayleigh-Taylor growth within 10% across an Atwood scan

RayleighTaylor was added to src/navier_stokes.rs: a density field advected by the same velocity, with buoyancy -g d_x rho in the vorticity equation. The measurement protocol is fixed before the numbers: discard four time units for the seed to reach the eigenmode, then fit the enstrophy growth over the next eight. Results against gamma = sqrt(A g k) at g = 1, k = 1: ratio 0.9505 at Atwood 0.05, 0.9107 at 0.10 and 0.8986 at 0.20, the shortfall increasing with A in the direction finite-Atwood corrections require. The first version had the buoyancy sign inverted (+g d_x rho), which made the seeded interface stable: the perturbation decayed for six time units before a different mechanism produced growth, and the non-monotone record is what exposed it. ADR-254.


## 2026-12-10 - D15 attempted: the forcing blows the CFL and there is no cascade

Kolmogorov-type forcing (amp sin(k_f y) added to the vorticity each step) and a binned energy spectrum were added to the 2-D solver. The first setup - amp = 0.05 per step at k_f = 4 with nu = 1e-4 - drives the flow to omega ~ 220, i.e. u ~ 55 against dx/dt ~ 4.9, a Courant number of 11. The measured spectrum is therefore pure forcing with no cascade: E(4) = 1.7e7 against about 1e-27 in neighbouring bins, which is a numerical blow-up rather than turbulence. The item is recorded as attempted-not-converged with the required changes: a much smaller forcing or larger viscosity, a viscosity scan at fixed enstrophy dissipation, and hyperviscosity at the grid scale. The forcing and spectrum functions are in place and the spectrum has a unit test on a known field (a shear layer puts energy in the low bins). ADR-255.


## 2026-12-10 - D11 attempted: the two-slit geometry does not separate the cases

src/quantum2d.rs adds a split-step two-dimensional Schrodinger solver (kinetic exact in Fourier, potential exact in real space); the norm is conserved to 1e-8. The two-slit test does not work yet: with n = 256, L = 200, an aperture of 2 units (about 2.5 cells) and a barrier of 1e3 at dt = 0.05, the potential phase is 50 radians per step and is under-sampled, so one slit and two slits both show three intensity maxima at the screen. The first version of the test used variance contrast, which is wrong in principle because a single slit diffracts as well; it measured 1.17 against 1.39. The test is ignored with the diagnosis and the item stays open; the fringe-spacing control needs a finer grid, wider apertures and a smaller time step. ADR-256.


## 2026-12-10 - D1 closed: a conserved phase charge does not stop the Z3 decay

The last open Z3 reopening mechanism was tested. examples/z3_conserved_charge.rs couples a scalar phase theta with conserved total to the vector field's azimuth through -(lambda/2)[1 - cos(3(phi - theta))], with Model-B dynamics for theta. The lambda = 0 control reproduces the recorded Z3 and H exactly (0.528225821 and 0.936964507 at N=64), so the implementation is sound, and int theta is conserved to machine precision after two fixes that its own conservation control caught: the seven-point Laplacian leaked through the faces (29% drift) and theta was frozen at boundary sites while the field had fixed faces (13% drift). The N=64 scan has a peak at weak coupling - Z3 = 0.528 (lambda 0), 0.647 (0.1), 0.300 (1), 0.009 (16) - so a strong lock destroys order rather than pinning it. The decisive pre-registered test is the ratio across grids: Z3(96)/Z3(64) = 0.3593 at lambda = 0.1 against 0.3258 at lambda = 0, within 11% of baseline and far from the 0.6 that would reopen. The lock multiplies Z3 at every grid but leaves the exponent untouched, and a constant prefactor does not change a scaling law. The mechanism is therefore closed, claim 15's negative stands as an early-time, timescale-scoped statement, and all four of the closure note's reopening mechanisms are now settled. ADR-257.


## 2026-12-10 - D19 recorded as not independent: the AB phase is the winding D18 measures

The Aharonov-Bohm item reduces to D18. The flow around a superfluid vortex is irrotational outside the core, so the vector potential is a pure gauge there and the phase along a closed path is exactly the enclosed circulation - which D18 already measures as an exact integer. A simulation that multiplies the wavefunction by exp(i Gamma theta) would be a tautology, and one that evolves a packet around the core is a two-path interferometer, blocked on the same geometry that stopped D11. The item is recorded as not independent rather than manufactured: a real test needs a medium with a non-integrable gauge field. ADR-258.


## 2026-12-10 - D10 convergence: 55% -> 16% -> two of three energies pass

Doubling the tunnelling grid twice tests the diagnosis that the barrier's discrete width was the dominant error. At n=8192 the transmission was 55% high; at 16384, 16% high; at 32768 the two lower energies (E=1, V0=4 and E=2, V0=4) pass the 10% test and only the highest (E=3, V0=5, a=1.5) misses, at 0.0369 against 0.0539 (31% low). The residual is the packet's energy spread sampling the steep part of the barrier's energy dependence, which a plane-wave calibration would settle. D10 stays recorded as converging-not-calibrated with the numbers, and the test remains ignored rather than deleted. ADR-259.


## 2026-12-10 - D3: the ES-07 exponent plateaus at 0.26, and the N~700-1000 bound is withdrawn

ES-07 at N=512, L=200, kappa=1, 30000 steps gives exponent 0.2611 (late 0.2547) with L_final 26.96 in a box of 200 and mass drift 4.0e-16. Against the same box at lower resolution - 0.2296 at N=128 and 0.2686 at N=256 - the exponent does not rise toward 1/3; it plateaus near 0.26. The earlier projection that N ~ 700-1000 would deliver the Lifshitz-Slyozov exponent, and the Band E item built on it (ES-07 at N=1024, ~19 h), are therefore withdrawn: the shortfall is a saturation of this scheme rather than a finite-size effect. What survives is the harness validation (conservation to 4e-16, monotone energy, null suppressed by eleven orders) and the stability of the exponent at 0.26 across a factor 4 in N. The results note and the plan record the correction, and the Band E ES-07 item is cancelled rather than left as a paid-for prediction that the data contradict. ADR-260.


## 2026-12-10 - D15: a single-mode forcing cannot cascade, and the random forcing shows a -5.0 slope

Three distinct failure modes are now measured for D15. The first was a Courant blow-up at amp 0.05 with nu 1e-4. The second is structural: a single-mode shear forcing is an exact steady solution of 2-D Euler, so its nonlinear term vanishes identically and no cascade can form at any amplitude - reducing the forcing produced E(4)=6.5e5 with every neighbouring bin at 1e-24. The third was an implementation error: the replacement band-limited random forcing was normalised in spectral space and came out 1/n^2 too small in real space (max omega 3.8e-4); with real-space normalisation there is a genuine cascade, E falling from 8.9e4 at k=4 to 0.98 at k=40. The measured slope over k=8..26 is -5.0 (ln E 9.086 to 3.186), steeper than the -3 enstrophy law, so the available range at 128^2 with nu=1e-3 is dissipation-dominated. The item stays open with the requirement named: nu ~ 1e-5 at 256^2 or more. ADR-261.


## 2026-12-10 - D9: the core locator finds the periodic corners, not the vortex

Tracking core positions over relaxation settles what the locator is measuring. With a charge-2 seed at N=256, L=100, the two cores sit 70.2 units apart - opposite corners of a 100-unit box - and that separation is constant to three decimals while the energy falls from 255.7 to 183.6; at 4500 steps three and then four cores appear at the same scale. So the minima are periodic-wrap artefacts of the (r/xi)^2 amplitude profile rather than the vortex, and the split question cannot be asked with this instrument. The total winding is 2 in every sample, which is the one positive statement. The spec now requires either a locator restricted to a neighbourhood of the seeded core or a proper vortex detector. ADR-262.


## 2026-12-10 - E2 blocked on its driver, not on compute

The last unstarted plan item is E2, Hopfion production at N=256. Inspecting examples/hopfion_production_rerun.rs shows it cannot simply be pointed at a larger grid: the example hard-codes N=64 and asserts the recorded N=64 verdict at step 600 (H = 0.9998405846563078 and Z3 = 0.11699055739249345). Those asserts are the two-process agreement gate for the original scan, so parameterising the grid would either break them or turn them into no-ops. E2 therefore needs the driver split into a parameterised runner plus a separate N=64 verdict gate - about two hours of work - followed by the 10-20 h run itself. It is recorded as blocked on the driver rather than on compute, because the distinction matters for whoever picks it up next. ADR-263.


## 2026-12-10 - E2 unblocked: parameterised production driver, N=64 gate still exact

The production driver was split rather than parameterised in place. examples/hopfion_production.rs takes <N> <steps> as arguments and drops the verdict asserts; examples/hopfion_production_rerun.rs is unchanged and remains the N=64 agreement gate. The gate still passes exactly - H = 0.999840585 and Z3 = 0.116990557 at step 600, final Z3 = 0.607430343 and H_upsampled = 0.989238052, exit 0 - so the recorded verdict is still enforced while a larger grid becomes runnable. The N=256 run (3600 steps, the same physics) is in flight; its residuals will be the last entry in Band E. ADR-264.


## 2026-12-10 - D15 calibrated: the enstrophy cascade at -3.29

With the three failure modes fixed, the turbulence item closes at the larger resolution. At 256^2 with nu = 1e-5 and a band-limited random forcing (normalised in real space), the averaged spectrum falls from ln E = 12.035 at k=8 to 6.944 at k=40, and the least-squares slope over k=8..40 is -3.291 - inside the pre-registered 0.4 tolerance around the -3 enstrophy prediction. The earlier -5.0 at 128^2 with nu = 1e-3 was therefore a dissipation-range artefact, exactly as the diagnosis said, and the inertial window opens two decades lower in viscosity. What the run does not establish is the specification's second control, slope independence from the forcing amplitude, because one realisation cannot test it; that is recorded rather than claimed. examples/d15_turbulence.rs reproduces the measurement. ADR-265.


## 2026-12-10 - D12 converges under a conservative flux scheme

The Burgers vortex failed twice: circulation grew as exp(alpha t) from a delta seed and the exact profile drifted 20% in 0.2 time units. The cause was the discretisation, not the physics: the radial vorticity equation is exactly a flux divergence, d_t omega = (1/r) d_r F with F = nu r d_r omega + (alpha r^2 / 2) omega, because stretching and advection combine into the second term. Differencing the flux rather than the individual terms gives an exact profile held to 3%, circulation conserved to 1e-6 from a delta seed, and a profile error falling monotonically 3.06 -> 1.31 -> 0.74 -> 0.47 -> 0.31 -> 0.21 -> 0.15 -> 0.10 over 4000 steps. The convergence is demonstrated in the approach; a longer run would tighten the tolerance, and the old failing test is kept as ignored rather than deleted. ADR-266.


## 2026-12-10 - D20 started: a walking droplet with a real threshold

src/walker.rs implements the minimal pilot-wave model: the droplet bounces at a fixed frequency, each impact deposits a Gaussian wave packet that decays with a memory time, and the droplet is accelerated by the surface slope of the accumulated field. Two controls are met. The wave memory decays exactly as exp(-t/T_m) (to 1e-6), and there is a genuine walking instability: below impact ~ 0.037 the droplet rests (speed 7e-6 at 0.02), above it walks (0.53 at 0.05) and the speed grows monotonically to 9.76 at an impact of 5. That is the qualitative behaviour real walkers show, and the threshold was located by bisection to 0.0372. What remains open is the quantitative content of the specification: the threshold depends on the model's drag and memory rather than on a measured critical acceleration, and the orbital quantisation at the Faraday wavelength needs a corral geometry and a calibration this harness does not have. The qualitative reproduction is the claim; the rest stays specified. ADR-267.


## 2026-12-10 - D21 and D22: the two exact statements of "geometry generates fields"

D21 and D22 put the geometry-generates-physics idea on the same calibrated footing as the rest of the programme, and both are exact rather than fitted. D21 (src/kk.rs) checks the Kaluza-Klein reduction: a compact coordinate y ~ y + 2 pi R admits only integer cycles, so a massless field reduces to a tower m_n = n/R with the integer as the charge conjugate to g_{mu y}. The lattice mass converges to n/R at second order (error ratios 3.994, 3.999, 4.000 for ny = 16 -> 128) and the full 2D reduction matches sqrt(k^2 + (n/R)^2) to 2e-5 on four mode pairs. The observational bound R < 1e-18 m is an input from existing data and is labelled as one. D22 (src/chern.rs) checks charge quantisation: the flux of a U(1) bundle is a Chern number and therefore an integer. The first implementation used FHS plaquette phases on a polar eigenstate gauge and returned 2 for every gapped phase; the per-plaquette phases were O(1) rather than O(1/n^2), the signature of a gauge discontinuity, and the wrong integer was stable in n, which is how a gauge artefact masquerades as a result. The replacement computes minus the degree of the map k -> dhat(k) onto the sphere with no eigenstates at all. It gives C = +1 for 0 < m < 2, -1 for -2 < m < 0 and 0 for |m| > 2, identical at n = 16..96, with the degree converging to +-1.000000 already at n = 8. The -1/2 Berry factor was measured on three loops (ratio -0.5000), so the sign of C is derived rather than borrowed from a reference. A control also caught an ill-posed test: m = 0 is the gapless point (min_gap 1.2e-16), where C is undefined, so the original "monopole at m = 0" test would have been a false confirmation. ADR-268, ADR-269.


## 2026-12-10 - D9 split confirmed once the instrument was fixed

The D9 diagnosis said the core locator was finding periodic-wrap artefacts, and the fix it named is a window around the seeded core. That is now implemented as Superfluid::cores_within with a regression test (the window keeps one core while the full-box scan keeps a far artefact 70 units away). With the fixed instrument the charge dependence is monotone: a charge-1 seed never produces two cores to 6000 steps, charge 2 does at 5000, and charge 3 at 1000, which is the signature of an instability rather than of a locator artefact. For charge 2 the two cores sit at (126,126) and (129,129) at 5000 steps, separation 1.657 units, each with winding +1 summing to the total 2, and the energy falls smoothly through the transition (183.6 against 190.3 at 4000) so the split rearranges rather than injects energy. The old puzzle 'per-core windings do not sum to the total' is also explained: a doubly-wound core advances the phase by 2 dtheta per cell, which exceeds pi and aliases the contour estimator to 0 until the cores separate. ADR-270.


## 2026-12-10 - D15's amplitude control failed at equal step counts and passed at matched vorticity

The D15 calibration was a single-amplitude measurement (slope -3.291 at amp 0.03), with slope independence from forcing stated as an open control. Running the control failed it: at equal 12000-step spin-up the slopes are -3.824 (amp 0.015), -3.291 (0.03) and -3.230 (0.06), a 0.53 drift outside the pre-registered 0.4 tolerance, and the direction (steeper at lower forcing) looked like a dissipation-limited inertial window. The competitor was that the low-amplitude run is simply not spun up, and max_omega decides it: at 12000 steps the amp 0.015 flow reaches max_omega 1.568 against 2.594 at amp 0.03. Running the same amplitude on gives slopes -3.824, -3.246, -3.316, -3.516 with max_omega 1.568, 2.277, 2.794, 2.711, so at matched vorticity the slope returns to -3.32, the amp 0.03 value. So the control passes at matched vorticity and fails at matched step count: equal steps are not equal statistical states. The calibration is restated as -3.3 +/- 0.2 at max_omega ~ 2.7, where the +/-0.2 is the measured scatter at fixed vorticity (the last block wanders to -3.52), and examples/d15_turbulence.rs now takes both the amplitude and the spin-up length so the trap cannot be re-entered silently. ADR-271.


## 2026-12-10 - E2 measured at N=256: five residuals, and an upsample that will not fit

The N=256 production run answers its question even though it never printed a final aggregate line. Five metric points over t = 0.3..1.5 give H = 1.000000000 down to 0.999999999, max_bond pinned near 0.155, force_rms near 0.00084 and Z3 rising 0.001836919, 0.003673594, 0.005510018, 0.007346184, 0.009182084. Against N=64 at the same physics (H 0.788 native, bond 1.480, force 0.037) the larger grid is resolved rather than under-resolved with exact topology, while Z3 is 64x smaller, and the t=1.5 value reproduces the recorded D2 number 0.009182 to six figures from an independently launched process. Two attempts died for a measured reason: the example finishes by computing H on a spectrally upsampled 256^3 grid, an allocation of 402653184 bytes, and that request fails. The same event starved a concurrent job's 50 MB allocation, which is how the cause was identified - the earlier reading of that crash as random was wrong. The aggregate line is not needed for the item's question, but a 256^3 upsample has to be computed in slabs here. ADR-272.


## 2026-12-10 - Correction: E2 died in the force buffer, not in the upsample

The E2 note said the missing aggregate line was caused by the 256^3 spectral upsample needing 402653184 bytes. The arithmetic refutes that, and the correction is now recorded rather than quietly edited. The failing size is 402653184 = 256^3 x 3 x 8, which is exactly one three-component field at N=256 - the buffer tangential_force allocates every step. The N=256 upsample would need 512^3 x 3 x 8 = 3221225472 bytes, so it was never reached. A concurrent N=128 job lost a 50 MB request at the same second, so the event was aggregate memory pressure rather than a hard per-allocation cap, which is why the run completed 3000+ steps first. This is the second time today that a plausible cause was replaced by a measured one; the first was the D15 amplitude drift. ADR-273.


## 2026-12-10 - E2 upsample measured: 9.66 GB, so H_upsampled is unavailable at N=256

A 60-step control at N=256 isolates the end-of-run code path from the long integration, and it fails with 'memory allocation of 9663676416 bytes failed'. So the N=256 spectral upsample needs 9.66 GB - the 512^3 data buffer plus two 512^3 spectra plus FFT scratch - and never starts. This completes the correction chain: the original note blamed the upsample for the 402 MB crash (wrong, that was the per-step force buffer), and the first correction predicted 3.2 GB from the field buffer alone (right about the cause, wrong about the size). The measured number is 9.66 GB. Consequence: E2's residuals are the deliverable and H_upsampled at N=256 is unavailable here until the transform is streamed in slabs. The control cost 60 steps and two minutes, which is the cheap way to have settled a question I had already answered wrongly twice. ADR-274.


## 2026-12-10 - Measured ordering time at N=128, and a pre-registered N=256 prediction

The B10 continuation gives the first measured ordering time: Z3 crosses 0.5 at t_ord(128) = 11.29 with H = 0.99867, where the previous record stopped at t = 6 with Z3 = 0.284742. Two caveats travel with it. It is not a stationarity transition - the relative energy change per chunk is -0.0298 at the start and -0.0335 at t = 12, so the field is still relaxing at a steady fractional rate, and corr(Z3, 1-H) = 0.772 over 24 chunks shows order and topology degradation are driven by the same relaxation. And the growth exponent is falling, from 0.998 at the start to 0.810 at t = 12 with a global value of 0.965, so any extrapolation must carry that drift. Combining Z3 ~ N^-2.87 at fixed time with Z3 ~ t^p gives t_ord ~ N^(2.87/p), and the band over the measured p is t_ord(256) between 88 and 131 - 8 to 12 times later than N=128. That prediction is registered in paper/z3_ordering_time_prediction.md before the t=30 run finished and before any N=256 long run exists, with the falsification band [80, 145] and the interpretation of each direction of miss. ADR-275.


## 2026-12-10 - The ordering-time exponent measured directly: 2.99

Two measured crossing times now exist - t_ord(96) = 4.776 from the recorded N=96 extension and t_ord(128) = 11.29 from the B10 continuation - so the ordering-time exponent can be measured rather than derived: ln(11.29/4.776)/ln(128/96) = 2.991. The value predicted from the two independent laws is 2.87/p, and with the growth exponent measured globally on this run (p = 0.9649 over t = 0.5..12) that is 2.974, so the direct and predicted exponents agree to 0.6 percent. This is a self-consistency check across three separately measured numbers: the fixed-time decay exponent -2.87 from a four-point pre-registered N-scan, the growth exponent 0.965 from one long run, and the ordering-time exponent 2.99 from two independent runs. The prediction sharpens from the band [88,131] to t_ord(256) = 89.7 (and t_ord(192) = 38.0), with the falsification band tightened to [85,95]. Caveats recorded: a two-point exponent has no error bar of its own, the N=96 crossing is interpolated from a different run, and the N=128 crossing is still in flight, so a continued fall in the growth exponent would move the prediction toward the band's top. ADR-276.


## 2026-12-10 - ES-19 added and refuted: the reconstruction horizon diverges with resolution

ES-19 takes the Nasadiya hymn's refusal and tests the one precise form it takes in dynamics: a gradient flow amplifies an observer's ignorance, so reconstructing a state T earlier from data known to precision eps costs error eps*A*exp(lambda*T), giving a horizon T* = ln(1/eps)/lambda. At fixed grid the law is clean - the error is proportional to eps to 0.13%, the short-time amplification is A = 1.40 at every grid, and eps = 0 recovers the initial state to 1.3e-13. At N=24, lambda = 13.50, giving T*(1e-3) = 0.49 and T*(1e-9) = 1.52, i.e. about 990 to 3040 steps of reachable age. The physical reading then dies on a grid scan: lambda falls 13.502, 6.246, 3.121, 2.050 at N = 24, 32, 40, 48 while A stays 1.40, so lambda ~ N^-2.72 and T* ~ N^2.72 diverges. The refusal is a discretisation artefact of this model, the item's own falsifier is triggered, and it is recorded as illustrative only. This is the fifth apparent law in the programme to weaken under refinement, after the Z3 resolution law, the ES-07 plateau, the D15 slope and the D9 core count - a claimed bound that grows with resolution is a statement about the grid. ADR-277.


## 2026-12-10 - Correction: ES-19's amplification is 1.30-1.35, and the rate exponent is -2.76

Two numbers in the ES-19 record were wrong as first written and are corrected here rather than quietly edited. I had recorded the short-time amplification as A = 1.40 at every grid, taken from a single ratio; measured across the grid it is A = 1.299, 1.330, 1.347, 1.350 at N = 24, 32, 40, 48, i.e. constant only to 4% and rising slowly. And the rate exponent from the least-squares fit is -2.762, not the -2.72 I quoted from mental arithmetic on four points. Neither changes the conclusion - lambda falls by a factor 6.6 across those grids while A moves by 4%, so the horizon T* ~ N^2.76 still diverges and the falsifier still fires - but a wrong constant in a record is a wrong record. The contrast is in fact the sharper statement: the effect lives in the rate, not in the perturbation's amplification. A doctest also broke the test gate: the grid block was indented four spaces in the module documentation and cargo compiled it as Rust, the same trap that broke kk.rs and chern.rs earlier today; it is now fenced as text. ADR-278.


## 2026-12-10 - Amendment at t=19: the exponent is not constant, and the prediction will miss high

Recorded while the B10 run is still in flight, so it cannot be a post-hoc rescue. Two measurements change the earlier prediction. First, the local growth exponent falls almost linearly with time - 0.998 at t=0.5-1.5, 0.960 at 4.5-5.5, 0.852 at 9.5-10.5, 0.699 at 14.5-15.5, 0.599 at 17.5-18.5 - fitting p(t) = 1.075 - 0.0247t, so Z3 ~ t^p is a local approximation rather than a law and the identity t_ord ~ N^(2.87/p) inherits that. Evaluating it with late exponents gives t_ord(256) = 259 (p=0.635) and 312 (p=0.600) against the registered 89.7, so the pre-registered band [85,95] is expected to fail and to fail high - the direction the prediction document already named as 'p is still falling and the growth saturates below the threshold'. Second, the increments behave oppositely: dZ3 per 0.5 declines by a constant 4.7e-4 per step (hitting zero at t ~ 30.7, so Z3 peaks near 0.78) while dH per 0.5 grows by a factor 1.33 per step and must vanish well before t=30. Projection recorded: order saturates near 0.78 while the Hopf charge is destroyed, so the coexistence at t = 11.3 is a window rather than a state. ADR-279.


## 2026-12-10 - Measured: the Z3 deceleration is partly physical, partly the grid

The question that decides whether the late series means anything is whether Z3's deceleration is physics or resolution loss. At t = 20.5 the answer is both, and separable. While the field is resolved (max_bond <= 0.5, the last such chunk being t = 14) the local exponent already falls from 0.998 at t = 1.5 to 0.748 at t = 14, so the deceleration begins and largely occurs in the resolved regime. But max_bond passes 1.0 at t = 18.56 and reaches 1.484 by t = 20.5, and over all 40 chunk increments corr(dZ3, max_bond) = -0.857: the slowing is strongly coupled to the loss of resolution, and at t = 19 the exponent has fallen to 0.583. Consequence: the projected peak Z3 ~ 0.854 at t ~ 31 is fitted mostly through the under-resolved regime and is recorded as an upper bound of doubtful standing rather than a prediction. The defensible statements are the two measured ones, and a clean late-time law needs max_bond < 0.5 at t = 30, which N=128 cannot provide. ADR-280.


## 2026-12-10 - The Hopf charge is intact; the apparent decay is the Nyquist band

A direct low-pass measurement overturns the projection recorded an hour earlier. At t=22.0 the full-band estimator reports H = 0.624496, and low-passing the same snapshot gives H = 1.000000 for every cutoff from kc=6 to kc=24, 0.999846 at kc=32, 0.996603 at kc=48, with the entire apparent loss confined to the Nyquist band kc=48..64 of the 128^3 grid. The same snapshot has max_bond = 1.591, so the core is under-resolved by more than a grid cell and the high-k band is exactly where the grid cannot represent the field. The analysis loader reproduces the run's own value to six figures (0.624496 against 0.624495636), so the conflict is with the interpretation and not the number. Consequences: at t=22 order (Z3 = 0.778659) and topology (H = 1.000000 on resolved scales) do coexist, the earlier 'texture unwinds into the ordered phase' reading was the grid, and H's decline in this series is a resolution diagnostic rather than a physical decay. Claim 15 at N=128 is therefore the strong statement: the order parameter grows to at least 0.78 while the resolved Hopf charge stays at 1. ADR-281.


## 2026-12-10 - The low-pass result confirmed at a second snapshot

The Nyquist-band reading is robust across time. At t=22.0 the full-band Hopf charge is 0.624496 and the low-passed value is exactly 1.000000 for kc=6..24; one time unit later, at t=23.0, the full-band number has fallen to 0.528071 while the low-passed value is still exactly 1.000000 for kc=6..16, 0.999962 at kc=24 and 0.994308 at kc=48. So the full-band number falls by 0.096 while the resolved charge does not move, and the loss deepens as max_bond grows from 1.591 to 1.623. Two snapshots, not one: the apparent decay is a diagnostic of how much of the field has been pushed below the grid scale. ADR-282.


## 2026-12-10 - Annihilation needs opposite charges; relaxation alone consumes nothing

The B10 series raised whether disorder consumes topological charge, and the answer differs by model. In the normalised O(3) model the Hopf charge is an integer invariant and the per-step renormalisation forbids the only channel that could destroy it, a vanishing amplitude - which is why the apparent fall to 0.53 turned out to be the Nyquist band. A Ginzburg-Landau field has that channel, and two seeded gases give a clean contrast: eight +1/-1 pairs drop from 28 to 12 defects in 2000 steps while sixteen +1 vortices stay at 24. The control is decisive - the same-sign gas loses just as much energy (773 -> 503 against 499 -> 310) with no charge loss at all, so relaxation is not consumption and annihilation needs opposite charges to be present. The contour_winding(45) reading was 0 for both gases including the sixteen-vortex one, so the defect counts are what is quoted. ADR-283.


## 2026-12-10 - B10 complete at t=30: Z3=0.872 with the Hopf charge intact

The run finished all sixty chunks. Z3 rises to 0.872289 at t=30, crossing 0.5 at t=11.287 and 0.8 at t=23.364, and the increment fit puts the peak at 0.896 near t=36.5, beyond the end. The full-band Hopf estimator reads 0.191088, but the low-passed charge at the same snapshot is exactly 1.000000 for kc=6..8, 0.999995 at kc=12, 0.999551 at kc=24 and 0.964054 at kc=48: the resolved field carries unit charge even with the core under-resolved by 1.75 grid cells. So both halves of the projection recorded at t=19 were wrong - Z3 overshot the 0.854 peak figure and H did not reach zero but levelled, because the linear extrapolation ran through the unresolved band. The exponent remains non-constant (p = 1.1015 - 0.0281 t, zero at 39.2), so there is no power law, only a measured curve. Final claim-15 statement at N=128: order and topology coexist for at least nineteen time units after the crossing; what happens next is unavailable because the core leaves the grid at t=14.35 (bond>0.5) and t=18.56 (bond>1.0). ADR-284.


## 2026-12-10 - D23 started, and its control failed: the transport was a diffusion

The claim-15 model has no transport at all, so D23 added advection to ask whether its ordering is a fluid effect. The three-arm design - relax only, advect only, both - was accepted with the advect arm as a hard control: an incompressible flow permutes the field without changing any statistic, so Z3 had to stay at 0 and H at 1. It did not. Z3 rose to 0.033 and the Hopf charge fell to zero, which is the signature of a numerical diffusion rather than a transport: the trilinear semi-Lagrangian scheme with renormalisation has D ~ CFL(1-CFL)dx^2/(2dt) = 2.72 in box units, larger than the advection itself. The headline comparison (both 0.808 against relax 0.821) therefore cannot be read as survival; subtracting the diffusion's crude contribution gives about 0.775, so transport may suppress ordering by roughly 6%, and the two effects cannot be separated by this design. The question stays open with the requirement named: unitary transport, either spectral for a uniform or linear strain flow or a high-order scheme whose diffusivity is shown to scale away. This is the eighth apparent result stopped by a control, and the first where the control was a required symmetry rather than a converged number. ADR-285.


## 2026-12-10 - D23 second attempt: cubic interpolation fails the control too

With the linear scheme's diffusion measured at D ~ 2.72 in box units, the transport was rebuilt with cubic Catmull-Rom interpolation to cut it by about a factor four and the neutrality control re-run. It fails: the order-parameter drift falls from 0.033 to 0.012 against a pre-set threshold of 0.005, and the Hopf number, which was collapsing to zero under the linear scheme, now oscillates through negatives (0.719, 0.889, -1.111, -0.305, -2.298, -1.255). That the better scheme makes H worse is not a paradox: H is a full-band estimator dominated by Nyquist modes, so it is the most sensitive possible probe of a diffusive scheme and a useless criterion for one - the correct control is the low-passed charge that the B10 analysis already uses. Two schemes have now been tried and both fail neutrality, so D23 remains open with the requirement unchanged: a unitary transport. The cubic arm also rises then falls (0.026, 0.032, 0.023, 0.012), which is what smoothing does to a texture - it manufactures coherence and then dissolves the structure carrying it. The relax arm reproduced the earlier run to six decimals. ADR-286.


## 2026-12-10 - D23 answered: exact shear transport passes the control, ordering survives with 3.5% loss

Both interpolation schemes had failed the neutrality control because both are diffusions. A shear needs no interpolation: along each line of constant (y, z) the flow is a translation whose length grows with y, and a translation of a band-limited field is a phase factor in x-Fourier space, so the operator is unitary by construction. With gamma = 2, displacing the top of the box by three box crossings over t = 3, the three arms are relax 0.821088, shear 0.000000 and both 0.792323. The control passes exactly - Z3 is 0.000000 at all seven samples of the shear arm, as uniform transport must leave the order parameter - and both/relax = 0.9650, so transport removes 3.5% of the ordering and creates none of it. The answer to the question D23 was built for: the claim-15 ordering is generated by the dissipative sector and survives transport; it is a condensate property robust to flow, not a fluid effect. The residual H loss in the shear arm (1.000 to 0.754) is the projection back onto the unit sphere after a shift, plus the full-band estimator's Nyquist sensitivity. ADR-287.


## 2026-12-10 - Is the relaxation the expansion? Two tests, both negative

The suggestion that the ordering might be cosmic expansion under another name was tested rather than argued. Expansion red-shifts (k -> k/a, peak moves, power preserved) while relaxation damps at fixed k (peak stays, power falls); comparing the analytic seed with the t=30 snapshot gives normalised fluctuation spectra of 1.000/0.19576/0.02926 at k = 1/2/3 for the seed and 1.000/0.28239/0.06089 for the relaxed field, with total power falling to 0.855. The peak stays at k=1, where a doubling of the scale factor would have moved it to k=2, so the smoothing is a damping and not a redshift. The second test needs no new run: the B10 evolution has H=0 (fixed box, no scale factor) and orders anyway, and its rate is set by the grid (lambda ~ N^-2.76) rather than by a cosmological rate. So relaxation is not the expansion; the converse is standard physics - expansion can act as a relaxation channel through cosmic no-hair, perturbations decaying as exp(-c H t) - but nothing in this model has a metric. ADR-288.


## 2026-12-14 - The corrected quench reaches t=30: two-time-scale order (DH-1), frozen texture

Chunk 88 was retried after a transient host exit-101 and the corrected-generator quench (n64g_s1) completed chunks 89-100: Z3w 0.90875 (t=26.4) -> 0.91725 (t=30.0), wall 0.6239 -> 0.6204, weighted vacua 0.3386/0.3318/0.3296 -> 0.3392/0.3323/0.3285. The order is still rising ~0.0022/unit. Refitting the full series rejects the single exponential (A=0.9098, RMS 0.0093, -0.0092 at t=30) and supports the pre-registered DH-1 two-time-scale form: A=0.9507, tau_f=3.00, tau_s=15.5, RMS 1e-4. The wall does not share the slow clock (its exponential fit runs to the 40-unit grid edge), so the phase order relaxes while the lattice-scale texture stays nearly frozen. The t=30 metric rows are reproducible with the new committed analyzers examples/z3_domain_metrics.rs (reproduces the recorded t=25.2/t=26.1 rows exactly) and examples/z3_quench_fit.rs. ADR-331.

## 2026-12-14 - The DH-1 two-scale quench fit passes an out-of-sample test at t=36

The driver chunk bound was raised to 120 and the corrected-generator quench continued from t=30.0 to t=36.0 (chunks 101-120). The t<=30 two-scale fit had predicted Z3w(33.0)=0.9233 and Z3w(36.0)=0.9281 before the run; the measured values are 0.92338 and 0.92868 (deviations +8e-5 and +6e-4). Refitting the extended series moves the parameters by <=0.0003 (A=0.9508, tau_f=3.00, tau_s=15.50, RMS 2e-4), so the pre-registered two-time-scale form holds out of sample and the ~0.95 phase-order asymptote is now prediction-backed. The wall keeps its own slow clock (0.6201 -> 0.6154) and the weighted vacua drift to 0.3401/0.3334/0.3265 (2.0% vacuum-0 excess, not selection). ADR-332.

## 2026-12-14 - DH-2 answered: there is no basin boundary, the smooth state is marginal

A 'mix' seed mode (smooth analytic field plus eps times an isotropic Gaussian direction per interior site) was swept over eps = 1e-4..1.6 with the analytic control and the pure quench, 10 chunks each (t=3.0), and the eps=1e-4 run was extended to t=9.0. The wall crosses over continuously from the control 0.0318 to the quench 0.6449 and the energy from 1044.6 to 34024.1: there is no finite critical noise, so the metastable-basin picture is wrong. The smooth state is marginal - any nonzero eps (down to 1e-4) seeds a label haze (wall ~0.20 at t=3) within t<1 while energy stays identical to the control (relative 1e-5) and Z3w tracks the analytic trajectory to 5 digits (t=9.0: 0.99355 vs 0.9935), and the haze anneals slowly (0.2403 at t=0.9 -> 0.1410 at t=9.0) without reaching the analytic 0.032. The 60-73x energy gap is the eps=0 to eps=infinity endpoint ratio of one continuous family, not a barrier between two attractors. The metrics tool now prints the driver's energy (mu=20) as a trailing column. Data: results/z3_basin_eps.csv. ADR-333.

## 2026-12-14 - The DH-2 haze anneals exponentially; the smooth basin does attract

The eps=1e-4 mix run was extended from t=9.0 to t=18.0 (chunks 31-60). The wall lands at 0.1198 (t=12.0), 0.1025 (t=15.0) and 0.0878 (t=18.0) against the pre-registered exponential prediction 0.112/0.095/0.081. Fitting the wall trajectory over t=0.9-18.0 gives a single exponential A=0.0487, tau=11.14 (RMS 0.0015), or a two-exponential form with a slow tau_s=15.00 (RMS 2e-4); both agree on an anneal time of 11-15 and an asymptote near the analytic 0.032. So the low-eps haze is transient: the smooth state attracts at zero energy cost on a ~12-15 time scale, while the quench's frozen labyrinth (wall 0.63, t=36) is the genuinely different high-energy end of the same continuous family (ADR-333). Data: results/z3_basin_eps.csv. ADR-334.

## 2026-12-14 - DH-3 answered: the doublet splitting is multiplicative, not an offset

Reading the four measured shapes from the H1 charge fit, the doublet half-splittings are 0.04592 (leptons) and 0.06153 (quarks), 34% apart, so the ADR-329 constant-offset delta was an artifact of the additive basis; splitting/center is 0.06946 vs 0.07236 (4.1% apart). The doublet centers (0.66118, 0.85026) are linear in hypercharge with fitted slope 0.35350, numerically the Koide ratio 1/(2 sqrt 2) (0.04%). A one-scale model r = r0 (1 + alpha Y)(1 + kappa tau) with alpha = 1/(2 sqrt 2), kappa = alpha/5 and only r0 free reproduces all four shapes at RMS 0.00115 (max 0.00150); the freely fitted version gains nothing. Predicting from the lepton doublet alone gives the quark center to 0.02% and the quark splitting to 4% (2.3% with kappa = alpha/5). The two shape constants are post-hoc numerical matches, not derivations; the Koide ratio as the hypercharge slope is the sharpest remaining hint. Data: results/dh3_doublet_relation.csv. ADR-335.

## 2026-12-14 - DH-4 stays open by construction; the register is fully dispositioned

The texture-to-ratio coupling cannot be tested without a unified model the current Lagrangian lacks, so DH-4 is recorded as open with its minimal operators and a falsifier. The two lowest-dimension Z3-preserving couplings (a potential-type g Z3w anisotropy of the circulant and a derivative-type g' (d n)^2 |m|^2 term) both reduce for a fixed background to r_eff = r0 (1 + g_wall * wall); the corpus gives no constraint because every sector shape is measured in one vacuum texture state. The falsifying measurement is a sector shape in a controlled texture background (matter in the quench labyrinth versus the smooth basin): a shift proportional to the wall confirms the coupling, an invariance bounds it. With DH-1 confirmed, DH-2 and DH-3 answered, every pre-registered hypothesis is now dispositioned. The lepton shape sits at the Koide point to 4e-6 relative (0.707104 vs 0.707107), the fixed point the doublet model perturbs. ADR-336.

## 2026-12-14 - Swarm audit corrects DH-3's precision and bounds the unified model

A 10-agent research swarm audited the recorded data. Its central challenge to ADR-335 was independently reproduced here with an exact linear-reduction least squares (no grid): the true free fit is kappa=0.071267 (the quoted 0.0715 was a 0.0005-grid point), alpha=0.353470, r0=0.803018, in-sample RMS 0.0010703, max 0.001277 (not 0.001429). Leave-one-out residuals are +0.0041/-0.0036/-0.0053/+0.0046 (RMS 0.0045), so the in-sample RMS is interpolation of four points with three parameters; the only predictive statement is the center law (quark center to 0.02% from the lepton doublet, splitting to 4.0%). kappa/alpha=0.2016 is 0.8% from 1/5 but nothing derives it; the per-doublet ratios 0.1964/0.2047 bracket it and no Casimir/trace/CG/colour candidate lands within 10%. alpha's match survives only as the convention-free invariant alpha(Yq-Yl)=0.235647 vs 1/(3 sqrt2)=0.235702 (0.023%). The heaviness sign is now derived: tau=sign(Y T3) gives (+,-,+,-) for (e,nu,u,d) exactly. DH-4 cannot be tested without three spectator root fields (9-21 min). The neutrino shape ratio is predicted to 0.25% but the absolute scale is not (forced m_nu~0.44 MeV, 1e7 too large). Fatal: circulants share the Fourier basis, so the model predicts CKM=PMNS=identity, which is falsified. No Z3-to-ratio constant exists (120 pairs, closest traps are monotone crossings). ADR-337.

## 2026-12-14 - DH-4 is computable: the texture-to-ratio transfer function is 0.2-0.9

The swarm's minimal extension was built and run: three spectator root fields lambda_k(x) carrying the circulant family matrix at each site, anchored to the DH-3 vacuum shape by a confining potential, relaxed on the two frozen N=64 backgrounds (smooth wall 0.0318 and quench wall 0.6449 at t=3.0) under the two ADR-336 operators. The g=0 control reproduces the input shape exactly (r=0.707100 on both backgrounds). The small-g slope of delta r = r(quench)-r(smooth) is -0.497 per unit g for the canonical Z3w operator, +0.875 for the wall variant and +0.023 for the derivative operator. The sign distinguishes the operator's texture dependence: the quench pushes the shape down under Z3w (local order 0.609 vs 0.979) and up under the wall measure. Detection reach: a two-texture shape measurement at 1e-3 would see g_wall >= 5.4e-3 (Z3w) or 1.9e-3 (wall). The first stage ran non-perturbatively (a weak quartic let the fields grow 3.5x) and was rerun with u=5 and g<=0.1; the scan costs 5.3 min for 30 points. The swarm's claim that the derivative operator gives delta r = 0 holds only in the pure harmonic limit; with the anharmonic potential the response is second order (+0.026 at g=0.10 on the quench). Data: results/dh4_spectator_roots.csv. ADR-338.

## 2026-12-14 - The t=48 extension rejects the 0.9508 asymptote and the vacua drift

The corrected-generator quench was extended from t=36 to t=48 (chunks 121-160, driver bound raised to 160, same seed). The pre-registered prediction from the t<=36 two-scale fit was Z3w(48.0)=0.9404; the measured value is 0.94420, a +0.00384 deviation outside the pre-registered +-0.002 window, so that asymptote is rejected. The residual grows monotonically through the extension (+1e-4 at t=33, +6e-4 at 36, +1.1e-3 at 39, +3.8e-3 at 48). Refitting over t<=48 gives A=0.9561, tau_f=3.05, tau_s=17.00 at RMS 4e-4: the asymptote moved +0.0053 between the two windows and each extension raises it, so A is not converged and the tail is slower than the fitted exponential; the honest limit at t=48 is > 0.944. The wall keeps decaying (0.6154 -> 0.6064), so the texture is frozen only relative to the phase clock. Unexpected: the weighted vacua drift monotonically away from 1/3 (vac2 0.3285 -> 0.3225, -1.4% -> -3.2% of 1/3 between t=30 and 48, roughly 0.15%/unit, no plateau), so the early Z3 symmetry is not a long-time property and "no vacuum selection" holds only in the early window. Data: results/z3_quench_gauss.csv, results/z3_asymptote_fit.csv. ADR-339.

## 2026-12-14 - The late quench selects vacuum 1 in the bulk; the vac0 excess was the boundary

The quench was extended from t=48 to t=72 with two pre-registered extrapolations: the t<=48 two-scale fit predicted Z3w(60)=0.9495 and Z3w(72)=0.9529, the linear late trend predicted 0.9580 and 0.9717. The measured values are 0.954874 and 0.961597, so both predictions are rejected; the growth decelerates (slope 0.001147 at t=45-48 -> 0.000764 at 57-60 -> 0.000334/unit at 69-72) but slower than any fixed two-exponential, and the window fits keep raising the asymptote (0.9508 -> 0.9561 -> 0.9632 -> 0.9658) and the slow clock (15.5 -> 20.5), so A is not converged and the limit at t=72 is > 0.9616. A new boundary audit separates the fixed [0,0,1] shell from the bulk: in the deep interior (margin 8) the weighted vacua go 0.3345/0.3316/0.3339 (t=3) -> 0.3347/0.3493/0.3159 (t=72), a monotone drain of vacuum 2 into vacuum 1 out of the initial minimum, while vacuum 0 is only transiently elevated (0.3402 at t=36) and ends at 1/3. The earlier "vacuum 0 excess grows" reading (ADR-339) is retracted: the full-box 0.3430 vac0 comes from the phase-0 shell. The texture phase does not rotate (theta < 1.4e-4 rad), so the drift is domain conversion. The deep interior is more ordered than the box (Z3w 0.9713 vs 0.9616 at t=72, wall 0.5800); energy decays to 9.16e3 while the Hopf charge grows from -1.58 (t=48) to +11.28 (t=72). Data: results/z3_quench_gauss.csv, results/z3_boundary_audit.csv. ADR-340.

## 2026-12-14 - The quench is periodic and the late drift is seed-independent in direction

A seed-2 run (n64g_s2, t=3..36) and a sub-volume audit corrected two ADR-340 claims. First, the recorded quench has no Dirichlet boundary: a run launched with the periodic mode reproduces field_1 and field_10 byte-for-byte (identical SHA256), site (0,0,0) at t=3 holds a free unit vector rather than [0,0,1], and both the driver's update loop and the periodic neighbour derivative show the run was always fully periodic. ADR-340's "fixed [0,0,1] shell pins phase 0" is therefore retracted. Second, the sub-volume fractions are samples of a large-domain mosaic: at t=36 seed 1 reads 0.3401/0.3334/0.3265 over the full 64^3 box, 0.3402/0.3373/0.3225 over 48^3, 0.3253/0.3557/0.3189 over 40^3 and 0.3244/0.3656/0.3100 over 32^3, a spread that grows as the volume shrinks (32^3: +-0.02). Seed 2's interior reads 0.3344/0.3422/0.3234, so the interior "vacuum 1 winner" is not seed-independent and is withdrawn. What IS seed-independent is the whole-box direction: seed 1 moves vacuum 0 up and vacuum 2 down by +0.0068/-0.0068 at t=36 (and +0.0097/+0.0050/-0.0147 at t=72), seed 2 by +0.0084/-0.0097 at t=36, with vacuum 1 parked at 1/3 in both. Seed 2 orders slower in the box (Z3w(36)=0.849 vs 0.929) while the central 48^3 agrees (0.9337), so the seeds differ in where the disorder sits, not how much exists. The raw generator already has a vacuum-1 deficit of ~0.001 at t=0.3 in both seeds, 10x smaller than the drift and not ordering-preserving; whether the shared drift is residual generator bias or dynamics is open, and the cheap next test is a third seed. Data: results/z3_seed2_quench.csv, results/z3_boundary_audit.csv. ADR-341.

## 2026-12-15 - The generator is unbiased and the solver is exactly Z3-covariant

Two cheap tests closed the ADR-341 open question and retracted one of its claims. First, rebuilding the driver's splitmix64 + Box-Muller unit field for 48 seeds at N=64 with no evolution gives mean weighted-fraction deviations +0.000056/+0.000023/-0.000079 (SEM ~0.00013, i.e. 0.5/0.2/0.6 sigma) with per-seed scatter 0.00089, so the initial condition carries no vacuum preference down to 0.0002. Second, rotating a checkpoint by +120 deg about z and continuing the same field one chunk in matched mode reproduces the rotation of the unrotated trajectory to max|rotate(src)-rot| = 1e-14 at chunks 11 and 12, with the vacuum bins mapping as rot=(src2,src0,src1) and energy, Hopf charge and Z3w identical to every printed digit. With an unbiased generator and a covariant solver the fraction distribution is invariant under all six permutations of the vacua, so two seeds agreeing in ordering has probability 1/6: ADR-341's "the drift direction is seed-independent" is retracted as a two-sample coincidence, and no vacuum can be dynamically preferred. Building the test exposed a driver ambiguity: the frozen [0,0,1] shell was tied to the name quench, so continuation runs silently froze the outer layer. quench and periodic are now identical (byte-identical chunk-1 fields, hash 0125A2..., the recorded seed-1 value) and a new explicit shell mode is the Dirichlet variant. Provenance: the t<=30 series is fully periodic, but the t=30..72 extension ran in the old quench mode that froze a seed-specific outer shell and carries an unmeasured seed-specific boundary influence; those points must be re-measured in a clean periodic continuation. Data: results/z3_generator_bias.csv, results/z3_rotate_covariance.csv. ADR-342.

## 2026-12-15 - A clean periodic re-run corrects every late point; the asymptote converges

Regenerating the checkpoint chain (lost to temp cleanup) with the corrected driver produced an exact reproduction test of the published series: a fresh periodic chain matches every recorded row from chunk 6 to chunk 87 to the printed precision (delta 0.00000), then diverges from chunk 88 - exactly where the historical chain was resumed after the exit-101 panic - and the divergence grows monotonically to +0.00146 at chunk 100. So the published series is periodic only to t=26.1, and every point from t=26.4 onward carries a frozen-shell artifact (results/z3_periodic_repro.csv). The clean series (results/z3_quench_periodic.csv) supersedes it: Z3w 0.91871 (t=30), 0.95094 (48), 0.96338 (60), 0.97125 (72); energy at t=72 is 7643 (was 9157, 17% lower) and the wall reaches 0.5908. Late-window single-exponential fits give A = 0.9820/0.9856/0.9843 for t>=18/30/48 with tau = 24.3/27.3/25.7 (RMS 6e-4 to 4e-5), stable to +-0.002, so A = 0.985 +- 0.002 and tau = 26 +- 2: the asymptote converges, and the earlier "A is not converged, tail slower than exponential" reading (ADR-339/340/341) is retracted as a shell artifact. The full-window two-exponential fit gives A=0.9813, tau_f=3.20, tau_s=24.0 at RMS 7e-4, so DH-1's two-scale structure survives with a slow clock of 24 (not 15.5) and an asymptote of 0.981 (not 0.951). The late Hopf-charge growth is real and stronger in the clean box (-0.26 at t=48 to +18.1 at t=72, versus +11.3 contaminated), so the twist accumulates in the bulk. Pre-registered next test: Z3w(100) = 0.980 +- 0.002; Z3w(120) = 0.983 +- 0.002. ADR-343.

## 2026-12-15 - The clean asymptote passes its pre-registered t=100 test

The clean periodic chain was extended from t=72.0 to t=99.9 (chunks 241-333, 23.5 s/chunk) to test the prediction recorded in ADR-343 before the run. Five measured points land inside the pre-registered +-0.002 window: 0.97426/0.9741 (t=78), 0.97658/0.9763 (84), 0.97852/0.9782 (90), 0.98022/0.9796 (96) and 0.98111/0.9804 (99.9), with signed residuals +0.0002 to +0.0007 and a monotone ordering rather than a single lucky point. Refitting the extended series gives A = 0.9848/0.9865/0.9869/0.9878 for windows t>=18/30/48/72 (tau 25.7/28.0/28.8/30.8, RMS <=7e-4), so A = 0.986 +- 0.002 and tau = 28 +- 3; a mild upward drift of A remains but is 5x smaller than the contaminated-series inflation that ADR-339 misread. The full-window two-exponential fit gives A=0.9844, tau_f=3.25, tau_s=25.5 at RMS 8e-4. The late Hopf twist rises from -0.26 (t=48) to a peak of +33.13 at t=90 and then falls to +30.07 at t=99.9, so it saturates and reverses rather than diverging. The vacuum redistribution continues slowly (0.3488/0.3360/0.3151 at t=99.9, deltas +0.0155/+0.0027/-0.0182, still a single-seed fluctuation). Data: results/z3_quench_periodic.csv. ADR-344.
<!-- coderabbit-ai-generated:v1 -->

## 2026-12-13 - Scope of the spurion and Hopfion simulations

The homogeneous modulus-weighted sum excludes the unequal phase targets
even with a free shared offset. Hessian rank alone neither counts tunable
couplings nor proves global uniqueness; this corrects the rank
interpretation in the December 8 entries. The Hopfion resolution pilot
compares grids at equal volume weighted flow time and finds that the
choice of clock explains much of the early triatic ordering gap. Claim 15
retains its existing status. See [simulation batches](paper/simulation_batches.md)
for the evidence, exact scope, and next experiments.

<!-- /coderabbit-ai-generated:v1 -->


## 2026-12-15 - The 17 CodeRabbit pull requests are verified and integrated

The open PR batch (#1-#17, opened 2026-12-13) was triaged: they are five lines, not seventeen independent changes. Standalone are #1 (spurion scope and Hopfion flow clock), #2 (Fourier flavor holdout) and #4 (CKM shared-site holdout); #3-#17 form two stacks (Hopfion #3->#5->#6->#7->#9->#11->#13->#15->#17 and quark #8->#10->#12->#14->#16), so the five tips #1/#2/#4/#17/#16 carry all fifteen commits and 51 files. Verification in an isolated worktree: the merged tree builds every example, passes 594 tests with 0 failed, passes the hygiene scan with no findings, and the committed CSVs reproduce (two byte-exact, two to 1e-16 in near-zero controls, and hopfion_flow_clock byte-exact in 28 s). PR #1 independently rederives the H4 unit-artifact result that the comparable gradient-descent time is raw_time*dx^3, and corrects an overclaim from the 2026-12-08 entries: Hessian rank counts independent charge vectors, not tunable coefficients. The five tips are merged into local main, with a follow-up adding the .github line the merge made necessary in README and regenerating the codebase map; gates 4/4. The PRs are closed on the forge with a pointer to the local integration, because origin/main is 274 commits behind local main and merging them there would publish a main line missing the work they build on. The Hopfion analyses use frozen faces by design and are a different problem from the periodic quench of ADR-343. Claim 15 unchanged. ADR-345.

## 2026-12-15 - origin/main is synced to the local line

The PR integration of ADR-345 brought the Dependabot commit into the local history, so origin/main became an ancestor of local main (298 commits behind, 0 ahead) and the sync was a plain fast-forward. Local main was pushed to origin/main through the gated aikit push path; gates 4/4 passed; origin/main now equals the local head and the forge contains the full local research line. The closed PRs keep their ADR-345 disposition (their commits are the merge commits in the pushed history). ADR-346.

## 2026-12-15 - The t=120 prediction is met at its edge, and A is still creeping

The clean periodic chain was extended from t=99.9 to t=120.0 (chunks 334-400, 47-85 s/chunk, periodic mode) to test the second pre-registered prediction (ADR-343: Z3w(120)=0.983+-0.002; ADR-344 refit: 0.9833). The four measured points are 0.98226/0.98326/0.98405/0.98479 at t=105/110.1/114.9/120, all inside the window but all positive residuals (+0.0009 to +0.0017, +0.0015 at the last point against the refit). Refitting on t<=120 moves the late-window single-exponential A up again: 0.9860/0.9873/0.9880/0.9894 for t>=18/30/48/72 (tau 26.5/28.8/30.5/35.4), against 0.9848/0.9865/0.9869/0.9878 on t<=100, so ADR-344's A=0.986+-0.002 is withdrawn: the asymptote is still creeping, A > 0.989, and stretched (A=0.992, beta=0.42) or algebraic (A=0.998, p=1.41) tails point at a limit in 0.99-0.995. At t=120 the wall is 0.5803, the weighted vacua are 0.3525/0.3348/0.3127 (deltas +0.0192/+0.0015/-0.0206), energy 4623.9, and the Hopf twist keeps falling from its t=90 peak (+27.85 at 105, +23.10 at 120). Data: results/z3_quench_periodic.csv (now to t=120). ADR-347.

## 2026-12-15 - The t=150 point rejects the single-exponential tail; the algebraic form is stable at A=0.997

The clean periodic chain was extended from t=120.0 to t=150.0 (chunks 401-500, periodic mode). Eight predictions for Z3w(150) were pre-registered from the t<=120 fits (spread 0.9853-0.9901). The measured points are 0.98612/0.98670/0.98727/0.98773/0.988127 at t=129.9/135/140.1/145.2/150.0. The lower single-exponential windows miss by +0.0014 to +0.0028 (exp t>=18/30/48 predict 0.9853/0.9862/0.9867), exp(t>=72) is still low by +0.0007, while stretched(t>=48) 0.9878 (+0.0003) and algebraic(t>=48) 0.9884 (-0.0003) land on the measurement. Refitting on t<=150 moves the single-exponential A up again in every window (0.9874/0.9885/0.9894/0.9907/0.9909 for t>=18/30/48/72/100); the stretched form gives A=0.991-0.994 (beta 0.4-0.7); the algebraic form gives A=0.9972/0.9961/0.9972 for t>=48/72/100 (p=1.445/1.545/1.400), the most stable asymptote. Best description: Z3w = 0.997 - 12.5/t^1.445, limit in 0.993-1.0. At t=150 the wall is 0.5774, weighted vacua 0.3555/0.3335/0.3110, energy 3808.4 and the Hopf twist 11.07 (down from 23.10 at t=120). Data: results/z3_quench_periodic.csv (now to t=150). ADR-348.

## 2026-12-15 - Second swarm audit: confirmed tail and energy, killed Hopf plateau, corrected wall slope

Six free Muse Ember agents analysed the t<=120 clean series (reports folded into reports/combined/fluid-universe-swarm2-2026-12-15.md, inbox cleared). The t=150 point already measured in ADR-348 tests five of the six. Confirmed: the stretched/two-exponential tail (agent Z3w(150)=0.9878 vs measured 0.988127, +0.0003; next prediction Z3w(180)=0.9894) and the exponential energy tail (refit on t>=30 gives E_inf=3300, tau=39.5, RMS 33.8). Falsified by t=150: a Hopf-twist plateau at H~22 (H(150)=11.07; a plateau+exp fit collapses to H_inf=0, post-peak exp-to-0 A=129 tau=68.2 RMS 1.39). Mosaic: xi(36)~4.5 cells, xi(72)~6.3, no conventional coarsening, wall falls only 6-10%, N=64 not self-averaging (+-0.015-0.02 fraction uncertainty). Wall-Z3 geometric law falsified (1-Z3w=c*wall, c drifts 0.466->0.026); the report's wall slope correction is right: ~-2.2e-4/unit (verified -2.1e-4 at 105-120, -0.97e-4 at 120-150), not -0.003 as the t=150 pre-registration line said. Vacuum drift is a ~1.3 sigma single-seed fluctuation (cheapest test: fresh clean seed to t=36). ADR-349.

## 2026-12-16 - Seed 3 repeats seed 1's ordering; the initial d0 sign is the likely seed

A clean periodic seed-3 run to t=36.0 (120 chunks, N=64) was the pre-registered test from ADR-349. Seed 3 reads Z3w=0.93255 (seed 1: 0.93221) and weighted vacua 0.3444/0.3283/0.3273 (seed 1: 0.3409/0.3331/0.3260): same ordering (vac0 high, vac2 low), the 1/6 coincidence branch rather than the expected different-ordering (5/6) outcome. The likely source is the initial condition's tiny anisotropy: from the 48-seed unbiased table (results/z3_generator_bias.csv) seeds 1, 2 and 3 all start with d0>0 and d1<0 (seed 1 +4.2e-4, seed 3 +2.1e-3), and the final drift sign follows the initial sign by 5-18x amplification. The 48-seed table is balanced overall (d0>0 in 26/48), so the shared quadrant is a coincidence. Seed 4 has the opposite initial sign (d0=-1.538e-3, d1=+8.83e-4, d2=+6.56e-4) and is pre-registered to come out vac0 low at t=36. Data: results/z3_seed3_quench.csv. ADR-350.

## 2026-12-16 - ADR text repair: PowerShell here-string escapes had corrupted ADRs 331-350

A swarm numeric audit (report 19) flagged a mismatch in ADR-337 (quark-center prediction 0.85010 quoted vs 0.850441 in results/dh3_doublet_relation.csv). Root cause: the ADRs in the range 331-350 were appended with PowerShell double-quoted here-strings, and PowerShell treats a backtick as an escape: backtick-0 became NUL (the leading 0 of numbers was replaced), backtick-a/b/t/f/r became BEL/BS/TAB/FF/CR (alpha, beta, tau, fluid, results), and backtick-n became a newline (3 line breaks). No other tracked file was affected (decisions.md had 158 control bytes; everything else 0). The damage was repaired mechanically (control char -> the swallowed letter, 3 line breaks re-merged, unbalanced code backticks dropped in the affected range) and the ADR-337 numbers set to the CSV values (center prediction 0.850441 vs 0.850259; splitting 0.059068 vs 0.061527). The gate re-passes after the repair. ADRs before 331 were written with single-quoted or editor paths and are clean.

## 2026-12-16 - Seed 4 flips the vacuum drift sign; third 20-agent swarm audit

Seed 4 (initial d0=-1.538e-3, opposite to seeds 1-3) was run clean and periodic to t=36 (chunks 1-120, N=64). At t=36 it reads wvac=0.3278/0.3408/0.3313 (d=-0.0055/+0.0075/-0.0020), vac0 LOW, the reverse of seeds 1 (0.3409/0.3331/0.3260) and 3 (0.3444/0.3283/0.3273): the initial-sign memory is confirmed and the additive common-drift model is falsified. The amplification is nonlinear: d0(36)/d0(0)=18.1 (seed 1), 5.3 (seed 3), 3.6 (seed 4), and the d0-only extrapolation over-shot 5x. d1's initial sign tracks too, d2's does not. Z3w(36)=0.93213 matches seed 1 (0.93221) and seed 3 (0.93255), so the ordering curve stays universal (also E 14248.3 vs 14150.9/14176.8, wall 0.6109 vs 0.6143/0.6108). ADR-351.

The third swarm (20 free agents; 9 initial OpenCode-pool agents hit the free usage limit and were re-dispatched on the Command Code pool; reports folded into reports/combined/fluid-universe-swarm3-2026-12-16.md) confirmed the stretched/algebraic tail (A=0.995+-0.003; Z3w(180)~0.990, Z3w(200)~0.9908 vs exp 0.9889), the exponential energy tail (E_inf~3300, tau~39.5), and a 1-D slow manifold in (E,wall,Z3w) (seeds 1 and 3 lie on the same E(Z3w) to 0.5%); it found the wall is nearly at its 0.578 plateau (stretched A=0.5779, tau=49.9, beta=1.36), the Hopf decay is accelerating (stretched 40 exp(-(t/144)^3.41) RMS 1.00; best-AIC finite-time extinction at t~163; H(180)=5+-5), four separate clocks (tau_E~38, tau_Z~46-81, tau_H~68) with E-3300 ~ (1-Z3w)^2.07 (rel. resid 1.9%), and the analytic seed tail is exponential (tau~1.5). Ratio sector: independent DH-3 recompute matches ADR-337 exactly (r0=0.803018, alpha=0.353470, kappa=0.071267, RMS 0.001070, LOO 0.004462); the Y*tau cross-term is required (dAIC +15.9) but the multiplicative constraint is not proven; arithmetic-tensor Bose/Fermi moves give no CKM ansatz. DH-4 has only a conditional bound g_wall < ~2.1e-3 (wall variant) from the DH-3 residual; no empirical bound exists, and the cheapest real test is one dh4_spectator_roots run on two frozen backgrounds. ADR-352.

## 2026-12-16 - Checkpoint microstructure: staggered rho, interpenetrating label networks (ADR-353)

The fourth swarm could not run (both free pools exhausted), so four of its analyses were done directly from the clean checkpoints at t=36,72,120,150. (1) A numpy port of hopf_charge_spectral reproduces the driver table exactly (H=0.4125, 18.1200, 23.1031, 11.0748 at t=36,72,120,150). (2) The field is strongly out-of-plane and staggered in the in-plane amplitude: mean rho=0.567, 52% of sites have |nz|>0.8, and the rho autocorrelation is ~0 at r=1 but +0.758 at r=2 (+0.434 at r=4, +0.208 at r=6) - a 2-sublattice modulation; the potential rho^2(1-cos3phi) vanishes both at the three planar vacua and at the two poles, so pole-like sites are potential-degenerate, not defects. (3) Label transitions are anti-correlated: P(d1=0)=0.42 and then same (0.87), P(d1=+1,d2=-1)=0.246 and P(d1=-1,d2=+1)=0.246 (immediate reversal); P(same label) = 0.42 (r=1), 0.853 (r=2), 0.413 (r=3), 0.719 (r=4). (4) Wall decomposition: P(label differs)=0.50 when both sites have rho>0.7 and 0.63 when a site has rho<0.3, so the 0.577 wall is half genuine vacuum mismatch and half ill-defined low-rho phase. (5) Connected components at t=150: each label has one giant percolating component (0.2773/0.2603/0.2434 of the volume, next-largest 0.0004/0.0008/0.0002), so the state is three interpenetrating networks, not a mosaic of small domains. (6) xi from C(r) fit: 5.74 (36), 5.84 (72), 7.61 (120), 7.75 (150) cells; unweighted mean cos3phi 0.777->0.924; sites with cos3phi<0.5 fall 13.7%->4.3%, cos<0 7.4%->2.1%; rho<0.5 0.490->0.435. ADR-353.

## 2026-12-16 - Continuous rho2 toy: slow tail and pole decoupling reproduced, frozen wall not (ADR-354)

Swarm4 member 14 (Crux Alpha) finished before the free quotas ran out: it simulated continuous 3-component unit-vector toys (2D 96^2, 3D 32^3) with the real potential mu*rho^2*(1-cos3phi) and projected gradient descent, plus a strict planar XY variant. Findings: (1) strict planar XY cannot hold high wall with high Z3w (frozen tangle Z3w=0.454, wall=0.395; snapping phi to label minima gives Z3w=1.000, wall 0.395); (2) the rho2+pole toy (mu=0.5 matching the real ratio mu*dx^2/K~0.49) gives a slow algebraic tail 1-Z3w ~ t^-0.725 (R2=0.9991; single-exp R2=0.890), Z3w 0.968 at t=30, and the Z3w/wall decoupling (pole-escape cores carry the wall, down-weighted in Z3w) - the same mechanism ADR-353 found in the real checkpoints; (3) it does NOT reproduce the frozen wall + symmetric vacua: the wall coarsens 0.667->0.07-0.19 and a vacuum selects ~0.15/0.54/0.32, whereas the real state keeps wall 0.64->0.577 and ~1/3 vacua. Note added: the toy omits the real E4 term (kappa=1 Skyrme-like quartic), which may be what stabilises the frozen network - the obvious next toy includes E4. Report folded to reports/combined/fluid-universe-swarm4-14-2026-12-16.md (local only).

## 2026-12-16 - Second swarm4 wave on the new free providers: Hopf extinction candidate, tied tail, frozen three-network mosaic (ADR-355)

The 16 remaining swarm4 members were dispatched on the newly configured free providers (pollinations-free, cohere-free, requesty-free, aether-free, zai-free, vaaya-free, routeway-free, google-aistudio). Eight wrote full reports (02, 04, 05, 08, 09, 11, 12, 17); six were run centrally (01, 03, 06, 10, 13, 15) where the agent returned no file or irreproducible numbers; 07/16 were blocked by quota. Main findings: the Hopf numpy port is exact and the t>=90 decay is best fit by finite-time extinction H~50.6(1-t/159)^0.52 (tc 159-163, decided by t=165); the tail is algebraic on t>=72 (A=0.9961(15), p=1.543) with A=0.995+-0.003 and Z3w(200)=0.9907-0.9913; checkpoints show a frozen three-network mosaic (giant domains constant ~26-27%, xi_1e 4.99->10.88, C(2) 0.33->0.52, no vortices, nz spectator); the ODE dZ3w/dt=c(1-Z3w)^p gives p=1.66-1.81; N=128 t=36 not recommended; tanh drift map predicts seed 5; member 11's theta(0) claim rejected; DH-3 precision is dominated by input masses (Q_nu); one-parameter orthogonal CKM fix fails. Reports folded into reports/combined/fluid-universe-swarm4-2026-12-16.md (local only).

## 2026-12-16 - t=165/180 extension: Hopf twist crosses zero and turns negative; Z3w(180) hits the algebraic/stretched prediction (ADR-356)

Task fluid-t180 extended the clean periodic seed-1 chain n64q_clean from chunk 500 to 600 (t=150.3..180.0, N=64, periodic, CHUNKS 500->600). The Hopf twist H falls to +4.252 at t=165, passes through zero at t=174.85 and reaches -2.069 at t=180, decaying linearly at -0.433/unit t after t~156; all four pre-registered t>=90 models (exponential, stretched, logistic, finite-time extinction) are falsified. H is reproduced to 9 decimals by the numpy spectral port in a separate process. Z3w(180)=0.990038 lands in the pre-registered stretched/algebraic envelope 0.9899-0.9902 (refit algebraic A=0.9959, p=1.5595 predicts 0.990042), rejecting the single exponential (0.9889) and the ODE p=1.66 variant (0.9916). Wall 0.5762, E=3291.3 (below the 3300 estimate), vacua 0.3586/0.3313/0.3101. Data: results/z3_quench_periodic.csv (chunks to 600), results/z3_hopf_ext.csv (chunks 501-600).

## 2026-12-17 - Swarm5 on the reset free pools: linear Hopf drift, 2-D (Z3w,H) manifold, E/wall below old plateaus (ADR-357)

Nineteen swarm5 members ran on the reset free pools (14 full reports, 01 summary, 03/06 central re-runs after broken provider numbers). Key results: the Hopf twist falls linearly through zero (slope -0.433/unit, RMS 0.065; H(210) -15.2 linear vs -9.3..-9.8 plateau class vs >-5 oscillation); H is the sign-conjugated continuous linking number and its sign flip is carried by low-k shells (m=4 +11.08->+2.09, m<=6 drop -15.06; high-k quasi-steady); (Z3w,H) is a 2-D overdamped slow manifold (eigs -0.033/-0.005, no spiral). Tail refit with t=180: algebraic AIC/BIC winner on t>=72 (A=0.99594, p=1.5595), two-exp on t>=48; Z3w(200)=0.9908-0.9911, Z3w(300)=0.9927-0.9933; stretched vs algebraic separates after t~260. E crossed below the 3300 plateau (exp-plateau A=3006; 1/E gamma falling 1.54e-6->1.38e-6; E~ (1-Z3w)^0.77), wall below 0.5779 (plateau ~0.5752, wall(210)~0.5754). Drift is linear d0=0.0044+1.18e-4 t (tanh map refuted; d0=0.1 at t~812-960). Microstructure at t=180: sharpening at ~2/3 rate (<cos3phi> 0.9313, 1-Z3w 0.00996), xi_1e stalled 10.93, giant domains 0.741. Wall drop is discrete label flips of polar sites (13805 sites, 5.27%, rho mean 0.185, 0.76% of rho^2 weight). nz spectator slow and decoupled from H. Ratio sector: no positive-definite CKM spurion; DH-4 g=0 identical by construction; DH-3 conditional on Q_nu (determines r_nu=0.6117+-0.002, Q_nu*=0.5828; inverted ordering breaks it 32x). Report 12 verified ADR-356 (PASS, minor corrections). Report 20 stale-claims scan: only dated append-only entries. Next run pre-registered: t=210 (chunks 601-700) recommended.

## 2026-12-17 - t=210 extension: H(210)=-19.59, the downward drift accelerates and the linear model is falsified (ADR-358)

Task fluid-t210 extended n64q_clean from chunk 600 to 700 (t=180.3..210.0, N=64, periodic seed 1, CHUNKS 600->700; 29 min). H(210) = -19.589697030, confirmed to 9 decimals by the numpy spectral port at chunks 650 and 700. The pre-registered coarse region H<-12 is hit (no plateau, no return), but the linear-drift prediction -15.2 is missed by -4.4 (28 sigma of the 0.154 holdout RMSE) and the quadratic-on-<=165 prediction -14.80 by -4.8: the fall accelerates (dH/dt per 3-unit bin -0.38 at 180-183 to -0.75 at 204-207; d^2H/dt^2 ~ -0.014). Quadratic on t>=150 RMS 0.470 (cubic 0.150), H(240) -40.9 / H(270) -67.9 / H(300) -99.8; a fixed-period cosine (period 339) fits worse (RMS 2.16) and predicts a trough ~-31 at t~260, disfavoured because the slope is smallest, not largest, at the zero crossing. Z3w(210)=0.991424 and d0(210)=0.02917 hit their predictions exactly; wall(210)=0.5760 (+0.0004 above) shows the decline has nearly stalled (plateau ~0.5758-0.5760); E(210)=2932.2 strongly favours the 1/E law (pred 2849, exp-plateau 3197) with effective gamma still falling (1.54e-6 -> 1.38e-6 -> 1.23e-6 over 120-150/150-180/180-210). Next decisive point: t=240 (chunks 701-800). Data: results/z3_hopf_ext210.csv, results/z3_quench_periodic.csv (61 rows, to chunk 700).

## 2026-12-17 - Swarm6 on the t=180 data: H seed-specific, clock vortices, m=4 flip and m=1 runaway (ADR-359)

14 swarm6 members ran on the reset free pools (8 agent reports, 5 central re-runs; 10 cancelled, 14 rate-limited). Key results: H is seed-specific (H(36) = +0.41, -2.03, +7.73 for seeds 1,3,4 with Z3w agreeing to 4.2e-4); psi=3phi clock vortices carry the annealing 1-Z3w defect (18086 -> 1984 pairs, dens/(1-Z3w) 0.51-0.68, 97% paired within <=2 by t=180); defect u=1-cos3phi nearly uncorrelated per site (nn corr 0.007); potential mu=20, tau0=1/sqrt(2mu)=41.45 vs E tau 43.1, wall tau~50; m=4 shell (+11.08 -> +2.09) reverses via 20 sign-flip modes and negative-side deepening, not amplitude drain; local helicity density cancels +-800 to net 10 and the flip is a bulk planar-pattern rebalancing (bulk planar mean flips sign, polar stays positive); the analytic seed has H=+1.0 vs quench -5.6 at t=0.3; shell evolution shows S4 peaking ~t=115-120 and the post-180 acceleration driven by the fundamental m=1 mode (S1 -2.43 at 180 -> -14.33 at 210); structured rotation spurions for CKM are parametrizations (2-param Vub +21%..+135%, 3 angles exact); forecast-skill weights picked linear -15.8 (band -18.5..-13.0); seed-5 d0(36) pre-registered +0.008..+0.012. Combined report: reports/combined/fluid-universe-swarm6-2026-12-17.md (local only).

## 2026-12-17 - Swarm7 on the benchmarked models + t=240/t=270: the Hopf twist bottoms at -29.03 and rebounds to -24.79 (ADR-360)

Swarm7 used the top benchmarked free models (beam-contributor, deepseek-free, iceman-free, mimo-v2.6, muse-ember, glyph-cluster, flint, subq-savant, hy4-flash, cohere, nemotron, zai, gemini) with analyze/hypothesize/simulate/think tasks; 14 members (7 direct, 5 re-dispatched after opencode/requesty limits, 2 central). In parallel the clean periodic seed-1 chain was extended to t=240 (chunks 701-800, H(240)=-28.7564) and t=270 (chunks 801-900, 36.5 min). Result: H is a bounded excursion - peak +33.13 (t=90), zero 174.85, slope max -0.7473 (204-207), minimum -29.0290 at chunk 818 (t=245.4), rebound to -24.7940 at t=270 with slope +0.336/unit. Every pre-registered floor/acceleration extrapolation missed the rebound (Riccati -29.6 .. stretched -30.1 .. linear -34.1; observed -24.79); the best H(240) forecast was member 01's Riccati on t>=180 (-28.5, err +0.26). Shell mechanism: S1 saturates at -22.8 (does NOT reverse), S2 rises to +14.2 and drives the rebound; m=1 is a 1/k^2-weighted alignment mode whose B^2 grows only +8% (6 axis modes flip sign), so N=128 at L=10 cannot test it - a proper box test needs L=20. Small numpy lattices (N=16/24) show no run-up. H is not slaved to E/Z3w/wall (best dH/dt R^2 0.57; 2-D linear closure gives -37.1 at 270, falsified). Wall rose back to 0.5779 at t=270 (min 0.57595 at 210-222); clock-vortex pairs stalled at ~1470 (222-240) then fell to 1348; Z3w(270)=0.99283 and E(270)=2489.2 hit; d0(270)=0.03517 hit; gamma falls to 0.985e-6. Data: results/z3_hopf_ext240.csv, results/z3_hopf_ext270.csv, results/z3_quench_periodic.csv (81 rows).

## 2026-12-17 - Swarm8 + t=300 extension: rebound decelerates, H(300)=-14.625 (linear extrapolation hit); S2 overtakes |S1| (ADR-361)

Swarm8 (10 members on cohere/zai/nemotron/gemini/command_code; 8 reports incl. 2 central folds, 2 thin) + the t=300 run (chunks 901-1000, 24.2 min, CHUNKS 1000). H(300)=-14.624553635; slope per 3-unit bin +0.384 (270-273) to +0.395 (285-288) then +0.347, +0.283, +0.223, +0.193 (297-300): the rebound decelerates. Pre-registered linear 267-270 extrapolation -14.66 (err -0.04) and member 08's weighted -14.503 +- 3.027 (err -0.12) hit; quadratic acceleration -6.92, undamped cosine -20.18, member 06 Hopf normal form -24.5 all missed. Shells at 300: S2=+22.98 now exceeds |S1|=21.33 (S1 recovered slightly from -22.77 at 270); S4/S6 recover, S30+ turns -0.36; m=1 axis phases nearly static (0.01-0.02 rad over 60 units) and amplitudes +6%, so the swing is not a rotating m=1 phase. Gradient flow is explicit Euler descent (E monotone 28426->2318.6) -> no limit cycle; the twist is a transient nonlocal (1/k^2) alignment functional; linearized mode frequencies (~41.6) are ~300x faster than the observed 0.0188. Microstructure at 300: Z3w 0.993414, wall 0.57811 (rising), cos3phi 0.9475, rho 0.5367, |nz|>0.8 0.5578, xi 12.94, psi clock-vortex pairs 1033 (annihilation restarted: 1348->1033, ratio 0.399). E(300)=2318.6 hits the 1/E law (pred 2318.9); gamma plateaus ~0.985e-6. Data: results/z3_hopf_ext300.csv, results/z3_quench_periodic.csv (91 rows).

## 2026-12-18 (session 2026-12-17) - Swarm9 + t=330 extension: slope dip transient, rebound re-accelerates, H(330)=-6.633 (ADR-362)

Swarm9 (8 members on cohere/zai/gemini/command_code; 6 reports, 2 central re-runs) + the t=330 run (chunks 1001-1100, 29.9 min, CHUNKS 1100). H(330)=-6.633396871 after the floor -29.02897 at t=245.4; the slope dip at 294-300 (+0.19) was transient and the rebound re-accelerated (+0.22 at 300-309 to +0.30..+0.32 at 324-330): no crest yet. Pre-registered slope-hold region [-12,-7] hit at the edge; best pre-registered number linear 288-300 -6.80 (err -0.17); slope-fade crest [-17,-13] MISSED; member 02 shell-extrapolation -6.3 best member (err +0.33). Shells at 330: S2=+29.36 (largest, still growing) and S6=-0.10 (recovered) drive the rise; S1 plateau ~-21.5; S4/S5 recovering; S30+ -0.70. Zero crossing projected t~348-356 (linear 355.7, quad 347.7, cubic 349.5, dcos48 344.3); positive lobe ~317 wide. Microstructure: Z3w 0.99393, wall 0.57763 (down from 0.57811), cos3phi 0.9493, rho 0.5326, |nz|>0.8 0.5629, xi 12.96, psi clock-vortex pairs 1069 (up from 1033). E(330)=2169.6 hits 1/E (2168.5); gamma plateau ~0.987e-6; tail refits still low by 2-3e-4. Data: results/z3_hopf_ext330.csv, results/z3_quench_periodic.csv (101 rows).

## 2026-12-18 - t=360 and seed-5 runs + swarm10: zero crossing delayed (H(360)=-1.914), drift deceleration significant, seed 5 confirms seed-specific H (ADR-363)

Two pre-registered runs in parallel plus a 6-member swarm10. t=360 (chunks 1101-1200, 28.3 min, CHUNKS 1200): H(360)=-1.914032694, no zero crossing; the slope faded from +0.30 (324-327) to +0.068 (354-357) and recovered to +0.1485 (357-360). Delayed-crossing region [-5,+1] hit; the crossing forecasts (+1.15..+5.37) missed; quadratic t>=270 -2.61 best (err -0.70). Shells at 360: S2=+34.56 (largest, still rising), S6=+0.90 (positive), low1-6=+0.60 (positive); S4 deepened to -12.57. Aux: E(360)=2045.36 (+7.3 vs 1/E), Z3w(360)=0.994314 (+2.3e-4 above tail refits), wall(360)=0.5772 (easing), d0(360)=0.04137 (quadratic drift curvature -7.62e-8, t-stat -8.89 significant; quadratic AIC winner; exp-approach/rational closest at 0.0415-0.0416). Seed 5 (n64q_s5, chunks 1-120, 33.1 min): d(36)=(+0.01407,-0.02193,+0.00787) at the upper edge of the saturating band (tanh +0.0117, d0-only 0.0083-0.0085, superlinear 0.029); d0 and d1 signs follow initial bias, d2 flips; ratio d0(36)/d0(0)=8.71 consistent with saturation (positive-d0 ratios 18.2/8.7/5.3); H(36)=+1.092111278 with a completely different early trajectory from seed 1 (starts +3.64, peaks +7.99 at t~24.3) while Z3w/wall/E match seed 1 to 3e-5..2.6e-4/1.1% - H is seed-specific, the backbone is seed-universal. Swarm10: 04 vortex turnover 2.3% persistence, birth 69.7/death 67.3 per 30t, Nv/(1-Z3w) 188.8k -> 156.8k -> 176.1k; 03 rejected; 06 cancelled. Data: results/z3_hopf_ext360.csv, results/z3_quench_periodic.csv (111 rows), results/z3_seed5_quench.csv, results/z3_seed5_hopf.csv.

## 2026-12-18 - t=390 and seed-3 extension + hypothesis/sim swarm11: twist crosses zero at t=367.53, H(390)=+8.08; big positive swing is generic (seed 3 crosses at 39.6, +24.6 by 66) (ADR-364)

Two pre-registered runs in parallel plus an 8-member hypothesis/simulation swarm11. t=390 (chunks 1201-1300, 26.8 min, CHUNKS 1300): the zero crossing occurred at t=367.53 (H from -0.0094 to +0.0918 between chunks 1225/1226); H(390)=+8.082647856 with an accelerating slope (+0.43 at 372-375) then +0.32..0.35. The pre-registered crossing class [+1,+6] was exceeded (region >+6 hit); closest forecasts were the long-window linear fits t>=300/312/318 (crossing 362.2/363.7/365.3; H(390) +6.38/+5.59/+4.83); short-window and polynomial fits under-predicted. Shells 360->390: S2 +34.56 -> +40.02 (rate stabilized 0.173->0.182, no saturation), S3 +9.41->+11.12, S5 +1.51, S1 recovery +0.84, S6 +0.81, S4 deepening -0.74. Seed-3 extension (n64q_s3 chunks 121-220, 26.8 min): H(36)=-2.03 -> zero at 39.60 -> H(66)=+24.573 (Z3 0.96774, E 8365.1); slopes up to +1.21 (42-45); seed 1 at t=66 was +9.29 - the big positive twist swing is generic, earlier and steeper in seed 3; Z3w/E match seed 1 to 1e-5..2.5e-4/0.2%, wall -0.0035. Aux at 390: Z3w 0.994670 (+2.8e-4 above single-form tail refits; 05's two-exponential predicted 0.9946 HIT), E 1937.12 (+11.5 vs 1/E; gamma 9.09e-7), wall 0.57830 (+0.0006; 06 predicted 0.5760 missed), d0 0.04277 (drift deceleration continues, local slope 5.29e-5). Swarm11 reports: 05 (tail two-population; H3 supported; Z3w(450)=0.9952, Z3w(600)=0.9962), 06 (wall/polar; polar drift saturating f_inf 0.5908/r_inf 0.4998, flip-rate corr 0.93), 08 (MC crossing 377.8 [375.4-380.8], H(390)+1.60 - missed), 01/02/04 thin, 03 failed, 07 replaced centrally. Data: results/z3_hopf_ext390.csv, results/z3_seed3_hopf_ext.csv, results/z3_seed3_quench.csv (extended), results/z3_quench_periodic.csv (121 rows).

## 2026-12-18 - t=420 and seed-3 peak extension + swarm12: seed-1 swing +18.48 still rising (linear forecasts hit, S1 recovering); seed-3 crest ~+45.8 at ~91 = 1.38x seed 1 (ADR-365)

Two pre-registered runs in parallel plus a 5-member swarm12. t=420 (seed 1, chunks 1301-1400, 26.2 min, CHUNKS 1400): H(420)=+18.483026593; slope steady ~+0.34-0.38 through 390-420 (no crest). Pre-registered [+10,+20] steady-rise region hit; linear t>=360/375/381 forecasts +18.66/+17.90/+18.10 hit; poly2 t>=360 +19.14 hit; poly2 t>=300 +14.67, dcos +1.34/-1.15, seed-1 lobe analogy (~+33 at 424.5), shape-copy +30.38 missed. Shells at 420: S1 -18.288 (recovering strongly from -21.106 at 390), S2 +44.622 (rate slowing 0.19->0.15), S3 +13.933, S4 -15.267, S5 -6.294, S6 +1.546, S30+ -1.585; 390-420 rise = S2 +4.60 + S1 +2.82 + S3 +2.81 + S5 +1.96 - S4 -1.96 - S30+ -0.69. Seed-3 peak run (chunks 221-300, 21.7 min): H(90)=+45.769311098 still rising (slope +0.178 at 87-90), slope max +1.47 at 72-75, crest ~+45.8 at ~91; seed-3 amplitude 1.38x seed 1 (+33.13 at 90) while max slope is the same (~1.49 vs ~1.52); time-rescaled template (peak +33.13 at ~73) falsified in amplitude; constant-slope +51 closest (err -5.2). Seed-3 shells at 90: S1 +5.879, S2 +21.389, S3 -3.278, S4 +15.497, S5 +3.423, S6 +6.397, S30+ -4.251; the +12.6 gap vs seed 1 sits in S2/S6/S30+. Seed-1 early scan: zero-ups at 33.44 (wiggle) and 48.85 (sustained; dip -1.05 at 43.5). Aux 420: Z3w 0.994940 (+2.5-2.7e-4 above single-form tail refits; local exponent keeps falling 0.806->0.758), E 1846.39 (+2.4..+11.0 vs 1/E; gamma 8.46e-7), wall 0.57840 (flat; flips 2.20% net -813 bonds in 360-390 then 2.05% net -67 in 390-420), d0 0.04407 (slope 4.42e-5). Microstructure 1300/1400: |nz|>0.8 0.5708->0.5740, rho 0.5255->0.5226, cos3phi 0.9531->0.9554, psi pairs 838->782 (ratio 0.393), xi 12.99->14.91. Swarm12: 02 (dH/dt modulation not from S2 rate; 2-shell closure H(420) +10.3..+10.9 missed, S1 recovery underestimated), 04 (tail two-pop/two-exp mixed; Z3w(420) 0.99494-0.99507 hit low edge; S2 exp-plateau; H(420) +15.5..+20.2 hit), 03 thin (stats verified), 05 thin, 01 replaced centrally. Data: results/z3_hopf_ext420.csv, results/z3_seed3_hopf_peak.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (131 rows).

## 2026-12-18 - t=450 and seed-3 crest extension + swarm13: seed-1 swing +27.80 with slope turning over (crest ~+31..+36 at t~480-515); seed-3 crest +46.096 at t=96.6 (ADR-366)

Two pre-registered runs in parallel plus a 4-member swarm13. t=450 (seed 1, chunks 1401-1500, 25.8 min, CHUNKS 1500): H(450)=+27.802957370; slopes per 3-unit bin +0.3374 (420-423) .. +0.3628 (429-432) then down to +0.2259 (447-450) - no crest in the window, slope fading at -0.0073/unit -> linear-fade crest ~+31.3 at t~481; quadratic vertex ~+36.3 at ~515. Pre-registered [+20,+30] steady-rise region hit; [+28,+35] crest region not yet reached (27.80); linear forecasts +28.8..+29.1 high by 1.0-1.3; shell-based ~+31 high; dcos dead. Shells 420->450: S2 rate slowed 0.153->0.086 (S2(450)=+47.22), S3 rate rose 0.094->0.112 (S3=+17.30, now the largest contributor), S1 recovery slowed (rate 0.094->0.064, S1=-16.38), S4 -16.11, S5 -5.42, S6 +2.38, S30+ -1.92. Seed-3 crest run (chunks 301-340, 11.7 min): crest H=+46.0964 at chunk 322 (t=96.6), 1.39x seed 1's +33.13; plateau 45.8-46.1 for 6 units then slow decay (-0.036 at 96-99, -0.160 at 99-102), H(102)=45.4445; pre-reg height [45.5,46.5] hit, time [90.5,94] missed (+4.8 late), post-peak seed-1 shape much slower (drop 1.4% vs 3.6%). Seed-3 shells at 96.6: S1 +3.62, S2 +22.87, S4 +17.90, S6 +5.92, S30+ -5.39; at 102 S4 +20.07. Seed-1 at its peak: S4 +13.94->+14.53->+15.03 while S2 fades +5.29->+3.27->+1.11 (same pattern). Backbone universal: Z3w(96) 0.98038 vs 0.98022, E 5676.7 vs 5718.1, wall 0.5836 vs 0.5852. Aux 450: Z3w 0.995210 hit the two-pop consensus exactly (0.99518-0.99521; single-form refits still 3e-4 low); E 1769.41 (linear-gamma pred 1767.4, err +2.0); gamma 7.86e-7 (-14% per 30); wall 0.57860; d0 0.04497 (slope 3.91e-5). Swarm13: 02 (S2 slowing/S1 accelerating shell rates; H(450)~31 high), 04 (twopop wins 48/72, twoexp 100/150, leave-out-420 twopop ~0, no cutoff, gamma linear; Z3w(450) hit; E(450) 1751-1767), 03 thin (logistic A1=33.89 tau=5.47, A3=45.96 tau=6.06; second-lobe crest +28..30), 01 replaced centrally. Data: results/z3_hopf_ext450.csv, results/z3_seed3_hopf_crest.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (141 rows).

## 2026-12-18 - t=480 and seed-3 post-crest decay + swarm14: seed-1 second lobe crests at +29.192 at t=468.9 (0.881x the first), seed 3 dips to +43.905 at 110.1 and rebounds to +44.329 at 114 (ADR-367)

Two pre-registered runs in parallel plus a 4-member swarm14. t=480 (seed 1, chunks 1501-1600, 48.9 min, CHUNKS 1600): crest H=+29.192264 at chunk 1563 (t=468.9), H(480)=+28.477657247; slopes per 3-unit bin +0.1379 (450.3-453.3), +0.0995, +0.0831, +0.0481, +0.0440, +0.0309 (465.3-468.3), -0.0198, -0.0644, -0.0770, -0.0838 (477.3-480). Pre-reg: H(480)<+30 "crest before 480" hit; all four H(480) forecasts (quad 435-450 +31.6, slope fade +32.4, quad 420-450 +33.9, linear +35.3) high by 3.1-6.8; crest 14-46 units early and 2.4-7.1 low; the slope fade accelerates. Shells 1500/1550/1600: S1 -16.381/-16.802/-18.327; S2 +47.216/+48.952/+51.077 (re-accelerates, rate 0.086->0.116->0.142); S3 +17.299/+18.033/+18.455 (collapses 0.112->0.028); S4 -16.109/-17.364/-18.879; S5 -5.416/-5.171/-5.087; S6 +2.381/+2.706/+2.977; S30+ -1.923/-2.239/-3.046. Crest carried by S1 reversing (+0.064 -> -0.102) and S4/S30+ deepening; 02's decisive test (S2(1600)>49 -> crest 510-518) failed. Seed-3 decay run (chunks 341-380, 20.2 min): H(102.3)=45.3686 -> local minimum 43.9052 at chunk 367 (t=110.1; quad vertex 110.03/43.900) -> rebound to H(114)=+44.328946; slopes -0.2716, -0.1921, -0.0111, +0.1425; band [43,46] hit, seed-1-scaled +38.0 missed by 6.3; shells 340/360/380 S4 +20.07/+22.02/+23.37 rising through the dip, S1 +1.89/+0.34/-0.49, S30+ -6.49/-7.65/-8.21; backbone at matched t matches seed 1 (Z3w 0.98403 vs 0.98405, E 4808.98 vs 4814.00, wall 0.5834 vs 0.5811). Aux 480: Z3w 0.995419 (pre-reg hit; increment 0.000210 vs 0.000270); E 1700.649 (pre-reg 1710-1730 miss; lin-gamma ~1700 hit); gamma 7.62e-7; wall 0.5782 (pre-reg miss; peaked 0.5787 then fell); d0 0.04557 (pre-reg miss). Swarm14: 02 (shells verified, closure H(480) 34.3-36.2 high), 04 (d0=wvac0-1/3, p oscillates 0.73-0.87, E(480) 1701 hit, Z3w 0.99544 high by 2e-5), 03 and 01 replaced centrally. Data: results/z3_hopf_ext480.csv, results/z3_seed3_hopf_decay.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (151 rows).

## 2026-12-19 - Unification routes wave: DH-4 response linear in the mean texture contrast (1.39 Z3w, 1.44 wall, 0.0163 grad2), doublet alpha=1/(2sqrt2) pinned but kappa=0.071267 not alpha/5, Koide cone = 45 deg and zero of an S3-symmetric quartic (ADR-368)

Two pre-registered analysis tasks (routes 1-5). DH-4 trajectory (new example dh4_transfer_trajectory.rs, N=64, 11 backgrounds, g in {0.01,0.05}, small-g g in {0.001,0.0025,0.005} on 4 backgrounds, stiffness scan 5 (mu2,u) pairs): small-g linear coefficients dK/d<measure> = +1.394 (Z3w), +1.4413 (wall), +0.0163 (grad2) per unit mean contrast, scatter <=0.7% across t=3..480 and both seeds (K z3w: smooth 1.374, clean_t3 0.858, clean_t480 1.396, s3_t3 0.857; wall: 0.0250, 0.9086, 0.8120, 0.9095; grad2: 0.0000, 0.00541, 0.00508, 0.00542); phase 0 everywhere; g=0 control r=0.707100. Finite-g linearity band MISSED: quadratic fraction at g=0.05 is 17-27% for op1 (concave) and op2 is superlinear (K(0.01)=0.0233 vs linear 0.00541; K(0.05)=0.187). Trajectory bands HIT: z3w dK01 -0.4965 (t=3) -> -0.0587 (36) -> -0.0024 (90, crossing near Z3w 0.977) -> +0.0130/+0.0178/+0.0202/+0.0206 (180/300/450/480), regression 1.341 d<Z3w> corr 1.0000; wall dK01 +0.8748 (t=3) -> +0.7801 (t=480), regression 1.428 d<wall> corr 0.9978, all within -11.4% of the t=3 value (band +-30% HIT); seed 3 replicates. Stiffness: K ~ 1/mu2 within 5-6% (mu2*K 0.805/0.850/0.858); u flat in K01 (-0.7% at u=10), softening grows 12%->23%; grad2 u-sensitive. Consequence: g ~ 0.30-0.38 needed to move r by the observed spread 0.2965 via wall (O(1), nonlinear); conditional Koide-precision bound g <= 5.0e-6 (wall). Doublet audit (flavor_route_audit.rs): free product fit rms 0.00107034 (alpha=0.35347, kappa=0.0712672); alpha profile flat, alpha=1/(2sqrt2) rms 0.001070597 (+0.024%); exp form identical; additive 7.3x worse; hypothesis kappa=alpha/5 rms 0.00115082 (+7.5%, residuals lepton +0.000763/neutrino -0.000888/up -0.001295/down +0.001499); alpha fixed -> kappa=0.071267190 (+0.79% over alpha/5); residual is 4.1% splitting non-universality (kappa_L 0.069455 vs kappa_Q 0.072363), centers fit 0.01-0.02%; free fit misses lepton r by 1.1e-3 (~250x precision). Koide cone: theta lepton 44.9999 deg, neutrino 41.0268, down 48.1234, up 52.2058 (cos^2=1/(3Q)); Vhat=(2S1^2-3S2)^2/(4S2^2)=(9/4)cos^2(2theta) >= 0, zero at rho=1 for every delta (Hessian +4.5 in rho, 0 in delta). Routes 4/5 status unchanged. Data: results/dh4_trajectory.csv, results/flavor_route_audit.csv.

## 2026-12-19 - t=510 and seed-3 rebound + swarm15: seed-1 post-crest decay slow with a 490.5/497.1 dip-bump, H(510)=+26.339; seed 3's second crest reaches +48.475 at t=126 (1.05x the first, still rising) (ADR-369)

Two pre-registered runs in parallel plus a 3-member swarm15 (all landed). t=510 (seed 1, chunks 1601-1700, 23.2 min, CHUNKS 1700): H descended from the crest 29.1923 to a local minimum 27.3485 at chunk 1635 (t=490.5; quad 490.71/27.34816), bumped to 27.4896 at chunk 1657 (t=497.1; quad 496.97/27.48958), then fell to H(510)=+26.338985486; bins -0.1071,-0.1418,-0.1065,-0.0022,+0.0225,+0.0033,-0.0688,-0.0892,-0.1036; last 3 units -0.1221; 480-510 mean -0.0713; pre-reg [+25.5,+27.5] slow decay HIT; parent models constant +26.0, linear +27.2, quad +23.0, first-lobe scaled +20.4; 01 consensus [24.9,27.3] hit (damped cosine +27.30, constant 26.48, exp 26.58, shell-const 27.16, stretched 24.86, quad 22.98, shell-accel 23.17). Shells 1500/1550/1600/1650/1700: S1 -16.381/-16.802/-18.327/-19.939/-21.036; S2 +47.216/+48.952/+51.077/+53.768/+57.027; S3 +17.299/+18.033/+18.455/+18.115/+17.672; S4 -16.109/-17.364/-18.879/-20.430/-21.915; S5 -5.416/-5.171/-5.087/-5.225/-5.432; S6 +2.381/+2.706/+2.977/+3.118/+3.000; S30+ -1.923/-2.239/-3.046/-3.738/-4.516; mid7-29 +0.737/+0.966/+1.307/+1.765/+1.539. Rates 480-495|495-510: S1 -0.1075|-0.0732; S2 +0.1794|+0.2173; S3 -0.0226|-0.0295; S4 -0.1034|-0.0990; S30+ -0.0461|-0.0519; total -0.0695|-0.0731 (S2 acceleration offsets the negative deepening). Aux 510: Z3w 0.995627 (inc 0.000210; pre-reg 0.99555-0.99562 miss +7e-6; 02 power-law t>=360 point 0.995627 exact; p 0.774); E 1634.244 (pre-reg 1630-1648 hit; const-gamma 1634.6 nearest; gamma 7.964e-7 up from 7.617e-7, dlnE/dt flat 0.001321->0.001328); wall 0.5779 (pre-reg 0.5778-0.5784 hit; slide 0.5782->0.5779); d0 0.046467 (pre-reg 0.0459-0.0461 miss +0.00037; slope 3.0e-5 rebound from 2.0e-5); wvac 0.3798/0.3222/0.2980. Seed-3 rebound (chunks 381-420, 9.6 min): H(114.3)=44.3844 rises monotonically through +0.2323,+0.3716,+0.4174 to H(126)=+48.475493452 (last 3 units +0.3825, still rising); crosses old crest 46.0964 at t~120.1; rebound from trough 43.9052 +4.5703; second crest >=1.0516x first (vs seed-1 peak2/peak1 0.881; seed-3 second crest >=1.660x seed 1's 29.1923); pre-reg >47 new higher crest HIT (parent 46.0/45.2/46.7 low; 03 ensemble 47.23 [45.18,50.82], damped cosine 48.412 nearly exact). Seed-3 shells 380/400/420: S1 -0.495/-0.582/-0.662; S2 +23.191/+23.670/+24.019; S3 -3.161/-3.239/-3.463; S4 +23.366/+24.101/+25.104; S5 +0.834/-0.165/-0.482; S6 +6.830/+7.790/+8.577; S30+ -8.205/-8.510/-8.345; mid7-29 +1.969/+3.004/+3.727; rates 380-400|400-420: S4 +0.1225|+0.1672, S6 +0.1601|+0.1311, mid +0.1725|+0.1206, S5 -0.1664|-0.0528, total +0.2902|+0.4009; 03's S4 thresholds missed yet rebound accelerated via S6/mid-shells. Backbone at 126: Z3w 0.98573 vs ~0.98561, E 4381.64 vs ~4422 (-0.9%), wall 0.5828 vs ~0.5796; seed-3 gamma 1.672e-6. Data: results/z3_hopf_ext510.csv, results/z3_seed3_hopf_rebound.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (161 rows).

## 2026-12-19 - Unification routes wave 2: exact CKM spurion (10.051 GeV up / 0.1678 GeV down, 5.9% of sector norm, down-only optimal); exact doublet solve r_nu*=0.611674, Q_nu*=0.582763, m1=0.65 neV; DH-4 coupling exceeds texture energy at g~1e-3 (ADR-370)

Three pre-registered tasks (routes 1, 2, 4). Route 4 (ckm_spurion_geometry.rs): PDG CKM s12=0.2243, s13=0.00394, s23=0.0422, delta=1.144 rad (J=3.3054e-5; delta=1.015 gives J=3.0845e-5). Up-only exact mass-preserving spurion G_u=V^dag D_u V-D_u: Frobenius 10.051 GeV (5.9735% of ||D_u||), max entry 6.9507 GeV at (2,3), singular values 7.1173/7.09696/0.02029 (rank-1 50.1%); down-only G_d=V D_d V^dag-D_d: Frobenius 0.167822 GeV (5.9103% of ||D_d||), max 0.117545 GeV, singular values 0.11949/0.11783/0.001664 (rank-1 50.7%). Small-angle estimate sqrt(2) s23 (m3-m2) = 10.0047 (up, -0.46%) / 0.166258 (down, -0.93%); relative norms agree within 1.1%. G_d mass-basis diagonal (0.002584, 0.002424, -0.005008) GeV, off-diagonals 0.011230/0.010971/0.117545; generation-basis E_d max 0.088612; E_u max 5.0931 at (2,3); all entries nonzero. Norms/entry magnitudes phase-convention invariant. Cost split (||G_u||/||G_d||)^2=3586.9 -> optimal up share 0.0279% (down-only; m_t/m_b=59.27). Two-angle model: V_cb 0.041125 (-2.55%), V_ub 0.009465 (2.402x), J=0. delta sensitivity <0.01%. Checks 4.3e-13/3.3e-16/3.6e-14. Route 2 (doublet_exact_solution.rs): exact solve of the three charged-fermion shapes gives r0=0.8025414674, alpha=0.3567481645 (+0.90362% vs 1/(2sqrt2)), kappa=0.0723626566, kappa/alpha=0.20283960 (+1.41980% vs 1/5), r_nu*=0.6116737394 (resid vs 0.615259 = -0.00358526). Fixed-input fits: A free r0=0.8030179215, alpha=0.3534699973, kappa=0.0712671843, rms 0.0010703371; C alpha fixed r0=0.8030266713, kappa=0.0712672278, rms 0.0010705972; D one-scale r0=0.8030581164, rms 0.0011510664; E kappa=alpha/5 r0=0.8031102911, alpha=0.3541104405, rms 0.0011370910; F-test A vs E F=0.12862385, p=0.78078 (kappa=alpha/5 not disfavoured). ADR-368's alpha-pin and 4.1% splitting non-universality are conditional on r_nu=0.615259; with r_nu free the law is exact at the values above (matches ADR-357 item 15 r_nu=0.6117). CSV Y rounding (0.333->0.1665) shifts alpha by 0.02%/0.016% (A/E). Neutrino: Q_nu*=0.5827631756; set A (7.42e-5, 2.517e-3): Q(0)=0.5857249, m1*=6.49218e-7 eV = 0.65 neV, masses [0.65 neV, 8.6139 meV, 50.1697 meV], sum 58.784 meV; set B (7.41e-5, 2.507e-3): m1*=5.99676e-7 eV, sum 58.679 meV; rms(m1): 0.00108092 at 0, 0.00025993 at 1e-6 eV, 0.00313553 at 1e-5 eV, rms=0.002 at m1=5.315394e-6 eV = 0.005315 meV (correcting the 0.06 meV figure by 10x). Inverted ordering Q=0.500006995, rms 0.03433095 (32.07x), alpha=0.45639190, kappa=0.10582914, kappa/alpha=0.23188217. Route 1 (dh4_coupling_budget.rs): literal DH-4 action, O_Koide=-7.406055; texture energy per site: smooth 0.003985, clean_t3 0.129792, clean_t480 0.006487, s3_t384 0.018164; mean local measures z3w/wall/grad2: 0.7530/0.0318/0.00423, 0.6087/0.6449/1.99448, 0.9946/0.5782/1.87239, 0.9828/0.5832/1.89645. At g=0.005 z3w coupling per site: -0.027886 (smooth, 7.00x texture), -0.022540 (t3, 0.174x), -0.036830 (t480, 5.677x), -0.036394 (s3, 2.004x); at g=0.001: 1.400x smooth, 1.135x t480, 0.401x s3, 0.0347x t3. Threshold g* (|coupling|=texture total): smooth z3w 0.00071, wall 0.01690, grad2 0.12716; t3 0.02879/0.02717/0.00879; t480 0.00088/0.00151/0.00047; s3 0.00250/0.00421/0.00129. Force ratio g|O|/(mu vol)=0.09707 (g=0.001), 0.48536 (0.005), 0.97073 (0.01). Pre-reg bands: coupling/total>1 at g=0.005 hit for z3w (7.00, 5.68) and grad2 on t480 (10.69), partial for wall (t480 3.30, smooth 0.296); t480 threshold ratio <0.2 hit for z3w 0.176 and grad2 0.094, miss wall 0.303; force bands hit. Frozen-texture response valid only below g~1e-3 (z3w) / ~1.5e-3 (wall on t480); two-way back-reaction required. Routes 3/5 unchanged. Data: results/ckm_spurion_geometry.csv, results/doublet_exact_solution.csv, results/dh4_coupling_budget.csv.

## 2026-12-19 - Routes follow-up: CKM spurion is 99.9% family-off-diagonal (DH-4 operators are family-diagonal -> no CKM), two-way DH-4 back-reaction screens frozen response by 0.2-1.4%, ADR-370 smooth-z3w budget correction (ADR-371)

Three follow-ups to ADR-370 (routes 1 and 4). Route 4 family-basis audit (new example spurion_family_basis.rs, results/spurion_family_basis.csv): exact spurions H_u = V^dag D_u V - D_u and H_d = V D_d V^dag - D_d have off-diagonal family-basis fractions 0.999213099 (up) and 0.999331664 (down); squared off-diagonal fractions 0.998426818/0.998663775; up total ||H||_F 10.051001390 GeV, diag 0.398656484, off 10.043092251, largest off-diagonal 6.950716191 GeV at (2,1), diag entries (0.043586792, 0.257560573, -0.301147365) GeV; down total 0.167821989 GeV, diag 0.006134635, off 0.167709828, largest off-diagonal 0.117545037 GeV at (2,1), diag (0.002584167, 0.002423886, -0.005008053) GeV. Generation-basis images: up max |entry| 5.093054234 GeV, max diagonal 3.880380181 GeV; down max |entry| 0.088612335 GeV. Eigen residual 2.84e-14/4.44e-16; |V| recovery 1.11e-16. k-diagonal-only spurion gives CKM = identity exactly (max dev 0, eigen residual 0; diagonal shifts up 0.043587/0.257561/0.301147, down 0.002584/0.002424/0.005008 GeV); diagonal space reaches 0.1573182%/0.1336225% of ||H||^2. DH-4 operator templates Q1=diag(-2,1,1) (op1), Q2=I (op2) are family-diagonal: inner product with off-diagonal part 0.0 exactly; best Q1 alpha -0.021793396 (up, residual 0.999985896) / -0.001292084 (down, residual 0.999822154); Q2 alpha 0, residual 1.0. Any DH-4 coupling T(n)*Q is circulant -> CKM = identity: structural no-go for route 4 within the present operator set; CKM needs a family-off-diagonal spurion. Route 1 two-way (new example dh4_two_way.rs, results/dh4_two_way.csv; op2 coupling E_c = g sum grad2(n) S(lambda), S0=3.868990; 40 rounds x (5 lambda sweeps + 5 normalised-GD n steps dt_n=0.05), g in {0.005,0.02,0.05}): clean_t3 frozen delta_r 3.2692e-5/1.398318e-3/9.361887e-3 vs coupled 3.2636e-5/1.391531e-3/9.313011e-3 (ratios 0.998287/0.995146/0.994779; screening 0.17%/0.49%/0.52%), grad2 coupled-ctrl -0.082%/-0.207%/-0.296%; clean_t480 frozen 3.0700e-5/1.286356e-3/8.550299e-3 vs coupled 3.0281e-5/1.268054e-3/8.451573e-3 (ratios 0.986352/0.985772/0.988454; screening 1.36%/1.42%/1.15%), grad2 -0.556%/-0.653%/-0.678%; smooth ctrl drift grad2 +3.876%, at g=0.05 ratio 0.994129, grad2 -2.708% (6-dec quantisation at low g). Pre-reg scoring: (b) hit both, (c) hit both, (d) hit, (e) hit; (a) partial (t3 0.171% hit, t480 1.365% miss); (f) miss (plan arithmetic slip: op2 coupling at g=0.05 is 20.5% of smooth texture energy, not 1e-4; smooth not stationary under E_n). Coupling energy per site at g=0.005/0.02/0.05: clean_t3 29.7%/118.9%/297.3% of texture, clean_t480 558%/2234%/5584%, smooth 2.1%/8.2%/20.5%; force ratios t3 0.2375/0.9499/2.3747, t480 2.8045/11.218/28.045. Negative feedback, small because 200 normalised-GD steps are a short arc; long-time coupled run is the next step. Correction to ADR-370 budget (atan2 z3w fix in dh4_coupling_budget.rs, CSV regenerated): smooth <z3w> 0.9790 (not 0.7530); coupling per site g=0.001 -0.007251 (1.8195x texture total), g=0.005 -0.036253 (9.0976x), threshold g*=0.00055 (0.1099). Other rows unchanged. Data: results/spurion_family_basis.csv, results/dh4_two_way.csv, results/dh4_coupling_budget.csv.

## 2026-12-19 - Routes wave: exact CKM spurion is a nearly real (k=1,k=2) pair block (95.7%/98.1% of ||H||^2), up/down anti-aligned to 97.0%, diagonal compensation obligatory; long two-way DH-4 run screens 4.6-11.4% by texture smoothing with quasi-static family tracking (lag <2.1e-4) (ADR-372)

Two pre-registered tasks after ADR-371. Route 4 template decomposition (spurion_templates.rs, results/spurion_templates.csv): family basis k=0,1,2. UP ||H_u||_F=10.051001390 GeV; ||H||^2 split diagonal 0.001573182, real-symmetric off 0.991229939, imaginary-antisymmetric off 0.007196879; pairs (0,1) Re -0.189572117/Im -0.025350247 explained 0.000724199, (0,2) Re +1.318404614/Im +0.587047243 explained 0.041234627, (1,2) Re -6.949402768/Im +0.135117470 explained 0.956467993; pairs 01+02 0.041958825, 01+12 0.957192191, 02+12 0.997702619; eigenvalues 7.117255473/-7.096963556/-0.020291917 (rank-2 0.999995924). DOWN ||H_d||_F=0.167821989 GeV; split diagonal 0.001336225, real off 0.991328343, imag off 0.007335432; pairs (0,1) Re +0.011221475/Im -0.000428900 explained 0.008955011, (0,2) Re +0.004151997/Im -0.010154449 explained 0.008546440, (1,2) Re +0.117545031/Im +0.000039583 explained 0.981162323; pairs 0.017501452/0.990117334/0.989708763; eigenvalues -0.119491328/+0.117827304/+0.001664024 (rank-2 0.999901685). Eigen errors 8.27e-14/9.49e-16. Template-potential dictionary: real lambda_k lambda_l cross terms give R_kl Hessians, imaginary parts need a CP phase; S3-invariant potentials give equal off-diagonals, so the pair-selective R_12 breaks S3 to 1<->2 exchange. Alignment: Frobenius overlap -0.970303019 (imag 6.939e-18 by trace identity), best real scale c=-0.016201190, residual squared 0.058512052 (24.2% norm), norm ratio 0.016697042; |c| 3.99% below m_b/m_t=0.016873. Compensation: diag(m)+offdiag(H) shifts up (+0.300162868, -0.240770949, -0.059391919) GeV (rel +0.001784, -0.388340, -48.286113 on t,c,u), down (+0.004994736, -0.002419158, -0.002575578) GeV (rel +0.001759, -0.045507, -0.964636 on b,s,d); diagonal entries are the second-order compensation (down diag+SO = 4.41e-5/-3.81e-5/-5.96e-6 GeV <=1.7%, up -0.0279/+0.0285/-5.77e-4 GeV). Single-site span: coefficients = generation-basis diagonal of E (up -3.880380181/1.664632343/2.215747839 capture 0.225077192; down 0.088612335/-0.038668266/-0.049944069 capture 0.420455128), residual = generation off-diagonal fraction (0.774923/0.579545). Route 1 long two-way (dh4_two_way_long.rs, results/dh4_two_way_long.csv; 400 blocks x (2 lambda sweeps + 5 n steps) = 2000 n steps; op2 coupling): clean_t3 g=0.05 ctrl grad2 1.993151, z3w 0.6431, wall 0.6442, E 0.124165; frozen_initial +9.361887e-3, frozen_final_ctrl +9.350494e-3, frozen_final_coupled +8.931553e-3, coupled +8.931716e-3, grad2 1.941337 (-2.60% vs ctrl), z3w 0.6254, wall 0.6369, E 0.128250; ratios 0.954051/0.955213/1.000018. clean_t480 g=0.05: ctrl grad2 1.871944, z3w 0.9946, wall 0.5781, E 0.006432; frozen_initial +8.550299e-3, frozen_final_ctrl +8.546836e-3, frozen_final_coupled +7.573878e-3, coupled +7.574066e-3, grad2 1.744674 (-6.80%), z3w 0.9736, wall 0.5389, E 0.007026; ratios 0.885825/0.886184/1.000025. clean_t480 g=0.02: frozen_initial +1.286356e-3, frozen_final_ctrl +1.285698e-3, frozen_final_coupled +1.112139e-3, coupled +1.112364e-3, grad2 1.752951 (-6.36%), z3w 0.9779, wall 0.5413, E 0.006898; ratios 0.864741/0.865183/1.000202. Pre-reg scoring: (a) hit both; (b) hit both; (c) hit (0.885825 < 0.9425); (d) MISS (g=0.02 ratio 0.864741 < 0.93; both g reach the same smoothed texture, response steeper in T at smaller g: effective exponent 2.21 vs 1.72/1.71); (e) hit; (f) hit. Quasi-static coupling: coupled = frozen-on-final-texture to 2e-4 relative; no family hysteresis; screening entirely texture smoothing. g=0.02 and g=0.05 converge to nearly the same state (grad2 0.47% apart). Data: results/spurion_templates.csv, results/dh4_two_way_long.csv.

## 2026-12-19 - Routes wave 3: seed-1 descent re-accelerates to H(540)=+22.708 (accelerating band hit), seed-3 second crest +50.957 at t=135.6 then turns; DH-4 high-g saturates the texture path; CKM spurion truncation ladder and Koide-Hessian alignment (ADR-373)

Four pre-registered tasks. t=540 (seed 1, chunks 1701-1800, 29.6 min, CHUNKS 1800): H(510)=+26.338985 -> H(540)=+22.707753547, monotone, no extrema; bins -0.0899, -0.0614, -0.0721, -0.1212, -0.1341, -0.1386, -0.1443, -0.1467, -0.1464, last 3 units -0.1600; 510-540 mean -0.1210; band [+22,+24.5] accelerating HIT (slow/miss, flattening/miss, collapse/miss); parent forecasts +24.2/+22.7/+23.6/+24.8 (constant last-3-unit slope essentially exact); drop from peak 6.4845 (22.2%). Shells 1700/1750/1800: S1 -21.0363/-22.9983/-25.3152; S2 +57.0267/+59.6350/+62.1817; S3 +17.6725/+17.1753/+15.7657; S4 -21.9147/-22.4894/-22.4456; S5 -5.4324/-5.4613/-5.5245; S6 +2.9997/+2.7308/+2.3468; S30+ -4.5157/-4.8028/-5.0656; mid7-29 +1.5393/+1.1235/+0.7645; rates 510-525|525-540: S1 -0.1308|-0.1545, S2 +0.1739|+0.1698, S3 -0.0331|-0.0940, S4 -0.0383|+0.0029, S30+ -0.0191|-0.0175, mid -0.0277|-0.0239; total -0.0951|-0.1470. Aux 540: Z3w 0.995822 (inc +0.000190, band 0.99580-0.99590 hit, p 0.778), E 1572.818 (band 1560-1590 hit, gamma 7.9659e-7 vs 7.9643e-7 flat), wall 0.5774 (band 0.5775-0.5782 miss by 0.0001), d0 0.047467 (band 0.0468-0.0474 miss +0.000067, slope 3.333e-5); wvac 0.3808/0.3223/0.2969. Seed-3 ext (chunks 421-460, 14.1 min): H max +50.956734 at chunk 452 (t=135.6; quad 135.68/50.9566), H(138)=+50.650164; bins +0.3419, +0.2869, +0.1599, last 3 units -0.0933; band [48,52] crest-then-turn HIT; second crest 1.10545x first and 1.74547x seed-1's second; half-swings 2.1912 vs 7.0515 (growing 3.22x), peak spacing 39.0; shells 420/440/460: S1 -0.6622/-1.3920/-3.0505; S2 +24.0186/+24.5144/+24.9070; S3 -3.4625/-3.4128/-2.6926; S4 +25.1040/+25.9029/+26.2554; S5 -0.4818/-0.3724/-0.4687; S6 +8.5769/+8.8288/+8.7522; S30+ -8.3450/-7.7393/-7.2173; mid +3.7275/+4.0650/+4.1647; rates 420-440|440-460: S1 -0.0608|-0.2764, S2 +0.0413|+0.0654, S3 +0.0041|+0.1200, S4 +0.0666|+0.0587, S30+ +0.0505|+0.0870; turn carried by S1 plunging. Backbone seed 3 vs seed 1 at 132/138: Z3w 0.98645/0.98636 and 0.98705/0.98704; wall +0.0036/+0.0044; E -1.0%/-0.9%; seed-3 gamma 1.7385e-6..1.5315e-6 (360-380..440-460). Route 1 high-g (dh4_two_way_long at 2000 steps): clean_t480 g=0.1 grad2 1.740795 (-7.01%), z3w 0.9715, wall 0.5375, E 0.007086, ratios 0.906405/0.906693/1.000002, frozen_initial +2.4321794e-2; g=0.2 grad2 1.737838 (-7.16%), z3w 0.9701, wall 0.5365, E 0.007127, ratios 0.925208/0.925434/1.000000, frozen_initial +5.2270879e-2; clean_t3 g=0.1 grad2 1.929731 (-3.18%), z3w 0.6219, wall 0.6354, E 0.129487, ratios 0.957913/0.958930/1.000001, frozen_initial +2.6501749e-2. Scoring: (a),(b) MISS (drops 7.16% and 7.01% vs >20%/>10% bands), (c) attractor saturates HIT, (d) HIT, (e) HIT, (f) HIT (z3w diff 0.0014). Trajectories nearly coincide across g (normalised GD approaches the g->infinity pure-coupling direction); ratio rises with g because frozen delta_r is nonlinear (8.55e-3/24.32e-3/52.27e-3). Route 4 truncation ladder (spurion_inverse.rs, results/spurion_inverse.csv): full H reproduces CKM (drift 2.3e-11/3.6e-13); R12 only V_cb 0.041356 (up)/0.042082 (down), V_us=V_ub=0; R12+R02+diag V_us 0.105353 (up)/0.010192 (down); R12+R01+diag V_us 0.301162/0.227658; real offdiag+diag V_us 0.2243, V_cb 0.0422, V_ub 0.001631 (2.4x too small), J 0, drift 1.757/0.01298; diag only CKM=identity; dropping Im(0,2) drops V_ub to 0.002220 (up) / 0.001631 (down) and J to 1.14e-5 / 5.2e-7 -> Im H_02 is the V_ub/J carrier; imaginary-only offdiag gives V_us 0.030334 (up)/0.008515 (down). Heavy-mass scaling: H12/(s23 c23 (m3-m2)) = 0.983206 up / 1.000743 down; H12/m3 -0.041301574/+0.041403674 (Re ratio -0.016914408 vs -m_b/m_t -0.016872697, 0.247%); Im H01/m3 -0.000150661/-0.000151074 (0.27%); diag22/m3 -0.001790/-0.001764 (1.5%); Im H02/m3 +0.003489/-0.003577 (2.5%, opposite sign); other real entries differ. Koide Hessian: eigenvalues 0,0,278.567305, direction w=(-0.169097,0.696924,0.696924); overlap 0.996328 (up, eig -7.096964) and 0.963095 (down, eig +0.117827) - aligns with the symmetric (1+2) eigenvector. Implied c12=Re H12/T: grad2 -3.711509/+0.062778, wall -12.019029/+0.203295, z3w -6.987133/+0.118183; c12/m3 -0.022058/+0.022113; up |c12|>1 (outside linear regime). Data: results/z3_hopf_ext540.csv, results/z3_seed3_hopf_rebound2.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv, results/spurion_inverse.csv, results/dh4_two_way_highg.csv.

## 2026-12-19 - Routes wave 4: seed-1 hits collapse band H(570)=+15.508 (slope -0.333 mid-window, -0.143 at end), seed-3 plunges to +44.340; 8000-step two-way hits all bands (t480 grad2 -27.8%, ratio 1.00005); S3 spurion decomposition (ADR-374)

Four pre-registered tasks. t=570 (seed 1, chunks 1801-1900, CHUNKS 1900; one transient driver crash 0xC0000409 at chunk 1856 succeeded on retry): H(540)=+22.7078 -> H(570)=+15.507958432, monotone; bins -0.1920, -0.2372, -0.2675, -0.3129, -0.3334, -0.3056, -0.2548, -0.1935, -0.1577, last 3 units -0.1426; mean -0.2400; band <+16 collapse HIT (steady/steepening/easing MISS); parent forecasts +17.9/+18.3/+19.1/+17.2 all high; slope eased from -0.333 to -0.143; drop from crest 13.6843 (46.88%); shells 1800/1850/1900: S1 -25.3152/-27.9271/-30.2707; S2 +62.1817/+63.5826/+64.5309; S3 +15.7657/+14.1009/+12.5842; S4 -22.4456/-22.3311/-21.9794; S5 -5.5245/-5.5868/-5.4993; S6 +2.3468/+1.9708/+1.6622; S30+ -5.0656/-5.4469/-5.7609; mid +0.7645/+0.3634/+0.2409; rates 540-555|555-570: S1 -0.1741|-0.1562, S2 +0.0934|+0.0632, S3 -0.1110|-0.1011, S4 +0.0076|+0.0234, S30+ -0.0254|-0.0209; changes 540->570: S1 -4.956, S2 +2.349, S3 -3.181, S4 +0.466, S6 -0.685, S30+ -0.695, mid -0.524. Aux 570: Z3w 0.995964584 (inc +0.000140; pre-reg 0.99595-0.99605 hit; p 0.630), E 1523.131 (pre-reg 1508-1522 miss +1.1; gamma 6.9136e-7 down 13%), wall 0.5771 (hit), d0 0.048467 (hit); wvac 0.3818/0.3222/0.2961. Seed-3 ext2 (chunks 461-500, 31.9 min): H(150)=+44.340217035; bins -0.4348, -0.5597, -0.6000, last 3 units -0.5397; mean -0.5258; band [44,48] HIT; parents +50.0-50.5/+49.5/+48.9/+48-49 all high by 4.3-6.2; drop from crest 2 6.6165 (12.99%) over 14.4 units; shells 460/480/500: S1 -3.0505/-5.4070/-8.1229; S2 +24.9070/+25.4147/+26.2103; S3 -2.6926/-2.1946/-2.0287; S4 +26.2554/+26.3734/+26.9192; S5 -0.4687/-1.2260/-2.3294; S6 +8.7522/+7.8994/+6.9955; S30+ -7.2173/-6.9966/-7.1578; mid +4.1647/+3.8944/+3.8541; rates 460-480|480-500: S1 -0.3927|-0.4527, S2 +0.0846|+0.1326, S5 -0.1262|-0.1839, S6 -0.1421|-0.1507, total -0.4821|-0.5696; backbone at 144/150 matches seed 1 (Z3w 0.98762 vs 0.98762; 0.98809 vs 0.98813; E -0.83%/-0.76%; wall +0.0051/+0.0062); aux at 150: Z3w 0.98809 (hit), E 3779.33 (hit), wall 0.5836 (miss +0.0004), d0 0.01987 (hit); gamma 1.4911e-6 -> 1.4429e-6. Route 1 8k (g=0.05, 1600 blocks): t480 control grad2 1.870599, z3w 0.9948, E_n 0.006267; coupled grad2 1.350310 (-27.8%), z3w 0.8684, wall 0.4186, E_n 0.011933; frozen_initial +8.550299e-3, frozen_final_coupled +4.822754e-3, coupled +4.822977e-3; ratios 0.564071/0.564965/1.000046. t3: control z3w 0.6087->0.7303, E_n 0.129792->0.111212 (-14.3%, coarsening), grad2 1.994481->1.988177; coupled grad2 1.820218 (-8.45%), z3w 0.6579, wall 0.6148, E_n 0.124893; ratios 0.851253/0.856088/1.000022. All six bands (a)-(f) HIT. Route 4 S3 decomposition (spurion_s3_decomposition.rs, results/spurion_s3_decomposition.csv; 3A1+3E basis): up fractions realoff_A1 0.223573924, imag_A1 0.003204235, diag_E1 0.001346576, diag_E2 0.000226607, realoff_E1 0.745146268, realoff_E2 0.022509747, imag_E1 0.000280301, imag_E2 0.003712343 (A1 0.226778159 / E 0.773221841, E/A1 1.850); down realoff_A1 0.418197942, imag_A1 0.002631495, diag_E1 0.001335769, diag_E2 0.000000456, realoff_E1 0.571355897, realoff_E2 0.001774504, imag_E1 0.001345551, imag_E2 0.003358385 (A1 0.420829437 / E 0.579170563, E/A1 1.173); trace 0, Gram 2.2e-16. Copy scales up/down: diag +0.014126582 (cos +0.918010, res2 0.157258), realoff -0.016248217 (cos -0.973071, res2 0.053132), imag -0.016353591 (cos -0.970137, res2 0.058835); irrep scales A1 -0.022727132 (cos -0.999201, res2 0.001598), E -0.014287197 (cos -0.988681, res2 0.022509). Projections: A1-only up (0.650046, 0.016179, 0.001617, J 7.85e-6), down (0.499908, 0.015911, 0.016195, 8.69e-6); E-only up (0.633384, 0.033465, 0.011488, 6.33e-5), down (0.443802, 0.014673, 0.026526, 3.22e-5); full 0.224298/0.003940/0.042200/3.305353e-5. Data: results/z3_hopf_ext570.csv, results/z3_seed3_hopf_rebound3.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (176 rows), results/dh4_two_way_8k.csv, results/spurion_s3_decomposition.csv.

## 2026-12-19 - Routes wave 5: seed-1 second-lobe descent turns at +12.999 (t=598.6), H(600)=+13.006 (first lobe at same age -25.0); seed-3 descent +39.078; spurion irrep model: rank-1 fails 5.85% squared, irrep-split A1/E fits 1.37-1.78%, A1/E ratio differs 1.574x, two real templates fail 25% (ADR-375)

Three pre-registered tasks. t=600 (seed 1, chunks 1901-2000, CHUNKS 2000, 42.1 min): descent eases to a local minimum 12.999037 at chunk 1995 (t=598.5; quad 598.61/12.99898) then uptick to H(600)=+13.006367306; bins -0.1276, -0.1191, -0.1022, -0.1067, -0.1121, -0.0878, -0.0709, -0.0581, -0.0358, last 3 units -0.0018; mean -0.0834; band >+12.5 flattening/turn HIT (easing/steady/collapse MISS); parents +11.2/+12.5/+8.6/+8.3; drop from crest 16.1859 (55.45%); first lobe at same post-peak age (t=221.1) was -24.995: the second lobe is strongly damped. Shells 1900/1950/2000: S1 -30.2707/-31.6063/-32.4813; S2 +64.5309/+65.2027/+65.5765; S3 +12.5842/+10.9718/+9.4743; S4 -21.9794/-21.6102/-20.8355; S5 -5.4993/-5.1706/-4.5406; S6 +1.6622/+1.4405/+1.3500; S30+ -5.7609/-5.8518/-6.0492; mid +0.2409/+0.4186/+0.5120; rates 570-585|585-600: S1 -0.0890|-0.0583, S2 +0.0448|+0.0249, S3 -0.1075|-0.0998, S4 +0.0246|+0.0516, S5 +0.0219|+0.0420, S6 -0.0148|-0.0060, S30+ -0.0061|-0.0132; total -0.1142|-0.0526. Aux 600 (all four pre-reg bands HIT): Z3w 0.996080402 (inc +0.000120, p 0.588), E 1479.300 (gamma 6.4844e-7 from 6.9136e-7), wall 0.5770, d0 0.049167 (slope 2.333e-5); wvac 0.3825/0.3223/0.2952. Seed-3 ext3 (chunks 501-540, 17.4 min): H(162)=+39.077521852; bins -0.3584, -0.3678, -0.4837, last 3 units -0.5567; mean -0.4386; band [37,40] HIT; parents 38.3/37.9/39.9/36.3; drop from crest 2 11.8792 (23.31%) over 26.4 units; aux 162: Z3w 0.98887 HIT, E 3555.581 MISS below 3580-3640 by 24.4 (gamma 1.3680e-6), wall 0.5844 HIT, d0ex 0.01967 MISS by 3e-5; backbone matched: 156 Z3w 0.98849 vs 0.98856, E -0.71%, wall +0.0070; 162 Z3w 0.98887 vs 0.98900, E -0.63%, wall +0.0077. Seed-3 shells 500/520/540: S1 -8.1229/-10.6987/-13.0140; S2 +26.2103/+27.0768/+27.4409; S3 -2.0287/-2.1439/-2.8348; S4 +26.9192/+27.8011/+28.0768; S5 -2.3294/-2.9980/-3.2507; S6 +6.9955/+6.1932/+5.3921; S30+ -7.1578/-7.0905/-6.9086; mid +3.8541/+4.0172/+4.1759; rates 500-520|520-540: S1 -0.4293|-0.3859, S2 +0.1444|+0.0607, S3 -0.0192|-0.1152, S4 +0.1470|+0.0459, S5 -0.1114|-0.0421, S6 -0.1337|-0.1335, S30+ +0.0112|+0.0303; total -0.3638|-0.5133. Route 4 irrep model (spurion_irrep_model.rs, results/spurion_irrep_model.csv): M=[c_u;c_d] singular values 10.052320411/0.040589578, row cos -0.970303019, rank-1 fraction 0.999983696; rank-1 k=-0.016201190 res2 0.058512052 (norm 0.24189); irrep-split A1 scale -0.022727132 (cos -0.999200526, res2 0.001598308, norms 4.786410533/0.108868420), E scale -0.014287197 (cos -0.988681305, res2 0.022509277, norms 8.838150437/0.127717999), combined res2 0.013709326 down / 0.017767126 up; A1/E ratios 0.541562465 up, 0.852412512 down (ratio 1.573987430) -> fixed-ratio single multiplet excluded at 5.85% squared; two real templates (R12,R_A1): up alpha -10.988520400-0.078172292i, beta 4.039117632+0.213289763i, residual 0.252625469 of ||H||^2 (0.502618612 of offdiag), down alpha 0.168630810+0.005351048i, beta -0.051085779-0.005311466i, residual 0.248188661 (0.498185369 of offdiag) - R02/R01 asymmetry essential; diagonal second order: down within 1.7% (pred 0.002540065/0.002462034/-0.005002098), up third diagonal 0.2%, first two +64%/-11.1% (tiny m_u); rational approximations post-hoc: A1 -1/44 (rel -6.2e-6), E 1/70 (+1.04e-4), k -1/62 (+4.45e-3). Data: results/z3_hopf_ext600.csv, results/z3_seed3_hopf_rebound4.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (181 rows), results/spurion_irrep_model.csv.

## 2026-12-20 - Routes wave 6: seed-1 turn at +12.999 was a bump (local max 13.016 at 601.8), H(630)=+10.637; seed-3 plunges to +31.010 (all shells but S30+ falling); two-multiplet spurion shapes shared per irrep, A1/E scale 1.5907 matches no simple mass function, real templates give J=0 and V_us 0.81/0.15 (ADR-376)

Three pre-registered tasks. t=630 (seed 1, chunks 2001-2100, CHUNKS 2100, 60 min): local max 13.016121875 at chunk 2006 (t=601.8; quad 601.85/13.01619) then descent resumes to H(630)=+10.637230717; bins +0.0004, -0.0261, -0.0603, -0.0858, -0.0917, -0.1103, -0.1103, -0.1108, -0.1198, last 3 units -0.0867; mean -0.0790; band [+10.5,+12.5] renewed slow descent HIT (turn/steep/collapse MISS); parents +13.6/13.0/+11.5/+8.5; drop from crest 18.5550 (63.56%) over 161.1 units; first lobe at same age (t=251.1) was -28.916. Shells 2000/2050/2100: S1 -32.4813/-33.6065/-35.3439; S2 +65.5765/+66.1500/+66.3480; S3 +9.4743/+7.9144/+6.6033; S4 -20.8355/-19.8433/-18.6238; S5 -4.5406/-3.7415/-3.2490; S6 +1.3500/+1.1328/+0.8670; S30+ -6.0492/-5.8274/-5.5752; mid +0.5120/+0.0703/-0.3893; rates 600-615|615-630: S1 -0.0750|-0.1158, S2 +0.0382|+0.0132, S3 -0.1040|-0.0874, S4 +0.0661|+0.0813, S5 +0.0533|+0.0328, S6 -0.0145|-0.0177, S30+ +0.0148|+0.0168, mid -0.0294|-0.0306; total -0.0505|-0.1074; mid remainder turned negative. Aux 630: Z3w 0.996197471 (inc +0.000120; pre-reg 0.99617-0.99625 HIT; p 0.637), E 1435.781 (pre-reg 1435-1450 HIT; gamma 6.8299e-7 up from 6.4844e-7), wall 0.5772 (pre-reg 0.5767-0.5770 MISS +0.0002; slide reversed), d0 0.049467 (pre-reg 0.0496-0.0500 MISS -0.000133; slope 1.0e-5); wvac 0.3828/0.3224/0.2948. Seed-3 ext4 (chunks 541-580, 28.9 min): H(174)=+31.010483070; bins -0.6890, -0.7101, -0.6677, last 3 units -0.6257; mean -0.6723; band [30,34] HIT; parents 33.1/33.8/34.9/31.9; drop from crest 2 19.9463 (39.14%) over 38.4 units; aux 174: Z3w 0.98957 HIT, E 3365.168 HIT (gamma 1.3332e-6, 1.3192e-6), wall 0.5853 HIT, d0ex 0.01937 MISS -0.00013; backbone 168: Z3w 0.98923 vs 0.98936, E -0.55%, wall +0.0083; 174: Z3w 0.98957 vs 0.98970, E -0.47%, wall +0.0090. Seed-3 shells 540/560/580: S1 -13.0140/-14.7803/-15.9147; S2 +27.4409/+26.9901/+26.5814; S3 -2.8348/-3.7260/-4.8600; S4 +28.0768/+27.5001/+26.4122; S5 -3.2507/-3.5203/-3.5737; S6 +5.3921/+4.9660/+4.6693; S30+ -6.9086/-6.6632/-6.3294; mid +4.1759/+4.1346/+4.0254; rates 540-560|560-580: S1 -0.2944|-0.1891, S2 -0.0751|-0.0681, S3 -0.1485|-0.1890, S4 -0.0961|-0.1813, S5 -0.0449|-0.0089, S6 -0.0710|-0.0494, S30+ +0.0409|+0.0556; total -0.6961|-0.6484; all shells except S30+ now fall. Route 4 two-multiplet (spurion_two_multiplet.rs, results/spurion_two_multiplet.csv): A1 shape cos -0.999200526, E cos -0.988681305, E realoff cos -0.993231433, diag cos +0.918009571, imag cos -0.956467604; A1 scale -0.022727132, E -0.014287197, ratio 1.590734103 (inverse 0.628640574); 12 mass-hierarchy candidates none within 25%, nearest m_b/m_c 4.5790 (inverse 0.2184, 65% off inverse ratio); real two-template alpha R_A1 + beta R_E1: up alpha 0.564416248, beta -7.513819016, resid 0.011254874 of ||H||^2 (0.150150640 offdiag), V_us 0.814715, V_ub 0.035586, V_cb 0.021308, J=0, drift 254.1; down alpha 0.007686736, beta 0.109858295, resid 0.000887252 (0.042153033 offdiag), V_us 0.147729, V_ub 0.002823, V_cb 0.042221, J=0, drift 0.0262; shared-shape res2 up 0.017767126 down 0.013709326. All bands hit. Data: results/z3_hopf_ext630.csv, results/z3_seed3_hopf_rebound5.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (186 rows), results/spurion_two_multiplet.csv.

## 2026-12-20 - Routes wave 7: seed-1 slow descent with a wiggle reaches H(660)=+9.5612 (band hit); seed-3 plunge eases to +24.586 (S4 main driver); contraction-model no-go: no single shared spurion S reproduces both sectors (down residual 67%/23%/99.9%/34%) (ADR-377)

Three pre-registered tasks. t=660 (seed 1, chunks 2101-2200, CHUNKS 2200, 54.9 min): H descends from 10.6372 to H(660)=+9.561205442 with local min 9.81468 at chunk 2156 (t=646.87) and local max 9.84274 at chunk 2174 (t=652.26) then resumed descent; bins -0.0665, -0.0698, -0.0614, -0.0428, -0.0240, -0.0013, +0.0068, -0.0031, -0.0319, last 3 units -0.0632; mean -0.0359; band [+8.0,+10.5] slow descent HIT; parents +7.3/+6.1/+8.5/+10.6; drop from crest 19.6311 (67.25%); shells 2100/2150/2200: S1 -35.3439/-36.9100/-38.3041; S2 +66.3480/+66.6013/+67.0388; S3 +6.6033/+5.7369/+5.2366; S4 -18.6238/-17.2306/-15.5243; S5 -3.2490/-2.9775/-2.6388; S6 +0.8670/+0.6514/+0.3535; S30+ -5.5752/-5.5281/-5.8857; mid -0.3893/-0.5154/-0.7149; rates 630-645|645-660: S1 -0.1044|-0.0929, S2 +0.0169|+0.0292, S3 -0.0578|-0.0334, S4 +0.0929|+0.1138, S5 +0.0181|+0.0226, S6 -0.0144|-0.0199, S30+ +0.0031|-0.0238, mid -0.0084|-0.0133; total -0.0540|-0.0178; S4 nearly cancels S1/S3. Aux 660: Z3w 0.996298278 (inc +0.000100; pre-reg 0.99629-0.99636 HIT; p 0.573), E 1393.403 (pre-reg 1395-1415 MISS by -1.6; gamma 7.0608e-7 up from 6.8299e-7), wall 0.5770 (pre-reg 0.5770-0.5776 HIT), d0 0.049567 (pre-reg 0.0496-0.0500 MISS by -3e-5; slope 3.333e-6); wvac 0.3829/0.3226/0.2945. Seed-3 ext5 (chunks 581-620, 25.6 min): H(186)=+24.586220960; bins -0.5557, -0.4941, -0.5370, last 3 units -0.5507; mean -0.5354 (eased from -0.6723); band [22,26] HIT; parents 23.2/22.9/25.0/21.4; drop from crest 2 26.3705 (51.75%); aux 186: Z3w 0.99015 MISS below by 5e-5, E 3197.031 MISS above by 17 (gamma 1.3055e-6, 1.2992e-6), wall 0.5864 HIT, d0ex 0.01907 HIT; backbone 180: Z3w 0.98987 vs 0.99004, E -0.38%, wall +0.0097; 186: Z3w 0.99015 vs 0.99037, E -0.31%, wall +0.0103. Seed-3 shells 580/600/620: S1 -15.9147/-16.5236/-17.8926; S2 +26.5814/+26.0272/+25.4289; S3 -4.8600/-5.5885/-5.6742; S4 +26.4122/+25.0376/+23.2355; S5 -3.5737/-3.3224/-2.5274; S6 +4.6693/+4.3540/+4.0695; S30+ -6.3294/-5.9722/-5.6408; mid +4.0254/+3.8235/+3.5874; rates 580-600|600-620: S1 -0.1015|-0.2282, S2 -0.0924|-0.0997, S3 -0.1214|-0.0143, S4 -0.2291|-0.3003, S5 +0.0419|+0.1325, S6 -0.0526|-0.0474, S30+ +0.0595|+0.0552; total -0.5291|-0.5416; S4 now main driver. Route 4 contraction models (spurion_contraction.rs, results/spurion_contraction.csv): anticomm rank 9 (sv 3.365e2/2.460e-3), shared-from-up down residual 0.666461, joint 1.4009; icomm rank 6 (sv 1.683e2/0), sep up 0.056048 down 0.051661, shared-from-up down 0.231332, joint 1.4029; sandwich rank 6 (sv 2.831e4/1.5e-6), shared-from-up down 0.999144, joint 1.0886; combined shared-S (ALS): up a 0.999936 b -0.000155 residual 0.004977, down a -0.885262 b 0.036185 residual 0.340254 (down >20% band hit; up <0.1% band miss at the alternating fixed point, prototype found 0.0001/0.2268). Conclusion: no single shared family spurion S under these contractions explains both sectors; the two-copy A1+E structure is irreducible. Data: results/z3_hopf_ext660.csv, results/z3_seed3_hopf_rebound6.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (191 rows), results/spurion_contraction.csv.

## 2026-12-20 - Routes wave 8: seed-1 descent resumes to H(690)=+7.568 (band hit; drop 74.1%); seed-3 plunge decelerates to +21.812 (band hit by value, last-3 slope -0.037); two-tensor spurion fits both sectors to 0.04-0.10% squared but fitted A1/E ratio 1.09-1.11, not 1.59; S3 audit: legacy 3A1+3E is 2A1+A2+3E, legacy imag_A1 not a singlet (ADR-378)

Three pre-registered tasks. t=690 (seed 1, chunks 2201-2300, CHUNKS 2300, 35.8 min): wiggle ended, descent resumed monotonically to H(690)=+7.568117526; bins -0.0707 (660.3-663.3), -0.0751, -0.0562, -0.0381, -0.0562, -0.0948, -0.0923, -0.0664, -0.0508, last 3 units -0.0622, mean -0.0664; band [+6.5,+8.5] slow descent resumes HIT; parents +9.5/+8.4/+6.6/>+10; drop from crest 21.6241 (74.07%), H/peak2 0.2593; shells 2200/2250/2300: S1 -38.3041/-39.2028/-40.3095, S2 +67.0388/+67.0053/+67.0567, S3 +5.2366/+4.5285/+3.7719, S4 -15.5243/-13.7321/-12.5575, S5 -2.6388/-2.3235/-1.8532, S6 +0.3535/+0.0174/-0.1497, S30+ -5.8857/-6.5390/-7.0805, mid -0.7149/-1.0800/-1.3101; rates 660-675|675-690: S1 -0.0599|-0.0738, S2 -0.0022|+0.0034, S3 -0.0472|-0.0504, S4 +0.1195|+0.0783, S5 +0.0210|+0.0314, S6 -0.0224|-0.0111, S30+ -0.0436|-0.0361, mid -0.0243|-0.0153; total -0.0592|-0.0737. Aux 690: Z3w 0.996440003 (inc +0.000142; pre-reg 0.99638-0.99645 HIT), E 1351.344 (pre-reg 1350-1370 HIT at lower edge; gamma 7.2962e-7 from 7.0608e-7; dE -42.059), wall 0.5769 (pre-reg 0.5768-0.5772 HIT), d0 0.049367 (pre-reg 0.0496-0.0500 MISS below by -0.000233; slope -3.33e-6); wvac 0.3827/0.3232/0.2941. Seed-3 ext6 (chunks 621-660, 9.8 min): H(198)=+21.811971304; bins -0.4330, -0.2923, -0.1166, last 3 units -0.0366; mean -0.2312 (from -0.5354); band [+18,+22] HIT by value, easing band [+22,+25] MISS by 0.19; parents 18.1/18.2/19.8/16.2 all low; drop from crest 2 29.1448 (57.20%), H/crest2 0.4280; aux 198: Z3w 0.99068 HIT, E 3047.757 MISS above by 27.8 (gamma 1.2671e-6), wall 0.5879 HIT, d0ex 0.018367 MISS below by -0.00043; backbone at 192/198: Z3w 0.99042 vs 0.99069 and 0.99068 vs 0.99095, E -0.26%/-0.30%, wall +0.0110/+0.0118; shells 620/640/660: S1 -17.8926/-19.0609/-19.6891, S2 +25.4289/+25.0667/+24.7473, S3 -5.6742/-5.4415/-4.9817, S4 +23.2355/+21.4860/+20.2925, S5 -2.5274/-1.5848/-0.5615, S6 +4.0695/+3.9981/+3.9793, S30+ -5.6408/-5.5371/-5.3703, mid +3.5874/+3.3991/+3.3954; rates 186-192|192-198: S1 -0.1947|-0.1047, S2 -0.0604|-0.0532, S3 +0.0388|+0.0766, S4 -0.2916|-0.1989, S5 +0.1571|+0.1705, S6 -0.0119|-0.0031, S30+ +0.0173|+0.0278; total -0.3768|-0.0856. Route 4 S3 audit (spurion_two_tensor.rs, results/spurion_two_tensor.csv): under out[p(i)][p(j)]=m[i][j] the 9d Hermitian space has characters 9/+1/0, hence 2A1+A2+3E (not 3A1+3E); legacy imag_A1 maps under (01) to (1/3)b2 -0.471405 b7 -0.816496 b8 (8/9 squared in legacy E); strict A2 singlet in legacy = (1/3)b2 -0.471405 b7 +0.816496 b8; strict basis Gram 2.22e-16, block mixing 0; strict coefficients: A1 realoff -4.752476 up / +0.108528 down (scale -0.022835993, cos -1), A2 -0.389698 / +0.007973 (scale -0.020459963, cos -1), E scale -0.014278713, cos -0.988860953, res2 0.022154016; strict ratios A1/E 1.599303, A2/E 1.432900, A1/A2 1.116131; legacy A-block/E 1.590734103 reproduced. Two-tensor model H_s = a_s^A {D_s,S_A} + a_s^E {D_s,S_E} (64-restart ALS, tol 1e-12): legacy traceful A+E normalized res2 up 0.000963794 down 0.000588781 obj 0.001552576; unnormalized up 1.9124e-5 down 0.016700847 obj 0.002402325; strict two-tensor singlet+E normalized 0.000824084/0.000470027 obj 0.001294111; strict three-tensor A1+A2+E 0.000824963/0.000360655 obj 0.001185618, unnormalized down 0.015038671; A2+E only 0.014133/0.026370; shared-from-up res2: single S all9 0.294148, traceful A+E 0.291133, tracezero A+E 0.478478, strict two singlet+E 0.291124, strict three 0.290329, A2+E 0.994892. Fitted double ratio 1.104045 normalized / 1.089660 unnormalized (effective H scale ratio 1.108385/1.092928); contraction-trace double ratio 0.992578/1.141167: both MISS the 1.59 +/- 25% band; the 1.59 ratio does not emerge. Data: results/z3_hopf_ext690.csv, results/z3_seed3_hopf_rebound7.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (201 rows), results/spurion_two_tensor.csv.

## 2026-12-20 - Routes wave 9: seed-1 slows to H(720)=+5.887 (band hit; drop 79.8%); seed-3 re-steepens to +21.010 (band hit; last-3 slope -0.127, S2 main driver); two-tensor strict projection reproduces A1/E 1.606-1.611 vs 1.599 (ADR-378 raw-coupling reading corrected); S3 invariant ring has 59 quartics, E-copy orientations spread 32/29 deg (ADR-379)

Three pre-registered tasks. t=720 (seed 1, chunks 2301-2400, CHUNKS 2400, 25.1 min): descent decelerates mid-window then re-steepens slightly to H(720)=+5.887182083; bins -0.072624 (690.3-693.3), -0.072383, -0.068121, -0.069527, -0.046921, -0.033025, -0.048868, -0.056714, -0.049114, last 3 units -0.040615, mean -0.056031; band [+5.5,+7.0] slow descent HIT; parents +5.6/+5.7/+4.6/+6.7; drop from crest 23.3051 (79.83%), H/peak2 0.2017; shells 2300/2350/2400: S1 -40.3095/-41.3507/-41.9364, S2 +67.0567/+66.8785/+66.6209, S3 +3.7719/+3.5111/+3.4151, S4 -12.5575/-12.1903/-11.9905, S5 -1.8532/-1.2648/-0.9081, S6 -0.1497/-0.1652/-0.2668, S30+ -7.0805/-7.3322/-7.4350, mid -1.3101/-1.5183/-1.6120; rates 690-705|705-720: S1 -0.0694|-0.0390, S2 -0.0119|-0.0172, S3 -0.0174|-0.0064, S4 +0.0245|+0.0133, S5 +0.0392|+0.0238, S6 -0.0010|-0.0068, S30+ -0.0168|-0.0069, mid -0.0139|-0.0062; total -0.0667|-0.0454; S2 now negative. Aux 720: Z3w 0.996529486 (inc +0.0000895; pre-reg 0.99646-0.99650 MISS +0.00003), E 1315.523 (pre-reg 1310-1325 HIT; gamma 6.9017e-7 from 7.2962e-7; dE -35.821), wall 0.5771 (pre-reg 0.5767-0.5771 HIT at edge), d0 0.049067 (pre-reg 0.0492-0.0495 MISS -0.000133; slope ~-1.0e-5); wvac 0.3824/0.3238/0.2938. Seed-3 ext7 (chunks 661-700, 10.0 min): H(210)=+21.009853359; bins -0.027815, -0.039580, -0.079974, last 3 units -0.126781; mean -0.066843; band [+20.5,+22.5] HIT; parents +21.37/+19.04/+21.57/+20.61; drop from crest 2 29.9469 (58.77%), H/crest2 0.4123; aux 210: Z3w 0.991140 MISS below by 6e-5 (increments +0.00024, +0.00022), E 2915.837 HIT (gamma 1.2301e-6, dE -64.132), wall 0.5888 HIT, d0ex 0.017767 HIT; backbone 204/210: Z3w 0.99092 vs 0.99119 and 0.99114 vs 0.99142, E -0.40%/-0.56%, wall +0.0124/+0.0128; shells 660/680/700: S1 -19.6891/-19.7250/-19.2420, S2 +24.7473/+23.6733/+21.9375, S3 -4.9817/-4.3091/-3.6940, S4 +20.2925/+19.3716/+18.3262, S5 -0.5615/+0.3685/+1.0910, S6 +3.9793/+3.8716/+3.7630, S30+ -5.3703/-5.0817/-4.7487, mid +3.3954/+3.4482/+3.5768; rates 660-680|680-700: S1 -0.0060|+0.0805, S2 -0.1790|-0.2893, S3 +0.1121|+0.1025, S4 -0.1535|-0.1742, S5 +0.1550|+0.1204, S6 -0.0180|-0.0181, S30+ +0.0481|+0.0555, mid +0.0088|+0.0214; total -0.0324|-0.1012; S2 now the main negative driver. Route 4 correction + audit (spurion_two_tensor.rs updated, new spurion_potential.rs; results/spurion_two_tensor.csv 105 lines, results/spurion_potential.csv): exact strict ratios A1/E 1.599303292, A2/E 1.432899662, A1/A2 1.116130693. Reconstructed-H strict projections: legacy traceful normalized A1/E 1.608377080 (A2/E 0.943861046, A1/A2 1.704040109); legacy tracezero normalized A1/E 1.605951703; strict two-tensor singlet+E normalized 1.611300263/1.455489779/1.107050208; strict three-tensor normalized 1.610723721/1.546245894/1.041699594; unnormalized 1.6667-1.6768. Every normalized fit reproduces the A1/E ratio in reconstructed H to <=0.8% (bands a,b HIT), the legacy traceful A2/E misses by 34% (band c HIT: legacy singlet block mixes A2 and E), and the raw coupling double ratio 1.104045 is not the irrep ratio (band d HIT: corrected). Invariant audit: tracezero8 chars transposition 0 / 3-cycle -1, full9 1/0, cp commute 0; S3-invariant dims tracezero8 1,8,21,59; full9 2,10,31,90; CP quartic trace 13 -> even 36 / odd 23. Exact CP-odd fractions up 0.727047663/101.022628945 = 0.007196879, down 0.000206597/0.028164220 = 0.007335432. E-copy strict orientation angles: up diag -22.304606, realoff -9.859849, imag -42.215242 (spread 32.355393); down 1.058586, 176.810235, 152.245026 (spread 28.813560); down-up offsets diag 23.363192, realoff 6.670083, imag 14.460267 (spread 16.693109). Single-orientation bands (<5 deg) MISS; single S3-breaking orientation parameter excluded; S3 invariance alone leaves 59 quartic couplings for 7 gradient conditions so it cannot predict the ratios. Data: results/z3_hopf_ext720.csv, results/z3_seed3_hopf_rebound8.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (211 rows), results/spurion_two_tensor.csv, results/spurion_potential.csv.

## 2026-12-20 - Routes wave 10: seed-1 turns at local minimum 5.704 (t=727.5) and rebounds to H(750)=+8.181 (rebound band >+6.5 hit; S1 +1.992); seed-3 steepens to +19.312 (steepening band hit; last-3 -0.205, S2/S4 drive); S3-invariant gradient rank 8 (CP-even d2+4 suffices) and standardized E-copy orientations spread 92/62 deg (single E multiplet excluded) (ADR-380)

Three pre-registered tasks. t=750 (seed 1, chunks 2401-2500, CHUNKS 2500, 26.3 min): descent turned at local minimum 5.704450 at chunk 2425 (t=727.5; quadratic refine t=727.573, H=5.704399) then rebounded monotonically to H(750)=+8.181292221; bins -0.031003 (720.3-723.3), -0.022325, +0.007260, +0.065156, +0.094414, +0.113581, +0.127396, +0.137864, +0.142407, last 3 units +0.147922, mean +0.076470; band >+6.5 rebound HIT (all descent bands MISS); parents +4.2/+4.7/+3.5/+5.0 all below; drop from crest 21.0110 (71.97%) at 750 and 23.4879 (80.46%) at the min; H(750)/peak2 0.2803; shells 2400/2450/2500: S1 -41.9364/-41.5979/-39.9440, S2 +66.6209/+66.5004/+66.3730, S3 +3.4151/+3.3770/+3.6779, S4 -11.9905/-11.7585/-11.3696, S5 -0.9081/-0.9118/-1.0327, S6 -0.2668/-0.4717/-0.6914, S30+ -7.4350/-7.4284/-7.3635, mid -1.6120/-1.5229/-1.4685; rates 2400-2450|2450-2500: S1 +0.0226|+0.1103, S2 -0.0080|-0.0085, S3 -0.0025|+0.0201, S4 +0.0155|+0.0259, S5 -0.0002|-0.0081, S6 -0.0137|-0.0146, S30+ +0.0004|+0.0043, mid +0.0059|+0.0036; total +0.0199|+0.1330; rebound led by S1 (+1.992). Aux 750: Z3w 0.996616101 (inc +0.0000866; pre-reg 0.99656-0.99662 HIT at edge), E 1280.984 (pre-reg 1280-1295 HIT at edge; gamma 6.9187e-7; dE -34.539), wall 0.5780 (pre-reg 0.5770-0.5774 MISS +0.0006), d0 0.049167 (pre-reg 0.0488-0.0491 MISS +0.000067); wvac 0.3825/0.3242/0.2933. Seed-3 ext8 (chunks 701-740, 12.0 min): H(222)=+19.311589689; bins -0.113043, -0.111726, -0.139306, last 3 units -0.205417; mean -0.141522; band [+18,+19.5] steepening HIT, [+19.5,+21.0] renewed descent MISS below by 0.188; parents +19.49/+20.21/+20.77/+19.21 (closest d); drop from crest 2 31.6451 (62.10%), H/crest2 0.3790; aux 222: Z3w 0.991574 HIT, E 2799.485 HIT (gamma 1.1688e-6, dE -56.060), wall 0.5902 HIT, d0ex 0.017467 HIT; backbone 216/222: Z3w 0.99136 vs 0.99162 and 0.99157 vs 0.99178, E -0.74%/-0.90%, wall +0.0133/+0.0142; shells 700/720/740: S1 -19.2420/-18.6643/-18.0932, S2 +21.9375/+20.0314/+18.1243, S3 -3.6940/-2.9173/-2.1351, S4 +18.3262/+16.9680/+15.3447, S5 +1.0910/+1.8801/+2.7032, S6 +3.7630/+3.7492/+3.7222, S30+ -4.7487/-4.3524/-3.9721, mid +3.5768/+3.6374/+3.6177; rates 700-720|720-740: S1 +0.0963|+0.0952, S2 -0.3177|-0.3178, S3 +0.1295|+0.1304, S4 -0.2264|-0.2706, S5 +0.1315|+0.1372, S6 -0.0023|-0.0045, S30+ +0.0660|+0.0634; total -0.1130|-0.1701. Route 4 rank + orientation audit (spurion_potential.rs extended, results/spurion_potential.csv 22 lines): sym-averaged gradient Gram ranks up all_d234 8 (piv min 2.585260e-2 max 4.579544), cp_even 8, cp_odd 8, d24_cp_even 8; down all 8 (8.822664e-3/4.882318), cp_even 8, cp_odd 8, d24_cp_even 8; all rank bands HIT, so S3+quartic (even CP-even d2+4) cannot predict ratios/phase and CP-odd coupling not symmetry-forced. Standardized E-copy angles via intertwiners Q_realoff/Q_imag: up diag -22.304606, realoff -110.140151, imag -162.215242, mods -22.304606/69.859849/17.784758, spread 92.164455 deg; down 1.058586/63.189765/32.245026, spread 62.131180 deg; common-direction fit residual 0.006586650 up (lmax 77.769105096/trace 78.284739274), 0.004095358 down (0.016255583/0.016322429); single-E-multiplet band (<10 deg) MISS; three E copies need independent orientations. Data: results/z3_hopf_ext750.csv, results/z3_seed3_hopf_rebound9.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (to chunk 2500), results/spurion_potential.csv.

## 2026-12-20 - Routes wave 11: seed-1 rebound decelerates to H(780)=+11.415 (slow-rebound band hit at upper edge; slope peak +0.157 then +0.051; S1 +4.415, S2 -1.974); seed-3 collapses to +14.628 (band <+15 hit; last-3 -0.406, S2/S4 drive, 71.3% drop); S3-invariant potential joint up+down gradient rank 16 with 72 free couplings (quadratic-only fails jointly; cubic/quartic succeed) (ADR-381)

Three pre-registered tasks. t=780 (seed 1, chunks 2501-2600, CHUNKS 2600, 25.5 min): rebound decelerates after a mid-window slope max to H(780)=+11.415152050; bins +0.149659 (750.3-753.3), +0.151493, +0.151265, +0.157442, +0.134120, +0.100062, +0.068083, +0.054461, +0.050754, last 3 units +0.050612, mean +0.107795; band [+9.5,+11.5] slow rebound HIT at upper edge; [+11.5,+14] accelerating MISS by 0.085; parents +12.6/+10.5/+9.7/+6.7; drop from crest 17.7771 (60.90%), H/peak2 0.3910; shells 2500/2550/2600: S1 -39.9440/-37.5487/-35.5292, S2 +66.3730/+65.6359/+64.3990, S3 +3.6779/+3.8939/+4.0363, S4 -11.3696/-10.7048/-10.3598, S5 -1.0327/-1.3363/-1.6538, S6 -0.6914/-0.8490/-0.9314, S30+ -7.3635/-7.1830/-7.2171, mid -1.4685/-1.4844/-1.3288; rates 2500-2550|2550-2600: S1 +0.1597|+0.1346, S2 -0.0491|-0.0825, S3 +0.0144|+0.0095, S4 +0.0443|+0.0230, S5 -0.0202|-0.0212, S6 -0.0105|-0.0055, S30+ +0.0120|-0.0023, mid -0.0011|+0.0104; total +0.1495|+0.0661; rebound led by S1 +4.415, offset S2 -1.974. Aux 780: Z3w 0.996734591 (inc +0.0001185; pre-reg 0.99664-0.99672 MISS +1.5e-5), E 1245.662 (pre-reg 1245-1265 HIT at lower edge; gamma 7.2648e-7; dE -35.322), wall 0.5786 (pre-reg 0.5775-0.5790 HIT), d0 0.049467 (pre-reg 0.0491-0.0494 MISS +6.7e-5); wvac 0.3828/0.3244/0.2928. Seed-3 ext9 (chunks 741-780, 10.0 min): H(234)=+14.627619075; bins -0.306974, -0.425440, -0.439690, last 3 units -0.405937; mean -0.390331; band <+15 collapse HIT (all other bands MISS); parents +16.85/+17.61/+18.11/+19.07 all above; drop from crest 2 36.3291 (71.29%), H/crest2 0.2871; aux 234: Z3w 0.991937 HIT (increments +0.00020,+0.00017), E 2697.028 HIT (gamma 1.1180e-6, dE -49.692), wall 0.5909 HIT, d0ex 0.017367 MISS above by +0.000167; backbone 228/234: Z3w 0.99177 vs 0.99192 and 0.99194 vs 0.99206, E -1.06%/-1.22%, wall +0.0145/+0.0147; shells 740/760/780: S1 -18.0932/-17.6750/-17.6912, S2 +18.1243/+16.3136/+14.8195, S3 -2.1351/-1.7036/-1.7581, S4 +15.3447/+13.6787/+12.3576, S5 +2.7032/+3.4174/+4.1605, S6 +3.7222/+3.5242/+3.2307, S30+ -3.9721/-3.8805/-3.9414, mid +3.6177/+3.5003/+3.4500; rates 740-760|760-780: S1 +0.0697|-0.0027, S2 -0.3018|-0.2490, S3 +0.0719|-0.0091, S4 -0.2777|-0.2202, S5 +0.1190|+0.1239, S6 -0.0330|-0.0489, S30+ +0.0153|-0.0102, mid -0.0196|-0.0084; total -0.3561|-0.4246; S2 and S4 drive, S5 offsets. Route 4 by-degree + joint ranks (spurion_potential.rs extended; results/spurion_potential.csv 32 lines): single-direction ranks up/down identical d1 1/1/0 (all/even/odd), d2 7/6/2, d3 8/8/7, d4 8/8/8; invariant dims tracezero8 d1 1/1/0, d2 8/6/2, d3 21/14/7, d4 59/36/23. Joint unit up+down rank/inv/nullity: d2 all 8/8/0, even 6/6/0, odd 2/2/0 (no nonzero quadratic S3-invariant potential makes both shapes stationary); d3 16/21/5, even 14/14/0, odd 7/7/0; d4 16/59/43, even 16/36/20, odd 16/23/7; d23 16/29/13, even 16/20/4, odd 9/9/0; d24 16/67/51, even 16/42/26, odd 16/25/9; d34 16/80/64, even 16/50/34, odd 16/30/14; d234 16/88/72, even 16/56/40, odd 16/32/16. All rank bands HIT; CP-even cubic alone rank 14<16 (no solution), CP-even quartic rank 16 (nullity 20). Conclusion: quadratic-only fails jointly; cubic/quartic make both stationary but leave 72/51/43 couplings free after 16 conditions; S3-invariant polynomial potentials are over-parameterized and cannot predict the strict ratios, E orientations or CP phase. Data: results/z3_hopf_ext780.csv, results/z3_seed3_hopf_rebound10.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (to chunk 2600), results/spurion_potential.csv.

## 2026-12-20 - Routes wave 12: seed-1 rebound re-accelerates to H(810)=+14.039 (re-accelerating band [+13.5,+16] hit; slope +0.051 -> +0.102; S1 +4.021, S2 -2.557, mid +0.729); seed-3 plunge continues to H(246)=+10.308 (band [+8.5,+11] hit; last-3 -0.372, 79.8% below crest 2); S3-invariant gradient+Hessian jet joint rank 81/88; cubic+quartic S3 potential can make both exact spurion shapes nondegenerate positive-definite minima (identity-target residual 2.6e-13) (ADR-382)

Three pre-registered tasks. t=810 (seed 1, chunks 2601-2700, CHUNKS 2700, 25.5 min): H(810)=+14.039486927; bins +0.049411 (780.3-783.3), +0.075325, +0.092474, +0.097748, +0.084228, +0.080647, +0.092474, +0.101030, +0.105811, last 3 units +0.101863, mean +0.087478; pre-registered re-accelerating band [+13.5,+16.0] HIT; [+11.5,+13.5] MISS above by 0.539; parents +12.9/+14.7/+12.0/+15.9/+9.9; drop from crest 15.1528 (51.91%), H/peak2 0.4809; shells 2600/2650/2700: S1 -35.5292/-33.6902/-31.5087, S2 +64.3990/+63.1014/+61.8419, S3 +4.0363/+4.2070/+4.4981, S4 -10.3598/-10.0797/-9.9908, S5 -1.6538/-1.6678/-1.6228, S6 -0.9314/-1.0135/-1.0365, S30+ -7.2171/-7.3440/-7.5417, mid -1.3288/-0.9108/-0.6000; rates 2600-2650|2650-2700: S1 +0.1226|+0.1454, S2 -0.0865|-0.0840, S3 +0.0114|+0.0194, S4 +0.0187|+0.0059, S5 -0.0009|+0.0030, S6 -0.0055|-0.0015, S30+ -0.0085|-0.0132, mid +0.0279|+0.0207, total +0.0792|+0.0958; S1 +4.021 leads, S2 -2.557 offsets, mid +0.729. Aux 810: Z3w 0.99682 HIT, E 1213.649 HIT (gamma 7.0246e-7, dE -32.013), wall 0.5795 HIT, d0 0.049767 HIT; all four aux bands HIT. Seed-3 ext10 (chunks 781-820, t=234.3..246.0, 10.5 min): H(246)=+10.307967970; bins -0.352566, -0.348661, -0.366292, last 3 units -0.372037, mean -0.359971; pre-registered plunge-continues band [+8.5,+11.0] HIT (all others MISS); parents +9.76/+9.94/+11.63/+8.63; drop from crest 2 40.6488 (79.77%), H/crest2 0.2023; aux 246: Z3w 0.99225 HIT, E 2604.062 HIT (gamma 1.0966e-6, dE -45.393/6 units), wall 0.5920 HIT, d0ex 0.017167 HIT; backbone vs seed 1 at 240/246: dZ3 -0.00010/-0.00008, dE -1.38%/-1.55%, dwall +0.0149/+0.0152; shells 780/800/820: S1 -17.6912/-17.0890/-16.5908, S2 +14.8195/+13.4439/+12.2497, S3 -1.7581/-2.1191/-2.4526, S4 +12.3576/+11.1916/+9.8537, S5 +4.1605/+4.8166/+5.2614, S6 +3.2307/+2.8537/+2.5253, S30+ -3.9414/-3.9754/-3.8991, mid +3.4500/+3.3990/+3.3606; rates 780-800|800-820: S1 +0.1004|+0.0830, S2 -0.2293|-0.1990, S3 -0.0602|-0.0556, S4 -0.1943|-0.2230, S5 +0.1093|+0.0741, S6 -0.0628|-0.0547, S30+ -0.0057|+0.0127, mid -0.0085|-0.0064, total -0.3510|-0.3689; S2/S4 drive, S5/S1 rises offset. Route 4 jet ranks (spurion_potential.rs extended; results/spurion_potential.csv 41 lines): single-direction jet rank 43/43 of 44 (up/down identity-Hessian residual 3.8e-16/1.7e-16); joint up+down jet rank 81 of 88 (identity-target residual 6.6e-14); by-degree joint ranks/residuals: d2 8/0.3065, d3 21/0.9903, d4 59/0.1650, d23 29/0.3060, d24 67/0.1542, d34 80/2.6e-13, d234 81/6.6e-14. A cubic+quartic S3-invariant potential exists making both exact normalized shapes nondegenerate positive-definite minima; quadratic addition adds only rank 1; all pre-registered bands HIT; generic S3 potentials remain non-predictive. Data: results/z3_hopf_ext810.csv, results/z3_seed3_hopf_rebound11.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (to chunk 2700), results/spurion_potential.csv.

## 2026-12-20 - Routes wave 13: seed-1 decelerates to H(840)=+15.871 (numeric band [+15.5,+18.0] hit; slope +0.102 -> +0.050; S1 +3.225, S2 -3.538, S3 +1.517, mid +0.550); seed-3 plunge continues to H(258)=+5.573 (band [+4.5,+7.5] hit; last-3 -0.416; 89.1% below crest 2); OMP sparse invariant support 81/486 equals full jet rank (residual 3.1e-14 only at step 81) (ADR-383)

Three pre-registered tasks. t=840 (seed 1, chunks 2701-2800, CHUNKS 2800, 51.0 min): H(840)=+15.871099730; bins +0.073028 (810.3-813.3), +0.055073, +0.049382, +0.060808, +0.061031, +0.062344, +0.064701, +0.068544, +0.062870, last 3 units +0.049717, mean +0.061054; numeric band [+15.5,+18.0] HIT (labelled re-acceleration persists, but slope actually decelerated from +0.102 to +0.050; closer to deceleration forecast +15.2); [+18.0,+21.0] MISS below by 2.13; parents +17.1/+16.7/+18.5/+15.2/+12.5; drop from crest 13.3212 (45.63%), H/peak2 0.5437; shells 2700/2750/2800: S1 -31.5087/-29.6825/-28.2837, S2 +61.8419/+60.1190/+58.3041, S3 +4.4981/+5.1885/+6.0152, S4 -9.9908/-10.0302/-9.9922, S5 -1.6228/-1.5583/-1.4763, S6 -1.0365/-0.9031/-0.6566, S30+ -7.5417/-7.8241/-7.9890, mid -0.6000/-0.3627/-0.0504; rates 2700-2750|2750-2800: S1 +0.1218|+0.0932, S2 -0.1149|-0.1210, S3 +0.0460|+0.0551, S4 -0.0026|+0.0025, S5 +0.0043|+0.0055, S6 +0.0089|+0.0164, S30+ -0.0188|-0.0110, mid +0.0158|+0.0208, total +0.0605|+0.0616; changes 2700->2800: S1 +3.225, S2 -3.538, S3 +1.517, S4 -0.001, S5 +0.146, S6 +0.380, S30+ -0.447, mid +0.550 (net +1.832). Aux 840: Z3w 0.99690 HIT, E 1182.593 HIT (gamma 6.9355e-7, dE -31.056), wall 0.5801 MISS below by 0.0002, d0 0.050167 HIT; 3/4 aux bands hit. Seed-3 ext11 (chunks 821-860, t=246.3..258.0, 22.3 min): H(258)=+5.573382290; bins -0.390712, -0.390409, -0.380890, last 3 units -0.415897, mean -0.394549; pre-registered plunge-continues band [+4.5,+7.5] HIT; parents +5.84/+5.99/+7.31/+4.31; drop from crest 2 45.3834 (89.06%), H/crest2 0.1094; aux 258: Z3w 0.99254 HIT, E 2517.050 HIT (gamma 1.1082e-6, dE -42.842/6 units), wall 0.5937 HIT, d0ex 0.016767 MISS below by 0.000033; backbone vs seed 1 at 252/258: dZ3 -0.00006/-0.00004, dE -1.70%/-1.85%, dwall +0.0161/+0.0163; shells 820/840/860: S1 -16.5908/-16.1777/-15.9567, S2 +12.2497/+11.4007/+10.9296, S3 -2.4526/-2.9385/-3.7201, S4 +9.8537/+8.3335/+7.0230, S5 +5.2614/+5.6362/+6.0023, S6 +2.5253/+2.2890/+1.9453, S30+ -3.8991/-3.9033/-4.0589, mid +3.3606/+3.3261/+3.4089; rates 820-840|840-860: S1 +0.0689|+0.0368, S2 -0.1415|-0.0785, S3 -0.0810|-0.1303, S4 -0.2534|-0.2184, S5 +0.0625|+0.0610, S6 -0.0394|-0.0573, S30+ -0.0007|-0.0259, mid -0.0057|+0.0138, total -0.3903|-0.3988; S4/S2/S3 drive, S5/S1 offset. Route 4 OMP sparse audit (spurion_potential.rs extended; results/spurion_potential.csv 123 lines): support 81 of 486 (d2 8, d3 20, d4 53), final residual 3.136962e-14; step residuals 0.8661 (1), 0.7077 (2), 0.5600 (3), 0.4346 (4), 0.2810 (5), 0.1494 (10), 0.1270 (20), 0.1233 (50), 0.0949 (69), 0.0774 (79), 1.1067e-4 (80), 3.14e-14 (81); thresholds first 0.1 at 69, 0.01/1e-3 at 80, 1e-4/1e-6/1e-10 at 81. All bands HIT; greedy support equals full jet rank: no sparse invariant subset; generic/sparse S3 potentials exhausted. Data: results/z3_hopf_ext840.csv, results/z3_seed3_hopf_rebound12.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (to chunk 2800), results/spurion_potential.csv.

## 2026-12-20 - Routes wave 14: seed-1 steady ascent to H(870)=+17.630 (band [+16.5,+18.5] hit; slope +0.061 -> +0.059, last-3 +0.055; S1 +3.318 vs S2 -3.188, S3 +1.287, S6 +0.611); seed-3 approaches zero to H(270)=+0.0291 (band [0,+2.5] hit; last-3 -0.434; 99.94% below crest 2; no crossing yet); explicit 81-term cubic+quartic S3 potential has indefinite quartic form (refined min -2.28e5), hence unbounded below (ADR-384)

Three pre-registered tasks. t=870 (seed 1, chunks 2801-2900, CHUNKS 2900, 32.9 min): H(870)=+17.629905370; bins +0.038125 (840.3-843.3), +0.051656, +0.067560, +0.067988, +0.071815, +0.070373, +0.058738, +0.056535, +0.049790, last 3 units +0.055010, mean +0.058627; pre-registered steady-ascent band [+16.5,+18.5] HIT; [+18.5,+21.0] MISS below by 0.870; parents +17.36/+17.70/+17.82/+20.37/+16.47/+14.37; drop from crest 11.5624 (39.61%), H/peak2 0.6039; shells 2800/2850/2900: S1 -28.2837/-26.4430/-24.9653, S2 +58.3041/+56.6723/+55.1160, S3 +6.0152/+6.6795/+7.3022, S4 -9.9922/-10.2730/-10.2429, S5 -1.4763/-1.4530/-1.5150, S6 -0.6566/-0.3185/-0.0460, S30+ -7.9890/-8.1631/-8.1930, mid -0.0504/+0.0512/+0.1739; rates 2800-2850|2850-2900: S1 +0.1227|+0.0985, S2 -0.1088|-0.1038, S3 +0.0443|+0.0415, S4 -0.0187|+0.0020, S5 +0.0016|-0.0041, S6 +0.0225|+0.0182, S30+ -0.0116|-0.0020, mid +0.0068|+0.0082, total +0.0588|+0.0585; changes 2800->2900: S1 +3.318, S2 -3.188, S3 +1.287, S4 -0.251, S5 -0.039, S6 +0.611, S30+ -0.204, mid +0.224 (net +1.759). Aux 870: Z3w 0.99697 HIT, E 1155.965 HIT (gamma 6.4365e-7, dE -26.628), wall 0.5811 HIT, d0 0.050867 MISS above by 0.000167; 3/4 aux bands hit. Seed-3 ext12 (chunks 861-900, t=258.3..270.0, 13.0 min): H(270)=+0.029143038; bins -0.458493, -0.499223, -0.456891, last 3 units -0.434281, mean -0.462020; pre-registered near-zero-positive band [0.0,+2.5] HIT; parents +0.58/+0.84/+2.57/-0.43; no zero crossing (H positive throughout, linear extrapolated crossing near t=270.07); drop from crest 2 50.9276 (99.943%), H/crest2 0.000572; aux 270: Z3w 0.99276 HIT, E 2435.933 HIT (gamma 1.0921e-6, dE -39.512/6 units), wall 0.5948 HIT, d0ex 0.016467 HIT (all 4 hit); backbone vs seed 1 at 264/270: dZ3 -0.00003/-0.00007, dE -2.02%/-2.14%, dwall +0.0168/+0.0169; shells 860/880/900: S1 -15.9567/-16.0295/-16.1482, S2 +10.9296/+10.1670/+9.1174, S3 -3.7201/-4.7138/-5.3672, S4 +7.0230/+5.9357/+4.7520, S5 +6.0023/+6.4738/+6.9759, S6 +1.9453/+1.5431/+1.2440, S30+ -4.0589/-4.2046/-4.3043, mid +3.4089/+3.5463/+3.7593; rates 860-880|880-900: S1 -0.0121|-0.0198, S2 -0.1271|-0.1749, S3 -0.1656|-0.1089, S4 -0.1812|-0.1973, S5 +0.0786|+0.0837, S6 -0.0670|-0.0498, S30+ -0.0243|-0.0166, mid +0.0229|+0.0355, total -0.4759|-0.4481; S4/S2/S3 drive, S5/mid offset. Route 4 boundedness audit (spurion_potential.rs extended; results/spurion_potential.csv 127 lines): OMP support 81 (d2 8, d3 20, d4 53); QR coefficient solve relative residual 1.788845e-12; coefficient norm 5.874089e6 (max +1.682579e6, min -4.051532e6); potential components up/down F2 +3.807927351, F3 -5.410569801, F4 +2.153963675, total +0.551321225 (equal); 20,000 random unit directions F4 min -2.019826e5, max +2.960964e5, mean -2.662007e3; refined F4 min -2.283361e5 -> quartic form indefinite, potential unbounded below. All pre-registered bands HIT. Data: results/z3_hopf_ext870.csv, results/z3_seed3_hopf_rebound13.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (to chunk 2900), results/spurion_potential.csv.

## 2026-12-21 - Routes wave 15: seed-1 steady ascent slows to H(900)=+19.095 (band [+18.0,+20.5] hit; slope +0.061 -> +0.049, last-3 +0.046; S1 +3.466 vs S2 -3.587, S3 +0.672, S4 +0.593, S6 +0.393); seed-3 crosses zero at t=270.067 and reaches H(282)=-5.008 (band [-7,-4.5] hit; last-3 -0.311; 109.8% below crest 2); radial positive quartic tail mu r^4 + min-norm degree-2+3 refit restores stationarity but leaves both exact shapes as saddles (Hessian min -1.27e5 up, -1.94e5 down) (ADR-385)

Three pre-registered tasks. t=900 (seed 1, chunks 2901-3000, CHUNKS 3000, 26.9 min): H(900)=+19.094538299; bins +0.042599 (870.3-873.3), +0.043068, +0.045310, +0.045025, +0.051413, +0.053227, +0.058680, +0.052118, +0.050594, last 3 units +0.045547, mean +0.048821; pre-registered steady-ascent band [+18.0,+20.5] HIT; [+20.5,+23.0] MISS below by 1.405; parents +19.28/+19.39/+19.43/+22.13/+18.23/+16.13; drop from crest 10.0977 (34.59%), H/peak2 0.6541; shells 2900/2950/3000: S1 -24.9653/-23.4358/-21.4995, S2 +55.1160/+53.4067/+51.5292, S3 +7.3022/+7.8019/+7.9740, S4 -10.2429/-10.0175/-9.6495, S5 -1.5150/-1.5671/-1.7126, S6 -0.0460/+0.1090/+0.3471, S30+ -8.1930/-8.1870/-8.1993, mid +0.1739/+0.2034/+0.3053; rates 2900-2950|2950-3000: S1 +0.1020|+0.1291, S2 -0.1140|-0.1252, S3 +0.0333|+0.0115, S4 +0.0150|+0.0245, S5 -0.0035|-0.0097, S6 +0.0103|+0.0159, S30+ +0.0004|-0.0008, mid +0.0020|+0.0068, total +0.0456|+0.0521; changes 2900->3000: S1 +3.466, S2 -3.587, S3 +0.672, S4 +0.593, S5 -0.198, S6 +0.393, S30+ -0.006, mid +0.131 (net +1.465). Aux 900: Z3w 0.99701 MISS low by 0.000012 (driver 0.997007787), E 1131.560 HIT (gamma 5.9988e-7, dE -24.405), wall 0.5822 HIT, d0 0.051767 MISS high by 0.000067; 2/4 aux bands hit. Seed-3 ext13 (chunks 901-940, t=270.3..282.0, 10.5 min): first chunk negative H(270.3)=-0.101761713; zero crossing at t=270.0668; H(282)=-5.008260878; bins -0.466115, -0.493553, -0.400884, last 3 units -0.310708, mean -0.419784; pre-registered band [-7.0,-4.5) HIT; parents -5.18/-5.51/-2.97/-7.17; drop from crest 2 55.9650 (109.83%), H/crest2 -0.0983; aux 282: all four HIT - Z3w 0.99302, E 2360.230 (gamma 1.1037e-6, dE -37.475/6 units), wall 0.5955, d0ex 0.016067; backbone vs seed 1 at 276/282: dZ3 -0.00006/-0.00004, dE -2.27%/-2.43%, dwall +0.0176/+0.0176; shells 900/920/940: S1 -16.1482/-16.4387/-16.6512, S2 +9.1174/+8.0301/+7.3182, S3 -5.3672/-5.8170/-6.3686, S4 +4.7520/+3.3323/+2.2578, S5 +6.9759/+7.4818/+7.8933, S6 +1.2440/+1.0386/+0.8428, S30+ -4.3043/-4.4289/-4.4435, mid +3.7593/+3.9581/+4.1429; rates 900-920|920-940: S1 -0.0484|-0.0354, S2 -0.1812|-0.1186, S3 -0.0750|-0.0919, S4 -0.2366|-0.1791, S5 +0.0843|+0.0686, S6 -0.0342|-0.0326, S30+ -0.0208|-0.0024, mid +0.0331|+0.0308, total -0.4788|-0.3608; S4/S2/S3 drive, S5/mid offset. Route 4 tail stabilization (spurion_potential.rs extended; results/spurion_potential.csv 132 lines): mu=300000 radial quartic tail gives F4_new random min +9.801745e4, refined min +7.166388e4; degree-2+3 min-norm refit gradient residual 2.456784e-9, alpha norm 1.484955e6; Hessian up min -1.270077e5 max 2.395143e6, down min -1.940198e5 max 2.400051e6, psd=false; potential totals up -2.990309e5, down -2.999421e5. All pre-registered bands HIT; positive tail removes unbounded quartic direction and restores stationarity but both exact shapes become saddles. Data: results/z3_hopf_ext900.csv, results/z3_seed3_hopf_rebound14.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (to chunk 3000), results/spurion_potential.csv.

## 2026-12-21 - Routes wave 16: seed-1 peaks at 19.274 (t=907.84), turns down to H(930)=+18.781 (decelerating band [+18.0,+19.5] hit; last-3 -0.041; S1 +4.217 vs S2 -4.234, S3 -0.779, mid +0.546); seed-3 rebounds from min -5.676 (t=287.80) to H(294)=-5.288 (rebound band [-5.5,-2.0) hit); subgradient nullspace optimization finds positive-definite Hessians (+277/+277) at both spurion shapes (psd=true; negative-sign and psd=false pre-registered bands missed favorably) (ADR-386)

Three pre-registered tasks. t=930 (seed 1, chunks 3001-3100, CHUNKS 3100, 22.8 min): H(930)=+18.781188661; local max at chunk 3026 (t=907.8, H=19.274279175; refine t=907.836653, H=19.274282443); bins +0.037782 (900.3-903.3), +0.014836, +0.001561, -0.001142, -0.005307, -0.023201, -0.034868, -0.030710, -0.030961, last 3 units -0.041236, mean -0.010445; pre-registered decelerating band [+18.0,+19.5] HIT; [+19.5,+21.5] MISS below by 0.719; parents +20.46/+20.56/+20.59/+23.59/+19.69/+17.59; drop from crest 10.4111 (35.66%), H/peak2 0.6434; shells 3000/3050/3100: S1 -21.4995/-19.3215/-17.2828, S2 +51.5292/+49.3956/+47.2954, S3 +7.9740/+7.6774/+7.1951, S4 -9.6495/-9.4706/-9.4653, S5 -1.7126/-1.8138/-1.9633, S6 +0.3471/+0.4829/+0.6100, S30+ -8.1993/-8.2548/-8.4592, mid +0.3053/+0.5615/+0.8513; rates 3000-3050|3050-3100: S1 +0.1452|+0.1359, S2 -0.1422|-0.1400, S3 -0.0198|-0.0322, S4 +0.0119|+0.0004, S5 -0.0067|-0.0100, S6 +0.0091|+0.0085, S30+ -0.0037|-0.0136, mid +0.0171|+0.0193, total +0.0108|-0.0317; changes 3000->3100: S1 +4.217, S2 -4.234, S3 -0.779, S4 +0.184, S5 -0.251, S6 +0.263, S30+ -0.260, mid +0.546 (net -0.313). Aux 930: all four HIT - Z3w 0.99705, E 1107.033 (gamma 6.8414e-7, dE -24.527), wall 0.5832, d0 0.052667. Seed-3 ext14 (chunks 941-980, t=282.3..294.0, 9.8 min): local min at chunk 959 (t=287.7, H=-5.675765452; refine t=287.798282, H=-5.675939220); H(294)=-5.287735211; bins -0.161029, -0.035139, +0.070768, last 3 units +0.066739, mean -0.023290; pre-registered rebound band [-5.5,-2.0) HIT; parents -8.74/-10.05/-7.41/-11.61/-6.21; no zero crossing; drop from crest 2 56.2445 (110.38%), H/crest2 -0.1038; aux 294: Z3w 0.99325 HIT, E 2289.508 HIT (gamma 1.0880e-6, dE -34.739/6 units), wall 0.5967 HIT, d0ex 0.015567 MISS low by 0.000033; backbone vs seed 1 at 288/294: dZ3 -0.00003/-0.00004, dE -2.53%/-2.66%, dwall +0.0181/+0.0185; shells 940/960/980: S1 -16.6512/-16.3663/-15.8573, S2 +7.3182/+7.0287/+7.2582, S3 -6.3686/-6.9061/-7.4133, S4 +2.2578/+1.4610/+0.9049, S5 +7.8933/+8.3677/+8.7904, S6 +0.8428/+0.7873/+0.8411, S30+ -4.4435/-4.3057/-4.1146, mid +4.1429/+4.2581/+4.3028; rates 940-960|960-980: S1 +0.0475|+0.0848, S2 -0.0482|+0.0382, S3 -0.0896|-0.0845, S4 -0.1328|-0.0927, S5 +0.0791|+0.0705, S6 -0.0093|+0.0090, S30+ +0.0230|+0.0319, mid +0.0192|+0.0074, total -0.1112|+0.0646; S3/S4 drag, S1/S5/S30+/mid turn positive. Route 4 nullspace optimization (spurion_potential.rs extended; results/spurion_potential.csv 135 lines): basis 29, grad rank 16, null dim 13; subgradient 3x12000 finds psd=true: up min +277.0867 max 2.399837e6, down min +277.0202 max 2.396869e6; grad residual 3.086139e-9; alpha norm 3.356841e6, beta norm 2.695958e6; potentials up total -2.990041e5, down -2.990067e5; quartic tail positive (refined min +7.166388e4) -> bounded cubic+quartic S3-invariant potential with both exact shapes as strict local minima (condition ~8660, fine-tuned). Pre-registered negative-optimum and psd=false bands MISSED favorably (prototype Nelder-Mead/coordinate search had stalled). Data: results/z3_hopf_ext930.csv, results/z3_seed3_hopf_rebound15.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (to chunk 3100), results/spurion_potential.csv.

## 2026-12-21 - Routes wave 17: seed-1 steeper descent to H(960)=+16.325 (band [+15.5,+17.5) hit; last-3 -0.134, mean -0.082; S1 +4.439 vs S2 -5.524, S3 -1.515, mid +0.785); seed-3 rolls over from max -5.280 (t=294.76) to H(306)=-6.306 (band [-6.5,-4.8) hit numerically; last-3 -0.154); positive-Hessian spurion potential has no lower radial minimum in 5000 random directions but sits in a ~0.023% fine-tuning corridor (scale threshold 1.000231; mu threshold 299930.7) (ADR-387)

Three pre-registered tasks. t=960 (seed 1, chunks 3101-3200, CHUNKS 3200, 24.4 min): H(960)=+16.324647820; bins -0.036321 (930.3-933.3), -0.034727, -0.047469, -0.060945, -0.077983, -0.092502, -0.107069, -0.114829, -0.121371, last 3 units -0.133928, mean -0.081885; pre-registered steeper-descent band [+15.5,+17.5) HIT; [+17.5,+19.0) MISS below by 1.175; parents +17.55/+18.47/+17.88/+16.38/+18.48/+19.68; drop from crest 12.8676 (44.08%), H/peak2 0.5592; shells 3100/3150/3200: S1 -17.2828/-14.9702/-12.8433, S2 +47.2954/+44.6423/+41.7718, S3 +7.1951/+6.6420/+5.6800, S4 -9.4653/-9.6199/-9.7762, S5 -1.9633/-2.0052/-2.0512, S6 +0.6100/+0.6853/+0.7041, S30+ -8.4592/-8.5695/-8.7968, mid +0.8513/+1.2169/+1.6361; rates 3100-3150|3150-3200: S1 +0.1542|+0.1418, S2 -0.1769|-0.1914, S3 -0.0369|-0.0641, S4 -0.0103|-0.0104, S5 -0.0028|-0.0031, S6 +0.0050|+0.0013, S30+ -0.0074|-0.0152, mid +0.0244|+0.0279, total -0.0506|-0.1131; changes 3100->3200: S1 +4.439, S2 -5.524, S3 -1.515, S4 -0.311, S5 -0.088, S6 +0.094, S30+ -0.338, mid +0.785 (net -2.457). Aux 960: all four HIT - Z3w 0.99712, E 1080.842 (gamma 7.6650e-7, dE -26.191), wall 0.5841, d0 0.053867. Seed-3 ext15 (chunks 981-1020, t=294.3..306.0, 10.1 min): local max at chunk 983 (t=294.9, H=-5.280654804; refine t=294.761891, H=-5.280450767); H(306)=-6.305601654; bins -0.019323, -0.068024, -0.112705, last 3 units -0.154145, mean -0.084822; pre-registered band [-6.5,-4.8) gentle rebound HIT numerically; parents -4.49/-5.57/-3.85/-4.93/-5.89; drop from crest 2 57.2623 (112.37%), H/crest2 -0.1237; aux 306 all four HIT - Z3w 0.99347, E 2224.903 (gamma 1.0442e-6, dE -31.451/6 units), wall 0.5976, d0ex 0.015267; backbone vs seed 1 at 300/306: dZ3 -0.00004/-0.00005, dE -2.69%/-2.68%, dwall +0.0190/+0.0196; shells 980/1000/1020: S1 -15.8573/-15.5344/-15.1679, S2 +7.2582/+7.4879/+7.6161, S3 -7.4133/-8.3532/-9.7204, S4 +0.9049/+0.3765/-0.1041, S5 +8.7904/+9.1612/+9.4213, S6 +0.8411/+0.9595/+1.1329, S30+ -4.1146/-3.9486/-3.8018, mid +4.3028/+4.3320/+4.3182; rates 980-1000|1000-1020: S1 +0.0538|+0.0611, S2 +0.0383|+0.0214, S3 -0.1567|-0.2279, S4 -0.0881|-0.0801, S5 +0.0618|+0.0433, S6 +0.0197|+0.0289, S30+ +0.0277|+0.0245, mid +0.0049|-0.0023, total -0.0386|-0.1311; S3/S4 drive, S1/S5/S2/S6/S30+ offset. Route 4 landscape/robustness (spurion_potential.rs extended; results/spurion_potential.csv 144 lines): 5000 random directions radial scan target depths up -2.990041e5 / down -2.990067e5, random min -2.952802e5, gap +3726.5, below_target 0, best r 0.996425; scaling d2+3 min eig s0.99 +1.2274e4, s1.0 +277, s1.01 -1.1720e4, threshold 1.000231; mu min eig 275k -9.972e4, 300k +277, 325k +1.00277e5, threshold 299930.737, margin 69.263. All pre-reg bands HIT; no lower radial minimum found, but positivity corridor only ~0.023% in scaling and mu (extreme fine-tuning). Data: results/z3_hopf_ext960.csv, results/z3_seed3_hopf_rebound16.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (to chunk 3200), results/spurion_potential.csv.

## 2026-12-21 - Routes wave 18: seed-1 fast collapse to H(990)=+8.987 (band <+10.0 hit; last-3 -0.265, mean -0.245; S2 -5.819, S3 -2.660 drive, S1 +1.687 and mid +0.365 offset); seed-3 continues descent to H(318)=-8.078 (band [-8.5,-7.0) hit; last-3 -0.072; 115.9% below crest 2); re-optimizing the degree-2+3 nullspace across mu gives max-min Hessian slope 4.000 and zero crossing mu=299936.8 (within 6.1 of fixed-beta 299930.7) (ADR-388)

Three pre-registered tasks. t=990 (seed 1, chunks 3201-3300, CHUNKS 3300, 29.7 min): H(990)=+8.987204240; bins -0.163998 (960.3-963.3), -0.187137, -0.209289, -0.231742, -0.270215, -0.288166, -0.288951, -0.283118, -0.269872, last 3 units -0.264967, mean -0.244581; pre-registered fast-collapse band <+10.0 HIT; [13,15) MISS below by 4.013; [10,13) accelerating MISS below by 1.013; parents +12.31/+13.87/+13.32/+10.92/+14.52/+17.52; drop from crest 20.2051 (69.21%), H/peak2 0.3079; shells 3200/3250/3300: S1 -12.8433/-11.3628/-11.1561, S2 +41.7718/+38.8070/+35.9526, S3 +5.6800/+4.2368/+3.0196, S4 -9.7762/-9.8316/-9.9380, S5 -2.0512/-2.1795/-2.2372, S6 +0.7041/+0.7538/+0.7161, S30+ -8.7968/-9.1085/-9.3715, mid +1.6361/+1.8625/+2.0016; rates 3200-3250|3250-3300: S1 +0.0987|+0.0138, S2 -0.1977|-0.1903, S3 -0.0962|-0.0811, S4 -0.0037|-0.0071, S5 -0.0086|-0.0038, S6 +0.0033|-0.0025, S30+ -0.0208|-0.0175, mid +0.0151|+0.0093, total -0.2098|-0.2794; changes 3200->3300: S1 +1.687, S2 -5.819, S3 -2.660, S4 -0.162, S5 -0.186, S6 +0.012, S30+ -0.575, mid +0.365 (net -7.337). Aux 990: Z3w 0.99718 HIT, E 1055.857 HIT (gamma 6.8561e-7, dE -24.985), wall 0.5848 MISS low by 0.0001, d0 0.055267 HIT. Seed-3 ext16 (chunks 1021-1060, t=306.3..318.0, 10.8 min): H(318)=-8.077562052; bins -0.185733, -0.189270, -0.137024, last 3 units -0.072097, mean -0.147663; pre-registered descent-continues band [-8.5,-7.0) HIT; parents -8.155/-7.323/-8.706/-6.906/-5.946; no zero crossing; drop from crest 2 59.0343 (115.85%), H/crest2 -0.1585; aux 318: Z3w 0.99367 MISS low by 0.000009 (driver 0.993670650), E 2165.470 HIT (gamma 1.0196e-6, dE -29.071/6 units), wall 0.5984 HIT, d0ex 0.015067 HIT; backbone vs seed 1 at 312/318: dZ3 -0.00007/-0.00007, dE -2.69%/-2.70%, dwall +0.0201/+0.0203; shells 1020/1040/1060: S1 -15.1679/-14.8133/-14.0116, S2 +7.6161/+7.7954/+7.8948, S3 -9.7204/-11.2413/-12.6259, S4 -0.1041/-0.7454/-1.3326, S5 +9.4213/+9.5418/+9.4299, S6 +1.1329/+1.2937/+1.4242, S30+ -3.8018/-3.5542/-3.1536, mid +4.3182/+4.2932/+4.2972; rates 1020-1040|1040-1060: S1 +0.0591|+0.1336, S2 +0.0299|+0.0166, S3 -0.2535|-0.2308, S4 -0.1069|-0.0979, S5 +0.0201|-0.0186, S6 +0.0268|+0.0218, S30+ +0.0413|+0.0668, mid -0.0042|+0.0007, total -0.1874|-0.1079; S3/S4 drive, S1/S30+/S6/S2 offset. Route 4 mu scan (spurion_potential.rs extended; results/spurion_potential.csv 150 lines): each mu re-optimizes the 13-dim nullspace (2x12000 subgradient); best_min at mu=250000 -1.997396e5 (psd false), 275000 -9.978514e4 (psd false), 300000 +2.641093e2 (psd true), 325000 +1.002415e5 (psd true), 350000 +2.002452e5 (psd true); linear slope 3.999848, zero crossing 299936.792 (fixed-beta threshold 299930.737, diff +6.055), mu_bound 228336.117. All pre-reg bands HIT; threshold is intrinsic to the Hessian family, not fixed-beta artifact. Data: results/z3_hopf_ext990.csv, results/z3_seed3_hopf_rebound17.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (to chunk 3300), results/spurion_potential.csv.

## 2026-12-21 - Routes wave 19: seed-1 descent eases to H(1020)=+3.135 (band [2.5,5.0] hit; last-3 -0.174, mean -0.195; new post-crest minimum; S2 -3.122, S3 -1.582, S4 -0.682 drive, mid +0.338 offsets); seed-3 re-accelerates to H(330)=-9.765 (band [-10.0,-8.5) hit; last-3 -0.261; 119.2% below crest 2); log-determinant Hessian-margin optimization raises min curvature to +1376/+3392 and widens the positivity corridors ~5x (scale threshold 1.001148, mu threshold 299656) (ADR-389)

Three pre-registered tasks. t=1020 (seed 1, chunks 3301-3400, CHUNKS 3400; resumed from field_3349.bin after a provider interruption, final 51 chunks 24.7 min): H(1020)=+3.134790884; bins -0.257940 (990.3-993.3), -0.232737, -0.205214, -0.183356, -0.182948, -0.186354, -0.180112, -0.169363, -0.168889, last 3 units -0.174283, mean -0.195080; pre-registered easing band [2.5,5.0] HIT; [0.0,2.5] MISS above by 0.635; parents +1.04/+1.65/+2.99/+0.00/+5.39/+10.49; drop from crest 26.0575 (89.26%), H/peak2 0.1074, new post-crest minimum 2.570 below 5.704 at t=727.57 (all-time record -29.029 at t=245.4); shells 3300/3350/3400: S1 -11.1561/-11.2972/-11.6616, S2 +35.9526/+34.1001/+32.8308, S3 +3.0196/+2.1466/+1.4376, S4 -9.9380/-10.1171/-10.6203, S5 -2.2372/-2.2161/-2.0357, S6 +0.7161/+0.6486/+0.5317, S30+ -9.3715/-9.5969/-9.6870, mid +2.0016/+2.1081/+2.3393; rates 3300-3350|3350-3400: S1 -0.0094|-0.0243, S2 -0.1235|-0.0846, S3 -0.0582|-0.0473, S4 -0.0119|-0.0335, S5 +0.0014|+0.0120, S6 -0.0045|-0.0078, S30+ -0.0150|-0.0060, mid +0.0071|+0.0154, total -0.2141|-0.1761; changes 3300->3400: S1 -0.506, S2 -3.122, S3 -1.582, S4 -0.682, S5 +0.201, S6 -0.184, S30+ -0.316, mid +0.338 (net -5.852). Aux 1020 all hit: Z3w 0.99722 (increment +0.000046), E 1034.684 (gamma 6.3672e-7, dE -21.173), wall 0.5853, d0 0.056667. Seed-3 ext17 (chunks 1061-1100, t=318.3..330.0, 25.6 min): H(330)=-9.764572362; bins -0.039276, -0.098817, -0.183172, last 3 units -0.260575, mean -0.140584; pre-registered descent-continues band [-10.0,-8.5) HIT; parents -8.94/-9.85/-10.0/-8.92/-7.6; no extrema or zero crossing; drop from crest 2 60.7213 (119.16%), H/crest2 -0.1916; aux 330: Z3w 0.99382 HIT low edge (driver 0.993820410), E 2112.500 HIT (gamma 9.4671e-7, dE -25.657/6 units), wall 0.5990 MISS low by 0.0001, d0ex 0.015067 MISS high by 0.000067; backbone vs seed 1 at 324/330: dZ3 -0.00009/-0.00011, dE -2.67%/-2.63%, dwall +0.0207/+0.0214; shells 1060/1080/1100: S1 -14.0116/-12.9121/-12.4148, S2 +7.8948/+8.0401/+8.0560, S3 -12.6259/-13.7506/-14.7379, S4 -1.3326/-2.0821/-2.8183, S5 +9.4299/+9.2020/+8.8856, S6 +1.4242/+1.5142/+1.5145, S30+ -3.1536/-2.7682/-2.5619, mid +4.2972/+4.2936/+4.3122; rates 1060-1080|1080-1100: S1 +0.1832|+0.0829, S2 +0.0242|+0.0027, S3 -0.1874|-0.1646, S4 -0.1249|-0.1227, S5 -0.0380|-0.0527, S6 +0.0150|+0.0001, S30+ +0.0642|+0.0344, mid -0.0006|+0.0031, total -0.0643|-0.2169; S3/S4 drive, S1/S30+/S2 offset. Route 4 log-det margin optimization (spurion_potential.rs extended; results/spurion_potential.csv 159 lines, +9 rows): damped Newton on log det H_up + log det H_down over the 13-dim nullspace converged in 9 iterations; J=209.012310, grad norm 2.267468e-12, alpha norm 2.953102e7, beta norm 2.946321e7, up min/max +1.376047e3/+1.590820e7, down min/max +3.392019e3/+1.173873e7, psd true, jet-grad residual 1.933052e-8; all pre-registered bands HIT. Scaling s=0.99 min +1.336294e4/+1.563126e4, s=1.01 -1.061087e4/-8.959757e3, threshold 1.001148 (margin 0.115%); mu=290000 -3.862611e4/-3.804362e4, mu=310000 +4.137793e4/+4.388184e4, threshold 299656.007 (margin 343.993). Minimum curvature ~5x-12x higher and both corridors ~5x wider than the subgradient solution, but fine-tuning remains intrinsic to the affine Hessian family. Data: results/z3_hopf_ext1020.csv, results/z3_seed3_hopf_rebound18.csv, results/z3_seed3_quench.csv, results/z3_quench_periodic.csv (to chunk 3400), results/spurion_potential.csv.

## 2026-12-22 - Routes waves 20-21: seed-1 crosses zero at t=1036.90 and reaches H(1050)=-2.288 (band [-2.5,0.0) hit); seed-3 accelerates beyond all forecasts to H(342)=-13.595 and H(354)=-19.883 (accelerating/run-away bands hit); log-det optimum is a strict unique local maximum but fails the global landscape audit (98/5000 directions at -4.11e8); a controlled Pareto interpolation keeps a clean landscape up to t=0.32 (up min +705, down min +1574, ~2.5x corridor) before breaking at t*=0.33; Route-1 quasi-static ratio stays 1.000000 up to g=2 (g=5 integrator NaN) (ADR-390)

Six pre-registered tasks. t=1050 (seed 1, chunks 3401-3500, CHUNKS 3500): H(1050)=-2.288077122; zero crossing at t=1036.9005 (H(1036.8)=+0.018409, H(1037.1)=-0.036539), the first since the crest; bins -0.176213, -0.183044, -0.182985, -0.191989, -0.193859, -0.184052, -0.178169, -0.171733, -0.172262, last 3 units -0.173051, mean -0.180762; pre-registered near-zero-crossing band [-2.5,0.0) HIT; [-5.0,-2.5) MISS above by 0.212; drop from crest 31.4803 (107.84%), H/peak2 -0.0784; shells 3400/3450/3500: S1 -11.6616/-12.1441/-12.7243, S2 +32.8308/+31.8760/+31.1169, S3 +1.4376/+0.6197/-0.0697, S4 -10.6203/-11.2549/-11.7591, S5 -2.0357/-1.9636/-2.0314, S6 +0.5317/+0.3828/+0.2088, S30+ -9.6870/-9.7842/-9.9346, mid +2.3393/+2.6231/+2.9055; rates 3400-3450|3450-3500: S1 -0.0322|-0.0387, S2 -0.0637|-0.0506, S3 -0.0545|-0.0460, S4 -0.0423|-0.0336, S5 +0.0048|-0.0045, S6 -0.0099|-0.0116, S30+ -0.0065|-0.0100, mid +0.0189|+0.0188, total -0.1853|-0.1762; changes 3400->3500: S1 -1.063, S2 -1.714, S3 -1.507, S4 -1.139, S5 +0.004, S6 -0.323, S30+ -0.248, mid +0.566 (net -5.423). Aux 1050: Z3w 0.99727 HIT (+0.000047), E 1014.176 HIT (gamma 6.6238e-7, dE -20.508), wall 0.5854 MISS low by 0.0001, d0 0.058067 HIT. Seed-3 ext18 (chunks 1101-1140, 11.9 min): H(342)=-13.595414106; bins -0.257223, -0.277683, -0.342246, last 3 units -0.410645, mean -0.319237; pre-registered accelerating band <-12.0 HIT (all other bands MISS; 0.705 below even the accelerating parent); drop from crest 2 64.5521 (126.68%); aux 342: Z3w 0.99397 HIT, E 2064.644 HIT (gamma 9.0599e-7, dE -23.435), wall 0.5997 HIT, d0ex 0.015167 HIT; backbone vs seed 1 at 336/342: dZ3 -0.00011/-0.00011, dE -2.58%/-2.49%, dwall +0.0219/+0.0225. Seed-3 ext19 (chunks 1141-1180, 11.9 min): H(354)=-19.883157613; bins -0.455850, -0.496022, -0.559806, last 3 units -0.597997, mean -0.523979; pre-registered run-away band [-20.0,-17.5) HIT (all other bands MISS; 0.883 below even the accelerating parent); drop from crest 2 70.8399 (139.02%); aux 354: Z3w 0.99411 HIT, E 2020.192 HIT (gamma 8.8104e-7, dE -21.807), wall 0.6004 HIT, d0ex 0.015167 MISS low by 0.000033; backbone vs seed 1 at 348/354: dZ3 -0.00013/-0.00013, dE -2.39%/-2.32%, dwall +0.0229/+0.0233. Route 4 log-det audit (+3 rows): negative Hessian eigenvalues 1.718652e-16 to 8.443420e-9 (psd true, cond 4.912816e7); multistart 20/20 converged, max|dJ| 1.293643e-9, up min 1.376044e3-1.376055e3, down min 3.391960e3-3.392021e3, max bdiff 1.636976e-6; landscape target -2.930620e5, random_min -4.110525e8, gap -4.107594e8, below 98, best_r 8.870233. All pre-registered bands HIT: the log-det optimum is a strict locally unique maximum of J but fails the global radial landscape (98/5000 spurious directions) because its degree-2+3 coefficients are ~14x larger. Route 4 Pareto interpolation (jet_pareto x13, jet_pareto_fine x11, jet_pareto_threshold, post-hoc jet_pareto_posthoc x13, jet_pareto_posthoc_threshold): t=0 up min +277.09/down +277.02, scale_limit 1.000231, below 0, gap +6346.93; t=0.10 443.11/742.34, 1.000369, below 0; t=0.20 570.24/1130.70, 1.000475, below 0; t=0.30 683.63/1501.00, 1.000570, below 0, gap +1.774858e4; t=0.40 790.39/1863.64, 1.000659, below 1, rmin -3.201250e6; t=0.50 893.26/2222.05, 1.000745, below 10, rmin -1.353103e7; t=1.00 1376.05/3392.02, 1.001148, below 98, rmin -4.110525e8. Fine grid 0.40..0.50 gives t*=0.40; post-hoc grid 0.28..0.40 gives last clean t=0.32 (up min +705.39, down min +1573.98, gap +1.850856e4, below 0) and first break t=0.33 (below 1, rmin -4.074434e5, best_r 2.476802, t*=0.33). Curvature/corridor bands HIT at t=0.40/0.50/1.00, up-min bands MISS at t=0/0.10/0.20 and landscape/t* bands MISS at t=0.40 due to the Rust endpoint norm 2.696e6 (277/277) vs prototype 2.918e6 (295/293); net: sweet spot at t~0.30-0.32 (2.5x curvature and corridor, 0/5000 spurious) before the cliff at t*=0.33. Route 1 high-g sweep g=0.5,1,2,5 on clean_t480 (results/dh4_two_way_g5.csv): ratios final_coupled 1.000000, 1.000000, 1.000001 for g=0.5,1,2; grad2 1.734337, 1.731505, 1.733678; z3w 0.9688, 0.9679, 0.9683; wall 0.5350, 0.5338, 0.5338; E_n 0.007165, 0.007189, 0.007163; frozen_initial delta_r 0.103675, 0.145291, 0.183139; g=5 NaN in frozen and coupled relax (fixed-step DT=0.05 integrator instability, force_ratio 2804). Quasi-static equivalence and saturation hold up to g=2 (10x prior max); g=5 needs smaller DT. Data: results/z3_hopf_ext1050.csv, results/z3_seed3_hopf_rebound19.csv, results/z3_seed3_hopf_rebound20.csv, results/z3_quench_periodic.csv (to chunk 3500), results/z3_seed3_quench.csv, results/spurion_potential.csv, results/dh4_two_way_g5.csv.

## 2026-12-22 - Routes wave 22: seed-1 re-accelerates to H(1080)=-8.836 (accelerating band hit; last-3 -0.275); seed-3 run-away continues to H(366)=-27.888 (band [-29.0,-26.5) hit; last-3 -0.726; S1 now top driver); Pareto bifurcation pinned to t_first=0.326 with a single fixed breaking direction and a pre-existing radial minimum crossing below target; norm-constrained max-min at fixed N32 reaches clean min +1064..+1137 (up~down) with scale limit 1.00089-1.00095; Route-1 reduced-DT (dt_l=0.01) runs g=2,5,10 without NaN (ratios 1.00017/1.00002/1.00001) and exposes O(1e-3) fixed-sweep dt error at g=2 (ADR-391)

Four pre-registered tasks. t=1080 (seed 1, chunks 3501-3600, CHUNKS 3600, 33.0 min): H(1080)=-8.836439415; bins -0.170547, -0.169913, -0.187722, -0.192370, -0.200990, -0.218558, -0.238260, -0.266636, -0.272632, last 3 units -0.275263, mean -0.218279; pre-registered accelerating band [-10.5,-8.5) HIT; [-8.5,-6.5) MISS below by 0.336; no extrema or zero crossings; drop from crest 38.0287 (130.27%), H/peak2 -0.3027; shells 3500/3550/3600: S1 -12.7243/-13.6830/-15.1430, S2 +31.1169/+30.4869/+29.7138, S3 -0.0697/-0.6451/-1.2742, S4 -11.7591/-12.1904/-12.4609, S5 -2.0314/-2.1254/-2.2592, S6 +0.2088/+0.0181/-0.2669, S30+ -9.9346/-9.9823/-10.1521, mid +2.9055/+3.0789/+3.0060; rates 3500-3550|3550-3600: S1 -0.0639|-0.0973, S2 -0.0420|-0.0515, S3 -0.0384|-0.0419, S4 -0.0288|-0.0180, S5 -0.0063|-0.0089, S6 -0.0127|-0.0190, S30+ -0.0032|-0.0113, mid +0.0116|-0.0049, total -0.1836|-0.2529; changes 3500->3600: S1 -2.419, S2 -1.403, S3 -1.204, S4 -0.702, S5 -0.228, S6 -0.476, S30+ -0.217, mid +0.101 (net -6.548). Aux 1080: Z3w 0.997323326 (metric 0.99732; increment +0.000052; pre-reg 0.99729-0.99732 MISS above by 3.3e-6 on driver value), E 993.852 HIT (gamma 6.6955e-7, dE -20.324), wall 0.5853 MISS below by 0.0002, d0 0.059467 HIT. Seed-3 ext20 (chunks 1181-1220, 14.9 min): H(366)=-27.887624938; bins -0.622892, -0.637712, -0.692704, last 3 units -0.725578, mean -0.667039; pre-registered run-away-continues band [-29.0,-26.5) HIT (all other bands MISS); drop from crest 2 78.8444 (154.73%); aux 366: Z3w 0.994232659 MISS below by 1.7e-5, E 1977.275 HIT (gamma 9.0097e-7 from 8.8104e-7, dE -21.363/6 units), wall 0.6011 HIT, d0ex 0.015067 MISS below by 0.000133; backbone vs seed 1 at 360/366: dZ3 -0.00014/-0.00016, dE -2.28%/-2.26%, dwall +0.0236/+0.0237; shells 1180/1200/1220: S1 -15.1417/-16.6001/-18.2069, S2 +8.4698/+8.6826/+8.5324, S3 -18.8467/-20.0220/-21.1805, S4 -4.8897/-5.6100/-6.4413, S5 +7.7079/+7.2560/+6.8468, S6 +1.1497/+1.0666/+1.1114, S30+ -2.7143/-2.8353/-3.0460, mid +4.3819/+4.4087/+4.4965; rates 1180-1200|1200-1220: S1 -0.2431|-0.2678, S2 +0.0355|-0.0250, S3 -0.1959|-0.1931, S4 -0.1200|-0.1385, S5 -0.0753|-0.0682, S6 -0.0138|+0.0075, S30+ -0.0202|-0.0351, mid +0.0045|+0.0146, total -0.6284|-0.7057; changes 1180->1220: S1 -3.065, S2 +0.063, S3 -2.334, S4 -1.552, S5 -0.861, S6 -0.038, S30+ -0.332, mid +0.115 (net -8.004). Route 4 Pareto bifurcation (jet_pareto_bif x12, jet_pareto_bif_dir x11, jet_pareto_bif_first, jet_pareto_bif_radial x2, jet_pareto_normcap x3): grid 0.320..0.340 step 0.002/0.001: clean at 0.320 (gap +1.850856e4, below 0), 0.322 (+1.858455e4), 0.324 (+1.866055e4); first break at t_first=0.326 (random_min -3.197305e5, gap -2.266175e4, below 1, best_r 2.433530), bracket [0.324,0.326] width 0.002; 0.327 -4.400584e4, 0.328 -6.574099e4, 0.329 -8.787069e4, 0.330 -1.103985e5, 0.332 -1.566624e5, 0.334 -2.045614e5, 0.336 -2.541242e5, 0.340 -3.583579e5; the deepest direction is the SAME fixed direction for every t>=0.326: x=(0.254310,-0.080187,0.402382,-0.836134,0.093630,-0.007494,0.169150,-0.174444). Radial V(r)=A r^2+B r^3+C r^4, C=2.497137e5 constant: t=0.326 A=1.316853e6, B=-1.171000e6, disc 1.818414e12, r1=2.433530 v1=-3.197305e5, r2=1.083498 v2=+4.005958e5; t=0.400 A=1.608682e6, B=-1.399489e6, disc 4.772404e12, r1=3.195184 v1=-3.201250e6, r2=1.008096 v2=+4.589788e5: a pre-existing radial minimum crossing below target, not a newly created one. Norm-constrained max-min at N32=1.080102e7 (6000 steps, ca 4e5): trial 0 (beta(0.32)): min +1.137734e3 (up +1.137734e3, down +1.138348e3), up_max 6.924313e6, down_max 4.471963e6, scale_limit 1.000949, but BROKEN (below 1, gap -9.277943e4, best_r 2.455253); trial 1: min +1.064475e3 (up +1.064475e3, down +1.068562e3), up_max 6.985297e6, down_max 4.474155e6, scale_limit 1.000888, CLEAN (gap +2.049289e4, below 0, best_r 0.993507); trial 2: min +1.113081e3 (up +1.113081e3, down +1.113218e3), up_max 7.345717e6, down_max 5.204140e6, scale_limit 1.000928, norm 1.078330e7, CLEAN (gap +2.423741e4, below 0, best_r 0.987851). Beats the t=0.32 interpolation bottleneck (+705.39) by 1.51-1.61x with clean landscape in 2 of 3 restarts; the clean set is not convex (the start at beta(0.32) breaks at r 2.4553). Route 1 reduced-DT sweep (results/dh4_two_way_dtl001.csv; new optional --dt-l=0.01 flag, default 0.05 unchanged): no NaN at g=2,5,10; g=2 coupled 0.883004711 (frozen_final_coupled 0.882974457, ratio 1.000172; grad2 1.728201, z3w 0.9668, wall 0.5318, E_n 0.007215), g=5 0.919747165 (ratio 1.000020; grad2 1.723137, z3w 0.9651, wall 0.5287, E_n 0.007255), g=10 0.937846789 (ratio 1.000008; grad2 1.719293, z3w 0.9636, wall 0.5258, E_n 0.007294); frozen_initial delta_r 0.182283824, 0.218870996, 0.237212738 monotone; dt_l=0.01 vs 0.05 at g=2 differs by 8.82e-4 in r and 5.48e-3 in grad2 (fixed-sweep finite-dt/under-relaxation error, not a new regime); no back-reaction up to g=10 (50x prior max g=0.2). Data: results/z3_hopf_ext1080.csv, results/z3_seed3_hopf_rebound21.csv, results/z3_quench_periodic.csv (to chunk 3600), results/z3_seed3_quench.csv, results/spurion_potential.csv, results/dh4_two_way_dtl001.csv.

## 2026-12-22 - Route 2 wave 23: the SM-doublet law organizes the four Koide phases (multiplicative delta = delta0(1+aY)(1+b tau), rms 3.3e-4 rad; additive rejected 115x; 3-sector fit predicts the neutrino phase +1.48% but 0.00383 rad above the NH m1=0 maximum; common-scale M_Z lepton phase improves the fit to 2.18e-4 and lowers the prediction to +0.98%, still above the NH maximum); complex shape+phase bilinear law fails (2.6-5.4%); ADR-370 m1 unit correction (0.649 ueV = 649 neV, not 0.65 neV) (ADR-392)

Two pre-registered analysis tasks (no simulation re-run). uni-phase-doublet (new example examples/flavor_phase_doublet.rs, results/flavor_phase_doublet.csv 50 lines): phases from heaviest-first koide_params: e 0.222224623 (pole), nu 0.422616077 (NH set A), u 0.051826346, d 0.100017486 (M_Z); Y=(-1/2,-1/2,1/6,1/6), tau=(+1,-1,+1,-1). 2x2 table SVD s1 0.490588589, s2 0.000659822 (rank-1 rms 3.29911e-4). Multiplicative delta0(1+aY)(1+b tau): delta0=0.137639741, a=-2.684526768, b=-0.311109151, rms 3.299109e-4 rad, max 5.684963e-4 (e -1.341177e-4, nu +7.046895e-5, u +5.684963e-4, d -2.987028e-4); additive OLS delta0=0.137546525, a=-0.369747651, b=-0.062145649, rms 3.805008e-2 (alternating signs; ratio 8.670440e-3); exponential NLS delta0=0.103715369, a=-2.166415231, b=-0.321772950, rms 3.299109e-4 (log-OLS variant rms 9.005140e-4, max 1.552890e-3); weighted chi2 (PDG-set sigma 8.405e-6/4.457e-3/3.712e-4, assumed sigma_nu 1e-3): multiplicative 0.103920 (delta0 0.137024165, a -2.706157789, b -0.310778971), additive 1102.949891. pred3: b3=-0.317373050, delta_nu_pred=0.428861956 vs obs 0.422616077, rel +1.4779084%. NH scan: max 0.425033247 at m1=0; excess 0.003828709; no NH m1>=0 solution (0/20001); set B 0.423020981; IH 1.040907422. Informational sigma propagation: rel 4.5134%, abs 0.019356 rad (down-dominated), z vs obs 0.3227, z over NH max 0.1978. Complex c=r exp(i delta): multiplicative rms 1.971878e-2 (4.079/5.410/2.458/3.279%), additive rms 1.149759e-2 (2.300/2.643/1.783/2.062%). Constants: |b|/kappa 4.365391369, |a| alpha 0.948899669 (-5.11%), |b| sqrt10 0.983813519 (-1.62%), delta0/((sqrt2-1)/3) 0.996875189 (-0.3125%). uni-phase-scale (common-scale M_Z MS-bar lepton masses 0.48307/101.766/1728.56 MeV): delta_e(M_Z)=0.221129392 (-0.492849%); multiplicative delta0=0.137471727, a=-2.682439261, b=-0.313222446, rms 2.184876e-4 (0.6622625x pole), max 3.768527e-4; additive rms 3.832389e-2 (175.4x); exponential rms 2.184876e-4; pred3 0.426748316 (+0.9777760%), excess over NH max 0.001715069, 0 solutions. All pre-registered bands HIT. Unit correction: m1*=6.49218e-7 eV = 0.649218 ueV = 649.218 neV (ADR-370 prose 0.65 neV was 1000x low; numeric eV columns correct; living paper docs corrected). Data: results/flavor_phase_doublet.csv, examples/flavor_phase_doublet.rs.

## 2026-12-22 - Route 2 wave 24: the joint shape+phase doublet prediction for the neutrino sector underpredicts the oscillation ratio R=dm31/dm21 by 2.6-4.0% (M_Z to pole; exact d=3 rule substitution delta_nu=13/30 gives -6.7% and sits 1.95% above the NH m1=0 phase ceiling); the measured neutrino phase is the ratio-exact value, so the neutrino sector is the consistent weak side of both doublet laws (ADR-393)

One pre-registered analysis task (uni-phase-neutrino; no simulation re-run), extending examples/flavor_phase_doublet.rs with section (G) (results/flavor_phase_doublet.csv 58 lines; 2 unit tests pass). r_nu*=0.6116737394 (doublet_exact_solution B_charged_exact), rho_nu_star2=0.748289527, observed ratio 33.921832884 (2.517e-3/7.42e-5). Reconstruct masses m_k=(1+sqrt2 rho cos(delta+2 pi k/3))^2, heaviest first, R=(m3^2-m1^2)/(m2^2-m1^2). R(pole_pred 0.428861956)=32.574888 (rel -3.9707301%); R(MZ_pred 0.426748316)=33.023919 (rel -2.6470085%); R(obs_delta 0.422616077)=33.921833 (rel 1e-9); R(m1=0 0.425033247)=33.393342 (rel -1.5579676%); R(rule 13/30=0.433333333)=31.647185 (rel -6.7055575%); exact rule b3=-19/59=-0.322033898, excess over NH max 0.008300086 rad (+1.9528087% vs max, +2.5359319% vs observed); needed delta 0.422616077 (diff vs observed 1.383e-10). All pre-registered bands HIT. Conclusion: the phase-doublet prediction for delta_nu translates into a 2.6% (M_Z) to 4.0% (pole) underprediction of the neutrino mass-squared ratio; the exact d=3 rational phase 13/30 is 1.95% above the NH m1=0 ceiling and 6.7% low in R; the measured neutrino phase is exactly the ratio-exact value at rho_nu*, so the neutrino sector is the consistent weak side of both doublet laws (soft, given the 0.019 rad down-dominated prediction uncertainty). Data: results/flavor_phase_doublet.csv, examples/flavor_phase_doublet.rs.

## 2026-12-22 - Route 2 wave 25: precision audit of the SM-doublet laws: weighted fits pass (phase chi2 0.101, shape chi2 0.807) but the 1-dof cross-ratio tests are not yet significant (MC p 0.24 phase / 0.46 shape); the weighted constants replace the unweighted SVD headline values, and the closed-form alpha=1/(2 sqrt2) pin does not survive weighting (alpha=0.356677+/-0.000813 under the PDG widths, 3.84 sigma from 1/(2 sqrt2); fixing it costs dchi2=14.7; 1.88 sigma under HZ widths) (ADR-394)

One pre-registered analysis task (uni-doublet-precision; no re-run), new example examples/flavor_doublet_precision.rs and results/flavor_doublet_precision.csv (45 lines; 1 unit test passes). Uncertainties: PDG-set sigma_rho2=[2.046e-5,-,2.079e-3,1.481e-2] -> sigma_r=sigma_rho2/(4r)=[7.233725e-6,1.589598e-3,5.700351e-4,4.694243e-3]; PDG-set sigma_delta=[8.405e-6,-,3.712e-4,4.457e-3]; oscillation errors sigma(dm21)/dm21=0.21/7.42, sigma(dm31)/dm31=0.028/2.517 -> sigma_R/R=0.030410, dlnr/dlnR=0.084956, dlndelta/dlnR=-0.278702, nu_r0=0.615294487, nu_d0=0.425033247, sigma_r_nu=1.589598e-3, sigma_delta_nu=3.602262e-3; M_Z lepton values r_e=0.708333249, delta_e=0.221129392. Weighted shapes (PDG): F0=0.80434247, a=0.35667650, b=0.06991573, chi2=0.8068 (p=0.369), z=(+0.001,-0.358,-0.086,+0.819). Weighted phases: delta0=0.13706448, a=-2.70617911, b=-0.31098481, chi2=0.1007 (p=0.751), z=(-0.0003,+0.058,+0.049,-0.308). Unweighted rank-1 (ADR-368/392 headline): shapes (0.80301799,0.35346940,0.07126733) with lepton shape z=+153; phases (0.137639741,-2.684526769,-0.311109151) with lepton phase z=-15.96. Width-set sensitivity (assumed/pdg/hz): shape a 0.356495/0.356677/0.356583, b 0.070921/0.069916/0.069724, chi2 2.567/0.807/0.470; phase a -2.703278/-2.706179/-2.705158, b -0.311830/-0.310985/-0.310882, chi2 0.481/0.101/0.054; alpha=1/(2 sqrt2) fixed: chi2 14.450/15.518/3.987, dchi2 11.88/14.71/3.52, profile z 3.45/3.84/1.88 sigma; one-scale (alpha and kappa=alpha/5 fixed, F0 free): chi2 14.626/16.215/4.787 (p 0.0022/0.0010/0.188), PDG z=(+0.07,-0.98,-3.90,+0.15). 3-point charged exact: pole shape (0.80254160,0.35674712,0.07236266) pred r_nu=0.611674227 (rel -0.5826445%); pole phase (0.13832726,-2.70685664,-0.31737305) pred delta_nu=0.428861956 (+1.4779084%); M_Z shape (0.80282804,0.35447908,0.07236266) pred 0.612737090 (-0.4098941%); M_Z phase (0.13792615,-2.69727971,-0.31737305) pred 0.426748316 (+0.9777760%). Z: pole phase vs set-A +1.73388; ceiling 0.425033247, excess 0.003828709 rad, z_osc 1.06286, sig_pred 0.01935632, z_combined 0.19446; pole shape vs m1=0 -2.27747 (no tension: implies m1*=6.4904e-7 eV, sigma_m1=5.717e-7 (88%), sum m_nu=58.7843 meV). R=33.921833: pole 32.574957 (z -1.30568), M_Z phase 33.023989 (z -0.87038), M_Z both 33.176019 (z -0.72300). Cross-ratio: shape mismatch -0.005826445, sigma_rel 0.006518283, z -0.89386, MC p 0.45850, 68% 0.009095, perm_le 4/24, best other 0.005860591; phase +0.014779084, sigma_rel 0.045931964, z +0.32176, MC p 0.23780, 68% 0.048862, perm_le 8/24, best other 0.014563844. Power: 3-sigma cross targets phase 0.004926 (factor 9.32), shape 0.001942 (factor 3.36); phase ceiling target combined sigma 0.001276 rad (pred factor 15.17, osc factor 2.82). Closed-form deviations: alpha +0.8833%, kappa -1.1242%, |a| vs 6/sqrt5 +0.8533%, |b| vs 0.88 alpha -0.0457%, delta0 vs (sqrt2-1)/3 -0.7291%. Alternatives: shape rule slot r=0.645497 (+4.91%), Q=11/18=0.611111 (+4.34%; doublet Q 0.582764, -0.50%); phase n=0 1/3 (-21.13%). All pre-registered bands HIT.

## 2026-12-22 - Routes wave 26: Route-4 clean-landscape branch is narrow in the Rust endpoint (clean only to 0.98 N32 with min +1119.11/scale 1.000933; first break 1.02 N32 with the same fixed direction; 0/7 new restarts at N32 and 0/4 at 1.5 N32 clean; Python prototype's wide clean extension was an endpoint artifact); Route-1 dt_l=0.01 vs 0.05 frozen difference is a genuine O(dt) error of the explicit lambda integrator (converged delta_r 0.182294 vs 0.183135 at g=2; under-relaxation only 1.02e-5; dt=0.05 unstable at g=10 even with 1000 sweeps) (ADR-395)

Two pre-registered analysis tasks (no coupled re-run; host at ~98% load). uni-normcap2 (extends examples/spurion_potential.rs; results/spurion_potential.csv 264 lines): validation trials 0-2 reproduce ADR-391 normcap exactly (min +1137.734/+1064.475/+1113.081, below 1/0/0). New restarts 3-9 at N32 (amps 0.10,0.15,0.30,0.50,0.60,0.80,1.00): all positive Hessians but all landscapes broken (below 1,3,5,19,16,3,3; best_r 2.614,2.872,3.084,3.307,3.486,2.621,1.442; gaps -6.05e5,-2.16e6,-2.98e6,-5.65e6,-7.15e6,-4.86e5,-3.05e4); only 2/10 clean (ADR-391 trials 1,2). Norm-cap scan along scaled beta(0.32): min rises monotonically 926.9 (0.80 N32), 1033.2 (0.90), 1089.2 (0.95), 1119.112 (0.98, scale 1.000933, gap +1.8355e4, clean), 1160.310 (1.02, gap -2.211e5, below 1, best_r 2.524), 1195.1 (1.05), 1248.4 (1.10), 1303.2 (1.15), 1355.4 (1.20), 1408.6 (1.25), 1460.6 (1.30), 1513.1 (1.35), 1564.8 (1.40), 1618.3 (1.45), 1672.480 (1.50, scale 1.001396, below 8, best_r 4.251), 1726.5 (1.55), 1779.7 (1.60), 1800.7 (1.62), 1820.2 (1.64), 1832.7 (1.65), 1885.0 (1.70, below 14, gap -2.925e7, best_r 4.956); clean only 0.80-0.98, first break capx 1.020 with the same fixed direction x=(0.254310,-0.080187,0.402382,-0.836134,0.093630,-0.007494,0.169150,-0.174444). Hi-cap restarts at 1.50 N32: all broken (below 8,2,2,2; min +1672.5,+1638.6,+1762.0,+1050.0; best_r 4.251,3.920,4.039,3.345). Curvature/corridor at 1.5 N32 exceed 1.5x the t=0.32 line (+1058) and the logdet min (+1376.047) and scale 1.001396 > 1.001148, but only with broken landscapes; the last clean cap 0.98 N32 (+1119.112, scale 1.000933) does not reach the logdet values. Best clean Route-4 point: +1119.112 at norm 1.0585e7 (marginal +0.5% over ADR-391 trial 2 +1113.081). uni-dh4-relaxaudit (extends examples/dh4_two_way_long.rs with --relax-audit; results/dh4_relax_audit.csv 22 lines): frozen relaxation on fixed clean_t480 chunk-1600 g2_init: g=2 dt=0.05/200 +0.183139350, 0.05/1000 +0.183134962, 0.01/200 +0.182283824, 0.01/1000 +0.182293992, 0.01/3000 +0.182293992; g=10 dt=0.05/200 NaN, 0.05/1000 NaN, 0.01/200 +0.237212738, 0.01/1000 +0.237212836, 0.01/3000 +0.237212836. Under-relaxation at dt=0.01/200 is 1.02e-5; dt=0.05 and dt=0.01 converged frozen values differ by 8.41e-4 (0.46% of delta_r) = genuine first-order O(dt) error of explicit Euler; Richardson dt->0 estimate +0.182084; dt=0.05 is unstable at g=10 even with 1000 sweeps. All pre-registered landscape/clean bands MISS except validation/monotone/min/scale bands; the relaxation audit MISSES the under-relaxation hypothesis. Data: results/spurion_potential.csv, results/dh4_relax_audit.csv.

## 2026-12-23 - Routes wave 27: seed-1 reaches H(1110)=-16.878 (band [-19,-16) hit; brief acceleration to -0.301 then easing to -0.250/unit); seed-3 run-away eases off to H(378)=-35.231 (easing band [-35.5,-32.5) hit; bins -0.692, -0.653, -0.563, last-3 -0.522); Route-1 lambda dt ladder corrects ADR-395: the explicit Euler fixed point is dt-independent to 9 digits for dt <= 0.04 (g=2) and dt <= 0.01 (g=10), and dt=0.05 at g=2 is an unstable period-2 limit cycle (sweeps 201 vs 202), not a first-order O(dt) error (ADR-396)

Three pre-registered tasks. fluid-t1110 (n64q_clean chunks 3601-3700, CHUNKS 3700, 31.2 min): H(1110)=-16.878171667; bins -0.278179 (1080.3-1083.3), -0.301339, -0.293353, -0.273667, -0.264498, -0.265357, -0.253207, -0.249275, -0.249277; last-3 -0.250266; mean -0.268058; pre-registered band [-19.0,-16.0) accelerating descent HIT; [-16.0,-14.0) steady MISS below by 0.878; parents last-3 -0.275 -> -17.09, mean -0.218 -> -15.38, accel -0.32 -> -18.44, steady -0.20 -> -14.84, easing -0.12 -> -12.44, turn +0.05 -> -7.34 (actual 0.216 above last-3, 1.493 below mean; brief acceleration to -0.301 then easing); drop from crest 46.0704 (157.82%), H/peak2 -0.5782; shells 3600/3650/3700: S1 -15.1430/-16.4862/-18.1227, S2 +29.7138/+28.6296/+27.7544, S3 -1.2742/-2.0314/-2.8237, S4 -12.4609/-12.7196/-12.7975, S5 -2.2592/-2.3551/-2.2374, S6 -0.2669/-0.5823/-0.8653, S30+ -10.1521/-10.3060/-10.3299, mid +3.0060/+2.7807/+2.5439; rates 3600-3650|3650-3700: S1 -0.0895|-0.1091, S2 -0.0723|-0.0583, S3 -0.0505|-0.0528, S4 -0.0172|-0.0052, S5 -0.0064|+0.0078, S6 -0.0210|-0.0189, S30+ -0.0103|-0.0016, mid -0.0150|-0.0158, total -0.2823|-0.2539; changes 3600->3700: S1 -2.980, S2 -1.959, S3 -1.549, S4 -0.337, S5 +0.022, S6 -0.598, S30+ -0.178, mid -0.462 (net -8.042). Aux 1110 all four HIT: Z3w 0.997372289 (metric 0.99737; increment +0.000048963), E 975.074 (gamma 6.4591e-7; dE -18.778), wall 0.5852, d0 0.060667. fluid-s3ext21 (n64q_s3 chunks 1221-1260, 13 min): H(378)=-35.231211440; bins -0.691902 (366.3-369.3), -0.652981, -0.562659, last-3 -0.522420; mean -0.611966; pre-registered easing band [-35.5,-32.5) HIT; run-away band [-39.0,-35.5) MISS above by 0.269; parents last-3 -0.726 -> -36.59, mean -0.667 -> -35.89, accel -0.80 -> -37.49, easing -0.40 -> -32.69, turn +0.04 -> -27.41 (actual 1.36 above last-3, 0.66 above mean, 0.60 above accel, 2.54 below easing); drop from crest 2 86.1879 (169.14%), H/crest2 -0.6914; aux 378: Z3w 0.994366837 HIT, E 1935.674 HIT (gamma 9.0578e-7 over 366-378, 9.1265e-7 last 6 units, dE -20.737/6, -41.601/12), wall 0.6014 MISS low by 0.0001, d0ex 0.015067 HIT; backbone vs seed 1 at 372/378: dZ3 -0.00018/-0.00019, dE -2.22%/-2.16%, dwall +0.0234/+0.0236; shells 1220/1240/1260: S1 -18.2069/-19.6029/-20.6239, S2 +8.5324/+8.1006/+8.0337, S3 -21.1805/-22.1529/-23.0303, S4 -6.4413/-7.2774/-8.0748, S5 +6.8468/+6.5291/+6.2490, S6 +1.1114/+1.1833/+1.1917, S30+ -3.0460/-3.2708/-3.5238, mid +4.4965/+4.5378/+4.5473; rates 1220-1240|1240-1260: S1 -0.2327|-0.1702, S2 -0.0720|-0.0112, S3 -0.1621|-0.1462, S4 -0.1393|-0.1329, S5 -0.0529|-0.0467, S6 +0.0120|+0.0014, S30+ -0.0375|-0.0422, mid +0.0069|+0.0016, total -0.6776|-0.5463; changes 1220->1260: S1 -2.417, S2 -0.499, S3 -1.850, S4 -1.634, S5 -0.598, S6 +0.080, S30+ -0.478, mid +0.051 (net -7.344). uni-dh4-dtladder (results/dh4_relax_audit.csv 42 lines; --relax-audit combos extended): at g=2 dt=0.04/250, 0.02/500, 0.01/1000, 0.01/3000, 0.005/2000, 0.0025/4000 all give exactly r=0.889393992 delta_r=+0.182293992 (9 digits); dt=0.045 sweeps 222/223 give +0.182294061/+0.182293937 (1.2e-7 residual oscillation); dt=0.042/238/239 exactly +0.182293992; dt=0.05 sweeps 200/1000 +0.183139350/+0.183134962, sweeps 201/202 +0.182065772/+0.183139277 = period-2 limit cycle (amplitude ~5.4e-4). At g=10 dt=0.05, 0.045, 0.042, 0.04, 0.02 NaN; dt=0.01/1000 (0.01/200 T=2 +0.237212738), 0.01/3000, 0.005/2000, 0.0025/4000 all exactly +0.237212836. Stability boundary: g=2 between 0.045 and 0.05; g=10 between 0.01 and 0.02. Every first-order pre-registered band MISSES; the no-O(dt)-error conclusion corrects ADR-395 (true fixed point +0.182293992 at g=2, +0.237212836 at g=10; dt_l=0.01 runs of ADR-391 are stable; ADR-390 dt=0.05 g=2 carries ~8.8e-4 limit-cycle offset). Data: results/z3_hopf_ext1110.csv, results/z3_quench_periodic.csv (to chunk 3700), results/z3_seed3_hopf_rebound22.csv, results/z3_seed3_quench.csv, results/dh4_relax_audit.csv.

## 2026-12-23 - Routes wave 28: seed-1 re-accelerates after a flat window to H(1140)=-25.602 (band [-26.5,-23.5) hit; bins -0.26 flat then -0.290..-0.326; still 3.427 above the all-time record); seed-3 easing continues to H(390)=-40.426 (band [-41.0,-38.5) hit; bins -0.468, -0.431, -0.420, last-3 -0.406); Route-1 lambda stability boundary mapped to dt_c(2)=0.04536, dt_c(5)=0.02588, dt_c(10)=0.01612 with the 2/(a+bg) fit a=25.52, b=9.94 (R^2=0.9979, slightly below 0.999) (ADR-397)

Three pre-registered tasks. fluid-t1140 (n64q_clean chunks 3701-3800, CHUNKS 3800, 31.6 min): H(1140)=-25.601796225; bins -0.258365 (1110.3-1113.3), -0.263518, -0.252644, -0.258242, -0.289853, -0.306037, -0.316044, -0.324208, -0.326086 (1134.3-1137.3); last-3 -0.319762; mean -0.290787; pre-registered steady-descent band [-26.5,-23.5) HIT; easing [-23.5,-21.0) MISS below by 2.102; record bands MISS; parents last-3 -0.250 -> -24.39, mean -0.268 -> -24.92, steady -0.25 -> -24.38, accel -0.32 -> -26.48, easing -0.18 -> -22.28; drop from crest 54.7941 (187.70%), H/peak2 -0.8770, still 3.427 above the all-time record -29.028971 at t=245.4 (reachable near t~1151 at -0.32/unit); shells 3700/3750/3800: S1 -18.1227/-20.3120/-22.8997, S2 +27.7544/+26.8391/+25.7479, S3 -2.8237/-3.6670/-4.3537, S4 -12.7975/-12.8927/-13.2062, S5 -2.2374/-1.9787/-1.9525, S6 -0.8653/-1.0575/-1.1903, S30+ -10.3299/-10.1778/-9.9835, mid +2.5439/+2.4148/+2.2362; rates 3700-3750|3750-3800: S1 -0.1459|-0.1725, S2 -0.0610|-0.0727, S3 -0.0562|-0.0458, S4 -0.0063|-0.0209, S5 +0.0172|+0.0017, S6 -0.0128|-0.0089, S30+ +0.0101|+0.0130, mid -0.0086|-0.0119, total -0.2636|-0.3180; changes 3700->3800: S1 -4.777, S2 -2.007, S3 -1.530, S4 -0.409, S5 +0.285, S6 -0.325, S30+ +0.346, mid -0.308 (net -8.724). Aux 1140: Z3w 0.997417622 (metric 0.99742; increment +0.000045333; pre-reg 0.99740-0.99744 HIT), E 955.488 HIT (gamma 7.0076e-7 over 1110-1140, last 3 units 7.2470e-7; pre-reg 6.2-6.6e-7 MISS above; dE -19.586), wall 0.5852 HIT, d0 0.061967 HIT. fluid-s3ext22 (n64q_s3 chunks 1261-1300, 13.2 min): H(390)=-40.426497313; bins -0.468168 (378.3-381.3), -0.430806, -0.419753, last-3 -0.405949; mean -0.432940; pre-registered easing-continues band [-41.0,-38.5) HIT; continues-at-0.55-0.65 band [-43.5,-41.0) MISS above by 0.574; parents last-3 -0.522 -> -41.50, mean -0.612 -> -42.57, resume -0.65 -> -43.03, easing -0.35 -> -39.43, turn +0.04 -> -34.75; drop from crest 2 91.3832 (179.33%), H/crest2 -0.7933; aux 390: Z3w 0.994476078 HIT, E 1896.765 HIT (gamma 8.8313e-7 over 378-390, last 6 units 8.6483e-7, dE -18.854/6, -38.909/12), wall 0.6024 HIT, d0ex 0.015167 HIT; backbone vs seed 1 at 384/390: dZ3 -0.00020/-0.00019, dE -2.12%/-2.08%, dwall +0.0240/+0.0241; shells 1260/1280/1300: S1 -20.6239/-21.4400/-22.1447, S2 +8.0337/+8.4497/+8.8242, S3 -23.0303/-23.8778/-24.6611, S4 -8.0748/-8.8397/-9.4947, S5 +6.2490/+5.9485/+5.6428, S6 +1.1917/+1.1228/+1.0720, S30+ -3.5238/-3.9148/-4.3728, mid +4.5473/+4.5985/+4.7079; rates 1260-1280|1280-1300: S1 -0.1360|-0.1174, S2 +0.0693|+0.0624, S3 -0.1412|-0.1306, S4 -0.1275|-0.1092, S5 -0.0501|-0.0510, S6 -0.0115|-0.0085, S30+ -0.0652|-0.0763, mid +0.0085|+0.0182, total -0.4536|-0.4123; changes 1260->1300: S1 -1.521, S2 +0.791, S3 -1.631, S4 -1.420, S5 -0.606, S6 -0.120, S30+ -0.849, mid +0.161 (net -5.195). uni-dh4-dtbound (--relax-boundary mode; results/dh4_relax_boundary.csv 58 lines): references g=2 +0.182293992, g=5 +0.218871606, g=10 +0.237212836; thresholds dt_c(2) bracket [0.045351,0.045361], dt_c(5) [0.025870,0.025880], dt_c(10) [0.016111,0.016120]; hyperbola fit dt_c=2/(a+b g): a=25.523974, b=9.939811, R^2=0.997941 (MISS vs >0.999; lambda_max 44.10, 77.29, 124.14; slope 11.06 then 9.37); bands (1)-(5) HIT; (6) MISSes narrowly. dt_l=0.01 stable up to g~17.5; dt_l=0.05 stable only to g~1.46 (instable at g=2: period-2 limit cycle; NaN for larger excess); dt_l=0.02 stable to g~7.5. Data: results/z3_hopf_ext1140.csv, results/z3_quench_periodic.csv (to chunk 3800), results/z3_seed3_hopf_rebound23.csv, results/z3_seed3_quench.csv, results/dh4_relax_boundary.csv.

## 2026-12-24 - Routes wave 29: seed-1 sets a new all-time minimum at t=1151.66 and eases to H(1170)=-33.560 (band [-36.5,-33.5) hit; bins -0.301 to -0.234, last-3 -0.236); seed-3 continues its easing descent to H(402)=-45.128 (band [-45.5,-42.0) hit; bins -0.405, -0.406, -0.389, last-3 -0.367); look-elsewhere audit of the weighted doublet-law constants gives a negative: 19-94 formula hits within 1 sigma each, all noise-like (null p 0.16-0.92); the ADR-394 near-misses are numerological coincidences (ADR-398)

Three pre-registered tasks. fluid-t1170 (n64q_clean chunks 3801-3900, CHUNKS 3900, 50.2 min): H(1170)=-33.559804729; NEW ALL-TIME MINIMUM, record -29.028971 crossed at t=1151.6633 (chunks 3838-3839); bins -0.301192 (1140.3-1143.3), -0.294314, -0.293620, -0.279981, -0.261081, -0.248607, -0.252229, -0.243415, -0.233770; last-3 -0.236442; mean -0.265267; pre-registered descent-continues band [-36.5,-33.5) HIT; accelerating [-38.5,-36.5) MISS above by 2.94; easing [-33.5,-31.0) MISS below by 0.060; parents last-3 -0.320 -> -35.19, mean -0.291 -> -34.33, steady -0.32 -> -35.20, accel -0.36 -> -36.40, easing -0.24 -> -32.80, turn +0.05 -> -24.10; drop from crest 62.7521 (214.96%), H/peak2 -1.1496; shells 3800/3850/3900: S1 -22.8997/-25.1730/-26.7282, S2 +25.7479/+24.7209/+23.4275, S3 -4.3537/-4.7025/-4.7835, S4 -13.2062/-13.5069/-13.5804, S5 -1.9525/-1.9034/-1.8607, S6 -1.1903/-1.3761/-1.5717, S30+ -9.9835/-9.8394/-9.8790, mid +2.2362/+1.8690/+1.4163; rates 3800-3850|3850-3900: S1 -0.1516|-0.1037, S2 -0.0685|-0.0862, S3 -0.0233|-0.0054, S4 -0.0200|-0.0049, S5 +0.0033|+0.0028, S6 -0.0124|-0.0130, S30+ +0.0096|-0.0026, mid -0.0245|-0.0302, total -0.2873|-0.2432; changes 3800->3900: S1 -3.828, S2 -2.320, S3 -0.430, S4 -0.374, S5 +0.092, S6 -0.381, S30+ +0.104, mid -0.820 (net -7.958). Aux 1170: Z3w 0.997466337 HIT (increment +0.000048715), E 937.023 HIT (gamma 6.8746e-7 over 1140-1170, last 3 units 6.9340e-7; dE -18.465), wall 0.5851 HIT, d0 0.062967 MISS low by 3.3e-5 (slope 3.33e-5/unit). fluid-s3ext23 (n64q_s3 chunks 1301-1340, 23.8 min): H(402)=-45.127930304; bins -0.405153 (390.3-393.3), -0.406290, -0.388910, last-3 -0.366571; mean -0.391786; pre-registered descent-continues band [-45.5,-42.0) HIT; strong easing [-42.0,-39.5) MISS below by 3.128; accelerating <-45.5 MISS above by 0.372; parents last-3 -0.406 -> -45.30, mean -0.433 -> -45.62, cont -0.42 -> -45.47, accel -0.48 -> -46.19, easing -0.35 -> -44.63, turn +0.04 -> -39.83; drop from crest 2 96.0847 (188.56%), H/crest2 -0.8856; aux 402: Z3w 0.994586292 HIT, E 1860.884 HIT (gamma 8.4713e-7 over 390-402, last 6 units 8.5265e-7, dE -17.886/6, -35.881/12), wall 0.6031 HIT, d0ex 0.015267 HIT; backbone vs seed 1 at 396/402: dZ3 -0.00019/-0.00018, dE -2.04%/-2.00%, dwall +0.0244/+0.0246; shells 1300/1320/1340: S1 -22.1447/-22.8864/-23.5449, S2 +8.8242/+8.9851/+8.9433, S3 -24.6611/-25.2969/-25.8880, S4 -9.4947/-10.0754/-10.4752, S5 +5.6428/+5.3299/+5.0235, S6 +1.0720/+1.0546/+1.0798, S30+ -4.3728/-4.8228/-5.2319, mid +4.7079/+4.8545/+4.9656; rates 1300-1320|1320-1340: S1 -0.1236|-0.1098, S2 +0.0268|-0.0070, S3 -0.1060|-0.0985, S4 -0.0968|-0.0666, S5 -0.0521|-0.0511, S6 -0.0029|+0.0042, S30+ -0.0750|-0.0682, mid +0.0244|+0.0185, total -0.4051|-0.3784; changes 1300->1340: S1 -1.400, S2 +0.119, S3 -1.227, S4 -0.981, S5 -0.619, S6 +0.008, S30+ -0.859, mid +0.258 (net -4.701). uni-doublet-constants (flavor_doublet_precision.rs extended with param_sigma rows; new example flavor_doublet_constants.rs; results/flavor_doublet_constants.csv 50 lines): constants and (J^T J)^-1 sigmas from the weighted fits: shapes F0 0.80434247+/-0.00095697, alpha 0.35667650+/-0.00081270, kappa 0.06991573+/-0.00118024; phases delta0 0.13706448+/-0.00084156, a -2.70617911+/-0.01370841, b -0.31098481+/-0.00378278. Family F (atoms 1..12, sqrt2, sqrt3, sqrt5, sqrt6, sqrt7, sqrt10, pi, e, phi; atoms, a op b, (a op b) op c, a op (b op c), sqrt(a op b); 12-digit dedup): 40,019 unique values. Hits 1s/2s/3s: alpha 19/40/58, kappa 37/70/96, delta0 26/50/71, |a| 89/195/278, |b| 94/178/263. Nearest: alpha (phi/(12/sqrt7)) 0.356742962 |z| 0.082; kappa (sqrt5/(4*8)) 0.069877124 |z| 0.033; delta0 (sqrt5/(6*e)) 0.137100573 |z| 0.043; |a| ((sqrt7/9)-3) 2.706027632 |z| 0.011; |b| ((2+sqrt3)/12) 0.311004234 |z| 0.005. Null (2000 draws, +-10%, seed 0x123456789ABCDEF0) obs/mean/p at 1s and 2s: alpha 19/16.932/0.3435 and 40/34.2275/0.2120; kappa 37/33.3050/0.3125 and 70/65.8915/0.2065; delta0 26/22.9085/0.3170 and 50/46.4975/0.3475; |a| 89/101.0005/0.9240 and 195/201.9140/0.6860; |b| 94/86.1225/0.1635 and 178/172.4050/0.3030: all p in [0.16,0.92], the near-misses are numerological noise. Paired rules: shape rationals q<=24, 1s obs 0 (mean 0.008, p 1.0), 2s obs 1, pair (5/14, 1/14) (p=5,q=14,r=1; zx +0.5738, zy +1.2818, sum z2 1.9723; null mean 0.042, p 0.042); shape ratios p,q<=12: 1s obs 0 (mean 0.514, p 1.0), 2s obs 2 (both 1/5, z +1.2028, mean 1.040, p 0.348); phase rationals q<=12 obs 0 at 1s, 2s, 3s (means 0.008/0.030); phase ratios obs 0 at 1s, 2s (means 0.224/0.404), 1 hit at 3s (1/9, z -2.7224). Named z: alpha vs 1/(2sqrt2) -3.8429; kappa vs (1/(2sqrt2))/5 +0.6735; kappa vs alpha_obs/5 +1.2028; |a| vs 6/sqrt5 -1.6703; |b| vs 0.88/(2sqrt2) +0.0376; delta0 vs (sqrt2-1)/3 +1.1962. All pre-registered bands HIT (typo in the plan: best pair written (5,14,14) for (5,14,1)). Informational post-hoc: exact (5/14, 1/14) with F0 from the lepton shape alone gives r_nu 0.612824 (-0.396%), r_u +0.030%, r_d +0.218%. Data: results/z3_hopf_ext1170.csv, results/z3_quench_periodic.csv (to chunk 3900), results/z3_seed3_hopf_rebound24.csv, results/z3_seed3_quench.csv, results/flavor_doublet_precision.csv, results/flavor_doublet_constants.csv.

## 2026-12-25 - Routes wave 30: seed-1 extends the record to H(1200)=-40.292 (eases then re-steepens); seed-3 eases to H(414)=-48.584; DH-4 transfer law validated on the late new-record texture (7/7 bands); a dynamical Z3-breaking spurion generates the full CKM at c=0,g=1.5 (score 0.00346, 7/7 bands); N=160 stationarity rerun reproduces chunks 1-3 and continues in the background (ADR-399)

Five pre-registered tasks launched together. fluid-t1200 (n64q_clean chunks 3901-4000, CHUNKS 4000, ~30 min; the first process died after chunk 3997 and chunks 3998-4000 were resumed): H(1200)=-40.291452481; pre-registered descent-continues band [-43.0,-40.0) HIT at the lower edge; re-acceleration [-45.0,-43.0) MISS above by 2.71; strong easing [-40.0,-37.0) MISS below by 0.291; new record extended (H(1200) is the all-time minimum); bins -0.235366, -0.236095, -0.231082, -0.224612, -0.218493, -0.212354, -0.206619, -0.201766, -0.225654; last-3 -0.251420; mean -0.219571; the descent eased for eight bins then re-steepened in the last bin and the last 3 units (0.36 above the last-3 parent -40.65, 1.23 above the mean parent -41.52, 0.73 below the easing parent -39.56); drop from crest 69.4837 (238.02%), H/peak2 -1.3802; shells 3900/3950/4000: S1 -26.7282/-28.0402/-29.5746, S2 +23.4275/+21.5426/+19.4001, S3 -4.7835/-4.9347/-5.1837, S4 -13.5804/-13.5164/-13.3113, S5 -1.8607/-1.6692/-1.3641, S6 -1.5717/-1.6872/-1.6967, S30+ -9.8790/-9.7807/-9.4155, mid +1.4163/+1.0816/+0.8543; rates 3900-3950|3950-4000: S1 -0.0875|-0.1023, S2 -0.1257|-0.1428, S3 -0.0101|-0.0166, S4 +0.0043|+0.0137, S5 +0.0128|+0.0203, S6 -0.0077|-0.0006, S30+ +0.0066|+0.0243, mid -0.0223|-0.0152, total -0.2296|-0.2192; changes 3900->4000: S1 -2.846, S2 -4.027, S3 -0.400, S4 +0.269, S5 +0.497, S6 -0.125, S30+ +0.464, mid -0.562 (net -6.732); aux 1200: Z3w 0.997527571 HIT (increment +0.000061234), E 918.972 HIT (gamma 6.9874e-7 over 1170-1200, last 3 units 6.8621e-7; dE -18.051), wall 0.5851 HIT, d0 0.063867 HIT (slope 3.00e-5/unit). fluid-s3ext24 (n64q_s3 chunks 1341-1380, 10.4 min): H(414)=-48.583635309; pre-registered descent-continues band [-50.5,-48.0) HIT; easing [-48.0,-45.5) MISS below by 0.584; accelerating <-50.5 MISS above by 1.916; bins -0.315319, -0.275447, -0.281962, last-3 -0.272398, mean -0.283294; 0.95 above the last-3 parent -49.53, 0.51 below the easing parent -49.09 (eased beyond it); drop from crest 2 99.5404 (195.34%), H/crest2 -0.9534; aux 414: Z3w 0.994680127 HIT (increment +0.000093835), E 1826.130 HIT (gamma 8.5226e-7 over 402-414, last 6 units 8.5421e-7), wall 0.6042 HIT, d0ex 0.015167 MISS low by 3.3e-5 (flat); backbone vs seed 1 at 408/414: dZ3 -0.00021/-0.00021, dE -1.98%/-1.99%, dwall +0.0254/+0.0259; shells 1340/1360/1380: S1 -23.5449/-23.8954/-24.3116, S2 +8.9433/+8.5088/+8.1245, S3 -25.8880/-26.4504/-27.0141, S4 -10.4752/-10.7737/-11.0794, S5 +5.0235/+4.7687/+4.5966, S6 +1.0798/+1.1282/+1.2140, S30+ -5.2319/-5.4497/-5.6806, mid +4.9656/+5.2435/+5.5669; changes 1340->1380: S1 -0.767, S2 -0.819, S3 -1.126, S4 -0.604, S5 -0.427, S6 +0.134, S30+ -0.449, mid +0.601 (net -3.456). uni-dh4-realtex (results/dh4_spectator_realtexture.csv 49 lines; smooth analytic t=3.0 vs quench n64q_clean field_3900): all seven bands HIT; smooth wall 0.0318, z3w 0.9790 reproduced exactly; quench wall 0.5851, local z3w 0.9969; op1 z3w delta_r +0.000234/+0.000409/+0.000689/+0.000932 at g=0.01/0.02/0.05/0.10 (sign flip confirmed; K_z3w 0.521 vs early 0.570); op1 wall delta_r +0.007907/+0.015363/+0.033762/+0.055207 (K_wall 0.998 vs early 0.978); op2 grad2 +0.000223/+0.001324/+0.008752/+0.024764 (6.5% below early 0.026499); control r=0.707100 at g=0. uni-z3-mixing-dyn (new example z3_breaking_mixing_dynamics.rs + recorded starts examples/z3_mixing_starts.txt 616 rows; results/z3_breaking_mixing_dynamics.csv 143 lines; prototype used numpy default_rng(7).normal*0.8, recorded in the fixture): 136 vacua; best score 0.0034577 at c=0,g=1.5, eig (-0.814165,-0.575368,-0.078018), y_u 1.735679, y_d 0.361336, residuals (-0.019738,-0.041187,+0.000632,+0.037031), commutator ratio 0.919942, all eigenvalues negative; second 0.0268349 at (0,1.5); third 0.1306524 at (0,0); median 1.0615779; cells <0.05: 1, cells <0.15: 2; all seven bands HIT; 3 unit tests pass (0.49 s). fluid-n160stat (hopfion_n160_long CHUNKS 60->90, CHUNKS t=0.5/chunk): chunks 1-3 reproduce the recorded N=160 series exactly in all printed metrics; at fold time chunks 1-8 done (t=4.0: E 4409.835751583, H 0.999998626, Z3 0.099773515, force_rms 0.003332296, max_bond 0.244978859, drift 0.015311531); still far from a plateau; run continues in the background (~8-12 h). Data: results/z3_hopf_ext1200.csv, results/z3_quench_periodic.csv (to chunk 4000), results/z3_seed3_hopf_rebound25.csv, results/z3_seed3_quench.csv, results/dh4_spectator_realtexture.csv, results/z3_breaking_mixing_dynamics.csv, examples/z3_mixing_starts.txt, results/z3_ordering_n160_stat_series.csv.

## 2026-12-25 - Routes wave 31: seed-1 re-accelerates to H(1230)=-48.760 (all-time minimum, drop 267%); seed-3 eases to H(426)=-51.444 (drop 201%); DH-4 spread inversion closes the texture-coupling route (required g_wall 0.38-0.54, 248-356x the budget threshold); the CKM spurion fit is generic on the flat c=0 manifold and never fits at c!=0; a single spurion does not fit CKM and PMNS together (best joint 0.195); N=160 stationarity run resumed detached (chunk 16 at fold) (ADR-400)

Five pre-registered tasks. fluid-t1230 (n64q_clean chunks 4001-4100, CHUNKS 4100, 25.4 min): H(1230)=-48.759515140; pre-registered re-acceleration-continues band [-50.0,-47.0) HIT; accelerating [-53.0,-50.0) MISS above by 1.24; easing [-47.0,-44.5) MISS below by 1.76; all-time minimum extended (every sample below the t=1200 record -40.291452481); bins -0.264213, -0.264628, -0.278990, -0.288476, -0.288070, -0.280424, -0.283213, -0.290810, -0.294581; last-3 -0.292419; mean -0.282269; the first two bins held, then deepened monotonically to -0.295 (0.53 above the re-accel parent -49.29, 0.93 below the last-3 parent -47.83); drop from crest 77.9518 (267.03%), H/peak2 -1.6703; shells 4000/4050/4100: S1 -29.5746/-31.2341/-32.8022, S2 +19.4001/+16.8296/+14.4230, S3 -5.1837/-5.6187/-5.9840, S4 -13.3113/-13.3164/-13.3983, S5 -1.3641/-1.0599/-0.8927, S6 -1.6967/-1.7535/-1.8202, S30+ -9.4155/-8.9762/-8.6969, mid +0.8543/+0.6913/+0.4118; changes 4000->4100: S1 -3.228, S2 -4.977, S3 -0.800, S4 -0.087, S5 +0.471, S6 -0.124, S30+ +0.719, mid -0.443 (net -8.468); aux 1230: Z3w 0.997566043 HIT (increment +0.000038472), E 901.714 HIT (gamma 6.9423e-7 over 1200-1230, last 3 units 7.0275e-7; dE -17.258), wall 0.5856 HIT, d0 0.064867 HIT (slope 3.0e-5/unit). fluid-s3ext25 (n64q_s3 chunks 1381-1420, 11.1 min): H(426)=-51.444205617; descent-continues band [-53.0,-50.5) HIT; easing [-50.5,-48.0) MISS below by 0.944; re-acceleration [-55.5,-53.0) MISS above by 1.556; bins -0.260453, -0.247183, -0.225892; last-3 -0.215067; mean -0.238381; on the easing parent (0.46 below -50.98, 0.41 above the last-3 parent -51.85); drop from crest 2 102.4009 (200.96%), H/crest2 -1.0096; aux 426: Z3w 0.994761538 MISS low by 8.5e-6 (increment +0.000081411), E 1793.084 HIT (gamma 8.4101e-7 over 414-426, last 6 units 8.4227e-7; dE -33.046), wall 0.6051 HIT, d0ex 0.015067 MISS low by 3.3e-5; backbone vs seed 1 at 420/426: dZ3 -0.00022/-0.00024, dE -2.00%/-2.01%, dwall +0.0262/+0.0268; shells 1380/1400/1420: S1 -24.3116/-24.6762/-25.1329, S2 +8.1245/+7.7321/+7.5115, S3 -27.0141/-27.5429/-28.0278, S4 -11.0794/-11.3806/-11.6256, S5 +4.5966/+4.5907/+4.6718, S6 +1.2140/+1.3130/+1.4043, S30+ -5.6806/-5.9701/-6.1753, mid +5.5669/+5.8197/+5.9298; changes 1380->1420: S3 -1.014, S1 -0.821, S2 -0.613, S4 -0.546, S5 +0.075, S6 +0.190, S30+ -0.495, mid +0.363 (net -2.861). uni-dh4-invert (new example examples/dh4_spread_inversion.rs; results/dh4_spread_inversion.csv 54 lines; also normalised results/dh4_spectator_realtexture.csv to UTF-8): 6/7 bands HIT, band 3 MISS via a plan-formula slip (z3w g_req is 31.82 K_end / 19.01 small-g, not 0.34); sector shapes spread 0.296527 (up-neutrino; ratio 1.481955, fractional 0.392377); transfer coefficients wall K_end 0.997777, K_small 1.428784, z3w 0.520670/0.871408, grad2 0.132558/0.077044, early wall 0.977655/1.416938; full-spread wall g_req 0.537118/0.375091; pairwise (K_end) 0.166366, 0.370753, 0.147857, 0.537118, 0.314223, 0.222896; at clean_t480 wall threshold g_star 0.00151 delta_r 0.001543 (0.520%); at DH-3 bound 2.1e-3 delta_r 0.002004 (0.676%); 10% of spread needs g 0.037509 (linear) / 0.043234 (quadratic); ratios 355.71 and 248.40 over g_star, 255.77 over the DH-3 bound: the texture-coupling route is closed (sub-0.7% perturbation only). uni-z3mix-fine (new example z3_breaking_mixing_fine.rs + fixture z3_mixing_fine_starts.txt 560 rows; results/z3_breaking_mixing_fine.csv 127 lines, z3_breaking_mixing_pmns.csv 141 lines): fine-scan bands 1-6 HIT (121 vacua; best 0.0004567 at c=0,g=2.0 eig -0.459230,0.013184,0.888220, y_u 34.148, y_d 0.3938; second 0.0060095 at (0,1.25); c=0 cell bests 0.1686/0.00601/0.08191/0.06939/0.000457; median 0.9215; cells <0.05: 2, <0.15: 4; c!=0 best 0.8037, none <0.15); PMNS bands 7-8 MISS via a prototype sign bug (|J| vs signed J); corrected PMNS: best 0.0044368 at (-0.25,1.5) rank-1 (eig 0,0,1.132782; y_e 4.82e18 eV, y_nu 3.41e-3 eV), 12 vacua <0.05, 24 <0.15, median 0.7880; CKM-best vacuum PMNS 0.1950 with residuals (+0.2664,-0.2624,-0.0385,-0.2317); no vacuum with both <0.15 (best joint max 0.1950). fluid-n160stat-resume (hopfion_n160_long, WMI-detached loop, chunks 13..90): alive; chunks 13-16 appended (t=6.5..8.0; chunk 16 E 3886.755247432, Z3 0.197355578, force_rms 0.003189279, max_bond 0.246139332, drift 0.015915567); no plateau; t=35/40/45 bands pending. Data: results/z3_hopf_ext1230.csv, results/z3_quench_periodic.csv (to chunk 4100), results/z3_seed3_hopf_rebound26.csv, results/z3_seed3_quench.csv, results/dh4_spread_inversion.csv, results/z3_breaking_mixing_fine.csv, results/z3_breaking_mixing_pmns.csv, examples/z3_mixing_fine_starts.txt, results/z3_ordering_n160_stat_series.csv.

## 2026-12-25 - Routes wave 32: seed-1 deepens to H(1260)=-57.708 (steady re-acceleration, drop 298%; S1 now leads); seed-3 descends to H(438)=-54.071 (drop 206%; d0ex turns down); the single Z3 spurion cannot fit the PMNS with preserved doublet masses (best mass-preserving PMNS part 0.543; every unconstrained fit distorts masses by 7e2-1e32); N=160 stationarity run continues detached (chunk 24 at fold) (ADR-401)

Three pre-registered tasks. fluid-t1260 (n64q_clean chunks 4101-4200, CHUNKS 4200, 24.7 min): H(1260)=-57.707601588; pre-registered steady-re-acceleration band [-59.0,-56.5) HIT; accelerating [-62.0,-59.0) MISS above by 1.29; easing [-56.5,-54.0) MISS below by 1.21; strong easing [-54.0,-51.5) MISS below by 3.71; all-time minimum extended continuously (every sample below the t=1230 record -48.759515140); bins -0.279781, -0.269235, -0.268607, -0.274275, -0.273410, -0.287737, -0.314210, -0.323085, -0.341323; last-3 -0.357234; mean -0.298270; two flat bins then deepening over the last three bins (0.18 below the last-3 parent -57.53, 0.48 below mean -57.23, 0.55 below steady -57.16, 1.55 above accel -59.26); drop from crest 86.8999 (297.68%), H/peak2 -1.9768; shells 4100/4150/4200: S1 -32.8022/-34.4908/-36.8709, S2 +14.4230/+12.7850/+11.1917, S3 -5.9840/-6.3818/-7.0761, S4 -13.3983/-13.6708/-13.9442, S5 -0.8927/-0.8776/-0.8491, S6 -1.8202/-1.8831/-1.8665, S30+ -8.6969/-8.4181/-8.1047, mid +0.4118/+0.0778/-0.1878; changes 4100->4200: S1 -4.069, S2 -3.231, S3 -1.092, S4 -0.546, S5 +0.044, S6 -0.046, S30+ +0.592, mid -0.600 (net -8.948); S1 is now the largest driver; aux 1260: Z3w 0.997599595 HIT (increment +0.000033552), E 885.271 HIT (gamma 6.8662e-7 over 1230-1260, last-3 6.9853e-7; dE -16.443), wall 0.5859 HIT, d0 0.065767 HIT (slope 2.96e-5/unit). fluid-s3ext26 (n64q_s3 chunks 1421-1460, 10.1 min): H(438)=-54.070885990; descent-continues band [-55.5,-53.5) HIT; easing [-53.5,-51.5) MISS below by 0.57; re-acceleration [-58.0,-55.5) MISS above by 1.43; bins -0.208223, -0.206471, -0.231906; last-3 -0.232063; mean -0.218890; flattened then deepened (0.18 below last-3 parent -53.89, 0.23 above mean -54.30); drop from crest 2 105.0276 (206.11%), H/crest2 -1.0611; aux 438: Z3w 0.994844631 HIT (increment +0.000083093), E 1761.086 HIT (gamma 8.4445e-7 over 426-438, last-6 8.4723e-7; dE -31.999), wall 0.6059 HIT, d0ex 0.014767 MISS low by 2.3e-4 (flat line now falls at -2.5e-5/unit); backbone vs seed 1 at 432/438: dZ3 -0.00025/-0.00027, dE -2.05%/-2.09%, dwall +0.0270/+0.0277; shells 1420/1440/1460: S1 -25.1329/-25.7133/-26.4650, S2 +7.5115/+7.6363/+7.8714, S3 -28.0278/-28.5080/-28.9859, S4 -11.6256/-11.8479/-12.1177, S5 +4.6718/+4.6540/+4.5211, S6 +1.4043/+1.4835/+1.5403, S30+ -6.1753/-6.3507/-6.5267, mid +5.9298/+5.9595/+6.0916; changes 1420->1460: S1 -1.332, S2 +0.360, S3 -0.958, S4 -0.492, S5 -0.151, S6 +0.136, S30+ -0.351, mid +0.162 (net -2.627); S1 is now the largest driver, S2 and S6 positive. uni-z3-pmns-mass (new example examples/z3_pmns_mass_test.rs; results/z3_pmns_mass_test.csv 144 lines; 2 unit tests pass): 7/8 bands HIT, band 6 median MISS (2.53e7 vs prototype >1e10; the Rust multi-start unconstr search is stronger than the prototype's; min 718 HIT). Mass-preserving best total 0.754146, PMNS part 0.543371 at c=0,g=1.5, eig (-0.544350,0.096417,0.833299), y_e=1.0e-6 eV (zero), y_nu=0.037436 eV, PMNS residuals (+0.5065,-0.4234,-0.2892,-0.1545), charged-lepton masses untouched, neutrino-mass deviations (-0.3080,+0.3404); second 1.515795 (0,0; y_e=301.66 eV, y_nu=0.011728); third 1.680737; 0 vacua with MP PMNS part <0.5 (min 0.543371), 1 <0.8; medians total 3.249930 / PMNS part 3.249860; 42 best fits with y_e<1e-3 eV; unconstrained median mass deviation 2.53e7, min 718; ADR-400 PMNS-best vacuum dev 3.07e9; ADR-399 CKM-best vacuum MP PMNS part 3.249972 (y_e 3880.8 eV, y_nu 1.18e-15 eV), unconstr 0.195022 at y_e 1.64e8 eV, dev 1.24e5. N=160 detached run reached chunk 24 (t=12.0: E 3410.729153734, Z3 0.291068254, force_rms 0.003031808, max_bond 0.250676640, drift 0.016396556); no plateau; t=35/40/45 bands pending. Data: results/z3_hopf_ext1260.csv, results/z3_quench_periodic.csv (to chunk 4200), results/z3_seed3_hopf_rebound27.csv, results/z3_seed3_quench.csv, results/z3_pmns_mass_test.csv, results/z3_ordering_n160_stat_series.csv.

## 2026-12-25 - Routes wave 33: seed-1 deepens to H(1290)=-67.735 (band hit; -0.369 peak then easing to -0.297; drop 332%); seed-3 eases to H(450)=-55.855 (easing band hit; descent-continues missed above by 0.145; drop 210%); two independent spurion orientations do not rescue the lepton PMNS (best total 0.752509 vs single 0.754146, improvement 0.2%); N=160 stationarity run continues detached (chunk 55 at fold) (ADR-402)

Three pre-registered tasks. fluid-t1290 (n64q_clean chunks 4201-4300, CHUNKS 4300, 33.9 min): H(1290)=-67.735222371; pre-registered re-acceleration-continues band [-70.5,-67.5) HIT at the upper edge; accelerating [-74.0,-70.5) MISS above by 2.76; easing [-67.5,-64.5) MISS below by 0.235; all-time minimum extended continuously; bins -0.363349, -0.364089, -0.369463, -0.363176, -0.337305, -0.325277, -0.316807, -0.301869, -0.297015; last-3 -0.297451; mean -0.334254; the first four bins steepened to a -0.369 peak then the last five eased monotonically to -0.297 (0.68 above the last-3 parent -68.42, 1.09 below mean -66.65, 1.03 below steady -66.71, 2.53 below easing -65.21); drop from crest 96.9275 (332.03%), H/peak2 -2.3203; shells 4200/4250/4300: S1 -36.8709/-39.6686/-42.3583, S2 +11.1917/+9.1675/+7.0109, S3 -7.0761/-7.5935/-7.6702, S4 -13.9442/-14.1299/-14.0859, S5 -0.8491/-0.9107/-0.9832, S6 -1.8665/-1.8243/-1.7776, S30+ -8.1047/-7.7906/-7.4406, mid -0.1878/-0.3593/-0.4304; changes 4200->4300: S1 -5.487, S2 -4.181, S3 -0.594, S4 -0.142, S5 -0.134, S6 +0.089, S30+ +0.664, mid -0.243 (net -10.028); aux 1290: Z3w 0.997648714 HIT (increment +0.000049119), E 868.880 HIT (gamma 7.1032e-7 over 1260-1290, last-3 7.5587e-7; dE -16.391), wall 0.5863 HIT, d0 0.066767 HIT (slope 3.3e-5/unit). fluid-s3ext27 (n64q_s3 chunks 1461-1500, 14.6 min): H(450)=-55.855223710; easing band [-56.0,-54.0) HIT; descent-continues [-58.5,-56.0) MISS above by 0.145; re-acceleration [-61.0,-58.5) MISS above by 2.64; bins -0.174866, -0.121024, -0.137216; last-3 -0.156689; mean -0.148695; eased past the easing parent (1.18 above last-3 parent -57.03, 0.32 above easing parent -56.18); drop from crest 2 106.8120 (209.61%), H/crest2 -1.0961; aux 450: Z3w 0.994941459 HIT (increment +0.000096828), E 1729.614 HIT (gamma 8.6101e-7 over 438-450, first-6 8.4897e-7, last-6 8.7305e-7; dE -31.472), wall 0.6068 HIT, d0ex 0.014567 HIT (falling, -1.7e-5/unit); backbone vs seed 1 at 444/450: dZ3 -0.00028/-0.00027, dE -2.15%/-2.25%, dwall +0.0282/+0.0282; shells 1460/1480/1500: S1 -26.4650/-26.7797/-26.8580, S2 +7.8714/+8.1427/+8.2032, S3 -28.9859/-29.3117/-29.4647, S4 -12.1177/-12.4458/-12.7083, S5 +4.5211/+4.3529/+4.1279, S6 +1.5403/+1.5384/+1.4983, S30+ -6.5267/-6.6988/-6.8700, mid +6.0916/+6.2176/+6.2165; changes 1460->1500: S4 -0.591, S3 -0.479, S1 -0.393, S5 -0.393, S2 +0.332, S6 -0.042, S30+ -0.343, mid +0.125 (net -1.784). uni-z3-two-spurion (new example examples/z3_two_spurion_lepton.rs; results/z3_two_spurion_lepton.csv 278 lines; 1 unit test passes in 26.3 s): 18,496 ordered pairs of independent charged-lepton/neutrino spurion orientations from the 136 ADR-399 vacua; 2 of 5 quantitative sub-bands MISS via the prototype's weaker LM (closeness 0.003215 vs <=0.001; y_e 2.79e5 above [1e3,1e5]; improvement 0.001637 vs <=0.001), qualitative conclusion unchanged: best total 0.752509, PMNS part 0.540156 at Phi_A (0,0.75; eig -0.788103,-0.041937,0.614113), y_e 2.7888e5 eV, Phi_B (0,1.5; eig -0.544350,0.096417,0.833299), y_nu 0.037436 eV; residuals (+0.5063,-0.4236,-0.2849,-0.1524,-0.0397,-0.0002,0,-0.3080,+0.3404); the best neutrino spurion is the same (0,1.5) vacuum as the single-spurion fit; 136 of 18,496 pairs below 0.8 (all A with the best B); medians 3.250000/3.249985. N=160 detached run reached chunk 55 (t=27.5: E 2027.209178116, Z3 0.593223525, force_rms 0.002324852, max_bond 0.342017340, drift 0.016280900); no plateau; t=35/40/45 bands pending. Data: results/z3_hopf_ext1290.csv, results/z3_quench_periodic.csv (to chunk 4300), results/z3_seed3_hopf_rebound28.csv, results/z3_seed3_quench.csv, results/z3_two_spurion_lepton.csv, results/z3_ordering_n160_stat_series.csv.

## 2026-12-25 - Routes wave 34: N=160 FN+Z3 run completed and scored (16/19 items hit; no plateau: monotonic slow relaxation, max_bond>0.5 from t=34.5); resolved low-pass Hopf charge intact through t=45 (H=1.000000 for kc<=24, 0.999964 at kc=48, 0.9985 at kc=64; full-band 0.676 is the Nyquist tail); seed-1 deepens to H(1320)=-76.375 (easing band hit; S2 collapsing, S3 positive); seed-3 slowly descends to H(462)=-57.144 (slow-descent band hit; S1 positive, S4 sole driver) (ADR-403)

Four pre-registered tasks. fluid-n160stat-final (new example examples/z3_ordering_n160_final.rs; results/z3_ordering_n160_final_summary.csv 28 lines; 2 unit tests pass): the wave-31 detached run completed chunks 1-90; chunk 90 t=45.0 E=1219.995504126 E2=228.593437524 E4=201.116166107 V=790.285900496 H=0.675934692 Z3=0.794213464 force_rms=0.001571030 max_bond=1.604624438 min_pre_norm=1.0 chunk_drift=0.012421237; driver criteria t=30.0 resolved=false topology_preserved=true. Scoring: 16 items HIT, 3 MISS (t=40 max_bond 0.9397 vs [0.45,0.75] MISS above by 0.19; t=45 max_bond 1.6046 vs [0.50,1.10] MISS above by 0.50; t=45 H_native 0.6759 vs [0.85,0.99] MISS below by 0.174). Reproductions: chunks 1-60 match results/z3_ordering_n160_series.csv with 0 mismatches (max rel E diff 0). t=35: E 1601.96, Z3 0.6969, force 0.001969, max_bond 0.5310 all HIT. t=40: E 1389.69, Z3 0.7509 HIT. t=45: E 1220.00, Z3 0.7942 HIT. Stationarity: max plateau run 0 (registered NO HIT); non-stationary at t=40..45 HIT (min force 1.571e-3, min |drift| 0.012421); max_bond crosses 0.5 at chunk 69 t=34.5 HIT; topology min_pre_norm 1.0 HIT. fluid-n160stat-lowpass (hopf_charge_lowpass.rs on field_60.bin and field_90.bin, N=160; results/z3_ordering_n160_lowpass.csv 27 lines; elapsed 2572.7 s and 2328.5 s): 7/8 bands HIT, band (d) MISS above (t=45 H(kc=64)=0.998515 vs [0.50,0.95]: charge survives even at kc=64). t=30: full-band 0.995327; kc=2 0.041576; kc=4..64 all 1.000000. t=45: full-band 0.675935; kc=2 0.038859; kc=4 0.999999; kc=6..24 1.000000; kc=32 0.999998; kc=48 0.999964; kc=64 0.998515. The apparent full-band decay is confined to the top band beyond kc=64 (Nyquist 80); the resolved charge stays 1 through t=45. fluid-t1320 (n64q_clean chunks 4301-4400, CHUNKS 4400, 54.9 min): H(1320)=-76.375382550; easing-continues band [-78.5,-75.5) HIT; strong easing [-75.5,-72.5) MISS above by 0.875; re-accel [-82.0,-78.5) MISS above by 2.12; all-time minimum extended continuously; bins -0.307512, -0.320293, -0.329525, -0.331077, -0.313324, -0.293654, -0.263592, -0.239854, -0.234296; last-3 -0.240442; mean -0.288005; steepened to -0.331 then eased monotonically to -0.234 (0.28 above last-3 parent -76.66, 1.14 below easing parent -75.24); drop from crest 105.5676 (361.63%), H/peak2 -2.6163; shells 4300/4350/4400: S1 -42.3583/-45.2365/-47.7256, S2 +7.0109/+4.5468/+2.9153, S3 -7.6702/-7.3899/-7.0685, S4 -14.0859/-14.0470/-14.0252, S5 -0.9832/-0.8847/-0.8011, S6 -1.7776/-1.7434/-1.6663, S30+ -7.4406/-7.2290/-7.1717, mid -0.4304/-0.5567/-0.8323; changes 4300->4400: S1 -5.367, S2 -4.096, S3 +0.602, S4 +0.061, S5 +0.182, S6 +0.111, S30+ +0.269, mid -0.402 (net -8.640); S2 collapsing, S3 turned positive; aux 1320: Z3w 0.997688009 HIT (increment +0.000039295), E 853.116 HIT (gamma 7.0888e-7 over 1290-1320, first 15 units 7.3501e-7, second 15 units 6.8275e-7; dE -15.764), wall 0.5863 MISS low by 1e-4, d0 0.067567 MISS low by 3.3e-5 (slope 2.67e-5/unit). fluid-s3ext28 (n64q_s3 chunks 1501-1540, 23.5 min): H(462)=-57.143604793; slow-descent band [-58.0,-56.5) HIT; easing-to-stall [-56.5,-55.0) MISS below by 0.644; re-accel [-59.5,-58.0) MISS above by 0.856; bins -0.096121, -0.091165, -0.115496; last-3 -0.126413; mean -0.107365; nearly on the easing parent (0.08 below -57.06, 0.59 above last-3 parent -57.73); drop from crest 2 108.1003 (212.14%), H/crest2 -1.1214; aux 462: Z3w 0.995016864 HIT (increment +0.000075405), E 1699.457 MISS low by 2.5 (gamma 8.5497e-7 over 450-462, first-6 8.5573e-7, last-6 8.5422e-7; dE -30.157), wall 0.6074 HIT, d0ex 0.014367 HIT (falling -1.7e-5/unit); backbone vs seed 1 at 456/462: dZ3 -0.00027/-0.00028, dE -2.32%/-2.39%, dwall +0.0283/+0.0288; shells 1500/1520/1540: S1 -26.8580/-26.7144/-26.5133, S2 +8.2032/+8.2350/+8.2188, S3 -29.4647/-29.4638/-29.4247, S4 -12.7083/-12.9347/-13.2698, S5 +4.1279/+4.0016/+3.9332, S6 +1.4983/+1.3973/+1.2488, S30+ -6.8700/-7.1021/-7.3738, mid +6.2165/+6.1534/+6.0372; changes 1500->1540: S1 +0.345, S4 -0.561, S30+ -0.504, S6 -0.249, S5 -0.195, mid -0.179 (net -1.288); S1 turned positive, S4 sole large driver. Data: results/z3_ordering_n160_final_summary.csv, results/z3_ordering_n160_lowpass.csv, results/z3_ordering_n160_stat_series.csv (90 rows), results/z3_hopf_ext1320.csv, results/z3_quench_periodic.csv (to chunk 4400), results/z3_seed3_hopf_rebound29.csv, results/z3_seed3_quench.csv.

## 2026-12-26 - Routes wave 35: the N=160 non-stationarity is resolved (low-passed kc=48: 99.8-100% of energy, force 1.536e-3 and drift 2.43%/unit t at t=45); the c=0 lepton manifold fails PMNS even over its full continuum (best 0.3323; constant F-diagonal obstructs by 0.046 eV); the quartic anisotropy |Tr(Phi^2 P)|^2 fails worse (best 0.916, row-norm ratio 14.6); seed-1 deepens to H(1350)=-83.808 (drop 387%); seed-3 stalls at H(474)=-57.922 (registered near-turn band hit; ADR-403 parents erratum recorded) (ADR-404)

Four pre-registered tasks launched together. fluid-n160stat-resolved (new example examples/z3_ordering_n160_resolved.rs; results/z3_ordering_n160_resolved.csv 22 lines; radix-5 FFT; 2 unit tests; 93.2 s): low-passed (kc=48) N=160 observables at chunks 59-90; 7/7 bands HIT. E48/E_full 1.0000152 (t=30), 1.0000853, 1.0004678, 1.0022353 (t=45); |Z3_48-Z3_full| <= 3.5e-5; |E32-E48|/E_full <= 2.7e-5; bond48(45)=0.416210 (bond_full 1.604624); force_48/force_full 0.99965, 0.99868, 0.99069, 0.97753; drift_48 0.031780, 0.029611, 0.026933, 0.024321 (full 0.031785, 0.029637, 0.027078, 0.024842; ratio within 2.1%); force_48(45)=1.535723e-3 (15x plateau), drift_48(45)=0.024321 (24x plateau): the ADR-403 no-plateau verdict is resolution-robust (99.8-100% of energy, 97.8-100% of force in kc<=48; the missed full-band items were high-k tail). uni-z3-manifold-wide (new example examples/z3_manifold_wide.rs; results/z3_manifold_wide.csv 30 lines; 2 unit tests; 1.1 s): Part A c=0 manifold continuum fit: best total 0.332279, PMNS part 0.262245, y_e=1e-6 eV (start value, fit insensitive), y_nu=0.031386 eV, eig (-0.509864,0.062063,0.858013), residuals (+0.069191,-0.503699,+0.015027,-0.059325 | 0,0,0 | 0,-0.033947,+0.262452), CKM score at best 0.667344; p10 0.332279, median 0.332320, 35/48 below 0.35, 0 below 0.15; F-basis diagonal dev 2.2e-16. Bands 5/6 HIT, A5 MISS (35/48 < 1 - 90%). Part C target T=U diag(m_nu) U^dag - diag(m_nu): diag (0.003690,0.021279,-0.024969) eV, spread 0.046248 eV (vs m3-m2 0.0416), row norm^2 ratio 14.5679, TrT3 -0.105924: constant F-basis diagonal precludes c=0 fits. Part B quartic anisotropy h|Tr(Phi^2 P)|^2, 48 starts: all 48 converge at h=0.75/1.5/3.0; constraints <= 1.6e-10; h=1.5 best 0.915795, p10 1.354607, median 3.249322, 0 <0.15; h=0.75 best 0.924633; h=3.0 best 0.891790; ev row-norm manifold (ratio 14.6 from target) worse than c=0; all bands HIT. fluid-t1350 (n64q_clean chunks 4401-4500, CHUNKS 4500, 44.5 min after WMI relaunch at 4403): H(1350)=-83.807746503; easing-continues band [-85.0,-82.0) HIT; strong easing [-82.0,-79.0) MISS below by 1.81; re-accel [-88.0,-85.0) MISS above by 1.19; all-time minimum extended continuously; bins -0.246278, -0.257629, -0.263808, -0.260415, -0.246662, -0.252729, -0.251609, -0.238454, -0.233203; last-3 -0.225459; mean -0.247745; drop 387.09%, H/peak2 -2.8709; shells 4400/4450/4500: S1 -47.7256/-50.5825/-53.2750, S2 +2.9153/+2.1469/+1.7486, S3 -7.0685/-6.8264/-6.9125, S4 -14.0252/-14.1569/-14.2088, S5 -0.8011/-0.7992/-0.7975, S6 -1.6663/-1.5756/-1.4791, S30+ -7.1717/-7.0874/-7.0205, mid -0.8323/-1.3176/-1.8630; changes 4400->4500: S1 -5.549, S2 -1.167, S3 +0.156, S4 -0.184, S5 +0.004, S6 +0.187, S30+ +0.151, mid -1.031 (net -7.432); aux 1350: Z3w 0.997741603 HIT (+0.000053594), E 837.306 HIT (gamma 7.3777e-7; first-15 7.3288e-7, second-15 7.4266e-7; dE -15.810), wall 0.5868 HIT, d0 0.068467 HIT (3.0e-5/unit). fluid-s3ext29 (n64q_s3 chunks 1541-1580, 17.8 min after WMI relaunch at 1543): H(474)=-57.921979299; registered bands: near-turn [-58.0,-56.5) HIT; slow-descent [-61.5,-59.5) MISS above by 1.58; easing-to-stall [-59.5,-58.0) MISS above by 0.078; erratum: ADR-403's seed-3 next-step parents were miscomputed (H0 ~ -59.4 instead of -57.14); the correct parents from H(462)=-57.143605 are last-3 -> -58.66, mean -> -58.43, steady -> -58.58, re-accel -> -59.54, easing -> -57.98, turn -> -56.90; actual -57.922 is on the easing parent (stall, not turn); bins -0.081787, -0.038746, -0.054687; last-3 -0.079190; mean -0.064865; drop 213.67%, H/crest2 -1.1367; aux 474: Z3w 0.995113433 HIT (+0.000096569), E 1669.503 MISS low by 0.50 (gamma 8.7977e-7; first-6 8.8201e-7, last-6 8.7754e-7; dE -29.954), wall 0.6082 HIT, d0ex 0.014067 HIT (falling -2.5e-5/unit); backbone vs seed 1 at 468/474: dZ3 -0.00026/-0.00026, dE -2.51%/-2.61%, dwall +0.0293/+0.0299; shells 1540/1560/1580: S1 -26.5133/-26.0355/-25.7089, S2 +8.2188/+8.4024/+8.7694, S3 -29.4247/-29.4009/-29.5589, S4 -13.2698/-13.6964/-14.1296, S5 +3.9332/+3.7834/+3.6234, S6 +1.2488/+1.1124/+1.0321, S30+ -7.3738/-7.6424/-7.8676, mid +6.0372/+5.9498/+5.9181; changes 1540->1580: S1 +0.804, S2 +0.551, S3 -0.134, S4 -0.860, S5 -0.310, S6 -0.217, S30+ -0.494, mid -0.119 (net -0.778); S4 -0.860 largest negative, S1 +0.804 and S2 +0.551 offset. Data: results/z3_ordering_n160_resolved.csv, results/z3_manifold_wide.csv, results/z3_hopf_ext1350.csv, results/z3_quench_periodic.csv (to chunk 4500), results/z3_seed3_hopf_rebound30.csv, results/z3_seed3_quench.csv.

## 2026-12-26 - Routes wave 36: a free Hermitian spurion fits the mass-preserving lepton PMNS exactly (total 0.000000, 168/200 starts) and nearly fits CKM+leptons jointly (0.0267; J_PMNS -27%); the target's tangent gradients against the three natural Z3 terms are independent (smallest singular value 0.748), so no (a,g,h) potential has it as a critical point; seed-1 eases into the strong-easing band at H(1380)=-88.419 (drop 403%); seed-3 descends to H(486)=-59.396 (slow-descent band hit; all aux hit) (ADR-405)

Three pre-registered tasks, run sequentially (light example first, then seed-1 alone 21.7 min, then seed-3 alone 8.7 min; no parallel heavy jobs). uni-z3-free-spurion (new example examples/z3_free_spurion.rs; results/z3_free_spurion.csv 38 lines; 3 unit tests; 3.6 s): Part A free Hermitian sphere lepton mass-preserving fit: total 0.000000000, PMNS part 0.000000000, max|res| 1.561e-7, y_e=0.999999 eV (start value, flat direction), y_nu=0.046247 eV, eig (-0.740073,0.071342,0.668731), Fdiag (0.079785,0.460123,-0.539908); 168/200 starts <1e-3, 187 <0.05, 192 <0.15, p10=median=0.000000; bands 4/5 HIT, A2 y_e sub-band MISS (flat direction; prototype 0.20-0.23 eV vs Rust start value 0.999999, both exact). Part B joint CKM+lepton free fit: total 0.026730571 (CKM 0.005552559, lepton 0.021178012), y_u 0.225127, y_d 0.223435, y_e 1.000034 eV, y_nu 0.045095 eV, eig (-0.735360,0.041300,0.676417); residuals CKM (-0.046237,-0.041751,+0.038413,+0.0139998), lepton (+0.047171,-0.003399,+0.023900,-0.134375 | 1.73e-7,4e-9,0 | 0,-2.02e-7,0 | +0.005565,-0.016813,0); n=120, 3 <0.15, p10 0.165605, median 0.173595; 4/5 bands HIT, y_e sub-band MISS. Part C target Ts: eig (-0.740073,0.071342,0.668731), TrTs3 -0.105924, |TrTsP| 0.874283, |TrTs2P| 0.452929, comp diag (0.218153,-0.110407,-0.107745), Fdiag (0.079785,0.460123,-0.539908); tangent gradient singular values 0.747617, 0.948174, 1.241787; smallest right singular vector (-0.5590,0.3718,-0.7411); 5/5 bands HIT; rank 3 -> no (a,g,h) has Ts as a critical point. fluid-t1380 (n64q_clean chunks 4501-4600, CHUNKS 4600, 21.7 min): H(1380)=-88.418684595; strong-easing band [-89.5,-86.5) HIT; easing [-92.5,-89.5) MISS above by 1.08; re-accel [-96.0,-92.5) MISS above by 4.08; all-time minimum extended continuously; bins -0.205997, -0.189310, -0.172750, -0.160865, -0.148744, -0.137783, -0.140030, -0.142262, -0.123838; last-3 -0.104922; mean -0.153698; drop 402.88%, H/peak2 -3.0288; shells 4500/4550/4600: S1 -53.2750/-55.2837/-56.6903, S2 +1.7486/+1.6829/+1.7511, S3 -6.9125/-7.0194/-7.4143, S4 -14.2088/-14.1882/-14.0476, S5 -0.7975/-0.9307/-1.1015, S6 -1.4791/-1.3966/-1.3109, S30+ -7.0205/-7.0583/-7.0637, mid -1.8630/-2.2700/-2.5415; changes 4500->4600: S1 -3.415, S2 +0.002, S3 -0.502, S4 +0.161, S5 -0.304, S6 +0.168, S30+ -0.043, mid -0.679 (net -4.611); aux 1380: Z3w 0.997781973 MISS low by 8e-6 (+0.000040370), E 822.972399 HIT (gamma 6.9336e-7; first-15 7.1123e-7, second-15 6.7549e-7; dE -14.333), wall 0.5873 HIT, d0 0.069667 HIT (4.0e-5/unit). fluid-s3ext30 (n64q_s3 chunks 1581-1620, 8.7 min): H(486)=-59.395609290; slow-descent band [-59.8,-58.3) HIT; easing [-58.3,-57.5) MISS below by 1.10; re-accel [-61.2,-59.8) MISS above by 0.40; bins -0.117308, -0.152330, -0.140809; last-3 -0.080848; mean -0.122802; drop 216.56%, H/crest2 -1.1656; aux 486: Z3w 0.995195534 HIT (+0.000082101), E 1640.230610 HIT (gamma 8.9081e-7; first-6 8.7964e-7, last-6 9.0198e-7; dE -29.272), wall 0.6089 HIT, d0ex 0.013867 HIT (falling -1.7e-5/unit); backbone vs seed 1 at 480/486: dZ3 -0.00027/-0.00027, dE -2.69%/-2.78%, dwall +0.0305/+0.0308; shells 1580/1600/1620: S1 -25.7089/-25.5729/-25.5265, S2 +8.7694/+9.0586/+9.3178, S3 -29.5589/-29.8440/-30.1459, S4 -14.1296/-14.5014/-14.6799, S5 +3.6234/+3.4551/+3.2931, S6 +1.0321/+0.9451/+0.8707, S30+ -7.8676/-8.1291/-8.3832, mid +5.9181/+5.8769/+5.8584; changes 1580->1620: S1 +0.182, S2 +0.548, S3 -0.587, S4 -0.550, S5 -0.330, S6 -0.161, S30+ -0.516, mid -0.060 (net -1.474). Data: results/z3_free_spurion.csv, results/z3_hopf_ext1380.csv, results/z3_quench_periodic.csv (to chunk 4600), results/z3_seed3_hopf_rebound31.csv, results/z3_seed3_quench.csv.

## 2026-12-26 - Routes wave 37: a degree-4 Z3-invariant trace-ring potential has the PMNS spurion as a strict local minimum (78 monomials, rank 7, kernel 71; grad 6.8e-12 at Ts; Hessian 2 torus zeros + 7 positive, min 0.09736); every trace-ring potential has an exact U(1)^2 rephasing torus; seed-1 eases into the strong-easing band at H(1410)=-90.534 (drop 410%); seed-3 resumes descent to H(498)=-60.905 (descent band hit; all aux hit) (ADR-406)

Three pre-registered tasks, run strictly sequentially. uni-z3-invariant-potential (new example examples/z3_invariant_potential.rs + recorded coefficient fixture examples/z3_potential_coeffs.txt 85 lines; results/z3_invariant_potential.csv 19 lines; 2 unit tests; 0.1 s): in the F-basis (P diagonal) the trace-ring invariants are generated by L1=Tr Phi, L2/L3=Re/Im Tr(Phi P), x1..x3 = |(Phi_F)_01|^2, |(Phi_F)_02|^2, |(Phi_F)_12|^2, u+iv = (Phi_F)_01 (Phi_F)_12 conj((Phi_F)_02), all exactly invariant under the U(1)^2 torus of F-basis diagonal phase rotations; at Ts: L1=0, L2=0.119677706, L3=0.866052666, x=(0.007831938,0.022106809,0.215271261), u=0.003815749, v=-0.004765706; 78 monomials of degree <=4; gradient matrix (FD h=1e-6) rank 7, kernel dim 71, sv 4.92230772, 2.92446377, 2.10005062, 1.03943158, 0.32723045, 0.20361600, 0.07640930, 0, 0; torus invariance |dv|=0, max gen diff 2.2e-16. Recorded a (||a||=1): Vtotal = sum a_i M_i - 1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2; Vpoly(Ts)=-0.151926539, Vtotal(Ts)=-0.401926539, ||grad||=6.831e-12, radial=-1.128e-12; FD Hessian eigenvalues -0.000000000, 0.000000015, 0.097358610, 0.166580638, 0.281203762, 0.286892816, 0.311540305, 0.511085474, 3.024507964 (2 torus zeros + 7 positive); flow from Ts+0.05d (4000 steps): v -0.401693465 -> -0.401926539 (dv 0), gen diff 3.488e-11; growth at R=20: [3.786e4, 4.602e4]; 7/7 bands HIT; prototype global note: 25/40 random flows reach Ts, 15/40 a deeper minimum V=-0.50119 (local only; 71-dim critical family). The 20-term direct-linear dual-certificate no-go (0.138) is superseded (restricted linear ansatz). fluid-t1410 (n64q_clean chunks 4601-4700, CHUNKS 4700, 21.7 min alone): H(1410)=-90.534095145; strong-easing band [-91.0,-88.0) HIT; descent-continues [-93.5,-91.0) MISS (value above band by 0.47); re-accel [-96.0,-93.5) MISS above by 3.47; turn [-88.0,-85.0) MISS below by 2.53; all-time minimum extended continuously; bins -0.102821, -0.093940, -0.079351, -0.065504, -0.073259, -0.073910, -0.077263, -0.060819, -0.042331; last-3 -0.029189; mean -0.070514; drop 410.13%, H/peak2 -3.1013; shells 4600/4650/4700: S1 -56.6903/-57.5964/-58.1889, S2 +1.7511/+1.6972/+1.5902, S3 -7.4143/-7.6458/-7.7950, S4 -14.0476/-13.9540/-13.9549, S5 -1.1015/-1.2177/-1.2102, S6 -1.3109/-1.2565/-1.2035, S30+ -7.0637/-6.9831/-6.9395, mid -2.5415/-2.7148/-2.8323; changes 4600->4700: S1 -1.499, S2 -0.161, S3 -0.381, S4 +0.093, S5 -0.109, S6 +0.107, S30+ +0.124, mid -0.291 (net -2.115); aux 1410: Z3w 0.997806798 HIT (+0.000024825), E 809.785955 HIT (gamma 6.5955e-7; first-15 6.4700e-7, second-15 6.7211e-7; dE -13.186), wall 0.5878 HIT, d0 0.070767 HIT (3.67e-5/unit). fluid-s3ext31 (n64q_s3 chunks 1621-1660, 8.7 min alone): H(498)=-60.904660963; descent-continues band [-61.2,-59.6) HIT; strong easing [-59.6,-58.8) MISS below by 1.30; re-accel [-62.6,-61.2) MISS above by 0.30; bins -0.113342, -0.143213, -0.134060; last-3 -0.117421; mean -0.125754; drop 219.52%, H/crest2 -1.1952; aux 498: Z3w 0.995276477 HIT (+0.000080943), E 1611.068787 HIT (gamma 9.1963e-7; first-6 9.1771e-7, last-6 9.2156e-7; dE -29.162), wall 0.6098 HIT, d0ex 0.013767 HIT (falling -1.7e-5/unit); backbone vs seed 1 at 492/498: dZ3 -0.00026/-0.00027, dE -2.89%/-2.99%, dwall +0.0312/+0.0318; shells 1620/1640/1660: S1 -25.5265/-25.6587/-25.9048, S2 +9.3178/+9.4906/+9.6316, S3 -30.1459/-30.2945/-30.3732, S4 -14.6799/-14.7506/-14.7927, S5 +3.2931/+3.1253/+2.9438, S6 +0.8707/+0.7724/+0.6779, S30+ -8.3832/-8.6843/-8.9904, mid +5.8584/+5.8504/+5.9033; changes 1620->1660: S1 -0.378, S2 +0.314, S3 -0.227, S4 -0.113, S5 -0.349, S6 -0.193, S30+ -0.607, mid +0.045 (net -1.509). Data: examples/z3_potential_coeffs.txt, results/z3_invariant_potential.csv, results/z3_hopf_ext1410.csv, results/z3_quench_periodic.csv (to chunk 4700), results/z3_seed3_hopf_rebound32.csv, results/z3_seed3_quench.csv.

## 2026-12-26 - Routes wave 38: a 12-term sparse degree-4 Z3-invariant trace-ring potential has the PMNS spurion as a strict local minimum (support 12/78; lmin 0.001493; no PD found for k<=11 in 4000 random supports each); seed-1 turns a corner at H(1440)=-90.819 (local min -90.6157 at t=1416.47, local max -90.5479 at t=1425.06; decelerating-descent band HIT; new record); seed-3 nearly stalls at H(510)=-61.229 (strong-easing band HIT; local extrema at t=504.27 and t=506.20) (ADR-407)

Three pre-registered tasks, run strictly sequentially. uni-z3-sparse-potential (new example examples/z3_sparse_potential.rs; results/z3_sparse_potential.csv 21 lines; 2 unit tests in 0.17 s; 0.2 s): gradient matrix rank 7 (sv 4.92230772, 2.92446377, 2.10005062, 1.03943158, 0.32723045, 0.20361600, 0.07640930, 0, 0); TB orthonormality 1.1e-14; xorshift support search (seed 0x5EED_2026_1238 + k, 4000 supports per k, 3 ridge-projected samples per support): k=8 best lmin 2e-9, k=9 3.7e-6, k=10 0.0, k=11 1.1e-8 (none > 1e-4); k=12 best lmin 0.001492965 FOUND; support [7, 8, 14, 19, 25, 37, 51, 62, 69, 72, 74, 77] = L2L3, L3L3, L1L1L3, L2L2L3, L2x1, L1L1L2L3, L1L2x1, L2L3x3, x2x2, L1u, L2u, L3v with coeffs 7:-0.0553 8:0.0019 14:0.5146 19:0.2300 25:0.0240 37:-0.6216 51:-0.5232 62:0.0010 69:0.0230 72:0.1285 74:-0.0385 77:0.0066; transverse eigs 0.001493, 0.002800, 0.003970, 0.004658, 0.591803, 2.287602; full 9x9 eigs 0, 0, 0.001493, 0.002796, 0.003970, 0.004658, 0.589420, 2.010924, 2.287602; FD grad 3.377e-10; Vpoly(Ts) -0.001426485, Vtotal(Ts) -0.251426485; growth R=20 [2.217e4, 6.101e4]; all 6 bands HIT. The mid-wave untracked source and CSV disappeared (shared repo; regenerated byte-for-byte). fluid-t1440 (n64q_clean chunks 4701-4800, CHUNKS 4800, 21.8 min alone): H(1440)=-90.819121732; decelerating-descent band [-92.5,-90.5) HIT; easing-to-stall [-90.5,-89.0) MISS below by 0.32; turn [-89.0,-87.5) MISS; re-accel [-94.0,-92.5) MISS above by 1.68; extrema: local min chunk 4722 t=1416.47 H=-90.61574, local max chunk 4750 t=1425.06 H=-90.54789; bins -0.016453, -0.008562, +0.007838, +0.012007, +0.002734, -0.005719, -0.024253, -0.025650, -0.022718; last-3 -0.014055; mean -0.009501; new all-time minimum (every sample below the t=1410 record); drop 411.11%, H/peak2 -3.1111; shells 4700/4750/4800: S1 -58.1889/-58.5616/-59.3227, S2 +1.5902/+1.6938/+1.7472, S3 -7.7950/-7.8159/-7.6216, S4 -13.9549/-13.8767/-13.8216, S5 -1.2102/-1.2629/-1.4319, S6 -1.2035/-1.1337/-1.0703, S30+ -6.9395/-6.8234/-6.6098, mid -2.8323/-2.7675/-2.6884; changes 4700->4800: S1 -1.134, S2 +0.157, S3 +0.173, S4 +0.133, S5 -0.222, S6 +0.133, S30+ +0.330, mid +0.144 (net -0.285); aux 1440: Z3w 0.997841507 HIT (+0.000034709), E 796.380364 HIT (gamma 6.9291e-7; first-15 6.9173e-7, second-15 6.9408e-7; dE -13.406), wall 0.5883 HIT, d0 0.071767 HIT (3.33e-5/unit). fluid-s3ext32 (n64q_s3 chunks 1661-1700, 8.7 min alone): H(510)=-61.228981132; strong-easing band [-61.6,-60.5) HIT; steady-descent [-63.2,-61.6) MISS above by 0.37; turn [-60.5,-59.5) MISS below by 0.73; bins -0.056094, -0.012096, -0.002529; last-3 -0.032001; mean -0.027027; extrema: local min chunk 1681 t=504.27 H=-61.13636, local max chunk 1687 t=506.20 H=-61.11980; new all-time minimum (every sample below the t=498 record); drop 220.16%, H/crest2 -1.2016; aux 510: Z3w 0.995353922 HIT (+0.000077445), E 1581.869500 HIT (gamma 9.5479e-7; first-6 9.4134e-7, last-6 9.6823e-7; dE -29.199), wall 0.6107 HIT, d0ex 0.013767 MISS high by 6.7e-5; backbone vs seed 1 at 504/510: dZ3 -0.00028/-0.00028, dE -3.10%/-3.20%, dwall +0.0324/+0.0328; shells 1660/1680/1700: S1 -25.9048/-25.8828/-25.7941, S2 +9.6316/+9.8188/+10.0067, S3 -30.3732/-30.3382/-30.1189, S4 -14.7927/-14.8563/-14.9254, S5 +2.9438/+2.8722/+2.7904, S6 +0.6779/+0.5748/+0.4357, S30+ -8.9904/-9.2797/-9.5421, mid +5.9033/+5.9552/+5.9187; changes 1660->1700: S1 +0.111, S2 +0.375, S3 +0.254, S4 -0.133, S5 -0.153, S6 -0.242, S30+ -0.552, mid +0.015 (net -0.324). Data: examples/z3_sparse_potential.rs, results/z3_sparse_potential.csv, results/z3_hopf_ext1440.csv, results/z3_quench_periodic.csv (to chunk 4800), results/z3_seed3_hopf_rebound33.csv, results/z3_seed3_quench.csv.

## 2026-12-26 - Routes wave 39: degree 3 is the minimal degree for an invariant potential with the PMNS spurion as a strict local minimum (33 terms, total-Hessian margin 0.041852; degree <= 2 impossible: 12 terms, rank 6, transverse lmin <= 0); seed-1 rebounds to H(1470)=-90.618 after a new record minimum -90.8364 at t=1443.29 (easing-to-a-stall band hit); seed-3 turns up sharply to H(522)=-59.720 after a new record minimum -61.2431 at t=511.2 (rebound band hit); CI workflow ci.yml committed and green (ADR-408)

Three pre-registered tasks, run strictly sequentially. uni-z3-cubic-potential (new example examples/z3_cubic_potential.rs + recorded coefficients examples/z3_cubic_coeffs.txt 40 lines; results/z3_cubic_potential.csv 18 lines; 2 unit tests; 0.3 s): 33 monomials of degree <= 3 (L, LL, x, LLL, Lx, u, v), 12 at degree <= 2; G3 rank 7 (sv 3.710615, 2.674760, 1.917592, 0.870578, 0.280876, 0.173133, 0.057524, 0, 0; kernel 26); G2 rank 6 (sv 2.455413, 2.300676, 1.644300, 0.656157, 0.210270, 0.125155, 0, 0, 0; kernel 6). Degree <=2: 20000 kernel samples best transverse lmin6 1e-9 -> no strict min. Degree <=3: fixture b (||b||=1) gives FD grad 1.24e-10 at Ts, Vtotal Hessian eigs [-0.000000, -0.000000, 0.041852, 0.041852, 0.075313, 0.109657, 0.469569, 0.477931, 2.331284] (2 torus zeros, 7 positive); transverse 0.041852, 0.064247, 0.077060, 0.109714, 0.469616, 0.477931; radial entry 2.307037; Vpoly(Ts) -0.089469750, Vtotal(Ts) -0.339469750; growth R=20 [3.947e4, 4.023e4]; random cubic kernel samples (20000): lmin6 0.016348731, lmin7_total 0.016246450; all 6 bands HIT. The radial term Hessian 2 u u^T is essential (Vpoly-only has -0.08514). fluid-t1470 (n64q_clean chunks 4801-4900, CHUNKS 4900, 21.7 min alone): H(1470)=-90.617810236; easing-to-a-stall band [-91.0,-90.0) HIT; descent-continues [-92.5,-91.0) MISS above by 0.38; turn up [-90.0,-88.5) MISS below by 0.62; extrema: local min chunk 4811 t=1443.29 H=-90.836397 (new all-time minimum), local max chunk 4879 t=1463.73 H=-90.565444 (rise +0.271), then renewed descent; 72/100 samples above the t=1440 record; bins -0.004963, +0.002847, +0.005745, +0.018972, +0.021596, +0.023140, +0.015423, +0.002496, -0.004416; last-3 -0.013803; mean +0.006710; drop 410.42%, H/peak2 -3.1042; shells 4800/4850/4900: S1 -59.3227/-60.2687/-61.1397, S2 +1.7472/+2.0156/+1.9433, S3 -7.6216/-7.3708/-7.0132, S4 -13.8216/-13.6266/-13.3300, S5 -1.4319/-1.5146/-1.5786, S6 -1.0703/-1.0086/-0.9218, S30+ -6.6098/-6.3205/-6.0380, mid -2.6884/-2.6014/-2.5398; changes 4800->4900: S1 -1.817, S2 +0.196, S3 +0.608, S4 +0.492, S5 -0.147, S6 +0.148, S30+ +0.572, mid +0.149 (net +0.201); aux 1470: Z3w 0.997866826 HIT (+0.000025319), E 783.526040 HIT (gamma 6.8668e-7; first-15 6.6885e-7, second-15 7.0451e-7; dE -12.854), wall 0.5883 HIT, d0 0.072667 MISS low by 3.3e-5 (slope 3.0e-5/unit). fluid-s3ext33 (n64q_s3 chunks 1701-1740, 8.7 min alone): H(522)=-59.720290948; rebound band >-59.9 HIT; turning-up [-60.6,-59.9) MISS above by 0.18; slow-descent [-62.2,-61.3) MISS above by 1.58; extrema: local min chunk 1704 t=511.2 H=-61.243147 (new all-time minimum), then sharp upturn +1.509; bins +0.028112, +0.120613, +0.177470; last-3 +0.198121; mean +0.125724; drop 217.20%, H/crest2 -1.1720; aux 522: Z3w 0.995432025 HIT (+0.000078103), E 1554.129143 HIT (gamma 9.4031e-7; first-6 9.3900e-7, last-6 9.4163e-7; dE -27.740), wall 0.6115 HIT, d0ex 0.013867 HIT (flat); backbone vs seed 1 at 516/522: dZ3 -0.00027/-0.00026, dE -3.30%/-3.41%, dwall +0.0331/+0.0337; shells 1700/1720/1740: S1 -25.7941/-25.7155/-25.6795, S2 +10.0067/+10.2925/+11.0091, S3 -30.1189/-29.6644/-29.0777, S4 -14.9254/-14.9344/-14.8907, S5 +2.7904/+2.7469/+2.7857, S6 +0.4357/+0.3749/+0.3502, S30+ -9.5421/-9.7091/-9.8483, mid +5.9187/+5.7767/+5.6310; changes 1700->1740: S1 +0.115, S2 +1.002, S3 +1.041, S4 +0.035, S5 -0.005, S6 -0.086, S30+ -0.306, mid -0.288 (net +1.509). Data: examples/z3_cubic_potential.rs, examples/z3_cubic_coeffs.txt, results/z3_cubic_potential.csv, results/z3_hopf_ext1470.csv, results/z3_quench_periodic.csv (to chunk 4900), results/z3_seed3_hopf_rebound34.csv, results/z3_seed3_quench.csv.

## 2026-12-27 - Routes wave 40: the joint CKM+lepton optimal spurion orientation u_j is a strict local minimum of a cubic trace-ring potential (lmin7 0.027320; 9x9 Hessian 2 torus zeros + 7 positive; joint total 0.026730570); the cubic potential reduces to a 9-term sparse support (L1L1, L2L2, L2L3, x1, L2L3L3, L2x3, L3x2, u, v; lmin7 0.004757); seed-1 deepens monotonically to H(1500)=-91.761 (descent-continues band hit; new record); seed-3 rebounds to H(534)=-57.865 (rebound-continues band hit; easing) (ADR-409)

Four pre-registered tasks, run strictly sequentially (joint-cubic 0.1 s; cubic-sparse 20.8 s; seed-1 alone 21.7 min; seed-3 alone 8.7 min). uni-z3-joint-cubic (new example examples/z3_joint_cubic.rs + fixture examples/z3_joint_cubic_fixture.txt 43 lines; results/z3_joint_cubic.csv 19 lines; 2 unit tests; 0.1 s): joint residual at (u_j, q) total 0.026730570 (CKM 0.005552567, lepton 0.021178004; 1200-start scipy check p10 0.0267, 455/1200 <0.05); yukawas yu 0.225127593368, yd 0.223435221558, ye 0.004524 eV (flat), ynu 0.0450949978594 eV; CKM res (-0.046237,-0.041751,+0.038413,+0.014000), lepton res (+0.047170,-0.003399,+0.023900,-0.134375 | 0,0,0 | 0,+0.005565,-0.016814); G3 at u_j rank 7, sv 3.608646, 2.640233, 1.903191, 0.876849, 0.313783, 0.126961, 0.059899, 0, 0; torus norms 0.822166/0.727567 dot -0.315427; fixture b: grad 7.850e-11, full 9x9 Hessian eigs 0.000000, 0.000000, 0.027320, 0.027320, 0.027320, 0.356800, 0.548949, 0.550463, 2.335639, radial 2.276622, Vpoly -0.070403775, Vtotal -0.320403775; random kernel samples 20000 best lmin7 0.009442228; growth R=20 [3.757e4, 4.117e4]; 6/6 bands HIT. uni-z3-cubic-sparse (new example examples/z3_cubic_sparse.rs; results/z3_cubic_sparse.csv 32 lines; 2 unit tests; 20.8 s): search k=5..12 best lmin <= 3.07e-7; k=13 best 0.003602587 at support [1,2,4,6,9,11,13,15,21,27,29,31,32]; reduction: drop 1 -> 0.031051, drop 4 -> 0.031110, drop 15 -> 0.031110, swap 6->18 0.031867, swap 11->1 0.032459, swap 1->7 0.032798, drop 2 -> 0.000793, swap 13->14 0.000805, swap 18->6 0.002686, swap 14->13 0.002771, swap 21->20 0.004723, swap 13->3 0.004757; final k=9 support [3,6,7,9,20,27,29,31,32] lmin 0.004756830 (seed_ctr 4829); coeffs 3:0.016627, 6:0.817840, 7:-0.458258, 9:0.082009, 20:0.260990, 27:0.024930, 29:0.033547, 31:-0.131509, 32:0.164250; verify grad 5.551e-11, full eigs 0, 0, 0.004757, 0.044093, 0.099763, 0.111269, 0.114046, 1.951181, 2.549970; Vpoly -0.011713723, Vtotal -0.261713723; growth [3.955e4, 4.066e4]; 4/4 bands HIT. fluid-t1500 (n64q_clean chunks 4901-5000, CHUNKS 5000, 21.7 min alone): H(1500)=-91.760977379; descent-continues band [-92.3,-90.8) HIT; easing-to-stall [-90.8,-89.8) MISS below by 0.96; turn up [-89.8,-88.3) MISS; re-accel [-93.8,-92.3) MISS above by 0.54; monotone descent, no extremum; crossed the old record -90.836397 (t=1443.29) at chunk 4921 t=1476.3; bins -0.029692, -0.045941, -0.045264, -0.035706, -0.041900, -0.032912, -0.026226, -0.035828, -0.042563; last-3 -0.047361; mean -0.038106; drop 414.33%, H/peak2 -3.1433; shells 4900/4950/5000: S1 -61.1397/-61.4910/-61.3944, S2 +1.9433/+1.3370/+0.8490, S3 -7.0132/-6.8139/-6.8715, S4 -13.3300/-13.1561/-12.9547, S5 -1.5786/-1.7435/-1.9240, S6 -0.9218/-0.8667/-0.8457, S30+ -6.0380/-5.8367/-5.7634, mid -2.5398/-2.6356/-2.8562; changes 4900->5000: S1 -0.255, S2 -1.094, S3 +0.142, S4 +0.375, S5 -0.345, S6 +0.076, S30+ +0.275, mid -0.316 (net -1.143); aux 1500: Z3w 0.997903003 HIT (+0.000036177), E 769.698459 HIT (gamma 7.6428e-7; first-15 7.4784e-7, second-15 7.8072e-7; dE -13.828), wall 0.5881 MISS low by 1e-4, d0 0.073467 HIT. fluid-s3ext34 (n64q_s3 chunks 1741-1780, 8.7 min alone): H(534)=-57.865280651; rebound-continues band [-58.0,-56.5) HIT; accelerating [-56.5,-55.0) MISS below by 1.37; easing [-59.0,-58.0) MISS above by 1.13; bins +0.182358, +0.165348, +0.122946; last-3 +0.139850; mean +0.154584; no extremum; drop 213.56%, H/crest2 -1.1356; aux 534: Z3w 0.995498266 MISS low by 1.7e-6 (+0.000066241), E 1528.220111 HIT (gamma 9.0907e-7; first-6 9.1600e-7, last-6 9.0214e-7; dE -25.909), wall 0.6124 HIT, d0ex 0.013867 HIT; backbone vs seed 1 at 528/534: dZ3 -0.00027/-0.00027, dE -3.50%/-3.57%, dwall +0.0344/+0.0349; shells 1740/1760/1780: S1 -25.6795/-25.7199/-25.8140, S2 +11.0091/+11.7746/+12.4393, S3 -29.0777/-28.4921/-27.9324, S4 -14.8907/-14.7489/-14.5961, S5 +2.7857/+2.8040/+2.7485, S6 +0.3502/+0.3183/+0.2475, S30+ -9.8483/-10.0144/-10.1476, mid +5.6310/+5.4144/+5.1895; changes 1740->1780: S1 -0.134, S2 +1.430, S3 +1.145, S4 +0.295, S5 -0.037, S6 -0.103, S30+ -0.299, mid -0.442 (net +1.855). Data: examples/z3_joint_cubic.rs, examples/z3_joint_cubic_fixture.txt, examples/z3_cubic_sparse.rs, results/z3_joint_cubic.csv, results/z3_cubic_sparse.csv, results/z3_hopf_ext1500.csv, results/z3_quench_periodic.csv (to chunk 5000), results/z3_seed3_hopf_rebound35.csv, results/z3_seed3_quench.csv.

## 2026-12-27 - Routes wave 41: a 10-term sparse cubic trace-ring potential has the joint CKM+lepton optimal orientation u_j as a strict local minimum (lmin7 0.011736; k=12 first hit 0.002016); the recorded Ts cubic landscape shows no deeper minimum and Ts as the dominant attractor (192/200 flows within 1e-4 of V(Ts), 8 unconverged at the cap, 0 deeper); seed-1 accelerates to H(1530)=-94.679 (re-acceleration band hit; drop 424%); seed-3 accelerates to H(546)=-54.730 (accelerating-rebound band hit; 207% of crest 2) (ADR-410)

Four pre-registered tasks, run strictly sequentially (joint-cubic-sparse 33.7 s; cubic-landscape 0.6 s; seed-1 alone 22.1 min; seed-3 alone 8.7 min). uni-z3-joint-cubic-sparse (new example examples/z3_joint_cubic_sparse.rs; results/z3_joint_cubic_sparse.csv 31 lines; 2 unit tests; 33.7 s): search k=5..11 best lmin7 <= 2.2e-8; k=12 best 0.002016032 at support [0,2,3,11,19,20,21,24,25,26,31,32]; reduction: drop 0 -> 0.004036, swap 2->7 -> 0.004268, drop 20 -> k=10 0.003274, swaps 3->13 0.003291, 11->27 0.003372, 21->20 0.004121, 25->9 0.004566, 19->6 0.005222, 24->0 0.005235, 26->10 0.011683, 0->4 0.011736; final support [4,6,7,9,10,13,20,27,31,32] k=10 lmin 0.011736256 (seed_ctr 5191); coeffs 4:0.001264, 6:0.652347, 7:-0.453638, 9:0.038996, 10:0.293752, 13:0.035829, 20:0.267411, 27:0.035043, 31:-0.299437, 32:0.342288; verify grad 5.551e-11, full eigs 0, 0, 0.011736, 0.030418, 0.053701, 0.334501, 0.337707, 1.755367, 2.252975; Vpoly -0.013064570, Vtotal -0.263064570; growth [3.959e4, 4.032e4]; 4/4 bands HIT. The numpy prototype found the sibling 10-term support with 16 instead of 4 (lmin 0.011735780). uni-z3-cubic-landscape (new example examples/z3_cubic_landscape.rs; results/z3_cubic_landscape.csv 18 lines; 1 unit test; 0.6 s): Vtotal(u0) -0.339469750, FD grad 1.241e-10; 200 xorshift flows (seed 0x5EED_2026_1242, 3000 steps, lr 0.05): 192 within 1e-4 of V0, 199 within 1e-3, 0 deeper, min V -0.339469750, max -0.337282814; 163 generator-dist <1e-3, 190 <1e-2; 8 outliers (starts 51,56,93,101,134,142,158,161) all still descending at the cap (gap 1.1e-3..6.7e-3); gap<1e-6: 3, gap>=1e-4: 32, gap>=1e-3: 10; 6/6 bands HIT; no deeper minimum of the ADR-406 quartic type appears in the recorded Ts cubic. fluid-t1530 (n64q_clean chunks 5001-5100, CHUNKS 5100, 22.1 min alone): H(1530)=-94.678549413; re-acceleration band [-95.2,-93.8) HIT; descent-continues [-93.8,-92.3) MISS below by 0.88; easing [-92.3,-91.2) MISS below by 2.38; bins -0.055525, -0.071861, -0.078840, -0.085786, -0.094188, -0.103848, -0.109754, -0.113156, -0.127959; last-3 -0.140125; mean -0.097252; monotone accelerating descent, no extremum; new all-time minimum; drop 424.33%, H/peak2 -3.2433; shells 5000/5050/5100: S1 -61.3944/-61.3595/-61.6665, S2 +0.8490/+0.2139/-0.6693, S3 -6.8715/-7.0778/-7.4570, S4 -12.9547/-12.8811/-12.8833, S5 -1.9240/-2.0205/-1.9892, S6 -0.8457/-0.8348/-0.8259, S30+ -5.7634/-5.8577/-5.9670, mid -2.8562/-3.0875/-3.2203; changes 5000->5100: S1 -0.272, S2 -1.518, S3 -0.585, S4 +0.071, S5 -0.065, S6 +0.020, S30+ -0.204, mid -0.364 (net -2.918); aux 1530: Z3w 0.997923833 HIT (+0.000020830), E 759.152747 HIT (gamma 6.0160e-7; first-15 6.4386e-7, second-15 5.5934e-7; dE -10.546), wall 0.5881 HIT, d0 0.074267 HIT. fluid-s3ext35 (n64q_s3 chunks 1781-1820, 8.7 min alone): H(546)=-54.729648342; accelerating-rebound band [-55.5,-54.0) HIT; rebound-continues [-56.8,-55.5) MISS above by 0.77; easing-rebound [-58.0,-56.8) MISS above by 2.07; bins +0.179635, +0.237404, +0.286261; last-3 +0.358922; mean +0.261303; monotone accelerating rebound; drop 207.40%, H/crest2 -1.0740; aux 546: Z3w 0.995570705 HIT (+0.000072439), E 1504.307549 HIT (gamma 8.6681e-7; first-6 8.7023e-7, last-6 8.6338e-7; dE -23.913), wall 0.6129 HIT, d0ex 0.013967 HIT (rising); backbone vs seed 1 at 540/546: dZ3 -0.00029/-0.00028, dE -3.60%/-3.68%, dwall +0.0353/+0.0356; shells 1780/1800/1820: S1 -25.8140/-25.7382/-25.4559, S2 +12.4393/+13.1546/+14.0299, S3 -27.9324/-27.2595/-26.5215, S4 -14.5961/-14.4436/-14.2785, S5 +2.7485/+2.6615/+2.6690, S6 +0.2475/+0.1423/+0.0550, S30+ -10.1476/-10.2119/-10.1924, mid +5.1895/+5.0523/+4.9649; changes 1780->1820: S1 +0.358, S2 +1.591, S3 +1.411, S4 +0.318, S5 -0.080, S6 -0.192, S30+ -0.045, mid -0.225 (net +3.137). Data: examples/z3_joint_cubic_sparse.rs, examples/z3_cubic_landscape.rs, results/z3_joint_cubic_sparse.csv, results/z3_cubic_landscape.csv, results/z3_hopf_ext1530.csv, results/z3_quench_periodic.csv (to chunk 5100), results/z3_seed3_hopf_rebound36.csv, results/z3_seed3_quench.csv.

## 2026-12-27 - Routes wave 42: the recorded 33-term joint u_j cubic is only locally minimized at u_j (168/200 flows reach deeper minima V=-1.005591 and -0.988971; u_j basin 32/200 still descending at the cap); both recorded sparse cubic potentials have deeper competing minima (9-term Ts: -0.472347, 101/200 flows; 10-term u_j: -0.508025, 98/200 flows); the 33-term Ts cubic (ADR-410) remains the only recorded cubic whose target is the global minimum; seed-1 accelerates to H(1560)=-98.424 (re-acceleration band hit; drop 437%); seed-3 accelerates to H(558)=-49.648 (accelerating-rebound band hit; 197% of crest 2) (ADR-411)

Four pre-registered tasks, run strictly sequentially (joint-landscape 0.5 s; sparse-landscape 0.6 s; seed-1 alone 22.2 min; seed-3 alone 8.7 min). uni-z3-joint-landscape (new example examples/z3_joint_landscape.rs; results/z3_joint_landscape.csv 25 lines; 1 unit test; 0.5 s): fixture norm_u 1.000000000000, norm_b 1.000000000000, V0=-0.320403775, grad 7.850e-11; 200 xorshift flows (seed 0x5EED_2026_1244, 3000 steps, lr 0.05): n(|V-V0|<1e-4)=32, n(|V-V0|<1e-3)=32, n_deeper=168, min V=-1.005591328, max -0.320399095; dist<1e-3 23, dist<1e-2 32; gap<1e-6 168, gap>=1e-4 3, gap>=1e-3 0; clusters -1.005591 n=104 (converged), -0.988971 n=64 (converged), -0.320404 n=32 (still descending at the cap); 6/6 bands HIT; u_j is local only (84% of starts go to minima ~3.1x deeper). uni-z3-sparse-landscape (new example examples/z3_sparse_landscape.rs; results/z3_sparse_landscape.csv 35 lines; 1 unit test; 0.6 s): reads the final,coeffs rows (rounded 6 decimals) and renormalises: ts9 terms 9, raw_norm 0.999999979582, V0 -0.261713676, grad 5.233e-7: n_lt_1e4 99, n_lt_1e3 99, n_deeper 101, min -0.472347491, max -0.261651150, dist<1e-3 2, dist<1e-2 8, gap<1e-6 101, gap>=1e-4 93, gap>=1e-3 4, clusters -0.472347 n=101 (converged) and -0.261690 n=99; uj10 terms 10, raw_norm 1.000000265296, V0 -0.263064576, grad 1.634e-7: n_lt_1e4 99, n_lt_1e3 102, n_deeper 98, min -0.508024601, max -0.262929140, dist<1e-3 0, dist<1e-2 53, gap<1e-6 98, gap>=1e-4 97, gap>=1e-3 4, clusters -0.508025 n=98 (converged) and -0.263053 n=102; 6/6 bands HIT; both sparse potentials have deeper minima at about half of random starts. fluid-t1560 (n64q_clean chunks 5101-5200, CHUNKS 5200, 22.2 min alone): H(1560)=-98.424321022; re-acceleration-continues band [-100.5,-97.5) HIT; easing [-97.5,-95.0) MISS below by 0.92; accelerating [-105.0,-100.5) MISS above by 2.08; bins -0.140787, -0.126709, -0.125859, -0.130337, -0.118272, -0.116710, -0.123941, -0.117257, -0.123759; last-3 -0.123082; mean -0.124859; monotone descent, no extremum; new all-time minimum; drop 437.16%, H/peak2 -3.3716; shells 5100/5150/5200: S1 -61.6665/-62.4966/-63.5291, S2 -0.6693/-1.3284/-1.5507, S3 -7.4570/-7.9444/-8.4532, S4 -12.8833/-12.7780/-12.7000, S5 -1.9892/-1.8893/-1.8265, S6 -0.8259/-0.8745/-0.9531, S30+ -5.9670/-5.9966/-6.0092, mid -3.2203/-3.3057/-3.4025; changes 5100->5200: S1 -1.863, S2 -0.881, S3 -0.996, S4 +0.183, S5 +0.163, S6 -0.127, S30+ -0.042, mid -0.182 (net -3.746); aux 1560: Z3w 0.997947000 HIT (+0.000023167), E 749.661798 HIT (gamma 5.5590e-7; first-15 5.6577e-7, second-15 5.4602e-7; dE -9.491), wall 0.5880 HIT, d0 0.075267 HIT (slope 3.33e-5/unit). fluid-s3ext36 (n64q_s3 chunks 1821-1860, 8.7 min alone): H(558)=-49.648327607; accelerating-rebound band [-50.0,-48.5) HIT; strong-rebound [-51.8,-50.0) MISS above by 0.352; very strong >-48.5 MISS below by 1.152; bins +0.402547, +0.433529, +0.440510; last-3 +0.421705; mean +0.423443; on the re-acceleration parent; drop 197.43%, H/crest2 -0.9743; aux 558: Z3w 0.995626697 MISS low by 3.3e-6 (+0.000055992), E 1481.344943 HIT (gamma 8.5871e-7; first-6 8.5033e-7, last-6 8.6709e-7; dE -22.963), wall 0.6135 HIT, d0ex 0.014067 HIT (rising); backbone vs seed 1 at 552/558: dZ3 -0.00029/-0.00029, dE -3.76%/-3.89%, dwall +0.0359/+0.0363; shells 1820/1840/1860: S1 -25.4559/-24.8930/-24.1837, S2 +14.0299/+14.9755/+15.9003, S3 -26.5215/-25.8836/-25.3863, S4 -14.2785/-13.9857/-13.6935, S5 +2.6690/+2.7192/+2.7523, S6 +0.0550/-0.0039/-0.0223, S30+ -10.1924/-10.0953/-9.9928, mid +4.9649/+4.9280/+4.9777; changes 1820->1860: S1 +1.272, S2 +1.870, S3 +1.135, S4 +0.585, S5 +0.083, S6 -0.077, S30+ +0.200, mid +0.013 (net +5.081). Data: examples/z3_joint_landscape.rs, examples/z3_sparse_landscape.rs, results/z3_joint_landscape.csv, results/z3_sparse_landscape.csv, results/z3_hopf_ext1560.csv, results/z3_quench_periodic.csv (to chunk 5200), results/z3_seed3_hopf_rebound37.csv, results/z3_seed3_quench.csv.

## 2026-12-27 - Routes wave 43: the ADR-411 lift cubic has the joint CKM+lepton orientation u_j as its global minimum in sampled flows (0 deeper / 600 flows; 430 within 1e-4 of V(u_j)=-0.401353, 73 at a shallow V=-0.382054 minimum); seed-1 eases to H(1590)=-101.374 (easing band hit; drop 447%); seed-3 rebound decelerates to H(570)=-44.893 (rebound-continues band hit; 188% of crest 2) (ADR-412)

Three pre-registered tasks, run strictly sequentially (joint-global 1.7 s; seed-1 alone 21.7 min; seed-3 alone 8.9 min). uni-z3-joint-global (new example examples/z3_joint_global.rs + fixture examples/z3_joint_global_coeffs.txt; results/z3_joint_global.csv 22 lines; 1 unit test; 1.7 s): fixture ||b||=1.000000000000, V0=-0.401352713, grad 1.923e-10, Hessian 0 negative / 2 zeros / 7 positive (min_pos 0.003036, max 4.021139); candidate from the ADR-411 iterative lift over the 26-dim cubic critical family at u_j (round 0: 2 reps -> deeper minima -1.441455, -1.016922; round 1: 4 reps, margins 1.467597, 0.662426, 1.114904, 0.709318); 600 xorshift flows (ITERS 3000, lr 0.05, seeds 0x5EED_2026_1244/0x1111/0x2222): n_lt_1e4 147/145/138, n_lt_1e3 179/174/173, n_deeper 0/0/0, min V -0.401352713/-0.401352712/-0.401352712, max V -0.382054107 (all), secondary cluster -0.382054 n=21/26/26; 430/600 within 1e-4 of V(u_j), 73/600 at -0.382054 (converged), 97/600 slow-descent stragglers near u_j; 5/5 bands HIT; first recorded cubic whose sampled-flow global minimum is the joint orientation u_j. fluid-t1590 (n64q_clean chunks 5201-5300, CHUNKS 5300, 21.7 min alone): H(1590)=-101.374102138; easing band [-101.5,-99.0) HIT; all other bands MISS (re-accel above by 0.126; accelerating above by 2.63; strong easing below by 2.37; turn below by 4.87; plunge above by 6.63); bins -0.124050, -0.124234, -0.122550, -0.117050, -0.114203, -0.096003, -0.078494, -0.081844, -0.067496; last-3 -0.050166; mean -0.098326; monotone descent that slows, no extrema, no zero crossings; every sample below the t=1560 record; new record; drop 130.566366 (447.26%), H/peak2 -3.4726; shells 5200/5250/5300: S1 -63.5291/-65.0476/-66.4161, S2 -1.5507/-1.5475/-1.5421, S3 -8.4532/-8.7063/-8.6445, S4 -12.7000/-12.6607/-12.5759, S5 -1.8265/-1.8289/-1.8415, S6 -0.9531/-1.0002/-0.9788, S30+ -6.0092/-5.9504/-5.7932, mid -3.4025/-3.4942/-3.5820; changes 5200->5300: S1 -2.887, S3 -0.191, S4 +0.124, S30+ +0.216, mid -0.180 (net -2.950); aux 1590: Z3w 0.997970105 HIT, E 740.227527 HIT (gamma 5.6668e-7), wall 0.5879 HIT, d0 0.076167 HIT; all four aux HIT. fluid-s3ext37 (n64q_s3 chunks 1861-1900, 8.9 min alone): H(570)=-44.893364248; rebound-continues band [-45.5,-43.8) HIT; all other bands MISS (accelerating below by 1.093; very strong below by 2.893; easing above by 0.607; turn down above by 2.107; plunge above by 5.107); bins +0.420839, +0.391582, +0.372520; last-3 +0.396180; mean +0.396247; monotone rise that decelerates, no extrema, no zero crossings; drop 95.850098 (188.10%), H/crest2 -0.8810; shells 1860/1880/1900: S1 -24.1837/-23.4579/-22.8029, S2 +15.9003/+16.7395/+17.4969, S3 -25.3863/-24.9889/-24.6694, S4 -13.6935/-13.4953/-13.2866, S5 +2.7523/+2.7738/+2.7861, S6 -0.0223/+0.0127/+0.0369, S30+ -9.9928/-9.8493/-9.6863, mid +4.9777/+5.0677/+5.2318; changes 1860->1900: S1 +1.381, S2 +1.597, S3 +0.717, S4 +0.407, S30+ +0.307, mid +0.254 (net +4.755); aux 570: Z3w 0.995688880 HIT, E 1458.441105 HIT (gamma 8.8345e-7; last-6 8.9079e-7 slightly above the 7.8-8.8e-7 guide), wall 0.6142 HIT, d0ex 0.014167 HIT; backbone vs seed 1 at 564/570: dZ3 -0.00029/-0.00027, dE -4.05%/-4.25%, dwall +0.0367/+0.0371, dd0 -0.03410/-0.03430.

## 2026-12-27 - Routes wave 44: the ADR-412 global cubic stays the global minimum at 10x flow budget (0 deeper / 1000 flows; 475 stragglers converge to u_j; the shallow -0.382054 minimum is a Z3-symmetric strict local minimum); sparse cubic potentials with u_j as global minimum exist at supports of 14, 15, 16 terms (recorded 9/10-term supports fail to lift); seed-1 reaches H(1620)=-103.865 (steady-descent band hit; drop 456%); seed-3 rebound decelerates to H(582)=-40.714 (rebound-continues band hit; 180% of crest 2) (ADR-413)

Four pre-registered tasks, run strictly sequentially (global-robust 24.5 s; sparse-lift 18.3 s; seed-1 alone 52.9 min; seed-3 alone 17 min). uni-z3-global-robust (new example examples/z3_global_robust.rs; results/z3_global_robust.csv 40 lines; 1 unit test; 24.5 s): short-budget baseline reproduces ADR-412 (147/145/138 within 1e-4, 0 deeper, stragglers 161/158/156); the 475 stragglers continued 27000 more steps all converge within 1e-4 of V0 (gap_max 2.331e-5/5.323e-5/4.467e-5; cont all n=475 within 1e-4, 0 deeper, min -0.401352713, max -0.401352180); fresh long-budget seeds f1 0x3333: 167/167/0 (stragglers 0; secondary cluster -0.382054 n=33) and f2 0x4444: 179/179/0 (stragglers 1; secondary n=21); all five long-budget seeds: 873/1000 within 1e-4, 127/1000 at -0.382054, 0 deeper; secondary point V=-0.382054107, gap 1.707e-9, mu -0.341976, x_spread 8.741e-17, hol_norm 3.970e-31, generators l1 -0.087676 l2 0.935348 l3 -0.788214 x=0 (Z3-symmetric/circulant, torus orbit collapses), tangent Hessian 8 positive (min 0.130149, max 2.702429); 5/5 bands HIT. uni-z3-sparse-lift (new example examples/z3_sparse_lift.rs + fixtures examples/z3_global_lift_reps.txt and examples/z3_sparse_global_coeffs.txt; results/z3_sparse_lift.csv 60 lines; 1 unit test; 18.3 s): G rank 7, K 33x26 (orth_dev 6.661e-16), global cubic margins reproduced 1.467597/0.662426/1.114904/0.709318; ts9 family dim 2, best lmin7 0.000000, n_pd 0; uj10 family dim 3, round 0 best lmin7 0.011755, n_pd 17593, best PD margin 0.091705, candidate flows n_deeper 116 (min -0.543293), 1 rep added, round 1 best PD margin -0.145888, n_ok 0, lift fails; survey n_pd_sup 0/0/0/1/2/2/1/4/2 for k=8..16 (12 of 2600); three sparse lift candidates verified: k14 V0 -0.522246003 Hessian 0/2/7 min_pos 0.005175 max 3.017947 margins 1.180671/1.181871/1.302068/1.227200 flows n_lt_1e4 183/181/182 n_deeper 0/0/0; k15 V0 -0.501897218 min_pos 0.009600 max 2.660171 margins 0.320426/0.266391/0.338029/0.901031 flows 195/194/193 n_deeper 0/0/0 (secondary -0.361684 n=5/6/7); k16 V0 -0.677477424 min_pos 0.003896 max 3.645744 margins 0.385341/0.412670/0.714934/0.935306 flows 164/163/161 n_deeper 0/0/0; 6/6 bands HIT. fluid-t1620 (n64q_clean chunks 5301-5400, CHUNKS 5400, 52.9 min alone): H(1620)=-103.864690370; steady-descent band [-105.0,-102.5) HIT; all other bands MISS (easing below by 1.365; accelerating above by 1.135; strong easing below by 3.865; turn below by 6.365; plunge above by 5.135); bins -0.051529, -0.060999, -0.061179, -0.070381, -0.085392, -0.096896, -0.100346, -0.098978, -0.106339; last-3 -0.103944; mean -0.083020; monotone descent that eases then re-steepens; new all-time minimum; drop 133.056954 (455.80%), H/peak2 -3.5580; shells 5300/5350/5400: S1 -66.4161/-68.0623/-69.8657, S2 -1.5421/-1.3808/-1.2949, S3 -8.6445/-8.6138/-8.6844, S4 -12.5759/-12.3071/-12.0499, S5 -1.8415/-1.7668/-1.7593, S6 -0.9788/-0.9507/-0.9277, S30+ -5.7932/-5.6158/-5.5451, mid -3.5820/-3.6524/-3.7376; changes 5300->5400: S1 -3.450, S2 +0.247, S3 -0.040, S4 +0.526, S5 +0.082, S6 +0.051, S30+ +0.248, mid -0.156 (net -2.4906); aux 1620: Z3w 0.997990785 HIT, E 730.959894 HIT (gamma 5.7093e-7), wall 0.5881 HIT, d0 0.076767 HIT; all four aux HIT. fluid-s3ext38 (n64q_s3 chunks 1901-1940, 17 min alone): H(582)=-40.714013572; rebound-continues band [-41.2,-39.4) HIT; all other bands MISS (accelerating below by 1.314; very strong below by 3.114; easing above by 0.486; turn down above by 2.286; plunge above by 5.086); bins +0.392348, +0.357559, +0.320848; last-3 +0.312779; mean +0.348279; monotone decelerating rise; drop 91.670748 (179.90%), H/crest2 -0.7990; shells 1900/1920/1940: S1 -22.8029/-21.9645/-21.1913, S2 +17.4969/+17.9683/+18.1783, S3 -24.6694/-24.2543/-23.8883, S4 -13.2866/-13.0842/-12.9002, S5 +2.7861/+2.8257/+2.8994, S6 +0.0369/+0.0393/+0.0333, S30+ -9.6863/-9.5591/-9.4714, mid +5.2318/+5.4036/+5.6263; changes 1900->1940: S1 +1.612, S2 +0.681, S3 +0.781, S4 +0.386, S5 +0.113, S6 -0.004, S30+ +0.215, mid +0.394 (net +4.179); aux 582: Z3w 0.995742979 HIT, E 1435.440704 HIT (gamma 9.1555e-7; last-6 9.3437e-7), wall 0.6151 HIT, d0ex 0.014267 HIT; backbone vs seed 1 at 576/582: dZ3 -0.00028/-0.000257, dE -4.45%/-4.68%, dwall +0.0374/+0.0379, dd0 -0.03430/-0.03450.

## 2026-12-27 - Routes wave 45: sparse cubic lifts at u_j exist down to support size 11 (six new candidates at k=11, 12, 13, 0 deeper / 600 flows each; survey finds no PD support at k=8..10); seed-1 eases to H(1650)=-105.234 with a local minimum at 1645.93 and a turn up (easing band hit; drop 460%); seed-3 rebound re-accelerates to H(594)=-36.550 (rebound-continues band hit; 172% of crest 2) (ADR-414)

Three pre-registered tasks, run strictly sequentially (min-support 102.3 s; seed-1 alone 22.3 min; seed-3 alone 9.1 min). uni-z3-min-support (new example examples/z3_min_support.rs + fixture examples/z3_min_support_coeffs.txt; results/z3_min_support.csv 101 lines; 1 unit test; 102.3 s): setup rank 7, kernel_dim 26, orth_dev 6.661e-16, global margins 1.467597/0.662426/1.114904/0.709318; survey (3000 supports per k, 512 dirs each, seed 0x5EED_2026_4508+k): k=8,9,10 n_pd_sup 0, n_pd_dirs 0, best_lmin 0.000000; k=11 n_pd_sup 8, n_pd_dirs 76, best_lmin 0.022187, best_margin_pd 0.276430; k=12 9, 113, 0.025487, 0.819754; k=13 33, 213, 0.020109, 0.915667; prototype (numpy, seed 31000+k): PD supports 0,0,0 / 4 / 17 / 20 for k=8..13, lifts on all 41 PD supports -> k11 1 GLOBAL (pi 0 r0), k12 3 GLOBAL (pi 7 r1, pi 14 r0, pi 16 r0), k13 2 GLOBAL (pi 3 r0, pi 12 r0), 33 no_pd_margin, 2 rounds_exhausted; six candidates verified (3 seeds x 200 flows, 0 deeper each): k11 V0 -0.761643307 min_pos 0.000108 max 4.452750 margins 0.550280/0.443431/0.889119/0.973405, n_lt_1e4 120/120/118 (competing min +0.088138 n=4/3/4); k12a V0 -0.492289272 min_pos 0.005361 max 2.607937 margins 0.501130/0.467609/0.851918/1.265336, n_lt_1e4 192/191/190; k12b V0 -0.716265292 min_pos 0.000529 max 4.146943 margins 0.615105/1.161762/0.816064/0.891394, n_lt_1e4 87/80/75 (competing min +0.047343); k12c V0 -0.606167499 min_pos 0.001857 max 2.963468 margins 0.420885/0.414577/0.882896/1.629227, n_lt_1e4 140/134/128; k13a V0 -0.570360981 min_pos 0.000714 max 2.859299 margins 0.597116/0.333517/1.036471/1.590608, n_lt_1e4 130/126/118; k13b V0 -0.504108812 min_pos 0.004051 max 2.663239 margins 1.363331/1.401860/1.359383/1.417958, n_lt_1e4 169/172/162; 6/6 bands HIT; minimum sparse support over sampled supports = 11 (no PD support in 9000 sampled supports at k=8..10; 12000 in prototype). fluid-t1650 (n64q_clean chunks 5401-5500, CHUNKS 5500, 22.3 min alone): H(1650)=-105.233896108; easing band [-105.5,-103.0) HIT; all other bands MISS (steady above by 0.266; accelerating above by 3.266; strong easing below by 2.234; turn below by 5.234; plunge above by 6.766); bins -0.095228, -0.087207, -0.085418, -0.075065, -0.060339, -0.032318, -0.011035, -0.003083, -0.000104; last-3 +0.003646; mean -0.045640; local minimum at chunk 5486 t=1645.8 H=-105.246527587 (quadratic refine t=1645.9315, H=-105.246553473), the new all-time record, then turn up; drop 134.426160 (460.49%), H/peak2 -3.6049; shells 5400/5450/5500: S1 -69.8657/-71.5987/-72.6952, S2 -1.2949/-1.1526/-0.8032, S3 -8.6844/-8.7844/-8.7571, S4 -12.0499/-11.6960/-11.3070, S5 -1.7593/-1.7865/-1.8023, S6 -0.9277/-0.8495/-0.7721, S30+ -5.5451/-5.5048/-5.4218, mid -3.7376/-3.7159/-3.6751; changes 5400->5500: S1 -2.830, S2 +0.492, S3 -0.073, S4 +0.743, S5 -0.043, S6 +0.156, S30+ +0.123, mid +0.063 (net -1.3692); aux 1650: Z3w 0.998005686 HIT, E 721.715348 HIT (gamma 5.8415e-7; first-15 5.6772e-7, second-15 6.0057e-7; dE -9.2445), wall 0.5889 MISS high by 0.0003, d0 0.077267 HIT; 3/4 aux HIT. fluid-s3ext39 (n64q_s3 chunks 1941-1980, 9.1 min alone): H(594)=-36.550096533; rebound-continues band [-38.0,-36.2) HIT; all other bands MISS (accelerating below by 0.350; very strong below by 2.150; easing above by 1.450; turn down above by 3.450; plunge above by 5.950); bins +0.324611, +0.333560, +0.351676; last-3 +0.382855; mean +0.346993; rebounded re-accelerates; drop 87.506831 (171.73%), H/crest2 -0.7173; shells 1940/1960/1980: S1 -21.1913/-20.2489/-19.0342, S2 +18.1783/+18.3647/+18.6675, S3 -23.8883/-23.6365/-23.3754, S4 -12.9002/-12.7390/-12.6085, S5 +2.8994/+3.0442/+3.1495, S6 +0.0333/+0.0343/+0.0063, S30+ -9.4714/-9.4082/-9.3868, mid +5.6263/+5.8440/+6.0315; changes 1940->1980: S1 +2.157, S2 +0.489, S3 +0.513, S4 +0.292, S5 +0.250, S6 -0.027, S30+ +0.085, mid +0.405 (net +4.1639); aux 594: Z3w 0.995828453 HIT, E 1411.811191 HIT (gamma 9.7165e-7; first-6 9.7674e-7, second-6 9.6656e-7; dE -23.6295), wall 0.6158 HIT, d0ex 0.014367 HIT; all four aux HIT; backbone vs seed 1 at 588/594: dZ3 -0.00024/-0.00022, dE -4.93%/-5.14%, dwall +0.0384/+0.0388, dd0 -0.03450/-0.03470.

## 2026-12-27 - Routes wave 46: sparse cubic lifts at the leptonic orientation Ts exist down to support size 10 (four candidates at 10, 11, 12, 13 terms, 0 deeper / 600 flows each; the recorded 9-term Ts support and the degenerate 9-term family do not lift); seed-1 turns up to H(1680)=-104.949 without a new record (flat-stall band hit); seed-3 rebound holds pace to H(606)=-31.890 (rebound-continues band hit; 163% of crest 2) (ADR-415)

Three pre-registered tasks, run strictly sequentially (Ts sparse lift 145.7 s; seed-1 alone 56.9 min; seed-3 alone 11.3 min). uni-z3-ts-sparse-lift (new example examples/z3_ts_sparse_lift.rs + fixtures examples/z3_ts_global_lift_reps.txt and examples/z3_ts_sparse_lift_coeffs.txt; results/z3_ts_sparse_lift.csv 81 lines; 1 unit test; 145.7 s): setup norm_u 1.000000000000, rank 7, kernel_dim 26, orth_dev 3.331e-16, norm_gb_ts 3.212e-12, norm_gb_ts9 5.233e-7; ts cubic v0 -0.339469750 lmin7 0.041852 max 2.331284; ts9 sparse terms 9 v0 -0.261713676 lmin7 0.004757 rep0_v -0.472347491; reps 23 (max_norm_dev 2.220e-16). Survey at Ts (xorshift seed 0x5EED_2026_4608+k; 3000 supports k<=13, 1000 k>=14, 512 dirs): k=8,9,10 n_pd_sup 0; k=11 n_pd_sup 1, n_pd_dirs 3, n_degen_pd 1, min_eff 10, best_lmin 0.004650, best_margin_pd -0.090392; k=12 10, 66, 7, 11, 0.018624, 0.019348; k=13 19, 144, 2, 12, 0.027366, 0.017697; k=14 6, 39, 2, 13, 0.027241, 0.024736; k=15 22, 147, 0, 15, 0.032893, 0.021713; k=16 37, 235, 4, 15, 0.027802, 0.018460. eff9 family S10 [5,7,13,19,21,26,27,28,31,32]: dim 3, eff 9, eff_support 7/13/19/21/26/27/28/31/32; n_pd 4122, best_lmin 0.002390, best_pd_margin -0.017233, best_any_margin 0.011865, nnz_pd 9. Candidates (effective supports 10/11/12/13; Hessian 0/2/7; 0 deeper in 600 flows each): ts10 V0 -0.750847514 min_pos 0.000515 max 4.338232 margins 0.000843/0.049030/1.004512 n_lt_1e4 65/59/53 (competing min +0.083146); ts11 V0 -0.773062396 min_pos 0.000678 max 4.434474 margins 0.001007/0.049612/0.956879 n_lt_1e4 67/59/59 (competing +0.116274); ts12 V0 -0.775323406 min_pos 0.000658 max 4.445472 margins 0.001005/0.046553/0.954980 n_lt_1e4 67/54/55 (competing +0.118662); ts13 V0 -0.352494284 min_pos 0.023262 max 2.351983 margins 0.025713/0.083577/1.044205 n_lt_1e4 195/192/197 (competing -0.289918); 6/6 bands HIT. fluid-t1680 (n64q_clean chunks 5501-5600, CHUNKS 5600, 56.9 min alone): H(1680)=-104.948797408; flat-stall band [-106.0,-104.5) HIT; all other bands MISS (descent resumes above by 1.051; rebound below by 0.449; strong rebound below by 3.949; very strong below by 6.949; plunge above by 4.051); not a new record (window min -105.232861749 at chunk 5501, 0.0137 above the all-time record -105.246553473); local max chunk 5518 t=1655.4 H=-105.216519313 (refine 1655.3334, -105.216516551); local min chunk 5532 t=1659.6 H=-105.223354725 (refine 1659.6103, -105.223354862); bins +0.004301, +0.000967, -0.002047, +0.002961, +0.005090, +0.009764, +0.013931, +0.016966, +0.023381; last-3 +0.021600; mean +0.009503; drop 134.141061 (459.51%), H/peak2 -3.5951; shells 5500/5550/5600: S1 -72.6952/-73.5743/-74.1815, S2 -0.8032/-0.4178/-0.0441, S3 -8.7571/-8.7460/-8.8182, S4 -11.3070/-10.7954/-10.2394, S5 -1.8023/-1.7940/-1.7597, S6 -0.7721/-0.7210/-0.7043, S30+ -5.4218/-5.4220/-5.3988, mid -3.6751/-3.7304/-3.8029; changes 5500->5600: S1 -1.486, S2 +0.759, S3 -0.061, S4 +1.068, S5 +0.043, S6 +0.068, S30+ +0.023, mid -0.128 (net +0.2851); aux 1680: Z3w 0.998030590 HIT, E 711.622730 HIT (gamma 6.5502e-7; first-15 6.2720e-7, second-15 6.8284e-7; dE -10.0926; last-3 7.0391e-7), wall 0.5895 HIT, d0 0.077867 HIT; 4/4 aux HIT. fluid-s3ext40 (n64q_s3 chunks 1981-2020, 11.3 min alone): H(606)=-31.890131155; rebound-continues band [-33.6,-31.8) HIT (by 0.090); all other bands MISS (accelerating below by 0.090; very strong below by 1.890; easing above by 1.710; stalling above by 3.610; plunge above by 5.610); bins +0.393313, +0.353637, +0.378636; last-3 +0.428772; mean +0.388330; drop 82.846865 (162.58%), H/crest2 -0.6258; shells 1980/2000/2020: S1 -19.0342/-17.7542/-16.5062, S2 +18.6675/+19.0145/+19.5607, S3 -23.3754/-22.9572/-22.4974, S4 -12.6085/-12.5649/-12.5787, S5 +3.1495/+3.2410/+3.3765, S6 +0.0063/-0.0321/-0.0669, S30+ -9.3868/-9.3445/-9.2963, mid +6.0315/+6.1040/+6.1181; changes 1980->2020: S1 +2.528, S2 +0.893, S3 +0.878, S4 +0.030, S5 +0.227, S6 -0.073, S30+ +0.090, mid +0.087 (net +4.6600); aux 606: Z3w 0.995910665 HIT, E 1390.227311 HIT (gamma 9.1640e-7; dE -21.5839), wall 0.6166 HIT, d0ex 0.014467 HIT; 4/4 aux HIT; backbone vs seed 1 at 600/606: dZ3 -0.00021/-0.00020, dE -5.30%/-5.46%, dwall +0.0392/+0.0395, dd0 -0.03470/-0.03480.

## 2026-12-28 - Routes wave 47: u_j keeps a minimum sparse lift of 11 terms under effective-support bookkeeping (no degenerate PD supports at u_j; the first 10-term PD support exists but does not lift); seed-1 resumes its descent to H(1710)=-106.917 (descent-resumes band hit; new all-time record; drop 466%); seed-3 rebound accelerates to H(618)=-25.394 (accelerating-rebound band hit; 150% of crest 2) (ADR-416)

Three pre-registered tasks, run strictly sequentially (u_j survey 117.3 s; seed-1 alone 23.4 min; seed-3 alone 8.9 min). uni-z3-uj-survey-eff (new example examples/z3_uj_survey_eff.rs + fixtures examples/z3_uj_k10_coeffs.txt and examples/z3_uj_k10_reps6.txt; results/z3_uj_survey_eff.csv 41 lines; 1 unit test; 117.3 s): setup rank 7, kernel_dim 26, orth_dev 6.661e-16, global margins 1.467597/0.662426/1.114904/0.709318, reps 6 (max norm dev 2.220e-16). Survey at u_j (xorshift seed 0x5EED_2026_4708+k; 3000 supports k<=13, 1000 k>=14, 512 dirs): k=8,9 n_pd_sup 0, best_lmin 0.000000; k=10 n_pd_sup 0, best_lmin 0.000014; k=11 n_pd_sup 3, n_pd_dirs 23, n_degen_pd 0, min_eff 11, best_lmin 0.010113, best_margin_pd 0.038592; k=12 10, 111, 0, 12, 0.021802, 0.525691; k=13 23, 168, 0, 13, 0.023490, 0.884195; k=14 17, 84, 0, 14, 0.013056, 0.443016; k=15 27, 129, 0, 15, 0.018434, 0.495714; k=16 39, 164, 0, 16, 0.020100, 1.088931. Fresh numpy survey (rng 41010, 3000 supports at k=10): 1 PD support UJ10 [7,9,14,16,19,20,29,30,31,32], non-degenerate, dim 3, best lmin7 0.002504 (first at k=10; 6800 earlier k=10 supports had none). UJ10 Rust scan4 (seed 0x5EED_2026_4710, 200000 dirs): dim 3, eff 10, n_pd 4414, n_ok 46, best_lmin 0.002757, best_pd_margin 0.001485, best_any_margin 0.099512, nnz_pd 10. Candidate uj10: terms 10, norm_gb 2.613e-12, v0 -0.265432113, hessian 0/2/7 min_pos 0.000393 max 2.581433, margins4 min 0.001604 mean 0.071829 max 0.152593, margins6 min -0.988641 (m4 -0.988641, m5 -0.302359); flows s1 22/86/114 n_deeper (min -1.254073529, clusters -1.254074 n=87, -0.567791 n=27, near-u_j 86), s2 16/78/121 (92/29/79), s3 15/78/120 (84/36/80); scan6 (seed 0x5EED_2026_4711): n_pd 4425, n_ok 0, best_lmin 0.002757, best_pd_margin -0.740409, best_any_margin -0.002053; 6/6 bands HIT. fluid-t1710 (n64q_clean chunks 5601-5700, CHUNKS 5700, 23.4 min alone): H(1710)=-106.917396006; descent-resumes band [-108.0,-106.0) HIT; all other bands MISS (stall below by 0.917; rebound continues below by 2.417; accelerating rebound below by 3.917; strong rebound below by 6.417; very strong below by 9.917; plunge above by 1.083); local max chunk 5606 t=1681.8 H=-104.931195413 (refine 1681.6939, -104.931132879); bins -0.000281, -0.033325, -0.065151, -0.084246, -0.083343, -0.089018, -0.081950, -0.078418, -0.079723; last-3 -0.070384; mean -0.065620; new all-time record by 1.671 over -105.246553473; drop 136.109660 (466.25%), H/peak2 -3.6625; shells 5600/5650/5700: S1 -74.1815/-75.4701/-76.9191, S2 -0.0441/+0.5502/+0.9771, S3 -8.8182/-8.9933/-9.0863, S4 -10.2394/-9.9560/-9.8606, S5 -1.7597/-1.8418/-1.9939, S6 -0.7043/-0.7427/-0.7654, S30+ -5.3988/-5.3847/-5.3770, mid -3.8029/-3.8784/-3.8921; changes 5600->5700: S1 -2.738, S2 +1.021, S3 -0.268, S4 +0.379, S5 -0.234, S6 -0.061, S30+ +0.022, mid -0.089 (net -1.9686); aux 1710: Z3w 0.998049764 HIT, E 701.418114 HIT (gamma 6.8148e-7; first-15 7.2231e-7, second-15 6.4066e-7; dE -10.2046; last-3 6.4075e-7), wall 0.5902 HIT, d0 0.078267 HIT; 4/4 aux HIT. fluid-s3ext41 (n64q_s3 chunks 2021-2060, 8.9 min alone): H(618)=-25.393584190; accelerating-rebound band [-26.0,-24.0) HIT; all other bands MISS (rebound continues below by 0.606; strong rebound above by 1.394; very strong above by 3.894; easing above by 4.406; stalling above by 7.106; plunge above by 7.106); bins +0.454101, +0.530458, +0.598823; last-3 +0.598927; mean +0.541379; drop 76.350318 (149.83%), H/crest2 -0.4983; shells 2020/2040/2060: S1 -16.5062/-15.2720/-13.8456, S2 +19.5607/+20.3275/+21.2812, S3 -22.4974/-21.9131/-21.1331, S4 -12.5787/-12.4878/-12.2804, S5 +3.3765/+3.5874/+3.8116, S6 -0.0669/-0.0804/-0.0614, S30+ -9.2963/-9.2856/-9.2841, mid +6.1181/+6.1484/+6.1182; changes 2020->2060: S1 +2.661, S2 +1.720, S3 +1.364, S4 +0.298, S5 +0.435, S6 +0.006, S30+ +0.012, mid +0.000 (net +6.4965); aux 618: Z3w 0.995970257 HIT, E 1370.488909 HIT (gamma 8.6332e-7; first-6 8.8165e-7, second-6 8.4498e-7; dE -19.7384), wall 0.6174 HIT, d0ex 0.014567 HIT; 4/4 aux HIT; backbone vs seed 1 at 612/618: dZ3 -0.00019/-0.00019, dE -5.59%/-5.69%, dwall +0.0400/+0.0403, dd0 -0.03480/-0.03490.

## 2026-12-28 - Routes wave 48: the recorded sparse lifts reduce by one term (41 one-term reductions at u_j and Ts, 6 reaching the minimum sizes 11 and 10; prototype); the two smallest lifts (u_j k11, Ts ts10) are one-term irreducible (no PD direction in any of their 21 drop supports); seed-1 eases to a local minimum at t=1726.62 (H=-107.461, new record) and turns up to H(1740)=-107.051 (easing band hit; drop 467%); seed-3 rebound holds pace to H(630)=-18.743 (rebound-continues band hit; 137% of crest 2) (ADR-417)

Three pre-registered tasks, run strictly sequentially (drop-reduce 44.1 s; seed-1 alone 21.7 min; seed-3 alone 8.7 min). uni-z3-drop-reduce (new example examples/z3_drop_reduce.rs + fixture examples/z3_drop_candidates.txt; results/z3_drop_reduce.csv 419 lines; 1 unit test; 44.1 s): setup u_j and Ts kernels rank 7, kernel_dim 26 (orth_dev 6.661e-16 / 3.331e-16), reps 4 / 23, u_j cubics v_fix -0.320403775 v_global -0.401352713 lmin7 0.003036 margins 0.662426..1.467597; 13 recorded lifts loaded (sizes 11..16 u_j, 10..13 Ts; ||b||=1; ||G b|| 2.2e-11..3.3e-11 / 3.1e-12..1.5e-11). Drop scan (xorshift seed 0x5EED_2026_4800+1000 li+di, 8192 dirs per drop support, 164 drop supports): summary n_drops/n_pd_drops/n_ok_drops/best PD margin: u_j k11 11/0/0/none; k12a 12/4/4/0.597994; k12b 12/3/3/0.596044; k12c 12/2/2/0.417567; k13a 13/5/5/0.334974; k13b 13/6/6/1.292317; k14 14/8/8/1.105260; k15 15/11/8/0.420315; k16 16/10/9/0.549939; Ts ts10 10/0/0/none; ts11 11/3/3/0.024999; ts12 12/5/4/0.008267; ts13 13/3/3/0.024957. All 21 drop supports of u_j k11 and Ts ts10: dim 3, n_pd 0, best_lmin 0.000000 (unrestricted margins reach +0.4447 / +0.0254). Prototype (100000 dirs per drop; 200000-dir lift rounds; flow seeds 0x5EED_2026_1244 u_j / 0x5EED_2026_1250 Ts): 41 of 164 drops lift globally: u_j k12a d18; k12b d18; k12c d25, d28; k13a d4, d9, d22, d25; k13b d1, d2, d7, d12; k14 d2, d3, d8, d11, d13, d21, d30; k15 d4, d18, d23, d26, d27, d30; k16 d4, d5, d17, d21, d24, d26, d27, d29; Ts ts11 d9, d28; ts12 d1, d13, d20; ts13 d12, d17, d23 (33 + 8); 2 ts13 drops share an 11-term effective support [1,2,3,9,12,19,21,29,30,31,32] (degenerate nominal 12); effective sizes u_j 11 (4), 12 (8), 13 (7), 14 (6), 15 (8); Ts 10 (2), 11 (5), 12 (1); non-lifting drops: 103 no PD in 100000, 5 PD without positive margin, 12 out of candidates after 1-2 rounds, 3 exhausted 4 rounds. 41 candidates verified (||b||=1, ||G b|| 1.446e-12..3.255e-11 u_j and 1.761e-12..9.46e-12 Ts, Hessian 0/2/7, lmin7 0.000179..0.021004, max 2.158367..4.825669, margins 0.004023..3.365831, s1 flows n_deeper 0 for all 41, n_lt_1e4 40..200). Six minimum-size reductions (3 seeds x 200 flows, 0 deeper each): u_j k12a_d18 V0 -0.409564966 lmin7 0.000368 max 2.370781 margins 0.626769/0.768768/0.946964 n_lt_1e4 161/152/153; k12b_d18 V0 -0.715669838 lmin7 0.001620 max 4.143897 margins 0.616990/0.882881/1.203011 n_lt_1e4 96/74/86 max_v +0.047132777 (competing min 6/3/5); k12c_d25 V0 -0.598096855 lmin7 0.001392 max 2.944189 margins 0.418927/0.824460/1.576426 n_lt_1e4 88/66/83; k12c_d28 V0 -0.604419701 lmin7 0.000503 max 2.959606 margins 0.419352/0.827707/1.605542 n_lt_1e4 91/83/80; Ts ts11_d9 V0 -0.328143309 lmin7 0.001867 max 2.262508 margins 0.024684/0.049458/0.384177 n_lt_1e4 200/200/200; ts11_d28 V0 -0.300203158 lmin7 0.003422 max 2.161939 margins 0.025377/0.050204/0.428866 n_lt_1e4 200/200/200; 6/6 bands HIT. fluid-t1740 (n64q_clean chunks 5701-5800, CHUNKS 5800, 21.7 min alone): H(1740)=-107.051495540; easing band [-108.5,-106.5) HIT; all other bands MISS (accelerating above by 3.949; steady above by 1.449; strong easing below by 0.552; turn below by 3.052; plunge above by 7.949); local min chunk 5755 t=1726.5 H=-107.460777766 (refine 1726.6160, -107.460823771), new all-time record by 0.543; bins -0.056957, -0.048109, -0.035549, -0.019081, -0.013279, +0.001598, +0.020511, +0.028969, +0.040627; last-3 +0.047390; mean -0.004470; every sample below the old record -106.917396006 (max -106.936235852); drop 136.243760 (466.71%), H/peak2 -3.6671; shells 5700/5750/5800: S1 -76.9191/-78.2441/-78.8915, S2 +0.9771/+1.5748/+2.3884, S3 -9.0863/-9.1439/-9.2340, S4 -9.8606/-9.6141/-9.2525, S5 -1.9939/-2.1707/-2.2998, S6 -0.7654/-0.7226/-0.6890, S30+ -5.3770/-5.3087/-5.3335, mid -3.8921/-3.8231/-3.7397; changes 5700->5800: S1 -1.972, S2 +1.411, S3 -0.148, S4 +0.608, S5 -0.306, S6 +0.076, S30+ +0.044, mid +0.152 (net -0.1341); aux 1740: Z3w 0.998080993 HIT, E 691.125398 HIT (gamma 7.0777e-7; first-15 6.9065e-7, second-15 7.2489e-7; dE -10.2927; last-3 6.9337e-7), wall 0.5912 HIT, d0 0.078767 HIT; 4/4 aux HIT. fluid-s3ext42 (n64q_s3 chunks 2061-2100, 8.7 min alone): H(630)=-18.743361899; rebound-continues band [-20.4,-18.4) HIT; all other bands MISS (accelerating below by 0.343; strong below by 2.243; very strong below by 4.743; easing above by 1.657; stalling above by 3.857; plunge above by 6.757); bins +0.571667, +0.537878, +0.545028; last-3 +0.559293; mean +0.554185; drop 69.700096 (136.78%), H/crest2 -0.3678; shells 2060/2080/2100: S1 -13.8456/-12.2864/-10.7749, S2 +21.2812/+22.1653/+23.0286, S3 -21.1331/-20.3999/-19.5865, S4 -12.2804/-12.1234/-11.9927, S5 +3.8116/+3.9322/+4.0383, S6 -0.0614/-0.0314/+0.0072, S30+ -9.2841/-9.3272/-9.3552, mid +6.1182/+6.0217/+5.8919; changes 2060->2100: S1 +3.071, S2 +1.747, S3 +1.547, S4 +0.288, S5 +0.227, S6 +0.069, S30+ -0.071, mid -0.226 (net +6.6502); aux 630: Z3w 0.996032962 HIT, E 1351.648785 HIT (gamma 8.4755e-7; first-6 8.3483e-7, second-6 8.6026e-7; dE -18.8401), wall 0.6183 HIT, d0ex 0.014667 HIT; 4/4 aux HIT; backbone vs seed 1 at 624/630: dZ3 -0.00018/-0.000167, dE -5.77%/-5.86%, dwall +0.0406/+0.0411, dd0 -0.03480/-0.03480.

## 2026-12-28 - Routes wave 49: the reduction lattice continues (140 second-generation reductions, 24 at the minimum sizes; prototype); the four 11-term u_j reductions are one-term irreducible and two new 9-term PD families at Ts do not lift (minimum stays 11 / 10); seed-1 rebound accelerates to H(1770)=-104.073 (accelerating-rebound band hit; drop 457%); seed-3 rebound decelerates to H(642)=-12.871 (rebound-continues band hit; 125% of crest 2) (ADR-418)

Three pre-registered tasks, run strictly sequentially (drop2 110.2 s; seed-1 alone 38.7 min; seed-3 alone 9.1 min). uni-z3-drop2 (new example examples/z3_drop2.rs + fixture examples/z3_drop2_candidates.txt; results/z3_drop2.csv 899 lines; 1 unit test; 110.2 s): setup u_j/Ts kernels rank 7, kernel_dim 26 (orth_dev 6.661e-16/3.331e-16), reps 4/23, u_j cubics v_fix -0.320403775 v_global -0.401352713 lmin7 0.003036 margins 0.662426..1.467597; 41 first-gen reductions loaded; 6 minimum-size: uj k12a_d18, k12b_d18, k12c_d25, k12c_d28 (11 terms), ts ts11_d9, ts11_d28 (10 terms). Min6 drop scan (8192 dirs per drop support, seed 0x5EED_2026_4900+100 ci+di; 64 drops): all 44 uj drops dim 3, n_pd 0, best_lmin 0.000000 (unrestricted margins 0.166..0.767); 18 ts drops n_pd 0; ts11_d9 drop 2 (9-term support [3,6,7,21,28,29,30,31,32]): dim 3, n_pd 78, best_lmin 0.001729, best_pd_margin 0.003654, n_ok 78, best_any 0.020857; ts11_d28 drop 2 ([3,6,7,9,21,29,30,31,32]): dim 3, n_pd 146, best_lmin 0.002760, best_pd_margin 0.005329, n_ok 146, best_any 0.020167. Prototype (100000 dirs per drop, seed 130000+100 ci+di; 522 drops of the 41 first-gen reductions: u_j 435, Ts 87): 140 GLOBAL, 323 no PD, 20 PD without positive margin, 34 no PD+margin, 5 rounds_exhausted (uj k15_d4 drops 18, 27, 29; ts ts12_d1 drop 3, ts12_d20 drop 3); Ts 9-term PD drops 953/100000 (margin 0.003689) and 1542/100000 (0.005504) fail to lift at round 1. 140 second-gen: u_j effective sizes 11 (16), 12 (28), 13 (29), 14 (59); Ts 10 (8). Verification: ||G b|| 1.348e-12..3.373e-11, Hessian 0/2/7, lmin7 0.000101..0.016613, max 1.844847..5.193211, margins 0.003056..2.367751, s1 flows 0 deeper for all 140 (n_lt_1e4 12..200); 24 minimum-size candidates 3 seeds x 200 flows, 0 deeper each (weakest k13b_d12_d2 V0 -0.252645939 n_lt_1e4 12/10/6; k13b_d2_d12 V0 -0.252251737 21/16/15; Ts ts13_d12_d17 V0 -0.312981055 200/200/200; deepest u_j 11-term k13a_d4_d9 V0 -0.590552753); 6/6 bands HIT. fluid-t1770 (n64q_clean chunks 5801-5900, CHUNKS 5900, 38.7 min alone): H(1770)=-104.072507082; accelerating-rebound band [-104.5,-101.5) HIT; all other bands MISS (descent resumes above by 3.43; stall above by 1.93; rebound continues above by 0.43; strong rebound below by 2.57; very strong below by 6.57; plunge above by 5.43); bins +0.053712, +0.065582, +0.076154, +0.088868, +0.105885, +0.111601, +0.120672, +0.120200, +0.126708; last-3 +0.132174; mean +0.099300; no extrema; no new record (window min -107.036513932 at chunk 5801, 0.424 above -107.460823771); drop 133.264771 (456.51%), H/peak2 -3.5651; shells 5800/5850/5900: S1 -78.8915/-78.9586/-78.5555, S2 +2.3884/+3.8278/+5.7591, S3 -9.2340/-9.7237/-10.6888, S4 -9.2525/-8.8838/-8.6410, S5 -2.2998/-2.2957/-2.2012, S6 -0.6890/-0.7108/-0.7227, S30+ -5.3335/-5.4750/-5.5010, mid -3.7397/-3.6785/-3.5214; changes 5800->5900: S1 +0.336, S2 +3.371, S3 -1.455, S4 +0.612, S5 +0.099, S6 -0.034, S30+ -0.168, mid +0.218 (net +2.9790); aux 1770: Z3w 0.998109810 HIT, E 681.689242 HIT (gamma 6.6762e-7; first-15 6.4299e-7, second-15 6.9225e-7; dE -9.4362; last-3 7.3039e-7), wall 0.5920 HIT, d0 0.079167 HIT; 4/4 aux HIT. fluid-s3ext43 (n64q_s3 chunks 2101-2140, 9.1 min alone): H(642)=-12.870696740; rebound-continues band [-12.9,-11.1) HIT (by 0.029 above the easing edge); all other bands MISS (accelerating below by 1.77; strong below by 3.87; very strong below by 6.87; easing above by 0.029; stalling above by 2.23; plunge above by 5.23); bins +0.544148, +0.493313, +0.469783; last-3 +0.440361; mean +0.489389; drop 63.827431 (125.26%), H/crest2 -0.2526; shells 2100/2120/2140: S1 -10.7749/-9.3633/-8.1038, S2 +23.0286/+23.7543/+24.2899, S3 -19.5865/-18.6704/-17.7599, S4 -11.9927/-11.8036/-11.5663, S5 +4.0383/+4.1358/+4.1434, S6 +0.0072/+0.0678/+0.1758, S30+ -9.3552/-9.4527/-9.5649, mid +5.8919/+5.7259/+5.5151; changes 2100->2140: S1 +2.671, S2 +1.261, S3 +1.827, S4 +0.426, S5 +0.105, S6 +0.169, S30+ -0.210, mid -0.377 (net +5.8727); aux 642: Z3w 0.996084820 HIT, E 1334.222262 HIT (gamma 8.0526e-7; first-6 8.2301e-7, second-6 7.8752e-7; dE -17.4265), wall 0.6195 HIT, d0ex 0.014667 HIT (flat); 4/4 aux HIT; backbone vs seed 1 at 636/642: dZ3 -0.00015/-0.00015, dE -5.92%/-5.96%, dwall +0.0418/+0.0424, dd0 -0.03490/-0.03490.

## 2026-12-28 - Routes wave 50: the third-generation drop scan lifts nothing (0 of 256 drops of the 24 minimum-size second-generation reductions; five new 10-term PD supports at u_j from the k13a family all fail at round 1; the six k13b u_j reductions are one-term irreducible and the eight Ts reductions have no PD drop; minimum stays 11 / 10); seed-1 rebound decelerates to H(1800)=-101.710 (rebound-continues band hit; drop 448%); seed-3 rebound holds pace to H(654)=-7.466 (rebound-continues band hit; 115% of crest 2; E misses low) (ADR-419)

Three pre-registered tasks, run strictly sequentially (drop3 79.0 s; seed-1 alone 41.8 min; seed-3 alone 18.5 min). uni-z3-drop3 (new example examples/z3_drop3.rs; results/z3_drop3.csv 295 lines; 1 unit test; 79.0 s): setup u_j/Ts kernels rank 7, kernel_dim 26 (orth_dev 6.661e-16/3.331e-16), reps 4/23, u_j cubics v_fix -0.320403775 v_global -0.401352713 lmin7 0.003036 margins 0.662426..1.467597; 140 second-gen reductions loaded; 24 minimum-size selected (16 u_j 11-term, 8 Ts 10-term; 8 distinct u_j supports, 3 Ts supports); drop scan (8192 dirs per drop support, seed 0x5EED_2026_4A00+100 ii+di; 256 drops = 176 u_j + 80 Ts): totals n=256, n_pd_drops=10, n_ok_drops=10, n_pd_supports=5; the 10 PD drops are all u_j drop 2 of the ten k13a_* reductions (dim 3; n_pd 33..679; best_lmin 0.000426..0.002970; best PD margins 0.075008..0.147827; best unrestricted 0.139239..0.147827), giving five distinct 10-term supports 3/7/8/19/22/25/26/27/31/32, 3/7/8/9/19/22/26/27/31/32, 3/4/7/8/19/25/26/27/31/32, 3/4/7/8/19/22/26/27/31/32, 3/4/7/8/9/19/26/27/31/32; the other 246 drops (166 u_j, 80 Ts) dim 3, n_pd 0, best_lmin 0.000000 (all 66 drops of the six k13b_* u_j reductions and all 80 drops of the eight Ts reductions included); prototype (100000 dirs per drop, seed 230000+100 ci+di): 0 GLOBAL lifts of 256, same 10 PD drops all failing at round 1 (n_pd 473..7953, best PD margins 0.074938..0.147832); 6/6 bands HIT. fluid-t1800 (n64q_clean chunks 5901-6000, CHUNKS 6000, 41.8 min alone): H(1800)=-101.709762071; rebound-continues band [-103.5,-101.0) HIT; all other bands MISS (accelerating below by 0.710; strong below by 3.210; very strong below by 6.710; easing above by 1.790; turn down above by 4.290; plunge above by 7.290); bins +0.134415, +0.137498, +0.121997, +0.100172, +0.081614, +0.063903, +0.054668, +0.040206, +0.020468; last-3 +0.021466; mean +0.078758; no extrema; no new record (window min -104.033793764 at chunk 5901, 3.427 above -107.460823771); drop 130.902026 (448.41%), H/peak2 -3.4841; shells 5900/5950/6000: S1 -78.5555/-78.0314/-77.7685, S2 +5.7591/+7.4024/+7.9350, S3 -10.6888/-11.6332/-12.1571, S4 -8.6410/-8.4195/-8.2107, S5 -2.2012/-2.1347/-2.0801, S6 -0.7227/-0.6855/-0.6537, S30+ -5.5010/-5.4227/-5.3236, mid -3.5214/-3.4041/-3.4510; changes 5900->6000: S1 +0.787, S2 +2.176, S3 -1.468, S4 +0.430, S5 +0.121, S6 +0.069, S30+ +0.177, mid +0.070 (net +2.3627); aux 1800: Z3w 0.998126109 HIT, E 673.228 HIT (gamma 6.1456e-7; first-15 6.9252e-7, second-15 5.3660e-7; dE -8.4612; last-3 5.3556e-7), wall 0.5928 HIT, d0 0.079567 HIT; 4/4 aux HIT. fluid-s3ext44 (n64q_s3 chunks 2141-2180, 18.5 min alone): H(654)=-7.465960128; rebound-continues band [-8.9,-7.1) HIT; all other bands MISS (accelerating below by 0.366; strong below by 2.166; very strong below by 4.966; easing above by 1.434; stalling above by 3.234; plunge above by 6.234); bins +0.449840, +0.474994, +0.452184; last-3 +0.424226; mean +0.450395; drop 58.422694 (114.65%), H/crest2 -0.1465; shells 2140/2160/2180: S1 -8.1038/-6.8988/-5.6667, S2 +24.2899/+24.8332/+25.3035, S3 -17.7599/-16.7324/-15.7419, S4 -11.5663/-11.3368/-11.1353, S5 +4.1434/+4.0847/+3.9687, S6 +0.1758/+0.2495/+0.3043, S30+ -9.5649/-9.6008/-9.5875, mid +5.5151/+5.2943/+5.0889; changes 2140->2180: S1 +2.437, S2 +1.014, S3 +2.018, S4 +0.431, S5 -0.175, S6 +0.129, S30+ -0.023, mid -0.426 (net +5.4047); aux 654: Z3w 0.996141819 HIT, E 1317.639003 MISS low by 0.361 (gamma 7.8608e-7; first-6 7.7654e-7, second-6 7.9561e-7; dE -16.5833), wall 0.6205 HIT, d0ex 0.014767 HIT; 3/4 aux HIT; backbone vs seed 1 at 648/654: dZ3 -0.000145/-0.000138, dE -5.99%/-6.02%, dwall +0.0428/+0.0434, dd0 -0.03480/-0.03480.

## 2026-12-29 - Routes wave 51: no candidate-choice lift at the positive-definite frontier (all 96 candidates of the 8 frontier families with candidates have 114..188 deeper endpoints of 200; 23 of 24 control candidates clean; ts9 and eff9 have no PD positive-margin direction; minimum stays 11 / 10); seed-1 rebound re-accelerates to H(1830)=-100.300 (rebound-continues band hit; drop 444%); seed-3 rebound decelerates to H(666)=-3.158 (rebound-continues band hit; 106% of crest 2) (ADR-420)

Three pre-registered tasks, run strictly sequentially (frontier-flow record run 68.2 s, trial 96.5 s, identical stdout; seed-1 alone 22.9 min; seed-3 alone 9.1 min). uni-z3-frontier-flow (new example examples/z3_frontier_flow.rs; new fixtures examples/z3_frontier_families.txt and examples/z3_frontier_coeffs.txt; results/z3_frontier_flow.csv 275 lines; 1 unit test; 68.2 s): setup u_j/Ts kernels rank 7, kernel_dim 26 (orth_dev 6.661e-16/3.331e-16), reps 4/23, u_j cubics v_fix -0.320403775 v_global -0.401352713 lmin7 0.003036 margins 0.662426..1.467597; 12 families (6 u_j 10-term uj10, uj10a..e; 4 Ts 9-term ts9, eff9, ts9a, ts9b; controls ctl_k11 k=11 and ctl_ts10 k=10), frontier dims 3, controls dim 4; 120 candidates (10 families x 12: 6 top + 6 quantile; ts9 and eff9 n_ok=0: 200000 dirs, best PD margins -0.005650/-0.017881) from 200000 Gaussian directions per family (seed 300000+family index; lambda_min7>1e-4, margin>0); per-family candidate ranges (margin, lmin7, v0): uj10 0.000104..0.001491, 0.000177..0.002691, -0.265444..-0.264372; uj10a 0.070875..0.147827, 0.000101..0.000426, -0.257906..-0.251901; uj10b 0.066611..0.146951, 0.000113..0.001946, -0.257926..-0.251707; uj10c 0.067204..0.146950, 0.000120..0.002497, -0.257919..-0.251827; uj10d 0.009181..0.077666, 0.000100..0.002021, -0.257582..-0.255869; uj10e 0.010850..0.088868, 0.000113..0.002083, -0.257922..-0.255358; ts9a 0.001033..0.003710, 0.000100..0.001541, -0.254555..-0.252262; ts9b 0.001268..0.005524, 0.000102..0.002582, -0.254465..-0.252323; ctl_k11 0.034739..0.441706, 0.000379..0.009154, -0.759908..-0.373755; ctl_ts10 0.002772..0.025272, 0.002722..0.022476, -0.683916..-0.297496; flow test (seed 0x5EED_2026_1244, N=200, ITERS=3000, lr=0.05): 120 frontier/control flows; n_deeper ranges uj10 115..132, uj10a 132..155, uj10b 132..188, uj10c 130..181, uj10d 154..181, uj10e 144..177, ts9a 114..180, ts9b 115..162, ctl_k11 0..29, ctl_ts10 0..0; frontier min_v -1.254..-0.276, clean counts 0 for all 8 frontier families with candidates, 11 for ctl_k11, 12 for ctl_ts10; summary frontier n_cands=96,n_clean=0,min_deeper=114,max_deeper=188; control n_cands=24,n_clean=23,min_deeper=0,max_deeper=29; zero_candidates families=ts9/eff9,n=2; totals n=120,families=12,families_with_candidates=10,n_clean=23; prototype 0 mismatches; 5/5 bands HIT. fluid-t1830 (n64q_clean chunks 6001-6100, CHUNKS 6100, 22.9 min alone): H(1830)=-100.299702081; rebound-continues band [-100.8,-99.0) HIT; all other bands MISS (accelerating below by 1.300; strong below by 3.800; very strong below by 7.300; stall above by 0.500; turn down above by 1.700; plunge above by 4.200); bins +0.029061, +0.032792, +0.035961, +0.047258, +0.049959, +0.049279, +0.053147, +0.057227, +0.059630; last-3 +0.059057; mean +0.047002; no extrema; no new record (window min -101.701954164 at chunk 6001, 4.241 above -107.460823771); drop 129.491966 (443.58%), H/peak2 -3.4358; shells 6000/6050/6100: S1 -77.7685/-77.3827/-76.6284, S2 +7.9350/+8.2847/+8.4603, S3 -12.1571/-12.5076/-12.6975, S4 -8.2107/-7.9847/-7.8487, S5 -2.0801/-2.1048/-2.1545, S6 -0.6537/-0.6135/-0.5618, S30+ -5.3236/-5.2724/-5.2335, mid -3.4510/-3.5501/-3.6355; changes 6000->6100: S1 +1.140, S2 +0.525, S3 -0.540, S4 +0.362, S5 -0.074, S6 +0.092, S30+ +0.090, mid -0.185 (net +1.4101); aux 1830: Z3w 0.998140267 HIT, E 666.046 HIT (gamma 5.3390e-7; first-15 5.3227e-7, second-15 5.3553e-7; dE -7.1820; last-3 5.2789e-7), wall 0.5938 HIT, d0 0.080067 HIT; 4/4 aux HIT. fluid-s3ext45 (n64q_s3 chunks 2181-2220, 9.1 min alone): H(666)=-3.157943909; rebound-continues band [-3.7,-1.9) HIT; all other bands MISS (accelerating below by 1.258; strong below by 3.158; very strong below by 6.158; easing above by 0.542; stalling above by 2.342; plunge above by 5.342); bins +0.401457, +0.369105, +0.346704; last-3 +0.311083; mean +0.359001; drop 54.114678 (106.20%), H/crest2 -0.0620; shells 2180/2200/2220: S1 -5.6667/-4.6394/-3.8351, S2 +25.3035/+25.6974/+26.0630, S3 -15.7419/-14.7385/-13.7672, S4 -11.1353/-10.9021/-10.7673, S5 +3.9687/+3.8097/+3.6592, S6 +0.3043/+0.3287/+0.3591, S30+ -9.5875/-9.5825/-9.5333, mid +5.0889/+4.8900/+4.6637; changes 2180->2220: S1 +1.832, S2 +0.759, S3 +1.975, S4 +0.368, S5 -0.310, S6 +0.055, S30+ +0.054, mid -0.425 (net +4.3080); aux 666: Z3w 0.996186561 HIT, E 1301.851 HIT (gamma 7.6701e-7; first-6 7.8227e-7, second-6 7.5175e-7; dE -15.7884), wall 0.6215 HIT, d0ex 0.014967 HIT; 4/4 aux HIT; backbone vs seed 1 at 660/666: dZ3 -0.000132/-0.000143, dE -6.02%/-5.98%, dwall +0.0440/+0.0448, dd0 -0.034700/-0.034600.

## 2026-12-30 - Routes wave 52: no lift at the positive-definite frontier under constrained margin optimisation either (both controls lift round 0 with n_deeper 0; all 8 frontier families with a positive-margin PD direction fail round 0 with 113..180 deeper endpoints of 200 and turn no_positive_margin round 1; ts9 and eff9 no_positive_margin at round 0; minimum stays 11 / 10); seed-1 rebound decelerates to H(1860)=-98.783 (rebound-continues band hit; drop 438%); seed-3 rebound crosses zero to H(678)=+0.162 (rebound-continues band hit; 99.68% of crest 2) (ADR-421)

Three pre-registered tasks, run strictly sequentially (frontier-opt record run 25.8 s, trial 26.0 s, identical stdout; seed-1 alone in two passes: chunks 6101-6143 before a harness restart then 6144-6200 in 12.9 min; seed-3 alone 8.7 min). uni-z3-frontier-opt (new example examples/z3_frontier_opt.rs; results/z3_frontier_opt.csv 115 lines; 1 unit test; 25.8 s): setup u_j/Ts kernels rank 7, kernel_dim 26 (orth_dev 6.661e-16/3.331e-16), reps 4/23, u_j cubic v_fix -0.320403775, v_global -0.401352713, lmin7 0.003036, ||G b_global|| 7.105e-12, margins 0.662426..1.467597; 12 families (6 u_j 10-term uj10, uj10a..e; 4 Ts 9-term ts9, eff9, ts9a, ts9b; controls ctl_k11 k=11, ctl_ts10 k=10), frontier dims 3, controls dim 4; constrained optimiser b=Bz on the critical unit sphere, margin against accumulated representatives, PD lambda_min7>=1e-4, 100000 Fibonacci directions (d=3) or 36x56x56 Hopf grid (d=4), pattern search from up to 8 diverse PD starts (180 circle / 160 S^2 directions, h0 0.05 halving 24 times, max 80 accepted moves per scale), round-0 flow test seed 0x5EED_2026_1244, N=200, ITERS=3000, lr=0.05; round 0: uj10 margin 0.001648464 lmin7 0.0001 n_pd 2221 n_deeper 113 min_v -1.254368 added 2; uj10a 0.147837197/135/-1.085103/2; uj10b 0.146963357/131/-1.089393/2; uj10c 0.146957578/129/-1.089372/2; uj10d 0.077685768/163/-1.012770/2; uj10e 0.089167165/161/-0.968551/2; ts9 -0.004113265 no flow; eff9 -0.013124743 no flow; ts9a 0.003712545/180/-0.294731/20; ts9b 0.005533620/162/-0.297482/14; ctl_k11 0.444564116/0 lift; ctl_ts10 0.025408864/0 lift; round 1 for the 8 frontier families: margins -0.737741, -0.064564, -0.059684, -0.063540, -0.540304, -0.447134, -0.002693, -0.001650, all no_positive_margin; summaries frontier n_families=10,n_lifts=0,n_no_positive_margin=10; control n_families=2,n_lifts=2; totals families=12,lifts=2,frontier_lifts=0,control_lifts=2,no_positive_margin=10,rounds=20; prototype matches within 1e-6 on 20 round records (0 mismatches); 9/9 bands HIT. fluid-t1860 (n64q_clean chunks 6101-6200, CHUNKS 6200): H(1860)=-98.782936241; rebound-continues band [-99.5,-98.0) HIT; all other bands MISS (accelerating below by 0.783; strong below by 2.783; very strong below by 6.783; stall above by 0.717; turn down above by 2.217; plunge above by 4.217); bins +0.058632, +0.059562, +0.059006, +0.060463, +0.062103, +0.061389, +0.054927, +0.043179, +0.025919; last-3 +0.016578; mean +0.050559 (from +0.047002); no extrema; no new record (window min -100.28230801 at chunk 6101, 7.179 above -107.460823771); drop 127.975200 (438.39%), H/peak2 -3.3839; shells 6100/6150/6200: S1 -76.6284/-75.7056/-74.8744, S2 +8.4603/+8.6567/+8.8622, S3 -12.6975/-12.9473/-13.4096, S4 -7.8487/-7.8061/-7.8201, S5 -2.1545/-2.1805/-2.1705, S6 -0.5618/-0.5189/-0.4997, S30+ -5.2335/-5.2329/-5.1911, mid -3.6355/-3.6670/-3.6798; changes 6100->6200: S1 +1.754, S2 +0.402, S3 -0.712, S4 +0.029, S5 -0.016, S6 +0.062, S30+ +0.042, mid -0.044 (net +1.5168); aux 1860: Z3w 0.998154588 HIT (+0.000014321), E 658.617 HIT (gamma 5.6448e-7; first-15 5.4967e-7, second-15 5.7930e-7; dE -7.4286; last-3 5.9025e-7), wall 0.5949 HIT, d0 0.080667 HIT; 4/4 aux HIT. fluid-s3ext46 (n64q_s3 chunks 2221-2260, 8.7 min alone): H(678)=+0.161620747; rebound-continues band [-1.5,+0.2) HIT; all other bands MISS (accelerating below by 0.038; strong below by 2.038; very strong below by 4.338; easing above by 1.662; stalling above by 3.662; plunge above by 6.162); bins +0.275741, +0.263718, +0.275946; last-3 +0.291373; mean +0.276630 (from +0.359001); no extrema; one zero crossing at t=677.4464 (chunks 2258-2259); drop 50.795113 (99.68%), H/crest2 +0.0032; shells 2220/2240/2260: S1 -3.8351/-3.3536/-2.9932, S2 +26.0630/+26.4993/+27.1320, S3 -13.7672/-12.8725/-12.0387, S4 -10.7673/-10.6317/-10.4666, S5 +3.6592/+3.4410/+3.2045, S6 +0.3591/+0.3914/+0.4354, S30+ -9.5333/-9.4534/-9.3773, mid +4.6637/+4.4455/+4.2656; changes 2220->2260: S1 +0.842, S2 +1.069, S3 +1.728, S4 +0.301, S5 -0.455, S6 +0.076, S30+ +0.156, mid -0.398 (net +3.3196); aux 678: Z3w 0.996206601 HIT (+0.000020040), E 1287.632 HIT (gamma 7.0687e-7; first-6 7.1303e-7, second-6 7.0070e-7; dE -14.2191), wall 0.6222 HIT, d0ex 0.015167 HIT; 4/4 aux HIT; backbone vs seed 1 at 672/678: dZ3 -0.00016/-0.00017, dE -5.92%/-5.85%, dwall +0.0452/+0.0456, dd0 -0.034500/-0.034300.

## 2026-12-31 - Routes wave 53: exact frontier certificate (all 10 frontier families certified over the whole critical sphere, 1348 boxes, 0 counterexample, controls positive; minimum stays 11 / 10); seed-1 near-stall then re-accelerates to H(1890)=-98.2406 (stall/oscillation band hit); seed-3 accelerates to H(690)=+3.9205 (re-acceleration band hit) (ADR-422)

Three pre-registered tasks, run strictly sequentially (certificate record run 16.9 s, trial 17.2 s, identical stdout; seed-1 alone in five 20-chunk passes, 4.3-4.4 min each, 21.9 min total; seed-3 alone 8.8 min). uni-z3-frontier-cert (new example examples/z3_frontier_cert.rs; results/z3_frontier_cert.csv 87 lines; 1 unit test; 16.9 s): setup u_j/Ts kernels rank 7, kernel_dim 26 (orth_dev 6.661e-16/3.331e-16), reps 4/23, u_j cubic v_fix -0.320403775, v_global -0.401352713, lmin7 0.003036, ||G b_global|| 7.105e-12; 12 families (6 u_j 10-term uj10, uj10a..e; 4 Ts 9-term ts9, eff9, ts9a, ts9b; controls ctl_k11 k=11, ctl_ts10 k=10), frontier dims 3, controls dim 4; round-0 optimiser + flow test (seed 0x5EED_2026_1244, N=200, ITERS=3000, lr=0.05) reproduced wave 52 (margins 0.001648464, 0.147837197, 0.146963357, 0.146957578, 0.077685768, 0.089167165, -0.004113265, -0.013124743, 0.003712545, 0.005533620, 0.444564116, 0.025408864; flows n_deeper 113, 135, 131, 129, 163, 161, 180, 162; reps added 2 each u_j family, 20 ts9a, 14 ts9b, 0 ts9/eff9; final 6/6/6/6/6/6/23/23/43/37); quotient K = W^T H W 7x7 (W orthonormal complement of the 2-dim common kernel of H0 and Hk; sv_gap 7.441e7..3.219e8; kern_res 3.789e-10..7.244e-10; w_orth <= 3.331e-15; safety 1.0e-7; threshold 9.99e-5); interval branch-and-bound over 6 cube-map faces of S^2 (padding 1e-12; margin upper bound U = min(U1, U2); lambda_min(K) upper bound ev0(K(zc)) + sum_k rad_k |v^T Kk v| + 1e-12; centre counterexample checked with exact 9x9 ev[2](H(zc)) >= 1e-4): all 10 frontier families certified (uj10 22 boxes, uj10a 78, uj10b 186, uj10c 158, uj10d 130, uj10e 150, ts9 138, eff9 290, ts9a 98, ts9b 98; leaf 0, depths 4..13; total 1348 boxes), 0 counterexample; controls ctl_k11 and ctl_ts10 control_positive (margin 0.444564/0.025409, boxes 0); summaries frontier n_families=10,n_certified=10,n_counterexample=0,n_unresolved=0,total_boxes=1348; control n_families=2,n_witness=2; totals families=12,frontier_certified=10,frontier_counterexample=0,frontier_unresolved=0,control_witness=2,round0_frontier_witnesses=8,boxes=1348; prototype (numpy proto_cert7.py) matches box/prune/depth counts exactly on all 10 families; bounds validated 2000 boxes x 4 points (max violations 0.0); 10/10 bands HIT. fluid-t1890 (n64q_clean chunks 6201-6300, CHUNKS 6300, five 20-chunk passes): H(1890)=-98.240633112; stall/oscillation band [-99.5,-98.0) HIT; all other bands MISS; bins +0.011760, +0.006983, +0.004161, +0.011245, +0.015740, +0.018478, +0.027692, +0.031226, +0.027152 (near-stall at 1866.3-1869.3 then re-acceleration); last-3 +0.027753; mean +0.018077 (from +0.050559); no extrema; no new record (window min -98.77925355 at chunk 6201, 8.682 above -107.460823771); drop 127.432897 (436.53%), H/peak2 -3.3653; shells 6200/6250/6300: S1 -74.8744/-74.6693/-74.5865, S2 +8.8622/+9.0088/+9.1643, S3 -13.4096/-13.8301/-14.1442, S4 -7.8201/-7.6990/-7.4503, S5 -2.1705/-2.1736/-2.1499, S6 -0.4997/-0.4733/-0.4473, S30+ -5.1911/-5.1357/-5.0359, mid -3.6798/-3.6626/-3.5908; changes 6200->6300: S1 +0.288, S2 +0.302, S3 -0.735, S4 +0.370, S5 +0.021, S6 +0.052, S30+ +0.155, mid +0.089 (net +0.5423); aux 1890: Z3w 0.998174172 HIT, E 650.322 HIT (gamma 6.4554e-7 window; first-15 6.0559e-7, second-15 6.8549e-7; dE -8.2948; last-3 6.8078e-7; parenthetical gamma band ~4.5-5.5e-7 MISS), wall 0.5959 HIT, d0 0.081267 HIT; 4/4 aux HIT. fluid-s3ext47 (n64q_s3 chunks 2261-2300, 8.8 min alone): H(690)=+3.920548950; re-acceleration band [+3.2,+4.5) HIT; all other bands MISS; bins +0.295882, +0.315215, +0.324464; last-3 +0.320839; mean +0.313244 (from +0.276630); no extrema; no zero crossings; drop 47.036185 (92.31%), H/crest2 +0.0769; shells 2260/2280/2300: S1 -2.9932/-2.6690/-2.3457, S2 +27.1320/+27.9077/+28.7762, S3 -12.0387/-11.2973/-10.6732, S4 -10.4666/-10.2682/-10.0645, S5 +3.2045/+2.9897/+2.8337, S6 +0.4354/+0.4793/+0.5017, S30+ -9.3773/-9.2863/-9.1572, mid +4.2656/+4.1304/+4.0497; changes 2260->2300: S1 +0.647, S2 +1.644, S3 +1.366, S4 +0.402, S5 -0.371, S6 +0.066, S30+ +0.220, mid -0.216 (net +3.7589); aux 690: Z3w 0.996252580 HIT (increment +0.000045979), E 1273.493 HIT (gamma 7.2083e-7; dE -14.1390), wall 0.6230 HIT, d0ex 0.015267 HIT; 4/4 aux HIT and gamma band 6.5-7.5e-7 HIT; backbone vs seed 1 at 684/690: dZ3 -0.00018/-0.00019, dE -5.80%/-5.76%, dwall +0.0460/+0.0461, dd0 -0.034300/-0.034100.
