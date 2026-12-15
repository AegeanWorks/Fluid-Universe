# fluid-universe

<!-- aegean:media:start -->
<p align="center"><img src="assets/social-preview.png" alt="Fluid-Universe social preview" width="100%"></p>
<p align="center"><a href="LICENSE"><img src="https://img.shields.io/badge/license-ASL--1.1-1c7ed6" alt="License"></a> <a href="https://github.com/AegeanWorks/AIKit"><img src="https://img.shields.io/badge/AIKit-integrated-6f42c1" alt="AIKit Integrated"></a></p>
<!-- aegean:media:end -->


Falsification-first research codebase testing a Z3 circulant origin of the Koide lepton relation, with a separately labelled nematic-fluid UV speculation.

**Epistemic status (2026-12-05):** the signed-root circulant identities have an exact Fourier and trace derivation, with an independent two-process coefficient check; the algebra is likely known (Brannen 2006). The Z3/circulant structure by itself does **not** predict the Koide value; it has three parameters for three masses, and for positive fitted a, Koide is the extra condition \(|c|/a=1/\sqrt2\); for general nonzero signed a the denominator is \(|a|\). The exact one-loop statement "\(|c|/a\) is RG-invariant" is false, and the corrected diagonal top/bottom-truncated calculation has a small numerical drift; the historical mixed-normalization result is superseded. The nematic-fluid UV track has **no** validated calculation yet and is kept in a separate, clearly speculative section.

## 30-Second Cold-Start Quick Reference (Rust implementation)

- **Runtime Prerequisites**: Rust 2024 (cargo/rustc 1.85+). No crates, no Python, no network.
- **Test performance**: dev/test builds use `opt-level=2` so the exact bounded WZW searches remain practical; assertions and search domains are unchanged.
- **Canonical Regression Shield Gate**:
  ```bash
  cargo test
  ```
  On a host without the MSVC `link.exe`, build with `cargo test --target x86_64-pc-windows-gnu`.
- **Regenerate every reproducible number**:
  ```bash
  cargo run -- all            # human-readable check list
  cargo run -- json           # machine-readable check list
  cargo run -- <module>       # one family: circulant|spectra|rotor|derrick|fluid|radial_shell|multi_radial_shell|water|lorentz
  ```
- **Check reproducibility in two separate processes**:
  ```bash
  cargo run -- verify
  ```
  The binary launches two audit processes and compares their identified records exactly,
  including value bits and verdict details. It requires the ordered record IDs to match a
  fixed manifest and exits non-zero on disagreement, missing or malformed records,
  nonfinite record values, or a
  child failure. The current audit has 123 records and every PROVEN/NUMERIC/VERIFIED ledger claim ID
has been mapped to audit records in `AUDIT_COVERAGE.md` (FALSIFIED/UNVERIFIED/
RETRACTED IDs are outside that inventory by convention); several mapped claims
still carry scope caveats there, so a pass does not by itself establish complete
G-001 coverage.
  Each audit child has a 440-second deadline and verification has a 900-second deadline;
  a failed first child stops the comparison before a second child starts.
- **Migration map and port status**: [`MIGRATION.md`](MIGRATION.md). The former Python package
  directories are retained in Git history; the Rust crate is the canonical implementation.
- **Read the ledger first**: [`claims.md`](claims.md), [`SCORECARD.md`](SCORECARD.md), [`CHANGELOG.md`](CHANGELOG.md), [`src/ (Rust core)`](MIGRATION.md).
- **Audit coverage in progress**: [`AUDIT_COVERAGE.md`](AUDIT_COVERAGE.md) maps reviewed evidence and lists accepted claims still awaiting coverage review.
- **Fit inputs**: the fallible circulant fit accepts three finite positive masses and returns an error if the calculation cannot be represented with finite values. Its phase is ill-conditioned near equal roots.
- **Tau prediction inputs**: `circulant::koide_tau_prediction` returns a `Result`; it rejects nonpositive or nonfinite masses and unrepresentable predictions.
- **Conditional hierarchy fit**: ordered root ratios must be finite and at least 1; the fit assumes \(Q=2/3\) and is not a prediction of Z3 alone.
- **Down-quark running**: `cargo run -- quark_rg` is an illustrative aligned-flavor truncation, with omitted Yukawas and inputs that are not a matched set at one scale; it is not a calibrated full-SM trajectory.
- **Lepton-running diagnostics**: `cargo run -- gauge_running` derives Q and phase drift from the corrected diagonal top/bottom-truncated trajectory. The archived mixed-normalization lepton drift is superseded.
- **Partial two-loop test**: [`koide_two_loop_insertion.md`](paper/koide_two_loop_insertion.md) states the inserted terms and omissions.
- **Gauge-curve crossing**: `cargo run -- d3_running` compares an input-calibrated one-loop curve with 3/13. Its crossing is not a fixed point of that curve or an independent prediction of the W mass.
- **External 3/13 model**: Loginov's matching-boundary value, running angle, and on-shell angle are distinct; `peer_reviewed_37` reports them separately and does not treat cross-scheme comparisons as validation.
- **Phase-running scan**: `cargo run -- simulate rgscan` reports the requested phase, actual seed phase, clipping flag, and evolution from the actual seed separately. Its one-loop model omits bottom and lighter quark Yukawas and uses illustrative high-scale inputs.

### AIKit Commands (run from the AIKit folder)

| Role | Command |
|---|---|
| Status, task and gates | `aikit status fluid-universe` |
| Phase 4: every gate | `aikit check fluid-universe` |
| Repair memory and map, then check | `aikit fix fluid-universe` |
| Resume an interrupted task | `aikit resume fluid-universe` |

## What Is Actually Established

The periodic grid homotopy guard certifies a sampled-field interpolation only
when every space-time cell fits a common separating hemisphere. It passes for
the N=32 analytic field and a 0.01-radian rotation; failure is inconclusive,
and no historical production trajectory has been certified. A near-one Hopf
estimate alone does not prove topology preservation. See claim 90 and ADR-104.
Run `cargo run -- simulate topoguard` for a fixed 20-step N=32 relaxation with
each completed sampled-map transition checked. This short diagnostic has a
900-second watchdog; it does not certify an unsampled continuum trajectory.
The [recorded probe](results/rust_topoguard_probe.csv) agrees with two
independent local-energy finite-difference runs within predeclared tolerances.
Run `cargo run -- simulate topoguard-verify` to repeat that separate-process
comparison. It does not certify the historical run or an unsampled continuum path.
The [200-step continuation](results/rust_topoguard_extended.csv) has its first
inconclusive transition at step 156, with 45 inconclusive transitions in total.
Run `cargo run -- simulate topoguard-extended-verify` to compare two independent
calculations. An inconclusive guard does not establish a topology change.
A cell-mean separating direction certifies all 200 sampled transitions with
minimum margin 0.622477036916. Run `cargo run -- simulate topoguard-mean-verify`
to compare two independent calculations; this certifies only the constructed
sampled-map interpolation, not historical or continuum dynamics. In a 600-step
continuation, the mean guard first becomes inconclusive at transition 596;
`cargo run -- simulate topoguard-mean-limit-verify` checks two independent
reconstructions. An inconclusive transition does not establish topology change. A bounded adaptive
search certifies all 800 transitions; `cargo run -- simulate topoguard-adaptive-verify` repeats independent calculations. The result concerns
the constructed sampled-map interpolation.
Older production
JSON reports retain their original interpretation notes; those notes claiming
topology preservation are superseded by claim 15 and ADR-104.

The Koide condition does not fix the circulant phase. Choosing a root product
of 1/18 or identifying the phase with the SU(3)_3 conformal weight is an
additional, post-hoc assumption. The spacing ratio is determined by the same
two hierarchy ratios and is not an independent test. See claim 9 and ADR-092.

The single-model searches below match Casimir weight-difference expressions,
not established braiding channels. The nine recorded canonical witnesses
have center charges incompatible with fusing two fundamentals or their
conjugates; other external representations and phase conventions remain open.
The SU(23) witness charges are 18, 5 and 5 modulo 23 (ADR-093 corrects an
earlier recorded charge and Young-diagram count).
See claim 79 and ADR-090.
The conserved SU(N) fusion-ring charge is discussed in
[Naculich, Riggs and Schnitzer](https://arxiv.org/abs/hep-th/9205082).

For any SU(N) rank and positive level, the standard exponent magnitudes from
fundamental/antifundamental pair channels cannot contain both 2/9 and 2/39.
Their required ratio is 13/3; the four candidate Casimir numerators admit only
integer ratios except (N+1)/(N-1), which would require N=8/5. The obstruction
also holds for full-monodromy phases modulo one with either orientation: the
four target/complement ratios give no integer N. Other external representations
and single-braid conventions remain open. See claims 81–82 and ADR-095–096.

Higher-spin external fields evade that obstruction. In SU(2)_2338, four
identical fields with Dynkin label 558 admit pair channels 1070, 1044 and 688.
One common reversed full-monodromy orientation yields 2/9, 1/10 and 2/39
modulo one. The level and labels were selected post-hoc; no physical sector
assignment is established. Exact enumeration excludes every lower SU(2) level
for identical external fields, even allowing target orientations independently;
thus 2338 is minimal within that scope. See claims 83–84 and ADR-097–098. The
[SU(2) WZW fusion and weight formulas](https://arxiv.org/abs/hep-th/0209241)
are standard inputs to this check.

There is a level/representation tradeoff: SU(2)_7018 with external Dynkin
label 288 and channels 478, 556 and 0 realizes the same targets in one forward
orientation. Exact bounds and enumeration exclude every smaller external label
at every positive SU(2) level with one common orientation. This is a scoped
mathematical minimum, not a physical selection rule; see claim 85 and ADR-099.
If the orientation may instead differ by target, SU(2)_2338 admits external
label 180 (spin 90), and all smaller labels are excluded across positive
levels. This mixed-orientation construction requires an additional physical
interpretation; see claim 86 and ADR-100.

The SU(2) phase hosts cannot themselves be a direct conformal embedding of
the full Standard Model gauge current algebra: every SU(2)_k has central charge
below 3, while the positive-level gauge algebra has central charge at least 4.
More generally, the unextended SU(2) affine vacuum has only three weight-one
currents, versus twelve required by the full gauge algebra. Thus even a
nonconformal weight-one current subalgebra is excluded in that standalone
chiral algebra. Extensions and added sectors remain open. See claims 87–88.

One explicit decoupled extension is SU(2)_2338 x SU(3)_1 x U(1). Putting the
added factors in their vacua preserves the three monodromies, and the product
has central charge 2339/390. If its SU(2) factor is identified with weak
isospin, the phase-carrying field is a color-singlet, U(1)-neutral 559-dimensional
weak multiplet. This construction supplies current algebra only; it does not
derive Standard Model matter or dynamics. See claim 89 and ADR-103.

For SU(3)_3, four fundamental insertions on the sphere have no conformal
block. Two fundamentals and two antifundamentals have two blocks; the
previously calculated 2/9 and 1/9 monodromy-exponent magnitudes refer to that mixed
configuration. Their identification with particle phases remains a hypothesis.
See claim 80 and ADR-091.

An older SU(3)_62 adjoint calculation was incorrect: its Casimir weight
difference is 1/195, not 2/39. The separate SU(3)_49 singlet expression equals
2/39, but its model and sector assignments are post-hoc. See ADR-094.

The SU(7)_1163 candidate also admits a chosen block current-algebra subsector
SU(3)_1163 x SU(2)_1163 x U(1)^2. Its central charge is 8812057/679195;
the remaining coset has central charge 920175833/26488605. The full block
centralizer has three U(1) directions, and one remains in the coset. This
calculation does not identify Standard Model hypercharge or matter dynamics.
For SU(N), the group rank is N-1; witness checks ending in `_n` report N.

As a representation exercise, choosing `Y=diag(-2,-2,-2,3,3,0,0)/6` gives
`21 + 3 anti-7` the SU(5)-block content `10 + anti-5 + 2(5 + anti-5) + 7 singlets`.
This is charge bookkeeping, not a derived fermion spectrum or a connection
between these representations and the phase witnesses. An independent
SU(5) exterior-product derivation checks the multiplets; the [PDG review](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-guts.pdf) uses twice the hypercharge convention used here.

If these representations are assigned to left-handed Weyl fields in four dimensions,
the perturbative local SU(7) cubic gauge anomaly cancels: for traceless diagonal H,
`Tr_21(H^3) = (7-4) Tr_7(H^3)` and conjugate fundamentals reverse the cubic trace.
The full Cartan tensor and an independent polynomial expansion confirm the identity.
This does not establish global anomaly freedom, a physical spectrum or WZW dynamics.
Under the same hypothetical assignment, the chosen SU(2) block has eight Weyl
doublets counting color multiplicity, so the original odd-doublet obstruction is
absent ([Witten, 1982](https://www.sciencedirect.com/science/article/pii/0370269382907286)).
This parity check does not establish the absence of other global anomalies.
The five specified local subgroup anomaly sums also vanish with `q=6Y`; this
is conditional on the same Weyl assignment and does not establish its physical realization.

| Item | Verdict | Where |
|---|---|---|
| Hermitian circulant \(M=\mathrm{circ}(a,ce^{i\delta},ce^{-i\delta})\) has eigenvalues \(a+2c\cos(\delta+2\pi k/3)\) and DFT eigenvectors independent of \(\delta\) | PROVEN; likely known | `src/circulant.rs`, `src/circulant.rs` |
| \(Q=\sum m/(\sum\sqrt m)^2=1/3+2c^2/(3a^2)\) for the signed eigenvalues | PROVEN, with a positivity condition; likely known | `src/ (Rust core)` F1-F3 |
| Signed-root \(Q=2/3\) iff \(\lvert c\rvert/\lvert a\rvert=1/\sqrt2\), for \(a\ne0\) | PROVEN by exact algebra; not a prediction of Z3 alone | `claims.md` 1a/1c |
| Physical Koide relation with signed eigenvalues | Sign choices give the same squared matrix but different ratios and sampled running; the fixed-ratio phase scan gives physical \(Q\) from 0.4094 to 2/3 | `paper/koide_sign_branches.md` |
| Pole-mass fit and uncertainty propagation | NUMERIC | `src/circulant.rs`, `results/pdg_fit.json` |
| \(Q=2/3\) for MS-bar masses at \(M_Z\) | FALSIFIED: \(Q(M_Z)\approx0.6678\) | `results/rg_run.json` |
| \(\lvert c\rvert/a\) exactly RG-invariant at one loop | FALSIFIED; corrected truncated drift is numerical | `src/audit.rs`, `claims.md` |
| Rotor spectrum and free-rotor limit | Selected free levels checked numerically; general proof coverage remains open | `src/rotor.rs`, `results/rust_audit.json` |
| Rotor \(\to\) three distinct masses | FALSIFIED: sectors 1 and 2 are exactly degenerate | `results/rotor.json` |
| Domain-wall tension \((8/3)\sqrt\mu\) | PROVEN | `results/rotor.json` |
| Closed form for \(\delta\) | UNVERIFIED (null): 2/9 at 0.407\(\sigma\), look-elsewhere \(p=7.9\times10^{-4}\), not promoted | `results/delta_search.json` |
| Frank-Oseen equal-\(K\) dispersion | PROVEN for that statement only: 2 transverse modes, no photon | `results/frank_oseen.json` |
| Derrick scaling | PROVEN: \(d=3\) exponents \((1,-1,3)\), virial \(E_2-E_4+3V=0\) | `results/derrick.json` |
| Stable Hopfion existence | UNVERIFIED; \(\kappa>0\) is necessary, not sufficient; both tested candidates are saddles (14d, 14e), a saddle-escape search collapses to H=0.24-0.32, and a length scan 8-14 is a saddle at every length | `results/derrick.json` |
| Finite-energy H=1 configuration | NUMERIC: \(E_2=233.6\), \(E_4=159.3\), \(H=1.000000\), \(\lambda^*=0.82563\); no stability proof | `results/hopfion.json` |
| Pure-FN H=1 candidate | N=64, force RMS 0.00315, \(H=0.99999993\); near-stationary, not a stability proof | `results/hopfion3d_n64.json` |
| Scale-stationary H=1 candidate | NUMERIC candidate: virial 0.00961, \(H=0.99730\), RMS 0.0030 | `results/hopfion_scale.json` |
| Stability of the scale candidate | FALSIFIED: validated tangent Hessian, min \(-5.799863\) with 8 negative modes at N=64; the candidate is a saddle | `results/hopfion_stability.json` |
| Stability of the pure-FN candidate | FALSIFIED: min \(-2.600799\) with 8 negative modes at N=64; the near-stationary H=1 candidate is a saddle | `results/hopfion_purefn_stability.json` |
| 2D reduction lower bound | UNVERIFIED pending full audit; y-independence alone does not imply equality | `claims.md`, `results/rust_audit.json` |
| Exact reduction / finite \(I_{\rm eff}\) | FALSIFIED: \(1/r^4\) tail gives log-divergent \(I_{\rm eff}\) | `results/reduction.json` |
| Z3 from nematic topology | FALSIFIED: \(RP^2\) has no Z3 factor; \(\cos3\phi\) inserted by hand | `results/topology.json` |
| New prediction beyond Koide | UNVERIFIED (none found): seven candidate classes audited | `results/predictions.json` |
| Vortex-knot mass spectrum | FALSIFIED: \(m\propto E(T(2,n))\) gives 1:1.44:1.94 and \(Q=0.339\); observed 1:206.8:3477 and \(Q=2/3\); needs \(m\propto E^{12.3}\) or an exponentially small core | `results/vortex_knot_spectrum.json` |
| One-parameter vortex hierarchy | FALSIFIED: geometric cascade predicts tau 11.3\(\times\) high; power law fits either the muon ratio (+34.5% tau) or \(Q\) (-32.5% tau), not both | `results/vortex_cascade.json` |
| Real Z3 rotor potential | FALSIFIED: real potential keeps \(E_1=E_2\) at zero flux; second harmonic plus flux gives max \(Q=0.3376\), not \(2/3\) | `results/rotor_potential.json` |
| Madelung fluid dictionary | NUMERIC: QM is exactly continuity plus Euler with a quantum pressure; free Gaussian \(L^2=8.8\times10^{-13}\), coherent state \(1.2\times10^{-4}\), continuity \(3.3\times10^{-7}\), Euler \(6.1\times10^{-3}\); not a microphysical derivation | `results/madelung.json` |
| Nelson stochastic kinematics | NUMERIC: \(D=\hbar/(2m)\) osmotic drift reproduces the ground state (variance 0.500625, \(L^1=0.0177\)) and free packet (\(L^1=0.0195\)); exact-density drift, so a consistency check | `results/nelson.json` |
| Gaussian Madelung reduction | PROVEN: the Gaussian ansatz gives the Ermakov equation; its fixed point is \(\sigma^2=\hbar/(2m\omega)=0.5\), with max energy drift \(2.4\times10^{-14}\) and small-oscillation period \(3.141592654\) vs \(\pi\) (relative \(1.3\times10^{-12}\)) | `src/audit.rs`; `results/rust_audit.json` |
| Moving-center Gaussian | PROVEN: the displaced Gaussian decouples into \(x_0''=-\omega^2x_0\) and the Ermakov width; the interpolated center period is \(6.283185307\) vs \(2\pi\) (relative \(1.2\times10^{-12}\)), width pinned at 0.707106781187, energy drifts \(8.8\times10^{-15}\)/\(6.2\times10^{-15}\) | `src/audit.rs`; `results/rust_audit.json` |
| First excited state node | FALSIFIED: density vanishes at \(x=0\), phase jumps by \(\pi\), and the phase-gradient maximum scales as \(dx^{-1}\); the regular \(Q\) matches away from the node, but the node is a phase slip | `results/excited_fluid.json` |
| Hydrogen 1s reduction | PROVEN: the Coulomb potential and quantum pressure balance at \(a_0=\hbar^2/(me^2)=1\), with \(Q+V=-0.5\) and zero force residual; CODATA-2018 SI \(a_0=5.291772103\times10^{-11}\) m, \(E=-13.605693\) eV (the earlier pair came from an older constant set) | `src/audit.rs`; `results/rust_audit.json` |
| Hydrogen 2p vortex | NUMERIC: \(2p_{m=\pm1}\) has circulation \(2\pi\), axial angular momentum 1, most-probable radius \(4a_0\) and normalized radial density; \(m=0\) has no vortex | `src/audit.rs`; `results/rust_audit.json` |
| Shallow-water acoustic horizon | PROVEN: \(h=0.1\) m, \(Q=10^{-3}\) m³/s gives \(c=0.990454\) m/s, \(r_H=1.606888\times10^{-3}\) m by bisection, \(\kappa=610.497\) m/s² from the flow derivative, \(T_H=7.422\times10^{-10}\) K; \(g_{tt}\) vanishes and changes sign at the horizon; long-wavelength only | `src/audit.rs`; `results/rust_audit.json` |
| Capillary validity | PROVEN: \(\ell_c=2.726879\times10^{-3}\) m; the lab \(r_H\) is capillary-dominated (\((\ell_c/r_H)^2=2.8798\)); \(r_H=10\ell_c\) requires \(Q=1.696994\times10^{-2}\) m³/s; \(Q=0.05\) gives ratio \(1.152\times10^{-3}\) | `src/audit.rs`; `results/rust_audit.json` |
| Dispersive water horizon | PROVEN: \(\omega_c=84.824\) rad/s; horizon ratios 1.000013 at 0.1 rad/s, 1.151520 at 10, 5.192407 at 100; long-wavelength metric valid below about 1 rad/s | `src/audit.rs`; `results/rust_audit.json` |
| Radial ray separatrix | PROVEN: outgoing speed changes sign at \(r_H\) (\(-0.110\) at 0.9\(r_H\), \(+0.090\) at 1.1\(r_H\)); ray times match analytic to \(2\times10^{-6}\); the coordinate-time peeling rate is \(c/r_H=12.327610\) s⁻¹ \(=\kappa/c\), while the surface gravity is \(\kappa=c^2/r_H=12.209936\) m/s² (a factor \(c\) apart) | `src/audit.rs`; `results/rust_audit.json` |
| 1D horizon scattering | NUMERIC: the horizon transmits \(2.436\times10^{-6}\) of the packet energy (center −2.066667 m); the uniform control transmits 1.000000 (center 4.433333 m); the committed reference module reproduces the uniform leg exactly, and the older 7.503e-6/−1.433 m figures came from an uncommitted variant | `src/audit.rs`; `results/rust_audit.json` |
| Hydrated-electron cavity | NUMERIC: surface tension plus quantum pressure gives \(R=2.858071\times10^{-10}\) m and \(E=0.932839\) eV vs observed 1.7 eV (factor 1.8); screened hydrogen is \(4.149\times10^{-9}\) m and \(-2.214\) meV, ruled out | `src/audit.rs`; `results/rust_audit.json` |
| Finite-well test | NUMERIC (negative): the Born-depth well at \(R=2.858\) Å binds only 1s; the maximum Born-depth s->p gap is 0.614820 eV; a 1.7 eV gap needs 3.715111 eV at \(R=3.181453\) Å (1.480915 eV above Born, 1.19× the optical reorganization energy) | `src/audit.rs`; `results/rust_audit.json` |
| Bound-free finite well | NUMERIC: the Born-depth continuum peaks at 1.022658 eV (TRK sum rule 0.986301), not 1.7 eV; a 1.7 eV peak needs an extra 1.202293 eV of depth (\(V_0=3.689281\) eV), 0.869272 of the optical reorganization energy | `src/audit.rs`; `results/rust_audit.json` |
| VDE + absorption | NUMERIC: VDE \(3.27\pm0.10\) eV makes 1.7 eV bound-bound; the finite well needs \(R=3.732123\) Å, \(V_0=4.997523\) eV (\(E_{1s}=-3.27\), \(E_{1p}=-1.57\)), 30.6% larger and 2.01× deeper than the capillary/Born cavity | `src/audit.rs`; `results/rust_audit.json` |
| Soft-wall cavity | NUMERIC: VDE 3.27 eV > Born 2.486988 eV, so the depth is 0.783012 eV too small independent of shape; Woods-Saxon scan trades radius for depth (\(a=1.5\) Å: \(R=3.078071\) Å, \(V_0=6.643300\) eV, 2.67× Born) | `src/audit.rs`; `results/rust_audit.json` |
| Cavity pressure balance | NUMERIC: fixed-depth pressure balance moves \(R\) to 3.973437 Å at the Born depth (binding 1.177357 eV, gap 1.132992 eV); VDE-matched \(V_0=4.611\) eV gives \(R=4.335880\) Å, gap 1.344124 eV, not 1.7 eV; the recorded radii are flat-minimum artifacts (energies match to 1e-5) | `src/audit.rs`; `results/rust_audit.json` |
| Water reorganization | NUMERIC: VDE-optical difference 1.57 eV vs water \(\lambda=1.383104\) eV at \(R=2.858\) Å (11.9% of the difference, 1.87σ); required \(R=2.518\) Å (0.881× capillary); the pressure-balanced radius 3.973 Å gives only 0.995 eV | `src/audit.rs`; `results/rust_audit.json` |
| Born cavity synthesis | NUMERIC: self-consistent Born cavity \(R=2.444461\) Å, no bound 1p; water \(\lambda=1.617129\) eV predicts VDE \(3.317129\) eV (0.4713σ); required reorganization radius 2.518 Å (1.030× equilibrium). The 1.7 eV feature is a solvent reorganization transition | `src/audit.rs`; `results/rust_audit.json` |
| Marcus band width | NUMERIC: \(\lambda=1.617\) eV predicts FWHM 0.681 eV at 300 K (3.6% below the 0.706 eV classical reference, 11.9% below the 0.773 eV quantized); width scales as \(\sqrt{T}\): 0.556 eV at 200 K, 0.735 eV at 350 K | `src/audit.rs`; `results/rust_audit.json` |
| Temperature dependence | NUMERIC: water \(\epsilon_s(T)/\gamma(T)\) Born cavity gives \(\lambda\) 1.637568→1.589505 eV over 0-45°C, slope \(-1.068067\) meV/K (44.5%/38.1% of the observed 2.4/2.8 meV/K); FWHM 0.653822→0.695194 eV. The cavity is not temperature-independent but covers under half the shift | `src/audit.rs`; `results/rust_audit.json` |
| Temperature residual | NUMERIC: the dielectric slope (−1.068067 meV/K) and \(1/R\) geometric slope (0.946854 meV/K) oppose and net only 4.3-5.1% of the observed shift; the residual 1.33-1.85 meV/K (1.45-1.85 even with the geometric term alone) requires a temperature-dependent gap or non-cavity structure | `src/audit.rs`; `results/rust_audit.json` |
| Emergent metric at tree level | FALSIFIED: preferred frame; no metric; \(\xi=1.00348\) for \(K=(1,2,3)\) | `results/lorentz.json` |
| One-loop RG to a Lorentz-invariant IR | UNVERIFIED: no calculation | `results/lorentz.json` |
| Photon LV bounds on director modes | UNVERIFIED (not applicable): modes are neutral | `results/lorentz.json` |
| 1D simulation baseline | PASS: kink, gradient, monotone flow, rotor; Hessian partial | `results/sim_core.json` |
| Hopf preimage linking | PASS: H=0.999958 at 400 samples; reflection flips sign; rotation/shear invariant | `results/hopf.json` |
| Hopf grid Chern-Simons estimator | PASS (normalized): 1.000000 at N=64; agrees with preimage | `results/hopf.json` |
| Hopf grid resolution | N>=32 within 1e-3; N=16/24 under-resolved | `results/hopf_resolution.json` |
| 3D E2+E4+Z3 pilot | UNVERIFIED: N=32 not converged/resolution-limited; H/Z3 vary with steps; no conclusion | `results/hopfion3d.json` |
| N=64 3D diagnostic | Targeted, not part of `make results`: `make n64`; H falls below 0.8 as Z3 exceeds 0.6; no coexistence; not converged | `results/hopfion3d_n64.json` |
| N=64 candidate Hessian | Targeted, not part of `make results`: `make stability`; dense-validated tangent operator; min \(-5.799863\), 8 negative modes; saddle | `results/hopfion_stability.json` |
| 3D Hopfion + Z3 order | UNVERIFIED: N=64 production scan (`make production`, <15 min G-003) gives native H=0.7880, 2x upsampled H=0.9892, Z3=0.6074, max bond 1.480, min pre-norm 1.000000; the estimators differ substantially and do not prove topology preservation; not converged/under-resolved | `results/hopfion3d_production.json` |
| N=96 resolution check | UNVERIFIED: at the same physical time (3000 steps), native H=0.99994 and upsampled H=1.00000, but Z3=0.17207 and force RMS 0.01495; the N=64 Z3 order is not spatially converged, so no coexistence is demonstrated | `results/hopfion3d_convergence.json` |
| N=64 dt check | PASS: 3000 steps at dt=5e-4 versus 6000 at dt=2.5e-4, both at t=1.5, give ΔH=-1.07e-4 and ΔZ3=-4.6e-6; the N=96 Z3 gap is not a timestep artifact | `results/hopfion3d_temporal.json` |
| N=96 checkpointed extension | UNVERIFIED: four 3000-step chunks to t=6.0; Z3 rises 0.172→0.599 and crosses 0.5, but native H falls to 0.97262, max bond rises to 0.857 and force RMS is 0.01075; H, force and resolution criteria fail | `results/hopfion3d_extension.json` |
| Neutrino \(Q_\nu\) for both orderings | NUMERIC negative: max \(0.585612\), never \(2/3\) | `results/neutrinos.json` |
| Minimal circulant PMNS branches | FALSIFIED: both no-mixing and trimaximal branches excluded | `results/pmns.json` |
| Direct quark Koide extension | FALSIFIED: \(Q_U\approx0.888\), \(Q_D\approx0.748\) at \(M_Z\) | `results/quarks.json` |
| HO-1 finite-core node | NUMERIC: complex-shift core keeps finite velocity/Q and N-converged winding at eps0=0.1a0 | `src/fluid.rs`; `results/rust_fluid.json` |
| Regularized 2p vortex | FALSIFIED: blob loops miss 2pi and density-floor velocity diverges with resolution | `src/fluid.rs`; `results/rust_fluid.json` |
| HO-2 finite-core radial shell | NUMERIC: monotone regular phase, vmax=10, Q=-49.875 with converged FD, zero m=0 circulation | `src/radial_shell.rs`; `results/rust_radial_shell.json` |
| HO-3 finite-core double shell | NUMERIC: both 3s nodes keep regular product phase, finite velocity/Q and local FD convergence; zero m=0 circulation | `src/multi_radial_shell.rs`; `results/rust_multi_radial_shell.json` |
| Small-domain single WZW model | FALSIFIED: 474 bounded models and 1,337,784 primaries, zero hits; N<=7 all-level inverse search also negative | `src/single_model_test.rs`; `tests/single_model_search.rs` |
| Exact Casimir-expression matches | PROVEN: SU(7)_1163, SU(17)_1153 and SU(23)_1147 each contain three integrable primaries matching the targets arithmetically; these witnesses are excluded as fundamental-pair channels by center charge (claim 79). SU(7)_1163 is lowest-rank/minimal-level within the N<=7, Dynkin-labels<=20 arithmetic search domain. | `src/single_model_test.rs`; `tests/single_model_search.rs` |
| Nematic-fluid UV picture | SPECULATION; structural F-O/Derrick checks only | `src/ (Rust core)` |

## What's Inside

```text
fluid-universe/
├── .aikit/                   <- project memory: ledger and decisions
├── .gitignore                <- transient AIKit state excluded
├── .github/                  <- CI and Dependabot configuration
├── COMMERCIAL.md             <- commercial licensing terms
├── LICENSE                   <- Aegean Science License 1.1 (ASL-1.1): free non-commercial research
├── LICENSES/                 <- REUSE license texts
├── REUSE.toml                <- Machine-readable SPDX metadata
├── ASSETS.md                 <- Asset/data manifest: what the license covers
├── assets/                   <- brand artwork and social preview
├── README.md
├── .gitattributes            <- LF line endings
├── Cargo.toml                <- dependency-free Rust crate
├── Cargo.lock                <- locked crate metadata
├── examples/                 <- standalone reproducible diagnostics
├── MIGRATION.md              <- Python-to-Rust migration map
├── src/                      <- Rust implementation and CLI
│   ├── circulant.rs          <- Koide/circulant algebra
│   ├── spectra.rs            <- neutrino, quark and PMNS checks
│   ├── rotor.rs              <- rotor sectors and wall tension
│   ├── derrick.rs            <- scaling and virial
│   ├── confinement.rs        <- Cornell-potential radial spectrum and Koide Q
│   ├── froggatt.rs           <- FN integer-charge mass ansatz and hierarchy test
│   ├── fn_scan.rs            <- joint FN charge scan over both hierarchy ratios
│   ├── modular.rs            <- theta-series singular moduli at Z3 CM points
│   ├── geometry.rs           <- exact Q=2/3 <=> 45-degree angle to (1,1,1)
│   ├── anomaly.rs            <- anomaly-free generation-charge no-go
│   ├── unified_model.rs      <- conditional Koide hierarchy comparison
│   ├── shape_freedom.rs      <- proof that p is free under the symmetry
│   ├── flux_quantization.rs  <- discrete-flux candidate to fix p (fails)
│   ├── wzw.rs                <- conditional SU(3)_3 conformal-weight phase
│   ├── wzw_crosscheck.rs     <- independent neutrino/quark sector cross-check
│   ├── quark_phases.rs       <- literature quark phases fail the hierarchies
│   ├── circulant_inverse.rs  <- exact no-go: quark hierarchies imply wrong Q
│   ├── phase_arithmetic.rs   <- delta rational-in-radians vs pi-multiple angles
│   ├── conformal_block.rs    <- conditional SU(N)_N weight comparisons
│   ├── monodromy.rs          <- cube identity arg(z^3)=Q; N=3 over-determination
│   ├── rep_scan.rs           <- exhaustive SU(3)_k rep scan: only leptons fit
│   ├── jordan_spectrum.rs    <- non-circulant J3(O) spectrum: B,C fit, D,T fail
│   ├── mass_convention.rs    <- CORRECTION: mixed-mass no-go was an artifact
│   ├── fibonacci_phase.rs    <- post-hoc delta=A^2/F^2 pattern + uncertainty correction
│   ├── gauge_running.rs      <- gauge couplings: SM non-unification, RG stability
│   ├── exceptional_scan.rs   <- E6_k quantum dimensions: no A^2/delta match
│   ├── exceptional_nonsimply.rs <- F4/G2 with correct root-length normalization
│   ├── monodromy_block.rs    <- SU(3)_3 Verlinde fusion and mixed-block monodromy
│   ├── so10_gut.rs          <- SO(10) mass test + MSSM gauge unification at 2e16 GeV
│   ├── amplitude_seesaw.rs  <- rational amplitudes + GUT-scale seesaw test
│   ├── su3.rs                <- SU(3) representation-dimension scan (candidate numerology)
│   ├── fluid.rs              <- fluid, vortex and Marcus closed forms
│   ├── radial_shell.rs       <- HO-2 finite-core radial-shell probe
│   ├── multi_radial_shell.rs <- HO-3 double-radial-shell probe
│   ├── water.rs              <- shallow-water analogue
│   ├── lorentz.rs            <- director anisotropy
│   ├── linalg.rs             <- Jacobi eigensolver and quadrature
│   ├── fft.rs                <- dependency-free radix-2 3D FFT
│   ├── unification.rs        <- parameter-free Koide condition and bridge gap
│   ├── mass_spectrum.rs      <- Z3 rotor with symmetry breaking and mass-ratio scan
│   ├── potential_family.rs   <- generalised (1-cos3phi)^p wall
│   ├── flux_sector.rs        <- flux-threaded rotor and level splitting
│   ├── spinodal.rs           <- tilted Z3 potential spinodal and curvature masses
│   ├── rg_sector.rs          <- one-loop RG flow of the Koide phase and ratio
│   ├── rg_crosscheck.rs      <- independent truncated lepton-running audit
│   ├── two_component.rs      <- coupled topological and Z3-ordered layers
│   ├── potts_sector.rs       <- Z3 centre/Potts transfer matrix and Koide ratio
│   ├── xy_z3.rs              <- 2D XY+Z3 model and topological winding
│   ├── quark_rg.rs           <- down-quark RG and the Koide ratio
│   ├── water_mechanics.rs    <- gravity-capillary dispersion and analogue horizon
│   ├── water_unification.rs  <- independent h=2 l_c fixation from wave-speed matching
│   ├── puddle.rs             <- exact depth condition and puddle-height exclusion
│   ├── variation.rs          <- exact Q=(1+CV^2)/3 identity and distribution scan
│   ├── poisson.rs            <- exponential population vs sample CV test
│   ├── orthogonal.rs         <- exact Q=2/3 from Laguerre L_3^(-1) zeros
│   ├── classical_scan.rs     <- remaining classical WZW families
│   ├── compact_identity.rs   <- compact algebraic identity and SU(Fib) test
│   ├── cosmology_validation.rs <- d=3 cosmological prediction checks
│   ├── d3_chain.rs           <- non-post-hoc d=3 and electric-charge derivation
│   ├── d3_neutrino.rs        <- d=3 neutrino prediction validation
│   ├── d3_only_synthesis.rs  <- complete measured-input-free d=3 parameter set
│   ├── d3_running.rs         <- input-calibrated 3/13 gauge-curve crossing
│   ├── d3_spectrum.rs        <- independent d=3 spectral-axiom checks
│   ├── d3_validation.rs      <- independent d=3 prediction validation
│   ├── dynamical_flow.rs     <- RG-flow test of compact-index targets
│   ├── ew_from_planck.rs     <- electroweak scale from the Planck scale
│   ├── exact_phase_labels.rs <- conditional WZW differences and corrected level-62 value
│   ├── fib_significance.rs   <- significance of the Fibonacci-phase pattern
│   ├── foot_geometry.rs      <- Foot preprint's geometric Koide check
│   ├── gauge_flavor.rs       <- weak-angle and flavor-amplitude relation
│   ├── gj_relation.rs        <- d=3 Georgi-Jarlskog b-tau test
│   ├── gravity_relation.rs   <- numerical gauge-gravity relation
│   ├── index_framework.rs    <- compact one-index sector framework
│   ├── index_uncertainty.rs  <- uncertainty-aware index-framework verdict
│   ├── informational_geometry.rs <- external d=3 constant identities
│   ├── natural_phase_labels.rs <- singlet braiding labels at natural levels
│   ├── nosusy_unification.rs <- no-SUSY gauge-gravity boundary test
│   ├── null_model.rs         <- rational-amplitude statistical null model
│   ├── peer_reviewed_37.rs   <- source-specific 3/13 angle comparisons
│   ├── phase_interpolation.rs <- single d=3 phase-rule interpolation
│   ├── scale_choice.rs       <- M_W versus M_Z scale-choice diagnostic
│   ├── sector_count.rs       <- d=3 derivation of the sector count
│   ├── single_model_test.rs  <- bounded Casimir-match searches and fusion constraints
│   ├── su2_monodromy.rs      <- exact higher-spin SU(2) fusion and monodromy
│   ├── single_phase_rule.rs  <- up-quark amplitude-precision clarification
│   ├── threshold_unification.rs <- one-threshold no-SUSY negative test
│   ├── up_amplitude_gauge.rs <- up amplitude from the weak mixing angle
│   ├── up_phase_resolution.rs <- up-quark tension with a d=3 phase
│   ├── vortex_unification.rs <- pre-registered vortex-core unification test
│   ├── wzw_phase_origin.rs   <- SU(3)_3 conformal-weight differences
│   ├── simulation.rs         <- 3D field core, Hopf/Z3 estimators, relaxation
│   ├── analog_metric.rs      <- acoustic metric and Doppler dispersion (D4)
│   ├── flatness.rs           <- curvature evolution and the tuning it needs (D8)
│   ├── reversibility.rs      <- the numerical arrow: precision needed to reverse (D6)
│   ├── bh_interior.rs        <- Kantowski-Sachs interior as a cosmology (D5)
│   ├── linking.rs            <- Gauss linking number of closed polygons (Band C1 core)
│   ├── quantum.rs            <- split-step Schrodinger solver (D10)
│   ├── quantum2d.rs          <- two-dimensional split-step solver (D11)
│   ├── superfluid.rs         <- Ginzburg-Landau field and quantised winding (D18/D9)
│   ├── walker.rs             <- walking-droplet pilot-wave model (D20)
│   ├── chern.rs              <- Chern number / charge quantisation (D22)
│   ├── kk.rs                 <- Kaluza-Klein mass tower (D21)
│   ├── advection.rs          <- advected order parameter: transport vs relaxation (D23)
│   ├── mirror.rs             <- mirror-sector N_eff accounting (D7)
│   ├── navier_stokes.rs      <- spectral 2-D vorticity solver (D13/D14/D15)
│   ├── radial_vortex.rs      <- Lamb-Oseen and Burgers vortex solver (D17/D12)
│   ├── rossby.rs             <- quasi-geostrophic Rossby dispersion (D16)
│   ├── vortex_lines.rs       <- vortex-line extraction and chaining from a phase field
│   ├── topology_guard.rs     <- sufficient sampled-grid homotopy certificate
│   ├── topoguard_independent.rs <- local-energy finite-difference re-derivation
│   ├── audit.rs              <- independent per-claim audit
│   ├── reports.rs            <- deterministic result regeneration
│   ├── verify.rs             <- G-001 two-process comparison
│   ├── lib.rs                <- crate root and check registry
│   └── esoteric/            <- ES-01..ES-18 hypothesis-generation track (separate from the core model)
│   └── main.rs               <- CLI
├── tests/                    <- Rust integration tests
│   ├── integration.rs        <- crate-level test suite
│   ├── radial_shell.rs       <- HO-2 radial-shell regression tests
│   ├── multi_radial_shell.rs <- HO-3 double-shell regression tests
│   ├── single_model_search.rs <- bounded SU(N)_k search regression
│   ├── su2_monodromy.rs      <- higher-spin fusion and monodromy witness
│   └── suite/                <- periodic homotopy certificate controls
├── claims.md                 <- claim ledger with statuses and kill tests
├── AUDIT_COVERAGE.md         <- independent-audit coverage inventory
├── CHANGELOG.md              <- append-only corrections and retractions
├── SCORECARD.md              <- one-line status per claim
├── paper/                    <- two LaTeX documents, separate scopes
└── results/                  <- rust_*.json|md regenerated by the Rust binary
```

## Conventions and Non-Negotiables

- Every number in prose must regenerate from `cargo run -- regenerate`; the JSON records a non-cryptographic fingerprint of the check results and an in-process determinism check. Run `cargo run -- verify` separately to compare the available audit records in two processes.
- Labels: **derived**, **assumed**, **analogy**, **speculation**. A numerical fit is not a derivation.
- No production 3D simulation number is cited until `src/simulation.rs` passes its full baseline test set. Earlier lost-run numbers (\(|H|\sim0.16\), \(Z_3\sim0.72\), \(N=36\)) are **not** used.
- Negative results are kept. Corrections go to `CHANGELOG.md`; they are not silently edited.
- The Z3/Koide/RG paper must stand without any fluid-universe material.

<!-- aegean:brand-assets:start -->
## 🎨 Brand Assets

> **AI-Generated Brand Artwork.** The banner and logo are **AI-generated brand assets**. They are illustrative and may not literally depict every feature or the full project scope.
<!-- aegean:brand-assets:end -->

## 📜 License

Free for non-commercial research and teaching under the Aegean Science License 1.1 (ASL-1.1); see [LICENSE](LICENSE). It allows publication, reproducibility sharing, text/data mining and non-commercial ML training. Commercial or industry-sponsored use needs the Aegean Commercial License 1.0 (ACL-1.0); see [COMMERCIAL.md](COMMERCIAL.md).
