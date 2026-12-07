# Scorecard

One line per claim. See `claims.md` for the full statement, evidence, and kill test.

| ID | Status | One-line result |
|---|---|---|
| 1a | PROVEN | Exact Fourier and trace algebra gives the signed-root identity for real a != 0; a separate coefficient check agrees in two processes. |
| 1b | FALSIFIED | Z3/circulant alone does not predict \(Q=2/3\); 3 parameters fit 3 masses. |
| 1c | PROVEN | Signed-root Q=2/3 iff \(\lvert c\rvert/\lvert a\rvert=1/\sqrt2\) for a != 0; exact coefficients and negative-a control agree in two processes. |
| 1d | FALSIFIED | The \(Q(a,c)\) identity fails for physical masses when a signed eigenvalue is negative. |
| 2a | PROVEN | The matrix is Hermitian, not complex symmetric. |
| 2b | PROVEN | Eigenvectors are DFT columns, independent of \(\delta\). |
| 3a | NUMERIC | \(Q=0.666664463\), \(r=0.707104444\), \(\sigma_Q=5.1\times10^{-6}\); reproduced from `make results`. |
| 3b | FALSIFIED | MS-bar \(Q(M_Z)=0.6678240\ne2/3\). |
| 4a | FALSIFIED | Exact one-loop RG invariance of \(\lvert c\rvert/a\) is false. |
| 4b | NUMERIC (truncated) | Corrected diagonal model gives delta Q = +3.1195e-6, delta r = +3.3030e-6; omitted effects are not tested. |
| 4c | RETRACTED | Earlier 2-loop drift estimate had no evidence. |
| 5a | PROVEN (numeric) | Fourier spectrum converges; \(E_0=0.89118616\), \(E_1=1.31703451\). |
| 5b | UNVERIFIED | Selected free-rotor levels have an independent grid check; universal proof coverage remains open. |
| 5c | FALSIFIED | \(E_1=E_2\) exactly; naive map yields two distinct roots. |
| 5d | FALSIFIED | \(c/a\le1/2\) is false; \((10,1,1)\) gives \(c/a=0.75\). |
| 6a | PROVEN | \(T=(8/3)\sqrt\mu\) verified analytically and by quadrature. |
| 6b | UNVERIFIED (general bound) | The old equality condition was false: y-independence alone does not imply a minimum-energy wall. |
| 6c | FALSIFIED | Exact reduction false; \(I_{\rm eff}\) log-divergent for a \(1/r^4\) tail. |
| 7a | NUMERIC (negative) | \(Q_\nu^{\rm max}=0.585612\) (NO), \(0.500007\) (IO); never reaches \(2/3\). |
| 7b | FALSIFIED (ill-posed) | Both minimal circulant branches excluded; \(\theta_{13}\)-only wording is not general. |
| 8 | FALSIFIED | \(Q_U\in[0.8876,0.8926]\), \(Q_D\in[0.7385,0.7481]\); no scale reaches \(2/3\). |
| 9 | UNVERIFIED (null) | 2/9 closest at 0.407\(\sigma\); look-elsewhere \(p=7.93\times10^{-4}\); not promoted. |
| 10 | PROVEN (equal K) | \(\omega^2=(K/\rho)k^2\); 2 transverse modes; no photon; preferred frame. |
| 11a | FALSIFIED | No metric; preferred frame; \(\xi=1.00348\) for \(K=(1,2,3)\). |
| 11b | UNVERIFIED | No one-loop anisotropy/RG analysis. |
| 12a | UNVERIFIED (not applicable) | Photon bounds do not directly constrain neutral director modes. |
| 12b | PROVEN (conditional) | Equal \(K\): \(\xi=0\); O(1) \(\xi\) excluded if a photon coupling existed. |
| 13a | FALSIFIED | \(RP^2\) has no Z3 factor; \(\cos3\phi\) inserted by hand. |
| 13b | UNVERIFIED (null) | Rank-3, three-nematic, and 3-fold-lattice extensions all require an inserted Z3. |
| 14a | PROVEN | \(d=3\) exponents \((1,-1,3)\); virial \(E_2-E_4+3V=0\). |
| 14b | UNVERIFIED | Pure-FN N=64: near-stationary H=1 candidate (RMS 0.00315); not a stability proof; the scale candidate (14d) and the pure-FN candidate (14e) are both saddles; a saddle-escape search collapses to H=0.24-0.32; a length scan 8-14 is a saddle at every length. |
| 14c | NUMERIC (candidate) | Scale iteration: virial 0.00961, H=0.99730, RMS 0.0030. |
| 14d | FALSIFIED | Validated tangent Hessian: min -5.799863, 8 negative modes at N=64; the scale candidate is a saddle. Independent Rust Lanczos reproduces min -5.799300 at 40/80 steps (>=41 negative Ritz values; the 8-mode count is basis-dependent). |
| 14e | FALSIFIED | Pure-FN N=64 candidate: min -2.600799, 8 negative modes; a saddle. |
| 15 | UNVERIFIED (N=96 extension) | N=64 production scan (`make production`, <15 min): native H=0.78800, 2x upsampled H=0.98924, Z3=0.60743, max bond 1.480; at N=96 (3000 steps, same t) native H=0.99994, upsampled H=1.00000, but Z3=0.17207 and force RMS 0.01495; a same-N dt check gives \|dZ3\|=4.6e-6; a checkpointed extension to t=6.0 raises Z3 through 0.172→0.599 but native H falls to 0.97262, max bond rises to 0.857 and force RMS is 0.01075; the final state fails H, force and resolution, so no verified coexistence. |
| 16 | UNVERIFIED (none found) | Seven candidate classes audited; no new falsifiable prediction. |
| 17 | FALSIFIED | Vortex knots T(2,3),T(2,5),T(2,7): energy ratios 1:1.44:1.94, Q=0.339, not 2/3; needs m∝E^12.3 or an exponentially small core. |
| 18 | FALSIFIED | One-parameter hierarchies fail: geometric tau 11.3x high; power law fitted to muon gives +34.5% tau and Q=0.696; fitted to Q gives -32.5% tau. |
| 19 | FALSIFIED | Real Z3 rotor with second harmonic and flux: max Q=0.3376, zero-flux degeneracy exact, deep wells Q→1/3; no 2/3. |
| 20 | NUMERIC (verified) | Madelung dictionary: free Gaussian L2 8.8e-13, coherent state 1.2e-4, continuity 3.3e-7, Euler 6.1e-3; exact representation, not a microphysical derivation. |
| 21 | NUMERIC (verified) | Nelson stochastic kinematics: OU variance 0.500625 vs 0.5; ground-state L1 0.0177; free-packet L1 0.0195; exact-density drift, so a consistency check. |
| 22 | PROVEN (Ermakov) | Gaussian Madelung reduction: σ²=0.5 is the effective-potential minimum; energy drift 2.8e-12; small-oscillation period 3.141600 vs π (2.3e-6). |
| 23 | PROVEN (moving center) | Displaced Gaussian decouples into x0''=-ω²x0 and the Ermakov width; center period 6.284000 vs 2π, width error 0, energy drift 7.1e-15. |
| 24 | FALSIFIED (node phase slip) | First excited state: density node at x=0, phase jump π, phase-gradient max scales as dx^-1 (slope -1.000000000); regular Q matches away from the node but the node is singular. |
| 25 | PROVEN (Coulomb balance) | Hydrogen 1s: a0=1, E=-0.5, normalization 1.000000000000, force residual 0; wrong radius gives -0.5. SI: a0=5.291773369e-11 m, E=-13.605687 eV. |
| 26 | NUMERIC (2p vortex) | 2p_(m=±1): circulation 2π, axial angular momentum 1, most-probable radius 4a0, radial normalization 1; m=0 has no vortex. |
| 27 | PROVEN (acoustic horizon) | Shallow water h=0.1 m, Q=1e-3 m³/s: c=0.990454 m/s, rH=1.606888e-3 m, κ=610.497 m/s², TH=7.422e-10 K; g_tt=0 at the horizon; long-wavelength only. |
| 28 | PROVEN (capillary validity) | Water ell_c=2.726879e-3 m; lab r_H 1.607 mm is capillary-dominated (ratio 2.8798); r_H>=10 ell_c requires Q>=1.697e-2 m³/s; Q=0.05 gives ratio 1.152e-3. |
| 29 | PROVEN (dispersive horizon) | ω_c=84.824 rad/s (13.5 Hz); horizon ratios 1.000013 at 0.1 rad/s, 1.151520 at 10, 5.192407 at 100; long-wavelength metric valid below ~1 rad/s. |
| 30 | PROVEN (radial separatrix) | Outgoing speed changes sign at r_H (-0.110 at 0.9r_H, +0.090 at 1.1r_H); ray times match analytic to 2e-6; peeling rate c/r_H = 12.327610 s^-1, surface gravity c^2/r_H = 12.209936 m/s^2. |
| 31 | NUMERIC (horizon blocking) | 1D packet: horizon transmitted fraction 2.436e-6, final center -2.066667 m; uniform control transmits 1.000000, center 4.433333 m. The prescribed flow is a kinematic analogue. |
| 32 | NUMERIC (cavity scale) | Hydrated electron: capillary cavity R=2.858 Å, E=0.933 eV vs observed 1.7 eV (factor 1.8); screened hydrogen a*=41.5 Å, E=-2.2 meV, ruled out. |
| 33 | NUMERIC (negative; required depth 3.715 eV) | Finite well: at R=2.858 Å/Born (2.487 eV) only 1s (E=-0.528 eV), no 1p; max Born-depth s->p gap 0.615 eV; a 1.7 eV gap needs V0=3.715 eV at R=3.181 Å (1.481 eV above Born). |
| 34 | NUMERIC (bound-free peak 1.023 eV; extra depth 1.202 eV) | Born-depth bound-free peak 1.023 eV (sum rule 0.986), below 1.7 eV; a 1.7 eV peak needs V0=3.689 eV (extra 1.202 eV, 0.869 of the optical reorganization energy 1.383 eV). |
| 35 | NUMERIC (two-observable inversion; R=3.732 Å, V0=4.998 eV) | VDE 3.27 eV + 1.7 eV absorption force bound-bound; finite well needs R=3.732 Å, V0=4.998 eV (E1s=-3.27, E1p=-1.57), vs capillary R=2.858 Å/Born 2.487 eV; 30.6% larger, 2.01x deeper. |
| 36 | NUMERIC (hard depth bound; Woods-Saxon scan) | VDE 3.27 eV > Born 2.487 eV, so the depth is 0.783 eV too small independent of shape; soft-wall scan: a=1.0 Å R=3.687 Å/V0=5.920 eV, a=1.5 Å R=3.078 Å/V0=6.643 eV (2.67x Born); softness trades radius for depth. |
| 37 | NUMERIC (pressure-balance radius 3.973 Å; VDE-matched gap 1.344 eV) | Fixed-V0 pressure balance: Born depth R=3.973 Å (not 2.858), binding 1.177 eV, gap 1.133 eV; VDE-matched V0=4.611 eV gives R=4.336 Å, gap 1.344 eV, not 1.7 eV. |
| 38 | NUMERIC (reorganization relation; 11.9% residual, 1.87σ) | VDE-optical difference 1.57 eV vs water λ=1.383 eV at R=2.858 Å (residual 0.187 eV); required R=2.518 Å (0.881x capillary); pressure radius 3.973 Å gives λ=0.995 eV (0.634x), inconsistent. |
| 39 | NUMERIC (Born cavity R=2.444 Å; λ=1.617 eV; VDE 3.317 eV, 0.47σ) | Self-consistent Born cavity R=2.444456 Å, V0=2.907799 eV, E1s=-0.436572 eV, no 1p; λ=1.617133 eV predicts VDE 3.317133 eV (0.47σ); required R=2.518 Å (1.030x equilibrium). The 1.7 eV feature is water reorganization, not 1s→1p. |
| 40 | NUMERIC (Marcus FWHM 0.681 eV; reference 0.706-0.773 eV) | λ=1.617 eV predicts FWHM 0.680915 eV at 300 K (0.964x classical 0.706, 0.881x quantized 0.773); width scales as sqrt(T): 0.556 eV at 200 K, 0.735 eV at 350 K. |
| 41 | NUMERIC (temperature slope -1.068 meV/K vs observed 2.4-2.8) | Water ε_s(T)/γ(T) Born cavity: R 2.420→2.481 Å, λ 1.6376→1.5895 eV over 0-45°C; slope -1.068 meV/K (38-45% of observed); FWHM 0.6538→0.6952 eV. Nonzero but insufficient; residual points to non-cavity/bare gap. |
| 42 | NUMERIC (residual 1.33-1.85 meV/K) | Cavity λ slope -1.068 and 1/R geometric slope +0.947 have opposite signs and net -0.121 meV/K, 4.3-5.1% of the observed 2.4-2.8 meV/K shift; residual 2.52-2.92 meV/K (1.45-1.85 meV/K with the geometric term alone) requires a temperature-dependent gap or non-cavity structure. |
| 43 | FALSIFIED (Gaussian-only shape; scaling survives) | Fixed-λ Marcus Gaussian vs observed: width-ratio diff 0.0495 (HWHM 0.0357) vs 0.05 — scaling survives; Jou & Freeman two-Gaussian widths 0.71 vs 0.37 eV (ratio 1.92, diff 0.92 > 0.15) plus power-law tail n=4.4 — single symmetric Gaussian falsified. |
| 44 | FALSIFIED (shared-λ two-state; not independent of 43) | IF the 0.71/0.37 eV components were two Marcus states sharing λ=1.617 eV, both widths 0.681 eV (ratio exactly 1); observed 1.9189, diff 0.92 > 0.15 — assignment killed; λ₁≠λ₂ would fit but predict nothing. |
| 45 | FALSIFIED (two-component join; not independent of 43-44) | Gaussian-red (HWHM 0.3400) + n=4.4 blue-tail join at 1.72 eV predicts R=0.8632, FWHM 0.6334 eV; observed side widths give R=1.5857 (diff 0.72 > 0.15), FWHM 0.7868 (10.3% vs 5%) — join killed on both legs; non-Marcus shape required. |
| 46 | NUMERIC (two-branch representation; not independent of 20/24/26) | Exact split psi_1=s·|psi_1| gives identity residual 0, node density 0, slip pi, gradient slope -1.0000000000000002 (gate 0.01); 2p circulation 2pi/loop equal (gate rel 1e-6), radius 4.0, norm 1.0 — zero parameters, no dynamics; Wallstrom imposed on rho=0-excluding loops. |
| 47 | NUMERIC (radial-node generality; not independent of 20/24/25/26/46) | Exact split R_20=s·|R_20| gives node 2.0, slip pi, norm 1.0, overlap ~0, peaks 0.7639/5.2361 (gate 1e-6); 1s balance 0 and 2p loop 2pi preserved — zero parameters, no dynamics; no circulation claimed for the shell. |
| 48 | NUMERIC (osmotic-closure no-go; shares kinematics with 21) | Stationary FP with b=D*grad(ln rho) is the identity for every smooth positive rho; slopes -1.98..-2.00 universal, sigma-map flat (worst 5.7e-11), monotone decrease — no selection in osmotic data; selection lives in HJ leg (claim 22). Absolute residual gate retired as miscalibrated. |
| 49 | NUMERIC (Ritz width-selection; shares 0.5 with 21/22/48) | G-M Ritz trial selects sigma^2=nu/omega=0.5 (maximum, curvature -2.0); Yasui strictly decreasing, no extremum; nu/omega law at omega=2, mass=2 (both 0.25) — Newton-refined exact, zero parameters; trial class only, no full variation. |
| 50 | NUMERIC (Ritz saddle; shares 0.5 with 21/22/48/49) | 2D Ritz trial stationary at (0.5, 0) exact with mixed curvature (-4.0, +1.0): min in drift-rotation, max in width — Pavon saddle projected; Yasui selects c=0, no finite width; scaling omega=2 gives 0.25 — zero parameters; trial class only, no full variation. |
| 51 | NUMERIC (variational dynamics; shares Ermakov with 22) | Time-dependent Gaussian Ritz: discrete extremum is constant sigma_q (4 starts, residuals 2.2e-16); discrete EL is Ermakov term-by-term; release period pi (5.2e-7) and pi/2 at omega = 2 — zero parameters; trial path only, no full-field claim. |
| 52 | NUMERIC (Yasui discriminator; shares twin control with 51) | Yasui trial collapses monotonically (floor-hits 0.793/0.773/1.151, 0 upward crossings) while identical G-M twin oscillates at pi — sign discriminates; quadrature match 3.49e-08; scaling omega=2 floor-hit 0.396 — zero parameters; trial class only, no full-field claim. |
| 53 | NUMERIC (center-width co-emergence; shares Ermakov with 22/48/51) | One G-M action splits additively: constant (0, sigma_q) extremum (5 starts incl. displaced mu), mu period 2pi and sg period pi jointly, EL is Ermakov term-by-term, mixed sector exactly decoupled — zero parameters; trial path only, no full-field claim. |
| 54 | NUMERIC (fixed-endpoint bridge; shares Ermakov with 22/48/51) | Pinned-endpoint G-M action selects exactly two Pinney branches (B_1 primary, B_2 bounce); 6 Newton starts land on one (no third attractor), action diff 2.7e-08, Jacobi zero-free; scaling omega=2 preserves two branches — zero parameters; trial path only, no full-field claim. |
| 55 | NUMERIC (discriminator; shares Ermakov with 22/48/51/54) | Yasue 2-path: center tracks Newton (dev <= 9.9e-9), width collapses (hits 0.783/0.793/0.962 < pi, 0 returns); G-M twin co-oscillates (2pi/pi); BVP single arc recorded (0.70812/0.80723, residual <= 8.5e-11) — zero parameters; trial path only, no full-field claim. |
| 56 | NUMERIC (family; shares Ermakov with 22/48/51/54/55) | c<0 Pinney family (AC-B^2=-nu^2, not fitted): B_1=0.3660254038 attains recorded arc (6.3e-08), B_2=-1.3660254038 killed sibling (s^2<0); Jacobi zero-free (Yasue Q<0); scaling preserves structure; nu->0 bridge 1.0823922003*a — zero parameters; trial BVP only, no full-field claim. |
| 57 | NUMERIC (action; shares Ermakov with 22/48/51/54-56) | Midpoint discrete Yasue action on B_1 arc = analytic quadrature (2.04e-07); probe flat (<=4.9e-08, 2 shapes); nu=0 equals closed form -0.2071067812 (7.4e-08); scaling preserved; B_2 structural — zero parameters; trial BVP only, no full-field claim. |
| 58 | FALSIFIED (no re-selection; saddle, not minimum) | Unstructured G-M field escapes far below the bank at both tiers (coarse -3.26, fine -1.59 from the bridge itself, still descending); Hessian has negative directions; vacuum exploit diagnosed; nu=0 control approaches its bank (-0.23844 vs -0.23852814) — trial-class stationarity results stand; only the minimum reading dies. |
| 59 | UNVERIFIED (ladder_attainment; path_match) | Widened Hermite trial: K0 at bank (J=-0.390647 grad 4.6e-07 attrib 9e-06); K2 J-matches (4.1e-05) but shape fails (c2 0.0547 attrib 0.00518); K4/K6 non-converged; nu0 K=0 both converged (J=-0.23852652); no escape, no reversal — smooth-class minimality undecided; shares Ermakov with 22/48/51/54. |
| 60 | NUMERIC (finite-core regularized defect at eps0; HO-1 probe only) | Complex-shift core eps0=0.1a0: slope -1.0 intact; slip 3.12158 (diff 0.0200) monotone; Q -49.5 finite, FD N-converged (0.24% vs analytic, 0.73% step); far Q 1.003992; vmax 10 — single-valued core survives HO-1 kill test; 2p is claim 61 and 2s is claim 62. |
| 61 | FALSIFIED (regularized 2p vortex insufficient) | Blob loops 0.5/0.8/0.997506 of 2pi (all miss 1e-6 incl. far by 2.5e-3); floor holds 2pi but vmax N/10 diverges; umax 5.0 finite — capping and quantization incompatible in-core; singular phase / multi-component open; HO-1 (60) stands; 2s is tested in claim 62. |
| 62 | NUMERIC (finite-core regularized HO-2 radial shell at eps0) | Complex-shift 2s shell with u=rR: singular slope -1; phase slip 3.086078759467 within the frozen deficit bound; vmax 10; Q=-49.875 with FD fine/step errors 0.25%/0.74%; m=0 circulation 0; norm error 2.678e-12 — local radial core survives; no energy or dynamics claim. |
| 63 | NUMERIC (finite-core regularized HO-3 double radial shell at eps0) | 3s nodes 1.901923788647/7.098076211353; both singular slopes -1; product-phase slip 6.203291923082 within the summed bound; vmax 10.003702332469; Q=-49.843277943473/-49.971578003293 with local FD fine/step errors <=2.53e-5/7.57e-5; m=0 circulation 0; norm error 2.071e-10 — multi-node local core survives; no energy or dynamics claim. |
| 64 | FALSIFIED (bounded single-WZW-model existence) | Exact SU(N)_k enumeration covers 474 models and 1,337,784 integrable primaries with zero model containing all three phases; natural assignments remain SU(3)_9, SU(2)_13 and SU(3)_49. Larger N/k/labels not excluded. |
| 65 | PROVEN (explicit single-WZW-model existence and non-uniqueness) | SU(17)_1153 and SU(23)_1147 each have three exact integrable primaries matching 2/9, 1/10 and 2/39. The N<=7 all-level inverse search remains negative over 19,530 primaries. Existence is proven; physical model selection and dynamics are not. |
| 66 | PROVEN (lowest-rank explicit host in the searched domain) | SU(7)_1163 has three exact integrable witnesses for 2/9, 1/10 and 2/39. Relaxed all-level search: N<=7, labels<=6, sum<=24; 125,888 primaries, 1,259 any-phase models, one all-phase hit. Physical selection remains open. |
| 67 | FALSIFIED (bounded lower-rank existence) | All-level inverse search over N<=6 and Dynkin labels<=20 examines 4,288,305 primaries and 5,499 any-phase models with zero all-phase hits. Labels above 20 remain open. |
| 68 | PROVEN (minimal-level host in the widened domain) | SU(7) search with labels<=20 and k<1163 examines 85,766,121 primaries and 244 any-phase models with zero all-phase hits. Combined with claim 67, SU(7)_1163 is lowest-rank/minimal-level in the N<=7, labels<=20 domain. Physical selection remains open. |
| 69 | PROVEN (minimal label-sum witnesses at SU(7)_1163) | Fixed-level search over 85,766,121 primaries finds minimum sums 16/10/6 for 2/9, 1/10 and 2/39. Witness complexity is reduced; physical selection remains open. |
| 70 | PROVEN (canonical minimal witnesses at SU(7)_1163) | Minimal-sum families contain 4/2/2 representatives; the current vectors are exactly the lexicographic minima. Witness choice is canonicalized; physical host selection remains open. |
| 71 | NUMERIC (canonical SU(7)_1163 conformal data) | Exact weights 934/4095, 289/2730, 2/35; quantum dimensions 1.136e11, 4.072e8, 4.569e5 ordered lepton>down>up. No mass relation is asserted. |
| 72 | FALSIFIED (direct SM conformal embedding) | All known hosts have c>12: SU(7)_1163≈47.71, SU(17)_1153≈283.82, SU(23)_1147≈517.62. Equal central charge is necessary, so direct embedding is impossible; the smallest host's remaining coset has c>=6964/195≈35.71. |
| 73 | NUMERIC (chosen block current-algebra subsector) | SU(3)_1163 x SU(2)_1163 x U(1)^2 has c=8812057/679195; the coset has c=920175833/26488605. One of the three block-centralizer U(1) directions remains in the coset; hypercharge and dynamics are not established. |
| 74 | NUMERIC (chosen hypercharge census) | The `21 + 3 anti-7` representation has 42 weights in the recorded 6Y bins. Nonabelian assignment is addressed in 75; physical realization remains open. |
| 75 | NUMERIC (representation branching) | Independent exterior-product and weight routes give `10 + anti-5 + 2(5 + anti-5) + 7 singlets`; physical realization and anomalies remain open. |
| 76 | NUMERIC (conditional local cubic anomaly) | For hypothetical left-handed Weyl fields in `21 + 3 anti-7`, the local SU(7) cubic anomaly cancels; global anomalies and physical realization remain open. |
| 77 | NUMERIC (conditional SU(2) doublet parity) | The same assignment contains eight SU(2) doublets, so the original doublet-parity obstruction is absent; other global questions remain open. |
| 78 | NUMERIC (conditional local subgroup anomalies) | Five specified SU(3), SU(2), U(1) and mixed gauge-gravitational coefficients vanish with q=6Y; other global questions remain open. |

| 79 | NUMERIC (canonical witness center-charge exclusion) | All nine witnesses fail the necessary center-charge condition for fundamental/antifundamental pairs. |
| 80 | NUMERIC (SU(3)_3 sphere blocks) | Four fundamentals give dimension 0; two fundamentals and two antifundamentals give dimension 2. |
| 81 | NUMERIC (all-rank fundamental-pair obstruction) | No SU(N) level admits both 2/9 and 2/39 among the specified pair-channel exponent magnitudes; other representations and phase conventions remain open. |

| 82 | NUMERIC (full-monodromy modulo-one obstruction) | Both target phases remain incompatible for fundamental pairs even allowing either orientation; other fields and single-braid conventions remain open. |

| 83 | NUMERIC (higher-spin SU(2) witness) | One post-hoc SU(2)_2338 external representation admits three channels with the target full-monodromy phases in a common reversed orientation; physical interpretation remains open. |

| 84 | NUMERIC (SU(2) identical-field minimal level) | Denominator divisibility and exhaustive fusion checks exclude all lower levels; 2338 is minimal only under the stated full-monodromy assumptions. |

| 85 | NUMERIC (SU(2) common-orientation minimum spin) | A level-7018 witness has spin 144; an all-level bounded enumeration excludes smaller external spins in the stated identical-field scope. |

| 86 | NUMERIC (SU(2) independent-orientation minimum spin) | Spin 90 at level 2338 is minimal if each target may choose its own orientation; that physical assignment is not established. |

| 87 | FALSIFIED (SU(2) direct SM conformal embedding) | Every SU(2) host has c<3 while the positive-level SM gauge algebra has c>=4; additional sectors remain open. |

| 88 | FALSIFIED (standalone SU(2) weight-one gauge currents) | Three host currents cannot contain twelve gauge currents, even without conformal embedding; extensions remain open. |

| 89 | NUMERIC (decoupled gauge-current product) | SU(2)_2338 x SU(3)_1 x U(1) retains the phase witness, whose weak representation has dimension 559; physical matter is not derived. |

| 90 | NUMERIC (sampled-grid homotopy certificate) | The N=32 analytic field and a small rotation pass a sufficient hemisphere test; historical production topology is not certified. |

| 95 | NUMERIC (800-step adaptive certificate) | Production and two independent processes find positive separators for every sampled transition; continuum and historical results remain open. |
| 94 | NUMERIC (600-step certificate limit) | Two independent processes reproduce the first inconclusive mean-guard transition at 596; no topology change is established. |
| 93 | NUMERIC (mean-direction certificate) | Two independent processes certify the 200 sampled transitions with a positive cell-mean margin; continuum and historical runs remain open. |
| 92 | NUMERIC (200-step sampled trajectory) | Two independent processes reproduce 45 inconclusive transitions, first at 156; this is not evidence of topology change. |
| 91 | NUMERIC (short monitored relaxation) | Two independent finite-difference processes agree with the 20-step sampled-path probe within frozen tolerances; long-run and continuum evidence remain open. |
| 96 | PROVEN (denominator bound) | In the standard SU(N) normalization every affine monodromy exponent has reduced denominator dividing 4N(k+N); hosting {2/9,1/10,2/39} needs 585 | N(k+N), giving k+N=585 classes and explaining the SU(2)_2338 and SU(7)_1163 levels. |

Claim audit: two Rust processes produced 123 matching audit records. Every PROVEN/NUMERIC/VERIFIED claim ID is mapped to audit records in `AUDIT_COVERAGE.md` (claims 62/63 reviewed last among the original gaps, with closure records; claims 1a/1c/2a/2b also carry exact-arithmetic records in `verify`; claim 7a carries the full scan+corners record; claim 3a's Monte Carlo is independently re-derived; claims 46/47 carry split-identity records); FALSIFIED/UNVERIFIED/RETRACTED IDs are outside that inventory by convention, and several mapped claims still carry scope caveats there, so complete G-001 coverage is not established by the count alone.
