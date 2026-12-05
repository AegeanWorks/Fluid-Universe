# Audit coverage inventory

This is a working inventory of G-001 evidence, not a claim-acceptance report.
Before the domain and RG corrections on 2026-11-28, `claims.md` contained 79 numbered rows marked PROVEN, NUMERIC,
or VERIFIED; `results/rust_audit.json` now contains 106 audit records. Their
counts cannot be compared directly: a claim can need several checks, a record
can cover only part of a claim, and a record can test a different proposition.
The two-process `verify` command compares audit records; it does not establish
that every accepted claim has been independently re-derived.

The following links are **related evidence only**, not a finding that the full
claim satisfies G-001. Audit identifiers are in `src/audit.rs` and the generated
`results/rust_audit.json`; ledger statements and caveats are in `claims.md`.

| Ledger ID | Related audit record(s) | Coverage still to assess |
| --- | --- | --- |
| 1a | `audit.q_identity`, `audit.circulant_dft_eigenvectors`; `examples/koide_exact_audit.rs` | The audit records remain sampled. A separate exact Fourier/trace coefficient check and written derivation cover the signed-root identity; two separate processes agree. The standalone check is not in `verify`. |
| 1c | `audit.koide_ratio_condition`; `examples/koide_exact_audit.rs` | The audit record remains sampled. A separate exact polynomial check and written iff derivation cover a != 0, including a negative-a control; two processes agree. The standalone check is not in `verify`. |
| 2a | `audit.circulant_matrix_structure` | Checks sampled Hermiticity and one generic nonsymmetry example; a universal symbolic derivation remains to be assessed. |
| 2b | `audit.circulant_dft_eigenvectors` | Checks the DFT equation on sampled inputs; parameter independence for all inputs remains to be established symbolically. |
| 4b | `audit.rg_corrected_drift`, `audit.r_invariance` | Log-state and linear-state integrators agree on r and phase drift; the former also computes Q. Two audit processes agree and a step refinement passes. This covers only the documented diagonal top/bottom truncation, not omitted effects. |
| 3a | `audit.measured_pole_fit`, `audit.measured_pole_parameters` | Check measured-mass a, c, phase, ratio, Q and linearized uncertainties using independent errors. The original Monte Carlo remains to be assessed. The separate `audit.tau_prediction` checks a different proposition. |
| 5b | `audit.free_rotor_grid` | Independent periodic-grid quadratic form checks selected modes and convergence at I=1 in two processes; the all-mode, all-I proof remains unverified. |
| 5a | `audit.rotor_spectrum_convergence` | Rebuilds the sector matrices at four cutoffs and embeds the ground states on an N=2048 grid for a Rayleigh-quotient check; four finite cutoffs and one grid do not prove a continuum limit. |
| 6a | `audit.wall_tension`, `audit.wall_tension_scaling` | Simpson and a Richardson-extrapolated trapezoid independently reproduce the shape integral, and the mu-homogeneity is checked at four values; the factorization makes the scaling exact, while the quadratures remain numerical evaluations of the shape integral. |
| 6b | `audit.wall_equality_counterexample` | Two processes independently reproduce the higher energy of a y-independent nonminimal wall. The general lower bound still needs a complete independent audit. |
| 7a | `audit.neutrino_q_max` | The audit tests an oppositely worded proposition and labels it FALSIFIED; verify the full scan and uncertainty corners before mapping its verdict to the ledger claim. |
| 10 | `audit.equal_k_isotropy` | Checks equal-K isotropy; assess the full dispersion statement. |
| 14a | `audit.derrick_virial` | Checks the d=3 scaling and virial example; assess the complete stated relation. |
| 40 | `audit.marcus_width` | Checks the specified width and scaling; assess the stated reference comparison. |
| 22 | `audit.ermakov_width_minimum` | Bisects the effective potential for the width minimum, integrates the released width by RK4, and measures the pi period in two processes; it re-derives the reduction's fixed point and small oscillations, not the full field dynamics. |
| 20 | `audit.madelung_free_gaussian` | Propagates a free Gaussian with a local split-step Fourier integrator, extracts the density, velocity and quantum pressure, and checks continuity and Euler in the core with dx^2 refinement in two processes; the coherent-state harmonic-oscillator leg of the claim is not covered. |
| 27 | `audit.water_horizon_derivation` | Bisects the flow profile for the horizon, takes the surface gravity from the radial derivative, and checks the g_tt sign change in two processes; it re-derives the long-wavelength closure, not the capillary or scattering behaviour of claims 28-31. |
| 30 | `audit.water_ray_separatrix` | Recomputes the outgoing and ingoing ray speeds, integrates the outgoing ODE and matches the analytic ray time in two processes; it also separates the coordinate-time peeling rate c/r_H from the surface gravity c^2/r_H, correcting the earlier conflation. |
| 29 | `audit.water_dispersive_horizon` | Re-derives the capillary-gravity dispersion, group velocity and horizon wavenumber locally and matches all five recorded horizon ratios to 4.6e-7 in two processes; it does not test the wave-packet scattering of claim 31. |
| 26 | `audit.hydrogen_2p_vortex` | Rebuilds the 2p radial function, bisects its probability maximum, and derives the vortex circulation, loop integral, azimuthal velocity and angular momentum with the m=0 control in two processes; it identifies the angular-node defect and does not compute the 2p energy. |
| 25 | `audit.hydrogen_1s_coulomb_balance` | Rebuilds the 1s density and its quantum pressure, checks normalization, the constant Q+V and the zero force residual at four radii, and confirms the wrong-radius control in two processes; it re-derives the stationary balance and not the full dynamics. |
| 21 | `audit.nelson_stochastic_kinematics` | Runs a deterministic Euler-Maruyama sample for the oscillator and the free packet, checks the stationary and final variances and compares histograms with the exact densities in two processes; it validates the stochastic kinematics with the exact drift and not a self-consistent derivation. |
| 23 | `audit.coherent_moving_center` | Integrates the coupled displaced-Gaussian system, matches the cosine center at two end times, confirms the pinned width, measures the period by interpolated zero crossings and bounds both energy drifts in two processes; the first excited state's node singularity remains outside the check. |
| 28 | `audit.water_capillary_validity` | Recomputes the capillary length, both horizon radii and the squared ratios, and bisects the flow rate at which r_H=10 l_c in two processes; it tests the stated validity threshold and not claims 29-31. |
| 12b | `audit.photon_bounds_conditional` | Proves exact equal-K isotropy symbolically (zero coupling and diagonal gap) and scans a Fibonacci sphere for the K=(1,2,3) anisotropy in two processes; it addresses the conditional photon-identification bounds only. |
| 31 | `audit.water_horizon_blocking` | Reimplements the 1D Riemann-invariant solver and reproduces horizon transmission 2.4e-6 against a transmitting uniform control in two processes; the ledger's old horizon figures are not reproducible from any committed code, and the prescribed kinematic flow is not a consistent shallow-water equilibrium. |
| 32 | `audit.water_electron_cavity` | Re-derives the cavity radius and energy, the screened hydrogen scales, the infinite-well ground scale and the s->p spacing radius in two processes; it confirms a scale match with a 1.8x energy deficit and is not a derivation of the absorption. |
| 33 | `audit.water_born_well` | Re-solves the finite-well l=0/l=1 matching conditions, the 1p threshold radius, the maximum Born gap and the minimum required depth over radii in two processes; it reproduces the negative result that the Born well cannot reach 1.7 eV, with matter and polaron corrections outside scope. |
| 34 | `audit.water_bound_free_absorption` | Reimplements the bound-free continuum oscillator strength, the 81-point peak search, the TRK sum rule and the inverse-depth solve in two processes; it reproduces the 1.023 eV peak and the 1.202 eV target, and the continuum is broad with no bound 1p at the Born depth. |
| 35 | `audit.water_vde_inversion` | Re-solves the binding-matched depth and the radius whose 1s->1p gap is 1.7 eV, propagates the VDE band and compares with the capillary cavity and the reorganization energy in two processes; the VDE/1s identification is the claim's assumption, not tested. |
| 36 | `audit.water_soft_wall` | Reproduces the shape-independent VDE depth deficit and the three cited Woods-Saxon rows on an independent 1600-point grid with Sturm-count bisection in two processes; three cited rows are checked, not the full seven-point scan, and the softness no-rescue conclusion follows from the reproduced rows. |
| 37 | `audit.water_pressure_balance` | Minimizes the finite-well plus surface energy by golden section at the Born depth, at the recorded VDE-matched depth and at a self-consistent depth in two processes; the gap comes out near 1.13-1.34 eV and is not matched to 1.7 eV, and the recorded radii are shown to be minimizer-tolerance artifacts on a flat minimum. |
| 38 | `audit.water_reorganization` | Recomputes the closed-form dielectric reorganization energy, the predicted VDE, the residual relative to the 1.57 eV difference and the sigma count, plus the required and pressure-balanced radii in two processes; the relation's agreement or inconsistency is a model comparison, not a derivation. |
| 39 | `audit.water_born_cavity` | Minimizes the self-consistent E_1s(R,Born(R))+surface objective, confirms the no-bound-1p result, and recomputes the reorganization-predicted VDE (0.47 sigma) and the three radius ratios in two processes; the total is reproduced to all printed digits while the recorded radius is a flat-minimum artifact. |
| 41 | `audit.water_temperature_dependence` | Re-runs the temperature-dependent dielectric, surface tension and self-consistent cavity at 0 and 45 C, the lambda slope and its fraction of the observed 2.4-2.8 meV/K shift, and the Marcus FWHM broadening in two processes; the temperature dependence is real but covers under half the observed shift. |
| 42 | `audit.water_temperature_residual` | Re-derives the opposing dielectric and 1/R geometric slopes from the 25 C mid-scan radius and computes the coverage and residual bands in two processes; the near-cancellation and the large residual are confirmed, so a temperature-dependent gap or non-cavity structure is required. |
| 48 | `audit.osmotic_closure_no_go` | Reimplements the self-consistent osmotic Fokker-Planck residual and shows it is pure dx^2 discretization error across six probes, with a flat sigma map and a discretization-level OU instance in two processes; the identity makes the no-go vacuous, so no density is selected by osmotic data. |
| 49 | `audit.ritz_width_selection` | Recomputes the Guerra-Morato and Yasui Ritz actions, the Newton-refined G-M maximum and both curvatures, and the nu/omega scalings in two processes; the Yasui action has no finite extremum, and the Ritz trial class is not the full variation. |
| 50 | `audit.ritz_saddle_2d` | Recomputes the 2D Guerra-Morato and Yasui actions, the mixed-curvature stationary point, the exact 1D-vs-2D firewall, the boundary argmax and the omega=2 scaling in two processes; the saddle fingerprint is recorded but not gated, and the Ritz class is not the full variation. |
| 51 | `audit.variational_dynamics` | Rebuilds the midpoint path action, solves the discrete EL system by tridiagonal Newton from four starts, measures the Verlet release period and the omega=2 scaling, and matches the acceleration to the Ermakov RHS term by term in two processes; the Yasui time-dependent case is untested and the result shares the Ermakov fixed point with claim 22. |
| 52 | `audit.yasue_dynamics` | Reimplements the Yasue acceleration and shared Verlet release, confirms monotone collapse to the floor with no upward crossings, cross-checks the mild passage against the energy integral and runs the G-M twin and omega=2 controls in two processes; the sign of the osmotic term is the discriminator, with no full-field claim. |
| 53 | `audit.center_width_coemergence` | Re-derives the joint (mu,sigma) midpoint EL system with analytic tridiagonal Newton from 5 starts incl. displaced mu, the joint Verlet release carrying 2pi/pi simultaneously against single-leg controls, the omega=2 scaling and the term-by-term Ermakov match in two processes; additive split only, Yasui center leg untested, no full-field claim. |
| 54 | `audit.gaussian_bridge` | Re-derives the analytic Pinney two-branch family from the endpoint/quadratic-constraint algebra, solves the discrete EL BVP with distinct pinned ends by analytic-Jacobian Newton from all 6 recorded starts, attributes each path to its branch (5x primary, 1x bounce, no third attractor), matches discrete-vs-analytic actions and checks the primary Jacobi leg zero-free in two processes, with the omega=2 mirror; trial-class bridge only, no full-field claim. |
| 55 | `audit.yasue_center_dynamics` | Re-derives the Yasue discriminator bundle in two processes: the O(1) static residual at the constant path (sqrt(2), mu block zero), the 5-start pinned-endpoint BVP Newton attainment of the single recorded arc, joint Yasue releases (center track, monotone collapse, floor hits, deeper-floor probe), the G-M twin periods, the mild-crossing quadrature match, the acceleration sign/term match and the omega=2 scaling; trial-class discriminator only, analytic arc family is claim 56, no full-field claim. |
| 56 | `audit.yasue_pinney_family` | Re-derives the c<0 Pinney endpoint algebra in two processes (disc=3, admissible B1 = claim-55 arc, killed B2 sibling with min s^2<0, constraint A*C-B^2=-nu^2 unfitted), the 8th-order FD ODE identity on B1, fresh width-Newton attainment/attribution from 4 starts, the zero-free Yasue-sign Jacobi leg (Q<0), the omega=2 branch preservation and the nu->0 oscillator-bridge limit with discrete attainment; trial-class family only, no full-field claim. |
| 57 | `audit.yasue_action_stationarity` | Re-derives the Yasue action bundle in two processes: midpoint discrete action on the Newton B1 arc vs analytic-derivative continuous quadrature, two-shape variation-probe slopes at lam=0.01/0.02, the nu=0 closed form -m*w*a^2*alpha with discrete attainment, the omega=2 scaling pair and the B2 structural exclusion (min s^2<0); trial-class stationarity only, no full-field claim. |
| 60 | `audit.ho1_finite_core` | Re-derives the HO-1 finite-core bundle in two processes at eps0=0.1a0: singular-control phase-gradient log-log slope, complex-shift phase slips and monotonicity on N=256..2048 grids, analytic vs FD quantum-pressure-at-origin convergence, far-field regular Q and the 1/eps0 velocity cap; HO-1 probe only (2p claim 61, 2s shell claim 62), no dynamics claim. |
| 14c | `audit.scale_iteration_record` | Re-derives the recorded N=64 row arithmetic (lambda, lambda_eff, virial, monotone energy) and the stated best-row/drift trend in two processes; the 64^3 fixed-boundary relaxation is not re-run, so the candidate remains a recorded result. |
| 65 | `audit.single_model_witness_su17`, `audit.single_model_witness_su23` | Check both explicit hosts; assess the ledger's accompanying bounded-search details. |
| 66 | `audit.single_model_witness_su7`, `audit.single_model_relaxed_inverse` | Check the explicit witness and relaxed search; assess the full stated domain and uniqueness. |
| 68 | `audit.minimal_level_inverse_search`, `audit.lower_rank_inverse_search`, `audit.single_model_witness_su7` | Check the component searches and existence; assess the combined bounded minimality statement. |
| 69 | `audit.minimal_witness_search` | Tests the opposite smaller-witness proposition; assess the mapping and bounded search. |
| 70 | `audit.minimal_witness_canonical` | Checks counts and canonical representatives; assess the full claim against the search domain. |
| 71 | `audit.su7_conformal_weights`, `audit.su7_quantum_dimensions` | Check the quoted weights, dimensions and ordering; assess complete claim coverage. |
| 73 | `audit.su7_block_sm_coset` | Checks chosen generator properties and central-charge arithmetic; the embedding index and coset construction need separate assessment. |
| 74 | `audit.su7_hypercharge_census` | Independently checks the chosen generator's 42-weight charge census; the nonabelian multiplet assignment is addressed separately in claim 75. |
| 75 | `audit.su7_nonabelian_branching` | Independently derives representation multiplicities through SU(5) exterior products; physical realization and anomalies are outside the claim. |
| 76 | `audit.su7_local_cubic_anomaly` | Independently expands the cubic diagonal trace polynomial and checks a non-cancelling control; global anomalies and physical realization are outside the claim. |
| 77 | `audit.su7_su2_doublet_parity` | Independently restricts the SU(7) representations to SU(2) and checks an odd control; other global anomalies and physical realization are outside the claim. |
| 78 | `audit.su7_subgroup_local_anomalies` | Independently checks the generation and vectorlike-pair contributions to five local coefficients; other global anomalies and physical realization are outside the claim. |

For claim 5b, a candidate continuum derivation starts from the periodic
eigenvalue problem `-psi'' = lambda psi` on `[0, 2*pi]`, with both the function
and its derivative periodic. Integration by parts makes `lambda` nonnegative.
The zero mode is constant; for positive `lambda`, periodicity requires
`sqrt(lambda)` to be a positive integer. Thus the candidate eigenvalues of
`H = -d^2/(2 I d phi^2)` are `n^2/(2 I)` for integer `n` and positive `I`,
with the nonzero levels paired by `n` and `-n`. The usual completeness of the
Fourier basis supplies the no-other-levels step. This is a written derivation,
not the required two-process independent verification of the universal claim;
the grid audit above checks only the stated finite set of modes.

The remaining accepted IDs have **not yet been reviewed for audit coverage**:
62 and 63. This list is not a determination that
audit evidence is absent. Review must identify the exact claim, independently
re-derive its full content, and compare the resulting records in two separate
processes before treating it as G-001 evidence.

| 79 | `audit.fundamental_pair_center_selection` | Independently checks the nine center charges; physical braiding requires additional fusion and phase-convention analysis. |
| 80 | `audit.su3_four_point_dimensions` | Independently counts conjugate fundamental-pair summands; particle-phase identification is outside the claim. |
| 81 | `audit.fundamental_pair_target_no_go` | Independently checks the integer and neighboring-ratio cases; other external fields and phase conventions are outside the claim. |
| 82 | `audit.fundamental_pair_monodromy_no_go` | Independently checks the four target/complement ratio cases; other fields and single-braid conventions remain open. |
| 83 | `audit.su2_higher_spin_monodromy` | Independently checks spin fusion bounds and three reversed phase residues; physical realization and minimality are outside the claim. |
| 84 | `audit.su2_higher_spin_minimal_level` | Independently enumerates channel-first all lower divisibility-compatible levels; different external fields and braid conventions remain open. |
| 85 | `audit.su2_minimal_common_orientation_spin` | Independently enumerates levels first and checks the spin-144 witness; independently chosen orientations and other fields remain open. |
| 86 | `audit.su2_minimal_independent_orientation_spin` | Independently checks the mixed-orientation spin-90 witness and all smaller-label level-first cases; physical orientation assignment remains open. |
| 87 | `audit.su2_sm_conformal_embedding` | Independently checks the central-charge inequalities and witness fractions; the proposition is FALSIFIED, with additional sectors outside scope. |
| 88 | `audit.su2_sm_current_capacity` | Independently counts Cartan and root currents; the proposition is FALSIFIED for the unextended weight-one chiral algebra. |
| 89 | `audit.su2_decoupled_gauge_extension` | Independently checks central charge, spin dimension and phase residues with added vacuum factors; matter and dynamics are outside scope. |
| 90 | `audit.grid_homotopy_hemisphere` | Independently reconstructs the sampled field and projection via squared distances; no historical production snapshots are tested. |
| 95 | `results/rust_topoguard_adaptive_independent.csv`, `results/rust_topoguard_adaptive_comparison.json` | Separate verifier checks two independently reconstructed trajectories and separately selected positive separators; general audit manifest does not cover this claim. |
| 94 | `results/rust_topoguard_mean_limit_independent.csv`, `results/rust_topoguard_mean_limit_comparison.json` | Separate verifier compares two independent finite-difference processes with the 600-step production summary; the general audit manifest does not cover this claim. |
| 93 | `results/rust_topoguard_mean_independent.csv`, `results/rust_topoguard_mean_comparison.json` | Separate verifier compares two independent finite-difference processes and a distance-based mean guard with the 200-step production summary. |
| 92 | `results/rust_topoguard_extended_independent.csv`, `results/rust_topoguard_extended_comparison.json` | Separate verifier compares two independent finite-difference processes with the 200-step production summary; the general audit manifest does not cover this claim. |
| 91 | `results/rust_topoguard_independent.csv`, `results/rust_topoguard_comparison.json` | Separate verifier compares two local-energy finite-difference processes with production summary values; the general audit-record manifest does not cover this claim. |
