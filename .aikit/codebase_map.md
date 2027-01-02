# Codebase Map & Symbol Catalog 🗺️

> **AUTO-GENERATED & VERIFIED BY `aikit update-kb`**
> This document catalogues source modules, types, and exported functions. See Map Coverage for any stack it does not index. Line counts exclude inline `#[cfg(test)]` modules at the end of Rust files.
<!-- codebase-map-format: 1 -->

---

## 📊 Codebase Metrics
- **Total Rust Modules**: `355`
- **Total Public Types**: `53`
- **Total Public Functions**: `850`
- **Total Source Lines**: `96981`

## 🧭 Map Coverage
- **Indexed**: rust (`355` module(s))
- **Not indexed by this map**: rust test sources (`6` file(s) under `tests/`, skipped by design)

## 🦀 Rust Modules

### `examples/algebraic_relations.rs` (60 lines)
> Joint algebraic relations among the six numbers, with a look-elsewhere null.

### `examples/am_gm_equipartition.rs` (69 lines)
> Equipartition test of the AM-GM amplitude form rho^2(n) = (n + 1/n)/2.

### `examples/anomaly_family_charges.rs` (67 lines)
> Anomaly-constrained gauged family symmetry versus the Koide structure.

### `examples/boundary_test.rs` (60 lines)
> Boundary test: is the Z3 resolution law a wall effect?

### `examples/braiding_r_matrix.rs` (183 lines)
> Braiding (R-) matrix of the SU(7)_1163 host: phases, unitarity, consistency.

### `examples/ckm_shared_site_holdout.rs` (141 lines)
> Fit only |V_us| in a shared rank-one site breaking model.

### `examples/ckm_spurion_geometry.rs` (336 lines)
> Exact mass-preserving non-circulant spurion for the measured CKM (route 4).

### `examples/complex_coupling_rule.rs` (215 lines)
> Do the three complex couplings c_n lie on a low-parameter complex rule?

### `examples/coupling_vev_dynamics.rs` (89 lines)
> Coupling-fixing dynamics: can the per-sector Yukawas be VEVs?

### `examples/cp_invariant_phases.rs` (140 lines)
> Can one CP-violating invariant generate the three phases 2/9, 1/10, 2/39?

### `examples/d13_kelvin_helmholtz.rs` (46 lines)
> D13: Kelvin-Helmholtz growth rate against gamma = k DeltaU / 2.

### `examples/d14_rayleigh_taylor.rs` (41 lines)
> D14: Rayleigh-Taylor growth rate against gamma = sqrt(A g k).

### `examples/d15_turbulence.rs` (66 lines)
> D15: the two-dimensional enstrophy cascade.

### `examples/d16_rossby.rs` (30 lines)
> D16: Rossby wave dispersion on a beta-plane.

### `examples/d18_quantised_circulation.rs` (23 lines)
> D18: quantised circulation in a superfluid vortex.

### `examples/d20_walking_droplet.rs` (34 lines)
> D20: walking droplets - the threshold between resting and walking.

### `examples/d21_kk_tower.rs` (39 lines)
> D21 Kaluza-Klein: an extra dimension produces a mass tower and a charge.

### `examples/d22_chern.rs` (32 lines)
> D22 charge quantisation: the Chern number is an integer.

### `examples/d23_advection.rs` (69 lines)
> D23: does the Z3 ordering survive transport? Shears, done exactly.

### `examples/d3_amplitude_precision_audit.rs` (97 lines)
> Discriminating power of the three d=3 amplitude values.

### `examples/d3_circulant_mixing.rs` (150 lines)
> Structural obstruction: Z3-symmetric (circulant) mass matrices fit the

### `examples/d3_dynamical_spectrum.rs` (64 lines)
> Does a d=3 dynamical spectrum produce the Koide shapes?

### `examples/d3_form_multiplicity.rs` (68 lines)
> The three Q values do not determine a unique functional form.

### `examples/d3_gauge_precision_check.rs` (33 lines)
> Do the d=3 closed-form "predictions" survive the measurement uncertainties?

### `examples/d3_generation_counting.rs` (64 lines)
> Generation counting: is the rule's n = 0 slot compatible with neutrino data?

### `examples/d3_hz_width_provenance.rs` (109 lines)
> Provenance check of the recorded Huang-Zhou widths.

### `examples/d3_joint_null.rs` (98 lines)
> Joint look-elsewhere test of the three-sector Q(n) pattern.

### `examples/d3_mass_prediction.rs` (126 lines)
> Do the d=3 amplitude and phase rules predict the nine charged-fermion masses?

### `examples/d3_pdg_uncertainty_audit.rs` (179 lines)
> Sensitivity of the d=3 z-scores and discriminating power to the uncertainty set.

### `examples/d3_phase_precision_audit.rs` (101 lines)
> Discriminating power of the three d=3 phase values.

### `examples/d3_phase_rule_search.rs` (56 lines)
> Is the phase triple expressible by a simple rational rule of n?

### `examples/d3_prediction_audit.rs` (110 lines)
> Numerological null model for the d=3 framework's claimed predictions.

### `examples/d3_scale_dependence.rs` (44 lines)
> Scale behaviour of the d=3 Q(n) relation.

### `examples/d3_six_mode_test.rs` (129 lines)
> Can a Z3/6-mode operator with fewer parameters than data points derive the

### `examples/d3_traceless_fraction.rs` (83 lines)
> What the amplitude rule says geometrically.

### `examples/d3_z3_breaking_ckm.rs` (235 lines)
> Can a single Z3-breaking entry reproduce the CKM hierarchy?

### `examples/d4_analog_gravity.rs` (44 lines)
> D4: the acoustic metric - dispersion and a horizon.

### `examples/d5_bh_interior.rs` (54 lines)
> D5: the black-hole interior as a Kantowski-Sachs cosmology.

### `examples/d6_irreversibility.rs` (39 lines)
> D6: irreversibility of the core dynamics - the precision needed to run time

### `examples/d7_mirror.rs` (29 lines)
> D7: how much a mirror sector may contribute to N_eff.

### `examples/d8_flatness.rs` (38 lines)
> D8: flatness of the present universe and the tuning it requires.

### `examples/d9_nested_vortices.rs` (83 lines)
> D9 nested vortices: does a winding-2 vortex split?

### `examples/dh3_doublet_relation.rs` (168 lines)
> DH-3: what does the SM doublet structure actually organize in the sector

### `examples/dh4_coupling_budget.rs` (182 lines)
> DH-4 coupling energy budget (route 1): is the frozen-texture linear response

### `examples/dh4_spectator_roots.rs` (266 lines)
> DH-4 stage 2: does a Z3 texture background shift the family shape?

### `examples/dh4_spread_inversion.rs` (425 lines)
> DH-4 spread inversion: can the texture coupling explain the SM-doublet

### `examples/dh4_transfer_trajectory.rs` (280 lines)
> DH-4 trajectory test: time-resolved, seed-resolved and stiffness-resolved

### `examples/dh4_two_way.rs` (436 lines)
> DH-4 two-way (back-reaction) test: let the 3D texture respond to the family

### `examples/dh4_two_way_long.rs` (629 lines)
> DH-4 long two-way (back-reaction) test: coupled texture-family relaxation

### `examples/diophantine_degree_two.rs` (152 lines)
> Degree-two coupled Diophantine search among the six numbers.

### `examples/doublet_exact_solution.rs` (321 lines)
> Exact solve and neutrino-shape prediction of the DH-3 doublet law (route 2).

### `examples/es01_primordial_potential.rs` (55 lines)
> ES-01 Primordial potential: spectral dimension of three graph families.

### `examples/es02_emanation_cascade.rs` (33 lines)
> ES-02 Emanation cascade: the measured multifractal spectrum against the

### `examples/es03_primordial_contraction.rs` (48 lines)
> ES-03 Primordial contraction: the kink energy forced by the mean-zero

### `examples/es04_vessel_fragmentation.rs` (42 lines)
> ES-04 Vessel fragmentation: percolation, the analytic curve and repair.

### `examples/es05_dependent_origination.rs` (38 lines)
> ES-05 Dependent origination: community persistence against three nulls.

### `examples/es06_emptiness.rs` (50 lines)
> ES-06 Emptiness: a KdV soliton as a persistent pattern with no substrate.

### `examples/es07_primordial_waters.rs` (92 lines)
> ES-07 Primordial waters: Cahn-Hilliard domain growth and its null control.

### `examples/es08_light_darkness.rs` (28 lines)
> ES-08 Light and darkness: the Nagumo front speed against its analytic value.

### `examples/es09_cosmic_command.rs` (23 lines)
> ES-09 Cosmic command: rule 184's current against min(rho, 1-rho).

### `examples/es10_cosmic_measure.rs` (21 lines)
> ES-10 Cosmic measure: the log-gas equilibrium against the Wigner semicircle.

### `examples/es11_cyclic_creation.rs` (41 lines)
> ES-11 Cyclic creation: bounce recurrence and its step-size check.

### `examples/es12_seven_level.rs` (39 lines)
> ES-12 seven-level emergence: a collective ascent with an edge correction.

### `examples/es18_recreation.rs` (41 lines)
> ES-18 Re-creation each instant: nothing persists, yet the relaxation is exact.

### `examples/es19_refused_cosmology.rs` (50 lines)
> ES-19 "The refused cosmology": can an inside observer reconstruct the origin?

### `examples/expansion_vs_relaxation.rs` (103 lines)
> Expansion versus relaxation: is the smoothing a redshift or a damping?

### `examples/exponent_angle_check.rs` (69 lines)
> Does claim 66 survive under the standard CFT normalization?

### `examples/family_breaking_sector.rs` (104 lines)
> Can a minimal family-symmetry-breaking sector generate the six couplings?

### `examples/family_charge_flavon.rs` (140 lines)
> Discrete-charge flavon model: are the couplings powers of one VEV?

### `examples/family_hierarchy.rs` (61 lines)
> Hierarchy mechanism for the three sector scales.

### `examples/family_phase_terms.rs` (463 lines)
> How many phase-breaking terms does the family sector need?

### `examples/family_power_hypothesis.rs` (229 lines)
> Can one complex order parameter generate the three family couplings?

### `examples/family_scale_check.rs` (30 lines)
> Does the family embedding describe the sector mass scales?

### `examples/family_symmetry_degeneracy.rs` (74 lines)
> Is the six-parameter family embedding unique, or a family?

### `examples/family_symmetry_operator.rs` (91 lines)
> Cross-sector model: one family-symmetric operator with a shared coupling.

### `examples/family_symmetry_operator2.rs` (98 lines)
> Cross-sector model 2: B also carries a generation coupling.

### `examples/family_symmetry_operator3.rs` (99 lines)
> Cross-sector model 3: constrained family alignment, three parameters.

### `examples/family_symmetry_operator4.rs` (96 lines)
> Cross-sector model 4: five parameters (b and d share a phase).

### `examples/family_symmetry_operator5.rs` (112 lines)
> Cross-sector model 5: natural reductions to a single shared coupling.

### `examples/family_symmetry_solutions.rs` (90 lines)
> Uniqueness of the six-parameter family embedding.

### `examples/family_two_flavon_charges.rs` (143 lines)
> Two-flavon model with charges fixed by the Z3 family symmetry.

### `examples/flavor_doublet_constants.rs` (499 lines)
> Look-elsewhere audit of the weighted SM-doublet-law constants (route 2).

### `examples/flavor_doublet_precision.rs` (761 lines)
> Precision and discriminating-power audit of the Route-2 SM-doublet laws

### `examples/flavor_fourier_holdout.rs` (122 lines)
> Leave one sector out of the shared off-diagonal Fourier model.

### `examples/flavor_phase_doublet.rs` (756 lines)
> DH-5: does the SM-doublet law organize the Koide phases?

### `examples/flavor_route_audit.rs` (297 lines)
> Flavor-route audit (routes 2, 3 and the 4/5 status).

### `examples/hopf_charge_estimator_n.rs` (31 lines)
> Does `hopf_charge_grid` measure the charge, or the grid?

### `examples/hopf_charge_lowpass.rs` (76 lines)
> Where does the Hopf charge live? A low-pass test of the apparent collapse.

### `examples/hopfion_checkpoint_flow.rs` (448 lines)
> Fixed 128³ FN+Z3 experiment at half the onset flow step.

### `examples/hopfion_convergence_rerun.rs` (500 lines)
> Independent re-run of the claim-15 N=96 convergence leg.

### `examples/hopfion_extension_continue.rs` (557 lines)
> Chunked continuation of the claim-15 trajectory through t=9.0.

### `examples/hopfion_extension_rerun.rs` (535 lines)
> Independent chunked re-run of the claim-15 t=6.0 extension leg.

### `examples/hopfion_flow_clock.rs` (84 lines)
> Compare the initial FN+Z3 relaxation on grids at matched flow time.

### `examples/hopfion_guarded_flow.rs` (154 lines)
> Matched flow time and sampled topology checks for the FN+Z3 pilot.

### `examples/hopfion_hessian_lanczos.rs` (164 lines)
> Independent tangent-Hessian (Lanczos) analysis of the pure-FN

### `examples/hopfion_n112_long.rs` (501 lines)
> Chunked N=112 ordering-time test: does t_ord follow N^2.99?

### `examples/hopfion_n128_extension.rs` (518 lines)
> Chunked N=128 continuation of claim 15 through t=6.0.

### `examples/hopfion_n128_long.rs` (527 lines)
> Chunked N=128 continuation of claim 15 through t=30.0.

### `examples/hopfion_n128_rerun.rs` (501 lines)
> Chunked N=128 resolution leg of claim 15 to t=1.5.

### `examples/hopfion_n144_long.rs` (515 lines)
> Chunked N=144 ordering-time test: does t_ord follow N^2.99?

### `examples/hopfion_n144_rerun.rs` (543 lines)
> Chunked N=144 resolution leg of claim 15 to t=1.5 (fourth grid point).

### `examples/hopfion_n160_long.rs` (498 lines)
> Chunked N=160 resolved-window test: order and topology past t=30 on a grid

### `examples/hopfion_n64_domains.rs` (237 lines)
> Chunked domain-structure run; N defaults to 64 and can be given as the 5th argument.

### `examples/hopfion_phase_landscape.rs` (61 lines)
> The Z3 phase landscape: are the flavour phases vacua?

### `examples/hopfion_phase_tilt.rs` (62 lines)
> Can a linear transverse tilt move the Z3 vacuum to a Koide phase?

### `examples/hopfion_production.rs` (173 lines)
> Parameterised production run of the claim-15 scan.

### `examples/hopfion_production_rerun.rs` (179 lines)
> Independent re-run of the claim-15 N=64 production scan.

### `examples/hopfion_resolution_convergence.rs` (111 lines)
> Convergence orders of the claim-15 diagnostics at matched physical time.

### `examples/hopfion_saddle_flow.rs` (215 lines)
> Where does the claim-14e saddle go? Gradient flow along the unstable mode.

### `examples/hopfion_saddle_profile.rs` (212 lines)
> Nonlinear energy profile along the lowest eigenmode of the claim-14e field.

### `examples/hopfion_scale_rerun.rs` (178 lines)
> Independent re-run of the claim-14c damped scale iteration.

### `examples/hopfion_temporal_rerun.rs` (201 lines)
> Independent re-run of the claim-15 temporal (fine-dt) leg.

### `examples/hopfion_z3_phase.rs` (80 lines)
> Does the dynamical Z3 order carry a flavour phase?

### `examples/hopfion_z3_resolution_refit.rs` (94 lines)
> Four-point refit of the claim-15 Z3 resolution law at t = 1.5.

### `examples/hopfion_z3_resolution_scaling.rs` (123 lines)
> Resolution scaling of the claim-15 Z3 order parameter.

### `examples/hubbard_koide.rs` (226 lines)
> Interacting 3-site / 6-mode Hubbard model: do the Koide shapes appear?

### `examples/integer_label_derivation.rs` (126 lines)
> Is the integer label n = 1, 2, 3 derived, or is it the data ordering?

### `examples/inverse_problem_uniqueness.rs` (165 lines)
> The inverse problem: is the action unique given the six numbers?

### `examples/joint_null_calibration.rs` (206 lines)
> Calibrate the d=3 joint-uniqueness count against the measurement precision.

### `examples/kahler_r_symmetry_selection.rs` (135 lines)
> Can one gauge-invariant Kaehler potential with a discrete R-symmetry select

### `examples/koide_exact_audit.rs` (146 lines)
> Independent exact Fourier and coefficient audit for signed Koide identities.

### `examples/koide_hierarchy_domain.rs` (21 lines)
> Cross-check the ordered positive-root fit against the independent Koide quadratic.

### `examples/koide_rg_branches.rs` (90 lines)
> Local running of sign-branch ratios in the project's diagonal truncation.

### `examples/koide_rg_full_branches.rs` (78 lines)

### `examples/koide_root_operator.rs` (109 lines)
> Matrix-level test of sign choices for a fixed square-root spectrum.

### `examples/koide_sign_branches.rs` (206 lines)
> Eight signed circulants for one exact physical Koide spectrum.

### `examples/koide_two_loop_insertion.rs` (128 lines)
> Partial two-loop lepton flavor insertion, not a complete two-loop SM flow.

### `examples/kun_quench.rs` (168 lines)
> The kun quench: an instantaneous versus a ramped command.

### `examples/lattice_dynamics_selection.rs` (144 lines)
> Exact lattice dynamics on the 3-site triangle: Heisenberg and XY models with

### `examples/lowparam_operator_search.rs` (161 lines)
> Systematic search over low-parameter operators, then quantisation.

### `examples/modular_fixed_points.rs` (116 lines)
> The modular group's fixed points as a parameter-free source of couplings.

### `examples/modular_form_selection.rs` (79 lines)
> Finite modular symmetry selection: do the couplings follow modular forms?

### `examples/monomial_sum_breaking.rs` (106 lines)
> One breaking coupling, many monomials, weights fixed by the moduli.

### `examples/ordering_rate.rs` (46 lines)
> The relaxation rate at a chosen grid: is `lambda ~ N^-2.76` still true where

### `examples/phase_defects.rs` (197 lines)
> Why does the Z3 order decay with resolution? Defect gas versus box effect.

### `examples/phase_mechanism_scan.rs` (178 lines)
> Can a principled U(1)-breaking term put the vacua at the flavour phases?

### `examples/phase_two_field.rs` (139 lines)
> Two-field variant: the U(1)-breaking phase set by a secondary field.

### `examples/prime_power_form.rs` (91 lines)
> The prime-power form of the quotients: 2/3 = 2^1/3^1, 3/4 = 3^1/2^2, 8/9 = 2^3/3^2.

### `examples/q_rule_derivation.rs` (220 lines)
> Is Q(n) = (n+1)^2/(6n) a derivation, and does the same n force the phases?

### `examples/q_rule_out_of_sample.rs` (82 lines)
> Out-of-sample falsification test for Q(n) = (n+1)^2/(6n).

### `examples/quark_texture_prediction/stress_box.rs` (147 lines)
> Outward-rounded enclosures for the fixed nearest-neighbor texture.
- **Functions**: `run`

### `examples/quark_texture_prediction.rs` (294 lines)
> Mixing bounds from two nearest-neighbor Hermitian mass textures.

### `examples/raqia_interface.rs` (118 lines)
> The firmament (*raqia*) test: can this model hold an amplitude interface?

### `examples/rg_shape_attractor.rs` (68 lines)
> Are the Koide shapes infrared fixed points of the family-coupling RG flow?

### `examples/scale_rule_selection.rs` (91 lines)
> Sector scales: do the ratios 1 : 1.188 : 8.331 follow a parameter-free rule?

### `examples/scales_predict_shapes.rs` (73 lines)
> A breaking sector that sets both the scales and the shapes.

### `examples/scales_predict_shapes_exp.rs` (85 lines)
> Non-linear shape-scale map: sqrt-masses a_s exp(lambda_i / a_s).

### `examples/scales_predict_shapes_offdiag.rs` (128 lines)
> Off-diagonal shared spurion: M_s = a_s P + Phi.

### `examples/scales_predict_shapes_signs.rs` (56 lines)
> Can a sign flip or permutation repair the scale-driven shape construction?

### `examples/spectral_action_selection.rs` (188 lines)
> Spectral-action selection on the fixed 3-site lattice.

### `examples/spurion_contraction.rs` (459 lines)
> Family-spurion contraction-model test (route 4, follow-up to ADR-375/376).

### `examples/spurion_family_basis.rs` (379 lines)
> Family-basis structure of the exact CKM spurion and the DH-4 operator

### `examples/spurion_inverse.rs` (462 lines)
> Spurion truncation ladder, heavy-mass scaling and Koide-Hessian audit

### `examples/spurion_irrep_model.rs` (364 lines)
> Spurion S3 irrep-model test (route 4, follow-up to ADR-374).

### `examples/spurion_phase_breaking.rs` (136 lines)
> Minimal U(1)^3 breaking: can one spurion and one discrete coupling fix the phases?

### `examples/spurion_potential.rs` (3274 lines)
> Quartic-potential invariant audit of the strict spurion multiplet

### `examples/spurion_s3_decomposition.rs` (430 lines)
> S3 representation decomposition of the exact CKM spurion (route 4,

### `examples/spurion_shared_offset.rs` (111 lines)
> Shared-offset audit of the modulus-weighted homogeneous breaking potential.

### `examples/spurion_templates.rs` (439 lines)
> Family-basis template decomposition of the exact CKM spurion (route 4,

### `examples/spurion_two_multiplet.rs` (457 lines)
> Two-multiplet spurion shape and scale test (route 4, follow-up to ADR-375).

### `examples/spurion_two_tensor.rs` (845 lines)
> Two-tensor family-spurion test and S3 irrep audit (route 4, follow-up to ADR-377).

### `examples/su2_family_mass_structure.rs` (73 lines)
> SU(2)_F family symmetry with generations in 2 + 1: allowed mass structure.

### `examples/su2_fusion_selection.rs` (45 lines)
> Fusion-channel selection for the Koide phases in SU(2)_2338.

### `examples/su3_adjoint_spurion.rs` (80 lines)
> SU(3)_F with generations in the 3 and a single adjoint (8) spurion.

### `examples/su3_circulant_spurion.rs` (97 lines)
> Non-rank-one two-spurion SU(3): chi = (1, omega, omega^2) alignment.

### `examples/su3_single_spurion.rs` (122 lines)
> Single-spurion SU(3) family model: what does it predict?

### `examples/su3_two_spurion.rs` (105 lines)
> Two-spurion SU(3) family model: does the invariant structure give the shapes?

### `examples/su3_two_spurion_adjoint.rs` (164 lines)
> SU(3)_F with two spurions: adjoint Phi and 3bar chi.

### `examples/su3_two_spurion_potential.rs` (125 lines)
> Can a potential fix the six couplings of the two-spurion adjoint structure?

### `examples/su7_crossed_exponents.rs` (81 lines)
> Selection principle: are the three phases the crossed exponents of ONE

### `examples/su7_modular_s_matrix.rs` (247 lines)
> Modular S matrix of SU(7)_1163: do the Koide phases appear as S phases?

### `examples/su7_monodromy_phases.rs` (89 lines)
> Monodromy exponents in SU(7)_1163: are the Koide phases representable, and

### `examples/su7_quantum_dimensions.rs` (395 lines)
> Quantum dimensions and fusion of SU(7)_1163: can the quotients arise?

### `examples/thdm_shape_constraint.rs` (49 lines)
> Two-Higgs-doublet / SUSY completion: does tan(beta) or a partner matrix

### `examples/topology_annihilation.rs` (83 lines)
> Does disorder consume topological charge? The defect channel, and its control.

### `examples/tzimtzum_seed.rs` (188 lines)
> Tzimtzum-like initial conditions for the FN+Z3 dynamics (a Kabbalah-motif test).

### `examples/vacua_ladder.rs` (115 lines)
> Does the number of vacua matter? Z3 versus Z4 and Z7.

### `examples/vessel_potential.rs` (162 lines)
> Vessel potentials: does anchoring the amplitude stabilise the Z3 order?

### `examples/widened_newton_polish.rs` (25 lines)
> Dense Newton polish of the widened squared-Hermite trial (claim 59).

### `examples/widened_saddle_escape.rs` (25 lines)
> Saddle-escape probe for the widened squared-Hermite trial (claim 59).

### `examples/wzw_monodromy_phases.rs` (50 lines)
> Do the Koide phases arise as monodromy exponents in the minimal WZW hosts?

### `examples/z3_b_cone.rs` (674 lines)
> uni-b-criterion M1 (ADR-441 item 3): the admissible cone of coefficient

### `examples/z3_b_criterion_flows.rs` (546 lines)
> uni-b-criterion M3 (ADR-443 item 3): the flow-test verdict table.

### `examples/z3_boundary_audit.rs` (135 lines)
> Is the long-time vacuum drift a boundary artifact?

### `examples/z3_breaking_mixing_dynamics.rs` (601 lines)
> Dynamical Z3-breaking spurion test for CKM mixing (route 2 follow-up, ADR-399).

### `examples/z3_breaking_mixing_fine.rs` (812 lines)
> Fine Z3-breaking spurion scan and PMNS test (wave 31, ADR-400; follow-up

### `examples/z3_conserved_charge.rs` (112 lines)
> D1: the conserved-phase-charge test of the Z3 negative.

### `examples/z3_cubic_landscape.rs` (785 lines)
> Basin and landscape test of the recorded cubic Z3-invariant trace-ring

### `examples/z3_cubic_potential.rs` (881 lines)
> Cubic (degree <= 3) Z3-invariant trace-ring potential with the PMNS spurion

### `examples/z3_cubic_sparse.rs` (1180 lines)
> Sparse cubic (degree <= 3) Z3-invariant trace-ring potential with the PMNS

### `examples/z3_domain_metrics.rs` (114 lines)
> Measured Z3-sector metrics for field checkpoints, so the recorded columns

### `examples/z3_drop2.rs` (1227 lines)
> Second-generation drop scan at the joint orientation u_j and the leptonic

### `examples/z3_drop3.rs` (1183 lines)
> Third-generation drop scan: the 24 minimum-size second-generation

### `examples/z3_drop_reduce.rs` (1188 lines)
> One-term (drop-one-term) support reductions of the recorded sparse cubic

### `examples/z3_free_spurion.rs` (773 lines)
> Free Hermitian spurion test (wave 36, ADR-405; follow-up to ADR-404).

### `examples/z3_frontier_cert.rs` (1800 lines)
> Interval branch-and-bound certificate that no positive-margin

### `examples/z3_frontier_flow.rs` (1265 lines)
> Candidate-choice flow scan of the frontier positive-definite families and

### `examples/z3_frontier_opt.rs` (1451 lines)
> Constrained margin optimisation over the positive-definite cone with

### `examples/z3_frontier_rigorous.rs` (1950 lines)
> Rigorous frontier certificate: directed-rounding re-enclosure of the

### `examples/z3_generator_bias.rs` (118 lines)
> Is the quench generator phase-biased?

### `examples/z3_global_robust.rs` (785 lines)
> Long-budget robustness of the ADR-412 global-minimum cubic at the joint-optimal

### `examples/z3_invariant_potential.rs` (686 lines)
> Degree-4 Z3-invariant trace-ring potential with the PMNS spurion as a

### `examples/z3_joint_cubic.rs` (1091 lines)
> The joint CKM + mass-preserving-lepton optimal spurion orientation is a

### `examples/z3_joint_cubic_sparse.rs` (1182 lines)
> Sparse cubic (degree <= 3) Z3-invariant trace-ring potential with the

### `examples/z3_joint_global.rs` (543 lines)
> Gradient-flow test of a cubic Z3-invariant trace-ring potential whose

### `examples/z3_joint_landscape.rs` (528 lines)
> Basin and landscape test of the recorded 33-term cubic Z3-invariant

### `examples/z3_linking.rs` (53 lines)
> Band C1: preimage-linking estimator on a dumped phase field.

### `examples/z3_manifold_wide.rs` (867 lines)
> Continuum c=0 manifold-wide lepton fit and the quartic-anisotropy

### `examples/z3_min_support.rs` (936 lines)
> Minimum sparse support of a cubic Z3-invariant trace-ring potential with the

### `examples/z3_ordering_fit.rs` (111 lines)
> Analysis of the B10 ordering series: exponent drift, peak, and threshold crossings.

### `examples/z3_ordering_n160_final.rs` (233 lines)
> Final scoring of the completed N=160 FN+Z3 stationarity run (wave 34,

### `examples/z3_ordering_n160_resolved.rs` (420 lines)
> Resolved (low-passed) observables of the completed N=160 FN+Z3

### `examples/z3_pmns_mass_test.rs` (696 lines)
> Mass-preserving PMNS test of the single Z3-breaking spurion (wave 32,

### `examples/z3_quench_fit.rs` (162 lines)
> Least-squares asymptote fits to a Z3w time series, so the quoted numbers are

### `examples/z3_representation_counting.rs` (145 lines)
> Does the Z3 decomposition of sym(3) produce the amplitude rule?

### `examples/z3_rotate.rs` (124 lines)
> Z3 covariance of the solver, tested exactly rather than statistically.

### `examples/z3_scale_split.rs` (120 lines)
> Is the Z3 resolution law dynamical, or partly an estimator artifact?

### `examples/z3_seed_class.rs` (105 lines)
> Is the Z3 resolution decay universal across seed classes?

### `examples/z3_sparse_landscape.rs` (550 lines)
> Basin and landscape tests of the recorded SPARSE cubic Z3-invariant

### `examples/z3_sparse_lift.rs` (1189 lines)
> Sparse-support lift at the joint CKM+lepton optimal orientation u_j (wave 44,

### `examples/z3_sparse_potential.rs` (897 lines)
> Sparse degree-4 Z3-invariant trace-ring potential with the PMNS spurion as

### `examples/z3_ts_sparse_lift.rs` (1168 lines)
> Sparse-support lift at the leptonic PMNS orientation Ts (wave 46, ADR-415;

### `examples/z3_two_spurion_lepton.rs` (665 lines)
> Two-spurion lepton PMNS test (wave 33, ADR-402; follow-up to ADR-401).

### `examples/z3_uj_survey_eff.rs` (1070 lines)
> Survey of the joint CKM+lepton orientation u_j with effective-support

### `examples/z3_weighting_test.rs` (83 lines)
> Where does the Z3 phase contrast go: the weighting or the phase field?

### `src/advection.rs` (319 lines)
> D23 Advected order parameter: is the `Z3` ordering a fluid effect?
- **Functions**: `taylor_green`, `advect`, `fundamental`, `advect_cubic`, `advect_shear`

### `src/amplitude_seesaw.rs` (85 lines)
> Two structural tests: rational amplitudes and a seesaw link to the GUT scale.
- **Functions**: `a2_lepton`, `a2_down`, `a2_up`, `a2_nu`, `rational_a2`, `inverse_a2`, `seesaw_mnu_ev`, `mu_gut`, `observed_mnu_ev`, `checks`

### `src/analog_metric.rs` (260 lines)
> D4 Analog gravity: the acoustic metric of a moving medium.
- **Types**: `Medium`, `Field1`
- **Functions**: `uniform`, `ramp`, `metric`, `step`, `run`, `centre`, `packet`

### `src/anomaly.rs` (86 lines)
> Gauge-anomaly sector: can an anomaly-free generation charge supply the mass pattern?
- **Functions**: `anomaly1`, `anomaly3`, `identity_residual`, `cubic_from_pair`, `checks`

### `src/audit.rs` (10467 lines)
> Independent, falsification-first audit of the frozen claim ledger.
- **Types**: `AuditRecord`
- **Functions**: `widened_newton_probe`, `run_audit`, `audit_fingerprint`, `checks`, `widened_saddle_probe`

### `src/bh_interior.rs` (169 lines)
> A Kantowski-Sachs interior: the geometry inside a Schwarzschild black hole,
- **Types**: `Interior`
- **Functions**: `planckian`, `constraint`, `anisotropy`, `step`, `run`

### `src/chern.rs` (216 lines)
> D22 Charge quantisation from geometry: the Chern number as a topological integer.
- **Functions**: `degree`, `chern_number`, `berry_phase_loop`, `loop_solid_angle`, `min_gap`

### `src/circulant.rs` (333 lines)
> Exact algebra of the Hermitian 3x3 circulant mass matrix.
- **Types**: `Fit`
- **Functions**: `eigenvalues`, `q_signed`, `q_masses`, `q_physical_from_roots`, `q_from_ac`, `extract_ac_delta`, `fit_masses`, `koide_tau_prediction`, `checks`

### `src/circulant_inverse.rs` (83 lines)
> Exact inversion of the circulant mass triplet from its two hierarchy ratios.
- **Functions**: `roots_from_ratios`, `implied_q`, `up_ratios`, `down_ratios`, `checks`

### `src/classical_scan.rs` (94 lines)
> B_n = SO(2n+1) and C_n = Sp(2n) WZW scan -- the last classical families.
- **Functions**: `b2_qdim`, `c2_qdim`, `b3_qdim`, `checks`

### `src/compact_identity.rs` (86 lines)
> Compact algebraic identity and a new SU(Fib) structural test.
- **Functions**: `fib`, `q_compact`, `c2_box`, `required_level`, `d_box`, `checks`

### `src/confinement.rs` (116 lines)
> Cornell-potential sector: three lowest s-wave levels of V(r) = -A/r + sigma*r.
- **Functions**: `hamiltonian`, `levels`, `q_of_levels`, `checks`, `hamiltonian_power`, `levels_power`

### `src/conformal_block.rs` (92 lines)
> Conditional SU(N)_N conformal weights and phase comparisons.
- **Functions**: `casimir_box`, `casimir_lambda2`, `h_box`, `braiding_ratio`, `solve_n_for_h`, `checks`

### `src/cosmology_validation.rs` (69 lines)
> Test of the d=3 framework's cosmological predictions against observations.
- **Functions**: `ratio_pred`, `ratio_obs`, `geom_obs`, `checks`

### `src/d3_chain.rs` (137 lines)
> Non-post-hoc derivation chain from d=3 + electric charge.
- **Functions**: `dimension`, `fib`, `index_from_three_q`, `fib_label`, `amplitude_squared`, `delta`, `q`, `ratios`, `checks`

### `src/d3_neutrino.rs` (74 lines)
> Experimental validation of the d=3 framework's neutrino predictions.
- **Functions**: `d`, `fib9`, `beta`, `m3_mev`, `observed_m3_mev`, `nu_ratio_pred`, `nu_ratio_obs`, `sum_nu_pred_mev`, `sum_nu_obs_mev`, `sin2_theta_h`, `checks`

### `src/d3_only_synthesis.rs` (107 lines)
> Complete d=3-ONLY parameter set for all three sectors (no measured inputs).
- **Functions**: `d`, `beta`, `sin2tw`, `a2`, `fib`, `delta`, `q`, `ratios`, `checks`

### `src/d3_running.rs` (84 lines)
> Crossing of an input-calibrated one-loop gauge curve with sin^2(theta)=3/13.
- **Functions**: `sin2_at`, `crossing_scale`, `log_scale_slope`, `checks`

### `src/d3_spectrum.rs` (92 lines)
> Independent verification of the d=3 framework's spectral (SUSY-QM) axioms.
- **Functions**: `beta`, `s_from_beta`, `w`, `potential`, `alpha_star`, `u_max`, `log_derivative_psi_s`, `checks`

### `src/d3_validation.rs` (60 lines)
> Independent numeric validation of the d=3 framework's OTHER predictions.
- **Functions**: `predictions`, `checks`

### `src/derrick.rs` (196 lines)
> Derrick scaling for the Frank-Oseen + Skyrme + Z3 energy.
- **Types**: `ScalingMinimum`
- **Functions**: `exponents`, `scaling_energy`, `virial`, `second_derivative`, `stationary_scale_squared`, `scaling_minimum`, `checks`

### `src/dynamical_flow.rs` (69 lines)
> Dynamical (RG-flow) test of the compact index framework's target values.
- **Functions**: `q_up_range`, `q_down_range`, `q_lepton_range`, `target_up`, `target_down`, `target_lepton`, `checks`

### `src/esoteric/cosmic_command.rs` (117 lines)
> ES-09 Cosmic command: a generative rule with an exact conservation law.
- **Types**: `Rng`
- **Functions**: `new`, `next`, `unit`, `below`, `initial`, `initial_exact`, `step`, `steady_current`, `analytic_current`

### `src/esoteric/cosmic_measure.rs` (116 lines)
> ES-10 Cosmic measure (*mīzān*): a balance that fixes the distribution.
- **Types**: `Rng`, `LogGas`
- **Functions**: `new`, `next`, `unit`, `new`, `energy`, `step`, `variance`, `max_abs`, `semicircle`

### `src/esoteric/cyclic_creation.rs` (128 lines)
> ES-11 Cyclic creation: does a bounce recur without fine-tuning?
- **Types**: `Cycle`
- **Functions**: `new`, `constraint`, `step`, `run`

### `src/esoteric/dependent_origination.rs` (232 lines)
> ES-05 Dependent origination: can entities persist when only relations exist?
- **Types**: `Rng`, `Mode`, `Relational`
- **Functions**: `new`, `next`, `below`, `new`, `step`, `communities`, `partition`, `community_ages`

### `src/esoteric/emanation_cascade.rs` (107 lines)
> ES-02 Emanation cascade: a hierarchy of scales with an exact spectrum.
- **Types**: `Rng`
- **Functions**: `new`, `next`, `unit`, `cascade`, `tau_analytic`, `tau_measured`

### `src/esoteric/emptiness.rs` (276 lines)
> ES-06 Emptiness (*shunyata*): an entity that is a pattern, not a thing.
- **Types**: `Kdv`
- **Functions**: `soliton`, `field_at`, `field`, `step`, `run`, `amplitude`, `center`, `invariants`, `exact_soliton`

### `src/esoteric/light_darkness.rs` (128 lines)
> ES-08 Light and darkness: separation of two stable phases.
- **Functions**: `step_1d`, `front`, `front_position`, `measure_speed`

### `src/esoteric/mod.rs` (25 lines)
> Esoteric cosmology simulations (ES-01..ES-17).

### `src/esoteric/primordial_contraction.rs` (160 lines)
> ES-03 Primordial contraction: a constraint that forces structure.
- **Types**: `Scalar1D`
- **Functions**: `step_field`, `with_mean`, `relax`, `relax_constrained`, `energy`, `mean`

### `src/esoteric/primordial_potential.rs` (162 lines)
> ES-01 Primordial potential: can a dimension emerge without assuming a space?
- **Types**: `Rng`, `Graph`
- **Functions**: `new`, `next`, `unit`, `ring`, `torus`, `erdos`, `laplacian`, `eigenvalues`, `spectral_dimension`

### `src/esoteric/primordial_waters.rs` (221 lines)
> ES-07 Primordial waters: Cahn-Hilliard phase separation.
- **Types**: `Waters`
- **Functions**: `new`, `step`, `mass`, `free_energy`, `domain_size`

### `src/esoteric/recreation.rs` (236 lines)
> ES-18 Re-creation each instant (*kalam* occasionalism): nothing persists, yet
- **Types**: `Rng`, `Chain`
- **Functions**: `new`, `next`, `unit`, `below`, `new`, `polarised`, `sweep`, `run`, `snapshot`, `overlap`, `magnetisation`, `correlation`, `glauber_rate`, `correlation_length`, `measure_relaxation_rate`, `equilibrium_overlap`

### `src/esoteric/refused_cosmology.rs` (200 lines)
> ES-19 "The refused cosmology": how far back can an inside observer reconstruct?
- **Functions**: `error_at`, `reconstruction_error`, `rate_at`, `rate`, `amplitude_at`, `horizon_at`, `horizon`

### `src/esoteric/seven_level.rs` (265 lines)
> ES-12 Seven-level emergence: a hierarchy produced by the dynamics.
- **Types**: `Rng`, `Ladder`
- **Functions**: `new`, `next`, `unit`, `normal`, `new`, `coherent_start`, `fields`, `order`, `mean_order`, `step`, `run`, `settled_order`, `threshold_mean_field`, `mean_field_order`, `ascent`

### `src/esoteric/vessel_fragmentation.rs` (156 lines)
> ES-04 Vessel fragmentation (*shevirat ha-kelim*): breaking and repair.
- **Types**: `Rng`, `Network`
- **Functions**: `new`, `next`, `unit`, `below`, `erdos`, `giant_fraction`, `remove`, `add`, `analytic_giant`, `scan`

### `src/ew_from_planck.rs` (64 lines)
> The d=3 framework's weakest-scale prediction: electroweak scale from M_Pl.
- **Functions**: `d`, `beta`, `alpha_star`, `exponent`, `v_from_planck`, `m_higgs`, `checks`

### `src/exact_phase_labels.rs` (88 lines)
> Conditional WZW weight differences for selected phase targets.
- **Functions**: `delta_lepton_label`, `delta_down_label`, `delta_up_composite`, `up_braiding_level_su3`, `up_braiding_label_from_level`, `checks`

### `src/exceptional_nonsimply.rs` (112 lines)
> F4 and G2 WZW quantum dimensions with CORRECT non-simply-laced normalization.
- **Functions**: `g2_lengths`, `f4_lengths`, `g2_hvee`, `f4_hvee`, `g2_qdim`, `f4_qdim`, `checks`

### `src/exceptional_scan.rs` (99 lines)
> E6_k quantum dimensions: an extended-group test beyond SU(3)_k.
- **Functions**: `h_vee_e6`, `e6_qdim`, `e6_fund_qdim`, `required_a2`, `checks`

### `src/fft.rs` (287 lines)
> Minimal FFT for 3D grids, any size. No external crates.
- **Functions**: `fft1d`, `fft1d_any`, `fft3d`, `signed_k`

### `src/fib_significance.rs` (59 lines)
> Statistical significance of the A^2/delta ~ {3^2, 5^2, 8^2} pattern.
- **Functions**: `observed_a2_over_delta`, `observed_square_roots`, `null_rate_within_half_percent`, `null_rate_within_two_percent`, `null_median_error`, `joint_p_two_independent`, `checks`

### `src/fibonacci_phase.rs` (149 lines)
> New hypothesis: the Brannen phase is the amplitude divided by a squared
- **Functions**: `lepton_masses`, `fib_label`, `sector_masses`, `amplitude_squared`, `required_delta`, `predicted_delta`, `ratios`, `checks`

### `src/flatness.rs` (97 lines)
> D8 Flatness: how much tuning observed flatness requires.
- **Types**: `Cosmos`
- **Functions**: `h2`, `omega_minus_one`, `slope`, `omega_k_for`

### `src/fluid.rs` (269 lines)
> Closed-form fluid / vortex / Marcus checks.
- **Functions**: `ermakov_fixed_point`, `gm_action`, `pinney_branch_b`, `pinney_det`, `vortex_core_velocity`, `vortex_core_q_zero`, `blob_loop_fraction`, `marcus_fwhm`, `koide`, `checks`

### `src/flux_quantization.rs` (72 lines)
> Candidate external physics to fix the Z3-circulant shape parameter p.
- **Functions**: `product_from_wilson`, `pdg_product`, `required_flux_quantum`, `checks`

### `src/flux_sector.rs` (74 lines)
> Flux-threaded Z3 rotor: H = (n-alpha)^2/(2I) + mu(1-cos 3phi).
- **Functions**: `flux_levels`, `q_levels`, `checks`

### `src/fn_scan.rs` (95 lines)
> Joint Froggatt-Nielsen charge scan: both hierarchy ratios at once.
- **Types**: `Assignment`
- **Functions**: `q_of`, `eps_for`, `scan`, `checks`

### `src/foot_geometry.rs` (89 lines)
> Geometric reformulation of Koide's Q = 2/3 (Foot).
- **Functions**: `theta`, `foot_rhs`, `cos2`, `framework_theta_deg`, `checks`

### `src/froggatt.rs` (78 lines)
> Froggatt-Nielsen charge sector: masses m_i = eps^(2 q_i) for integer charges.
- **Functions**: `q_of_masses`, `eps_for_koide`, `ratios`, `checks`

### `src/gauge_flavor.rs` (126 lines)
> Gauge–flavor connection: the weak mixing angle fixes the amplitude scale.
- **Functions**: `g1_mz`, `g2_mz`, `sin2_theta_w`, `cot2_theta_w`, `a2_from_gauge`, `observed_a2`, `fib_label`, `delta_from_gauge`, `observed_delta`, `checks`

### `src/gauge_running.rs` (93 lines)
> Gauge-coupling running: a previously unaddressed sector.
- **Functions**: `couplings_mz`, `crossing_scales`, `q_start`, `q_end`, `delta_start`, `delta_end`, `d_box_su3_3`, `checks`

### `src/geometry.rs` (77 lines)
> Geometric characterization: Koide Q=2/3 means 45 degrees to (1,1,1).
- **Functions**: `q`, `cos2_theta`, `required_ratio`, `checks`

### `src/gj_relation.rs` (49 lines)
> Georgi-Jarlskog b-tau relation from the d=3 framework: m_b/m_tau = d*eta_QCD = 2.35.
- **Functions**: `d`, `predicted_ratio`, `eta_from_prediction`, `observed_ratio_mb_scale`, `observed_ratio_mz`, `checks`

### `src/gravity_relation.rs` (74 lines)
> Gauge-gravity numerical relation discovered in this session.
- **Functions**: `planck_mass_gev`, `reduced_planck_mass_gev`, `mu_gut`, `alpha_g`, `predicted_planck`, `relative_error`, `alpha_g_required`, `checks`

### `src/index_framework.rs` (136 lines)
> A compact single structure with one sector index n = 1, 2, 3:
- **Functions**: `fib`, `amplitude_squared`, `label`, `predicted_delta`, `predicted_q`, `predict_ratios`, `checks`

### `src/index_uncertainty.rs` (59 lines)
> Uncertainty-aware verdict for the single-index framework (index_framework.rs).
- **Functions**: `z_down_r1`, `z_up_r1`, `z_up_q`, `rel_sigma_up_r1`, `checks`

### `src/informational_geometry.rs` (80 lines)
> External candidate derivation: the d=3 identities that fix our constants.
- **Functions**: `dimension`, `beta`, `theta_h`, `cot_theta_h`, `phase_from_beta`, `sin2_theta_w`, `three_cot2_theta_w`, `checks`

### `src/jordan_spectrum.rs` (187 lines)
> First genuinely NON-CIRCULANT candidate: the exceptional Jordan spectrum.
- **Functions**: `jordan_delta`, `ratio_d`, `ratio_b`, `ratio_c`, `ratio_t`, `pdg_up`, `pdg_down`, `arithmetic_q`, `min_positive_q`, `nu_q_max`, `nu_target_ratios`, `nu_best_fit`, `checks`

### `src/kk.rs` (150 lines)
> D21 Kaluza-Klein: extra dimension geometry produces a mass tower and a charge.
- **Types**: `KkTower`
- **Functions**: `new`, `length`, `mass`, `lattice_mass`, `winding`, `dispersion`, `continuum`

### `src/lib.rs` (256 lines)
> fluid-universe: falsification-first research core, rewritten in Rust.
- **Types**: `Check`
- **Functions**: `new`, `all_checks`, `fingerprint`

### `src/linalg.rs` (123 lines)
> Small numerical kernels used by the physics modules. No external crates.
- **Functions**: `symmetric_eigenvalues`, `simpson`, `bisect`, `approx`

### `src/linking.rs` (110 lines)
> Linking number of two closed polygons: the core of the preimage-linking
- **Functions**: `linking_number`, `circle`

### `src/lorentz.rs` (225 lines)
> Linearised director dispersion and the emergent-metric question (claims
- **Functions**: `elastic_eigenvalues`, `residual_anisotropy`, `checks`

### `src/main.rs` (1123 lines)
> CLI for the Rust fluid-universe core. Every subcommand is bounded and silent

### `src/mass_convention.rs` (121 lines)
> CORRECTION: the earlier "exact circulant no-go" was a mass-convention artifact.
- **Functions**: `up_masses_mz`, `down_masses_mz`, `q_from_masses`, `sqrt_ratios`, `implied_q`, `amplitude`, `required_delta`, `checks`

### `src/mass_spectrum.rs` (109 lines)
> Mass-spectrum sector: a Z3 rotor with a symmetry-breaking field.
- **Functions**: `rotor_levels`, `koide_from_spacings`, `koide_from_levels`, `checks`

### `src/mirror.rs` (64 lines)
> D7 Mirror-sector accounting: how much a mirror sector may contribute to N_eff.
- **Functions**: `delta_n_eff`, `temperature_ratio_bound`

### `src/modular.rs` (78 lines)
> Modular sector: singular moduli at Z3 CM points via theta series.
- **Functions**: `lambda`, `koide`, `checks`

### `src/monodromy.rs` (173 lines)
> WZW monodromy: the cube identity and the N=3 over-determination of Q.
- **Functions**: `h_box`, `quantum_dimension`, `quantum_dimension_nn`, `wzw_number`, `cube`, `cube_argument`, `q_from_fusion`, `overdetermination_gap`, `unique_n`, `amplitude_from_q`, `ratios`, `checks`

### `src/monodromy_block.rs` (199 lines)
> Rigorous SU(3)_3 conformal-block monodromy calculation.
- **Types**: `Complex`
- **Functions**: `primaries`, `s_matrix_element`, `h_weight`, `fusion`, `sphere_four_point_dimension`, `braiding_label`, `checks`

### `src/multi_radial_shell.rs` (318 lines)
> HO-3 double-radial-shell finite-core probe (claim 63, ADR-059).
- **Types**: `Report`
- **Functions**: `nodes`, `phase`, `phase_slip`, `phase_slip_margin`, `velocity`, `velocity_max`, `q_at_node`, `fd_q_at_node`, `singular_gradient_max`, `raw_norm_closed_form`, `raw_norm_numeric`, `verdict`, `run`, `checks`

### `src/natural_phase_labels.rs` (62 lines)
> Singlet-channel weight differences at three post-hoc selected levels.
- **Functions**: `d`, `singlet_label`, `levels`, `checks`

### `src/navier_stokes.rs` (580 lines)
> D13 Kelvin-Helmholtz instability, on a spectral 2-D Navier-Stokes solver.
- **Types**: `Ns2d`, `RayleighTaylor`
- **Functions**: `new`, `k`, `shear_layers`, `perturb`, `velocity`, `gradient`, `step`, `run`, `random_forcing`, `force`, `spectrum`, `enstrophy`, `laplacian`, `new`, `seed`, `perturb`, `step`, `run`, `rt_growth`, `kh_growth`

### `src/nosusy_unification.rs` (70 lines)
> No-SUSY unification test using the d=3 gravity relation as boundary.
- **Functions**: `inv_alpha_at`, `spread`, `min_spread_scale`, `alpha_grav`, `checks`

### `src/null_model.rs` (65 lines)
> Statistical null model for the "rational amplitude" regularity.
- **Functions**: `observed_rational_errors`, `null_hit_fraction`, `null_median_error`, `joint_chance_probability`, `checks`

### `src/orthogonal.rs` (83 lines)
> Orthogonal-polynomial sector: exact Koide point from Laguerre zeros.
- **Functions**: `e1_squared_over_e2`, `laguerre_minus_one_zeros`, `q_of`, `nonzero_ratio`, `checks`

### `src/peer_reviewed_37.rs` (83 lines)
> Source comparison for Loginov, Eur. Phys. J. C73 (2013) 2293,
- **Functions**: `m_w_gev`, `sin2_mz_loginov`, `on_shell_sin2_mz`, `observed_sin2_mz`, `checks`

### `src/phase_arithmetic.rs` (93 lines)
> Why the WZW identification has the right arithmetic form and G2 geometry does not.
- **Functions**: `delta_rational`, `delta_radians`, `is_rational_multiple_of_pi`, `wzw_h_rational_form`, `checks`

### `src/phase_interpolation.rs` (56 lines)
> A single d=3 phase rule eliminating the Fibonacci/gauge branch split.
- **Functions**: `d`, `delta`, `checks`

### `src/poisson.rs` (86 lines)
> Poisson/exponential statistics as a candidate for unit CV.
- **Functions**: `exponential_population_cv`, `q_from_population_cv`, `expected_q_three_exponentials`, `sample_statistics`, `checks`

### `src/potential_family.rs` (99 lines)
> Generalized Z3 potential family V_p(phi) = (1 - cos(3phi))^p.
- **Functions**: `levels`, `q_levels`, `checks`

### `src/potts_sector.rs` (97 lines)
> Z3 center sector: the 3-state clock/Potts transfer matrix.
- **Functions**: `transfer_ratio`, `critical_coupling`, `eigenvalues`, `q_signed`, `koide_coupling`, `checks`

### `src/puddle.rs` (83 lines)
> Puddle and film geometry: can it fix the depth required by the Koide ratio?
- **Functions**: `root_y`, `required_depth_over_lc`, `max_puddle_height_over_lc`, `checks`

### `src/quantum.rs` (229 lines)
> D10 Quantum tunnelling: a wavepacket against a rectangular barrier.
- **Types**: `Wave`
- **Functions**: `new`, `dx`, `x`, `gaussian`, `step`, `run`, `probability_right`, `weighted_transmission`, `norm`, `transmission_exact`

### `src/quantum2d.rs` (231 lines)
> D11 Two-slit interference from a single wavefunction.
- **Types**: `Wave2d`
- **Functions**: `new`, `dx`, `k`, `packet`, `step`, `run`, `column_intensity`, `double_slit`

### `src/quark_phases.rs` (84 lines)
> Independent quark-sector test of the SU(3)_3 / Brannen framework.
- **Functions**: `amplitude_from_q`, `ratios`, `up_target`, `down_target`, `joint_error`, `checks`

### `src/quark_rg.rs` (110 lines)
> Down-quark RG channel: does Q_D reach 2/3 at the unification scale?
- **Functions**: `koide`, `run`, `checks`

### `src/radial_shell.rs` (272 lines)
> HO-2 radial-shell finite-core probe (claim 62, ADR-058).
- **Types**: `Report`
- **Functions**: `core_radius`, `node_position`, `phase`, `phase_slip`, `phase_slip_margin`, `velocity`, `velocity_max`, `q_zero`, `fd_q_zero`, `singular_gradient_max`, `raw_norm_closed_form`, `raw_norm_numeric`, `verdict`, `run`, `checks`

### `src/radial_vortex.rs` (300 lines)
> D17 Lamb-Oseen and D12 Burgers vortex: exact vortex solutions.
- **Types**: `RadialVortex`
- **Functions**: `new`, `set_profile`, `seed_circulation`, `radius`, `step`, `step_conservative`, `stable_dt`, `run`, `velocity`, `circulation`, `lamb_oseen_v`, `burgers_v`

### `src/rep_scan.rs` (150 lines)
> Systematic scan of SU(3)_k representations against every fermion sector.
- **Types**: `BestRep`
- **Functions**: `dimq`, `casimir`, `conformal_h`, `a2_from_q`, `closest_rep`, `ratios`, `checks`

### `src/reports.rs` (396 lines)
> Result regeneration for the Rust rewrite.
- **Types**: `GeneratedReport`
- **Functions**: `build_reports`, `write_reports`, `checks`

### `src/reversibility.rs` (169 lines)
> D6 Irreversibility of the core dynamics: the numerical arrow of time.
- **Functions**: `step`, `relax`, `mismatch`, `perturb`

### `src/rg_crosscheck.rs` (62 lines)
> Independent log-state reconstruction of the truncated lepton running.

### `src/rg_sector.rs` (173 lines)
> Truncated one-loop running of the circulant phase and ratio.
- **Functions**: `initial_state`, `run_high_to_mz`, `phase_difference`, `phase`, `effective_ratio`, `checks`

### `src/rossby.rs` (200 lines)
> D16 Rossby waves: the linear rotating-flow dispersion.
- **Types**: `Rossby`
- **Functions**: `new`, `kx`, `step`, `run`, `single_mode`, `mode_amplitude`, `rossby_frequency`

### `src/rotor.rs` (230 lines)
> Quantum rotor H = L^2/(2I) + mu (1 - cos 3 phi) and its spectra.
- **Functions**: `sector_matrix`, `lowest_levels`, `free_levels`, `domain_wall_tension`, `domain_wall_tension_quadrature`, `checks`

### `src/scale_choice.rs` (67 lines)
> The gauge–flavor offset is a scale-choice artifact: use M_W, not M_Z.
- **Functions**: `a1`, `b1`, `a2`, `b2`, `three_cot2_at`, `checks`

### `src/sector_count.rs` (62 lines)
> Derivation of the number of sectors from d=3 (no measured input).
- **Functions**: `q`, `admissible`, `lower_bound`, `upper_bound`, `nu`, `checks`

### `src/shape_freedom.rs` (100 lines)
> Structural proof: the Z3-circulant symmetry CANNOT fix the root product p.
- **Functions**: `p_degenerate`, `q_of_p`, `pdg_spacing_ratio`, `pdg_root_product`, `checks`

### `src/simulation.rs` (1079 lines)
> 3D field core: Hopf map, finite-difference energy/forces and relaxation.
- **Types**: `Field3`, `Energy`, `Metrics`
- **Functions**: `hopf_map`, `analytic_field`, `normalize_field`, `energy_terms`, `z3_order`, `hopf_charge_preimage`, `force_field`, `relax`, `z3_complex`, `z3_phase`, `phase_rotated_field`, `perturbed_field`, `hopf_charge_grid`, `hopf_charge_spectral`, `metrics`, `checks`

### `src/single_model_test.rs` (1098 lines)
> Single-WZW-model existence and bounded non-existence evidence.
- **Types**: `Witness`, `SearchSummary`, `InverseSearchSummary`, `MinimalDomainSummary`
- **Functions**: `fundamental_pair_center_allowed`, `fundamental_pair_weight_differences`, `fundamental_pair_monodromy_target_mask`, `phases`, `models`, `braiding_fraction`, `search`, `inverse_search`, `relaxed_inverse_search`, `lower_rank_inverse_search`, `minimal_level_inverse_search`, `minimal_witness_search`, `witness_fractions`, `witness_exact`, `all_witnesses_exact`, `conformal_weight`, `quantum_dimension`, `central_charge`, `sm_gauge_central_charge_upper_bound`, `sm_charge_compatible`, `su7_minimal_coset_central_charge`, `su7_block_sm_central_charge`, `su7_block_coset_central_charge`, `su7_hypercharge_branching`, `su7_weak_doublet_count`, `su7_subgroup_anomaly_coefficients`, `su7_cartan_cubic_anomaly`, `canonical_conformal_weights`, `canonical_quantum_dimensions`, `single_model_exists`, `checks`

### `src/single_phase_rule.rs` (80 lines)
> Clarification of the up-quark tension: it is an AMPLITUDE precision issue,
- **Functions**: `f_up`, `a2_framework`, `a2_measured`, `a2_best_fit`, `ratios`, `checks`

### `src/so10_gut.rs` (110 lines)
> SO(10) = D5 GUT test: mass parameters AND gauge unification.
- **Functions**: `h_vee_d5`, `so10_qdim`, `so10_casimir`, `mssm_unification_scale`, `mssm_alpha_g`, `checks`

### `src/spectra.rs` (217 lines)
> Mass-spectra Koide checks: neutrinos, quarks and PMNS angles.
- **Functions**: `q_from_masses`, `neutrino_masses`, `neutrino_q_max`, `pmns_angles_degrees`, `checks`

### `src/spinodal.rs` (125 lines)
> Tilted Z3 potential spinodal sector.
- **Functions**: `stationary`, `minima`, `q_from_curvatures`, `checks`

### `src/su2_monodromy.rs` (129 lines)
> Exact SU(2) fusion and full-monodromy witness with higher-spin fields.
- **Functions**: `fusion_allowed`, `reversed_monodromy_residue`, `lower_level_search`, `lower_spin_search`, `checks`

### `src/su3.rs` (84 lines)
> SU(3) representation sector: do representation dimensions reproduce Q=2/3?
- **Functions**: `dim`, `koide`, `closest`, `checks`

### `src/superfluid.rs` (402 lines)
> D18 Quantised circulation: a superfluid vortex has an integer winding.
- **Types**: `Superfluid`
- **Functions**: `new`, `dx`, `vortex`, `energy`, `relax`, `contour_winding`, `cores_within`, `cores`, `winding_about`, `defects`

### `src/threshold_unification.rs` (48 lines)
> No-SUSY unification with one intermediate threshold: honest negative.
- **Functions**: `sm_spread_min`, `threshold_spread`, `threshold_mu_g`, `threshold_mu_i`, `checks`

### `src/topoguard_independent.rs` (227 lines)
> Independent local-energy finite-difference check of the guarded probe.
- **Types**: `IndependentProbe`
- **Functions**: `run_independent_probe`, `run_independent_adaptive_probe`

### `src/topology_guard.rs` (194 lines)
> Conservative homotopy certificate for periodic sampled unit-vector fields.
- **Types**: `MonitoredRelaxation`
- **Functions**: `homotopy_hemisphere_margin`, `homotopy_mean_margin`, `homotopy_adaptive_margin`, `monitored_relaxation`, `checks`

### `src/two_component.rs` (136 lines)
> Two-component ansatz: a topological H=1 layer and a Z3-ordered layer.
- **Functions**: `z3_layer`, `mean_overlap`, `blended`, `checks`

### `src/unification.rs` (101 lines)
> The parameter-free condition a unified Z3/circulant model would have to satisfy.
- **Functions**: `required_r`, `r_for_q`, `delta_independence`, `bridge_gap`, `checks`

### `src/unified_model.rs` (255 lines)
> ONE falsifiable model: Z3-circulant charged-lepton mass matrix.
- **Functions**: `r_koide`, `root_product`, `delta_star`, `roots`, `q_signed`, `q_physical`, `symmetric`, `hierarchy_ratios`, `fit_p_to_ratio`, `ratios_of_cubic`, `held_out_tau_over_mu`, `held_out_spacing_from_mu_e`, `checks`

### `src/up_amplitude_gauge.rs` (77 lines)
> Up amplitude derived from the measured weak mixing angle to 0.016%.
- **Functions**: `a2_up_from_gauge`, `a2_up_from_q`, `ratios`, `checks`

### `src/up_phase_resolution.rs` (83 lines)
> Resolution of the persistent up-quark ratio tension using a d=3 phase.
- **Functions**: `d`, `beta`, `delta_lep`, `sin2_theta_w`, `delta_up_gauge`, `delta_up_chain`, `a2_up`, `ratios`, `z_chain`, `z_gauge`, `checks`

### `src/variation.rs` (127 lines)
> Exact reformulation: Q = 2/3 means CV = 1 for the three signed roots.
- **Functions**: `q`, `cv`, `q_from_cv`, `mean_cv_exponential`, `mean_cv_lognormal`, `checks`

### `src/verify.rs` (209 lines)
> Project rule G-001 requires per-claim agreement in two separate processes.
- **Types**: `Verification`
- **Functions**: `line`, `verify_in_process`, `compare`, `compare_audit_records`, `compare_expected_audit_records`, `verify_with`

### `src/vortex_lines.rs` (212 lines)
> Vortex-line extraction from a phase field, for the preimage-linking estimator
- **Types**: `Segment`
- **Functions**: `defect_segments`, `chain_loops`

### `src/vortex_unification.rs` (82 lines)
> Vortex-core and loop sector: does a pre-registered radius supply 1/sqrt(2)?
- **Functions**: `blob_fraction`, `radius_for_fraction`, `koide_radius_over_delta`, `velocity_ratio`, `checks`

### `src/walker.rs` (173 lines)
> D20 Walking droplets: a bouncing drop guided by its own wave field.
- **Types**: `Walker`
- **Functions**: `new`, `deposit`, `slope`, `step`, `run`, `speed`, `faraday_wavelength`

### `src/water.rs` (183 lines)
> Shallow-water acoustic-horizon closed forms (claim 27, ADR-018).
- **Functions**: `sound_speed`, `horizon_radius`, `surface_gravity`, `hawking_temperature`, `capillary_length`, `capillary_ratio`, `checks`

### `src/water_mechanics.rs` (127 lines)
> Water mechanics: gravity-capillary dispersion and the shallow-water horizon.
- **Functions**: `capillary_length`, `phase_speed_squared`, `minimum_wave_number`, `energy_ratio_at_minimum`, `depth_for_ratio`, `horizon`, `checks`

### `src/water_unification.rs` (79 lines)
> Independent water fixation of h = 2 l_c.
- **Functions**: `min_phase_speed_squared`, `shallow_speed_squared`, `matching_depth`, `ratio_at_matching_depth`, `checks`

### `src/wzw.rs` (90 lines)
> Physics beyond the Z3-circulant symmetry: SU(3)_3 WZW conformal dimension.
- **Functions**: `casimir_su3`, `dual_coxeter_su3`, `level`, `h_fundamental`, `derived_delta`, `checks`

### `src/wzw_crosscheck.rs` (74 lines)
> Independent cross-check of the SU(3)_3 WZW framework against other sectors.
- **Functions**: `quantum_dimension_fundamental`, `q_from_quantum_dimension`, `amplitude_squared_from_q`, `checks`

### `src/wzw_phase_origin.rs` (72 lines)
> SU(3)_3 conformal-weight differences and candidate phase labels.
- **Functions**: `h_box`, `h`, `label`, `checks`

### `src/xy_z3.rs` (192 lines)
> 2D XY + Z3 centre model: a new topological class (plaquette winding).
- **Functions**: `energy`, `z3_order`, `winding_number`, `winding_density`, `seeded_vortex`, `relax_from`, `relax`, `checks`
