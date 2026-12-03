# audit

| id | value | detail |
| --- | --- | --- |
| `audit.circulant_matrix_structure` | `0.000000000000000e0` | NUMERIC \| sampled Hermitian residual=0.000e0; generic transpose difference=5.452e-1 |
| `audit.circulant_dft_eigenvectors` | `1.554312234475219e-15` | NUMERIC \| maximum matrix-times-DFT residual across sampled parameters=1.554e-15 |
| `audit.q_identity` | `6.217248937900877e-15` | NUMERIC \| a != 0, both signs sampled; max \|Q_signed - (1/3+2c^2/3a^2)\| = 6.217e-15; sum/sum-sq residual 1.421e-14; not a universal proof |
| `audit.koide_ratio_condition` | `7.071067811865476e-1` | NUMERIC \| a != 0; both signs sampled at \|c\|/\|a\|=1/sqrt2; signed-root residual=1.110e-16; converse and universal statement not established by samples |
| `audit.z3_not_fixed` | `4.864864864864865e-1` | FALSIFIED \| five positive-root triples span Q in [0.333333, 0.819820] (spread 0.486486) |
| `audit.sign_caveat` | `8.733333333333333e-1` | FALSIFIED \| a=1, c=0.9, delta=pi: signed Q=0.8733333333, physical Q=0.3714555766 |
| `audit.tau_prediction` | `1.776969027083014e3` | NUMERIC \| m_tau = 1776.969027 MeV; Q(m_e,m_mu,m_tau) = 0.666666666667 |
| `audit.measured_pole_fit` | `6.666644634145000e-1` | NUMERIC \| a=17.715838478062, c=12.526948122000, Q=0.666664463415, sigma_Q_linear=5.080958197e-6; independent mass errors; delta and Monte Carlo not checked |
| `audit.measured_pole_parameters` | `2.316619864297221e0` | NUMERIC \| a,c,delta,r=[17.71583847806219, 12.526948121999721, 2.316619864297221, 0.7071044442808646]; linear sigma=[0.00035584109470129983, 0.00034709079165840814, 6.2606999480083495e-6, 5.389187805123487e-6]; independent mass errors; Monte Carlo not checked |
| `audit.r_invariance` | `3.302998226928366e-6` | FALSIFIED \| SU(5)-normalized g1; \|r(10^16 GeV) - r(M_Z)\| = 3.303e-6 (nonzero; generation-dependent RHS); historical mixed-normalization trajectory superseded |
| `audit.rg_corrected_drift` | `3.302998227150411e-6` | NUMERIC \| delta_q=3.119505226135e-6; delta_r=3.302998227150e-6; delta_phase=-3.824080248016e-6; step_refinement=7.772e-16; linear_state_r_difference=2.220e-16; linear_state_phase_difference=8.882e-16; diagonal top/bottom truncation |
| `audit.neutrino_q_max` | `5.856120093687199e-1` | FALSIFIED \| Q_nu(NO,m0=0)=0.585612009369, Q_nu(IO,m0=0)=0.500006628767; max=0.585612009369 < 2/3 |
| `audit.quark_q` | `8.875692313187327e-1` | FALSIFIED \| Huang-Zhou M_Z masses: Q_up=0.887569231319, Q_down=0.748065054803, both > 2/3 |
| `audit.free_rotor_grid` | `3.176672051719009e-5` | NUMERIC \| I=1; modes 0,+-1,+-3; fine_max_error=3.177e-5; refinement=3.999966; finite-grid evidence, not a universal proof |
| `audit.rotor_degeneracy` | `2.220446049250313e-16` | PROVEN \| E1=1.317034514042, E2=1.317034514042, \|E1-E2\|=2.220e-16 (exact by H(phi)=H(-phi)) |
| `audit.rotor_spectrum_convergence` | `9.884646678487577e-7` | NUMERIC \| I=mu=1; E0=0.8911861597, E1=1.3170345140; cutoff 20..160 spread=0.00e0/0.00e0; N=2048 grid Rayleigh rel=8.35e-7/9.88e-7; finite cutoffs and one grid do not prove a continuum limit |
| `audit.wall_tension` | `2.666666666667977e0` | PROVEN \| Simpson T(1)=2.666666666668 vs (8/3)=2.666666666667 |
| `audit.wall_tension_scaling` | `8.881784197001252e-16` | PROVEN \| Richardson trapezoid shape integral=2.666666666667 vs 8/3; T(mu)/((8/3)sqrt(mu)) worst deviation over mu=0.25,1,4,9=8.88e-16; homogeneity is exact by the sqrt(mu) factorization |
| `audit.wall_equality_counterexample` | `1.250000000000001e0` | NUMERIC \| mu=1; both walls independent of y; k=3 energy=2.666666666667, k=6 energy=3.333333333333; ratio=1.250000000000; finite-interval quadrature |
| `audit.derrick_virial` | `1.871001131803496e-9` | PROVEN \| d=3 exponents [1,-1,3]; numeric dE/dlambda=2.499999998, virial=2.500000000, residual 1.87e-9 |
| `audit.equal_k_isotropy` | `5.551115123125783e-16` | PROVEN \| xi(K=K=K)=5.6e-16; the elastic matrix is 2K*I, two degenerate transverse modes |
| `audit.k123_anisotropy` | `1.001633494422914e0` | FALSIFIED \| xi(K=1,2,3)=1.001633; axis speeds along x=[1,sqrt2], z=[sqrt3,sqrt3]: speeds split |
| `audit.photon_bounds_conditional` | `8.881784197001252e-16` | PROVEN \| Fibonacci sphere (4096 dirs, local 2x2 eigen-solver): at equal K the coupling \|b\|=0.0e0 and diagonal gap \|a-d\|=0.0e0 are exactly zero, so the matrix is exactly mid*I and xi=0 analytically (the scan's 8.9e-16 is direction-normalisation roundoff), passing birefringence 1e-34 < GRB 1e-18 < clock 1e-17; xi(K=1,2,3)=0.999756 > 1e-17, with axis c2 extremes 1.000/3.000 giving the exact sphere value 1.000 (ledger random-scan 1.00348 differs by 3.7e-3); conditional on O(1) photon coupling, equal K passes every bound and an O(1) anisotropy is excluded |
| `audit.scale_iteration_record` | `3.042435254137615e-5` | NUMERIC \| recorded rows (results/hopfion_scale.json): lambda=sqrt(E4/E2) matches to 0.0e0 relative, virial=E2-E4 to 0.0e0 absolute, total energy decreases monotonically; best \|virial\| is row 4 with 0.009610 (3.0e-5 of E), H within 2.7e-3 of 1 and force RMS 3.002e-3, while row 5 drifts (H off by 0.0138, force RMS 4.094e-3); only the recorded arithmetic and stated trend are audited, the 64^3 fixed-boundary relaxation is not re-run |
| `audit.delta_closed_form` | `2.222247619040263e-1` | UNVERIFIED \| delta_mod(2pi/3)=0.222224762; nearest 2/9 at 2.540e-6; post-hoc, not promoted |
| `audit.hopf_preimage_charge` | `9.999999999999938e-1` | NUMERIC \| Gauss linking of two linked circles = -1.000000; reflection gives 0.9999999999999938 |
| `audit.z3_limits` | `6.123233995736765e-17` | NUMERIC \| four evenly spaced phases -> Z3=6.123e-17 (min); single phase -> Z3=1.000e0 (max 1) |
| `audit.vortex_blob_fraction` | `8.000000000000000e-1` | NUMERIC \| r^2/(r^2+delta^2) at r=2*delta = 0.800000000000 (delta point 0.5, 20-delta point 400/401) |
| `audit.marcus_width` | `6.809145309595547e-1` | NUMERIC \| FWHM(lambda=1.617132544 eV, T=300K)=0.680914531 eV; scales as sqrt(T) |
| `audit.ermakov_width_minimum` | `3.141592653593795e0` | NUMERIC \| sigma_q^2=0.500000000000 (V' bisection); V''=4.000000109; range=[0.353553391,1.414213562] vs [0.353553391,1.414213562]; max energy drift=2.40e-14; small-oscillation period=3.141592654 vs pi (rel 1.27e-12); RK4, one method |
| `audit.madelung_free_gaussian` | `1.109644012026972e-12` | NUMERIC \| sigma^2=1, t=2, N=1024, L=40: density L2=1.11e-12; continuity residual=5.29e-5; Euler core residual=2.96e-4; doubling N refines them 4.2x/5.3x; exact-representation check of the free leg only |
| `audit.water_horizon_derivation` | `1.606888075604941e-3` | PROVEN \| h=0.1 m, Q=1e-3 m^3/s: c=0.990454441, r_H=1.606888076e-3 by bisection; kappa=c\|dv/dr\|=610.496783 vs c^2/r_H (rel 8.9e-11); T_H=7.421580e-10 K; g_tt=-1.060e-1/6.7e-16/9.120e-2 at 0.95/1/1.05 r_H; long-wavelength closure only |
| `audit.water_ray_separatrix` | `2.016228382725178e-6` | PROVEN \| h=0.1 m, Q=0.05 m^3/s: outgoing speed=-0.110050493/0.0e0/0.090041313 m/s at 0.9/1/1.1 r_H; ingoing stays negative; RK4 vs analytic ray time to 2 r_H at starts 1.01/1.1 r_H (rel 2.0e-6/1.4e-6); coordinate-time peeling rate c/r_H=12.327610 1/s is kappa/c, while kappa=c^2/r_H=12.209936 m/s^2 (factor c apart) |
| `audit.water_dispersive_horizon` | `4.585823454306137e-7` | PROVEN \| h=0.1 m, Q=0.05 m^3/s: omega_c=84.823569 rad/s; horizon ratios at 0.1/1/10/100/1000 rad/s = 1.000012714/1.001273431/1.151520193/5.192407346/2.177366541 vs recorded 1.000013/1.001273/1.151520/5.192407/2.177367 (worst diff 4.6e-7); long-wavelength metric is accurate only below about 1 rad/s |
| `audit.hydrogen_2p_vortex` | `9.999999999999888e-1` | NUMERIC \| a0=1: radial norm=1.000000000000 (Simpson); most-probable radius=4.000000000000 (bisected r^3(4a-r)=0); circulation=6.283185307180 (2 pi hbar m/m_e, m=1) with m=0 control 0; loop circulation at r=2, theta=pi/2=6.283185307180; v_phi=0.500000000000; L_z=1.000000000000; identifies the angular-node defect, not the 2p energy |
| `audit.hydrogen_1s_coulomb_balance` | `1.000000000000248e0` | PROVEN \| a0=1: density norm=1.000000000000 (4 pi Simpson); Q+V=-0.500000000000 at r=0.5/1/2/5; dQ/dr+dV/dr max\|.\|=2.8e-11; wrong-scale a=2 has 1/r coefficient -0.5; CODATA-2018 SI: a0=5.291772102576e-11 m (ledger historical 5.291773369e-11, rel 2.4e-7), E=-13.605693140 eV (ledger -13.605687, diff 6.1e-6) |
| `audit.nelson_stochastic_kinematics` | `2.320158216838917e-2` | NUMERIC \| D=1/2, 50k particles, Euler-Maruyama dt=1e-3: OU variance=0.499250 vs 0.5 with histogram L1=0.02191 (tol 0.05); free packet sigma^2 at t=1 is 1.25 vs measured 1.258012 with L1=0.02320 (tol 0.10); drift uses the exact quantum density, so this checks the stochastic kinematics, not a self-consistent derivation |
| `audit.coherent_moving_center` | `6.283185307171908e0` | PROVEN \| omega=hbar=m=1, dt=1e-3 RK4: x0(pi-run end 3.142)=-0.999999917034 and x0(2pi-run end 6.283)=0.999999982831 equal cos at those end times; width stays 0.707106781187; interpolated center period=6.283185307 vs 2 pi (rel 1.2e-12, replacing the ledger's coarse 6.284 grid value); energy drift fixed=8.8e-15, displaced=6.2e-15; first excited state's node singularity remains outside this check |
| `audit.water_capillary_validity` | `2.879788378353929e0` | PROVEN \| h=0.1 m: l_c=2.726879300973e-3 m; Q=1e-3 gives r_H=1.606888076e-3 m with (l_c/r_H)^2=2.879788 (the ledger's 'ratio'), so the metric does not apply; r_H=10 l_c is reached at Q=1.696993924e-2 m^3/s; Q=0.05 gives r_H=0.080344404 m, (l_c/r_H)^2=0.001152, kappa=12.209936 m/s^2 and T_H=1.484316e-11 K |
| `audit.water_horizon_blocking` | `2.435618289388245e-6` | NUMERIC \| N=1200, L=20, h=0.1, t=15 s, dt=2e-4, first-order upwind RK4 in Riemann invariants: horizon transmitted=2.435618e-6 (center -2.066667 m, E=8.347964); uniform v=-c/2 transmitted=1.000000e0 (center 4.433333 m, E=7.109958). The committed reference module reproduces the uniform leg bit-for-bit (7.109958) but yields the same horizon values as this audit, not the ledger's 7.503e-6/-1.4333, so those two ledger figures came from an uncommitted variant; the prescribed kinematic flow is not a consistent shallow-water equilibrium |
| `audit.water_electron_cavity` | `5.487290687039467e-1` | NUMERIC \| gamma=0.0728 N/m, eps_r=78.4: R=2.858071055585e-10 m from R^4=hbar^2/(8 pi m gamma), E=0.932839417 eV (kinetic=surface), ratio to 1.7 eV=0.548729; screened a0*=4.148749333480e-9 m, E*=-2.213546e-3 eV; infinite-well ground scale R=4.703128884401e-10 m and s->p spacing R=4.809506419720e-10 m at 1.7 eV (j11^2-pi^2 coefficient); cavity gap 4.603378007 eV; a scale match with a 1.8x energy deficit, not a derivation |
| `audit.water_born_well` | `6.148197959981528e-1` | NUMERIC \| R=2.858071e-10 m: V0=2.486987864 eV, kappa=2.309130015, u_1s=2.049532545, E_1s=-0.527752862 eV, no 1p; 1p threshold at kappa=pi needs R=5.290247544086e-10 m where the maximum Born gap is 0.614819796 eV < 1.7; minimum depth over radii is 3.715110814 eV at R=3.181452582965e-10 m against Born 2.234195810 eV (excess 1.480915004 eV vs optical-polarization 1.242517224 eV, ratio 1.192); R=3.2 A needs 3.715900201 eV; negative result reproduced |
| `audit.radial_shell_scale` | `1.000000000000000e-1` | NUMERIC \| eps0=0.1*a0 and r0=2*a0 with a0=1; transferred from claim 60, never scanned |
| `audit.radial_shell_singular_slope` | `-1.000000000000000e0` | NUMERIC \| gmax=pi/dx on N=250/500/1000/2000 gives slope -1.000000000000 |
| `audit.radial_shell_phase` | `3.086078759467158e0` | NUMERIC \| slip=3.086078759467, deficit=0.055513894123 <= bound 0.105555555556, monotone=true |
| `audit.radial_shell_quantum_pressure` | `-4.987499999999999e1` | NUMERIC \| Q0=-49.875000, FD fine=-49.749997, fine error=2.506e-3, step error=7.446e-3 |
| `audit.radial_shell_gates` | `1.000000000000000e0` | NUMERIC \| m=0 circulation=0, norm relative error=2.678e-12, hard gates=true, status=NUMERIC |
| `audit.multi_radial_shell_nodes` | `1.901923788646684e0` | NUMERIC \| r1=1.901923788647, r2=7.098076211353 from L_2^1(x)=x^2/2-3x+3 |
| `audit.multi_radial_shell_singular` | `-1.000000000000000e0` | NUMERIC \| inner slope=-1.000000000000, outer slope=-1.000000000000 |
| `audit.multi_radial_shell_phase` | `6.203291923081967e0` | NUMERIC \| slip=6.203291923082, deficit=0.079893384098 <= bound 0.146609564597, monotone=true |
| `audit.multi_radial_shell_quantum_pressure` | `-4.984327794347278e1` | NUMERIC \| Q1=-49.843277943, Q2=-49.971578003, fine errors=2.523e-5/2.504e-5, step errors=7.570e-5/7.512e-5 |
| `audit.multi_radial_shell_gates` | `1.000000000000000e0` | NUMERIC \| vmax=10.003702332469, m=0 circulation=0, norm relative error=2.071e-10, status=NUMERIC |
| `audit.single_model_search_coverage` | `1.337784000000000e6` | NUMERIC \| models=474, integrable primaries=1337784, N=2..7, k=1..79, Dynkin 0..4 |
| `audit.single_model_known_labels` | `1.000000000000000e0` | PROVEN \| SU(3)_9, SU(2)_13 and SU(3)_49 singlets match 2/9, 1/10 and 2/39 by exact cross-multiplication |
| `audit.single_model_exists` | `0.000000000000000e0` | FALSIFIED \| hit=false after 474 models and 1337784 primaries; bounded negative only |
| `audit.single_model_witness_su17` | `1.000000000000000e0` | PROVEN \| three integrable primaries match 2/9, 1/10 and 2/39 by exact cross-multiplication |
| `audit.single_model_witness_su23` | `1.000000000000000e0` | PROVEN \| second distinct host matches all three phases exactly; existence is non-unique |
| `audit.single_model_inverse_search` | `1.953000000000000e4` | FALSIFIED \| labels=19530, models_with_any_phase=694, all_phase_hit=false |
| `audit.single_model_witness_su7` | `1.000000000000000e0` | PROVEN \| rank-6 host matches all three phases exactly with label sums 19/12/7 <=1163 |
| `audit.fundamental_pair_center_selection` | `1.000000000000000e0` | NUMERIC \| SU(17), SU(23), SU(7) charges=[[11, 11, 6], [18, 5, 5], [3, 4, 3]]; allowed pair charges are 0 and +/-2 modulo N |
| `audit.su3_four_point_dimensions` | `2.000000000000000e0` | NUMERIC \| four fundamentals=0; two fundamentals and two antifundamentals=2; tensor-product singlet count |
| `audit.fundamental_pair_target_no_go` | `1.000000000000000e0` | NUMERIC \| 13/3 noninteger=true; 10N=16 has no integer solution=true; exact exponent representatives |
| `audit.fundamental_pair_monodromy_no_go` | `4.000000000000000e0` | NUMERIC \| four target/complement ratio cases excluded=[true, true, true, true]; full-monodromy exponent magnitudes lie in (0,1) |
| `audit.su2_higher_spin_monodromy` | `1.000000000000000e0` | NUMERIC \| k=2338, external spin=279, allowed channel spins=[535, 522, 344], bound=558, reversed residues=[520, 234, 120]/2340; post-hoc |
| `audit.su2_higher_spin_minimal_level` | `1.197787000000000e6` | NUMERIC \| channel-first levels, counts and masks=[(583, 85556, [390, 30, 80, 0, 68, 16, 0, 0]), (1168, 342225, [930, 71, 0, 0, 150, 18, 0, 0]), (1753, 770006, [1162, 23, 268, 0, 154, 147, 0, 0])]; denominator divisibility restricts lower levels to these three |
| `audit.su2_minimal_common_orientation_spin` | `6.642629000000000e6` | NUMERIC \| level-first lower-spin pairs/channels/hits=(30656,6642629,0); spin 144 at k=7018, channel spins=[239, 278, 0], forward residues=[1560, 702, 360]/7020 |
| `audit.su2_minimal_independent_orientation_spin` | `1.013210000000000e6` | NUMERIC \| lower-spin pairs/channels/hits=(7458,1013210,0); spin 90 at k=2338, channel spins=[64, 117, 84], forward residues=[1820, 2106, 120]/2340; mixed orientations |
| `audit.su2_sm_conformal_embedding` | `2.997435897435897e0` | FALSIFIED \| c(SU(2)_k)<3; positive-level SM gauge c>=4; k=2338: 1169/390, k=7018: 3509/1170 |
| `audit.su2_sm_current_capacity` | `9.000000000000000e0` | FALSIFIED \| positive-level SU(2) vacuum weight-one dimension=3; gauge currents=12; deficit=9; unextended chiral algebra only |
| `audit.su2_decoupled_gauge_extension` | `5.997435897435897e0` | NUMERIC \| c_product=14034/2340=2339/390; color and U(1) vacuum weights vanish; weak dimension=559; residues=[520, 234, 120]/2340; no physical matter claim |
| `audit.grid_homotopy_hemisphere` | `8.928190012388426e-3` | NUMERIC \| N=16 self margin=-0.884444444444; N=32 rotation margin=0.008928190012; nonpositive is inconclusive; no production snapshots tested |
| `audit.single_model_relaxed_inverse` | `1.258880000000000e5` | NUMERIC \| labels=125888, models_with_any_phase=1259, SU(7)_1163_hit=true |
| `audit.lower_rank_inverse_search` | `4.288305000000000e6` | FALSIFIED \| labels=4288305, models_with_any_phase=5499, all_phase_hit=false |
| `audit.minimal_level_inverse_search` | `8.576612100000000e7` | FALSIFIED \| labels=85766121, models_with_any_phase=244, all_phase_hit=false |
| `audit.minimal_witness_search` | `8.576612100000000e7` | FALSIFIED \| labels=85766121, best_sums=[16, 10, 6], expected_minimal=true |
| `audit.minimal_witness_canonical` | `1.000000000000000e0` | PROVEN \| counts=[4, 2, 2], canonical=[[0, 0, 2, 11, 2, 1], [0, 0, 3, 6, 0, 1], [0, 0, 0, 6, 0, 0]], expected=[[0, 0, 2, 11, 2, 1], [0, 0, 3, 6, 0, 1], [0, 0, 0, 6, 0, 0]] |
| `audit.su7_conformal_weights` | `2.280830280830281e-1` | PROVEN \| weights=[0.22808302808302808, 0.10586080586080586, 0.05714285714285714], exact=true |
| `audit.su7_quantum_dimensions` | `1.136464998628996e11` | NUMERIC \| qdim=[113646499862.8996, 407238213.43906987, 456865.8409657278], ordered=true |
| `audit.sm_conformal_embedding` | `4.771282051282051e1` | FALSIFIED \| c_host=55824/1170=9304/195 > 12 >= c_SM_gauge; direct embedding excluded=true |
| `audit.sm_coset_central_charge` | `3.571282051282051e1` | NUMERIC \| c_coset >= c_host-12 = 41784/1170=6964/195 |
| `audit.all_hosts_sm_embedding` | `4.771282051282051e1` | FALSIFIED \| c7=55824/1170, c17=332064/1170, c23=605616/1170; all >12=true |
| `audit.su7_block_sm_coset` | `3.473855391780730e1` | NUMERIC \| two traceless orthogonal block generators=true; c_sub=17624114/1358390=8812057/679195; c_coset=9201758330/264886050=920175833/26488605; exact=true |
| `audit.su7_hypercharge_census` | `4.200000000000000e1` | NUMERIC \| 6Y=-6..6 counts=[0, 0, 3, 6, 6, 0, 7, 6, 9, 4, 0, 0, 1]; traceless=true; total=42; group representation assignment requires separate assessment |
| `audit.su7_nonabelian_branching` | `4.200000000000000e1` | NUMERIC \| (color,weak,6Y,copies)=[(-3, 1, -4, 1), (-3, 1, 2, 3), (1, 1, 0, 7), (1, 1, 6, 1), (1, 2, -3, 3), (1, 2, 3, 2), (3, 1, -2, 2), (3, 2, 1, 1)]; dimension=42; SU(5) exterior-product route |
| `audit.su7_local_cubic_anomaly` | `0.000000000000000e0` | NUMERIC \| nonzero cubic polynomial coefficients with 3 anti-7: 0; with 2 anti-7 control: 50; no global anomaly or physical spectrum claim |
| `audit.su7_su2_doublet_parity` | `8.000000000000000e0` | NUMERIC \| doublets=8, singlets=26, dimension=42; two anti-7 control doublets=7; original SU(2) parity only |
| `audit.su7_subgroup_local_anomalies` | `0.000000000000000e0` | NUMERIC \| generation=[0, 0, 0, 0, 0], vectorlike_pair=[0, 0, 0, 0, 0], unpaired_control=[2, 2, 3, 6, 6]; q=6Y; no global or physical spectrum claim |

## Provenance

- Generator: `fluid-universe-rust` (Rust edition 2024, no external crates).
- In-process determinism fingerprint (not G-001 evidence): run1=972098136838ce61, run2=972098136838ce61, agreement=PASS.
- Check-results FNV-1a 64-bit fingerprint: `94fa041e9e2a7390` (not a configuration hash or cryptographic digest).
