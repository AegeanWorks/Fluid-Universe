//! Project rule G-001 requires per-claim agreement in two separate processes.
//!
//! The binary compares identified audit records from two separate processes.
//! Audit coverage of all accepted ledger claims has not yet been established.

use crate::{Check, all_checks, fingerprint};

/// Expected audit identifiers in output order; update alongside audit rows.
pub const AUDIT_RECORD_IDS: &[&str] = &[
    "audit.circulant_matrix_structure", "audit.circulant_dft_eigenvectors",
    "audit.q_identity", "audit.koide_ratio_condition", "audit.koide_exact_fourier_moments", "audit.koide_exact_ratio", "audit.circulant_hermitian_symbolic", "audit.z3_not_fixed",
    "audit.sign_caveat", "audit.tau_prediction", "audit.measured_pole_fit", "audit.measured_pole_parameters", "audit.measured_pole_monte_carlo", "audit.widened_ritz_ladder", "audit.r_invariance", "audit.rg_corrected_drift",
    "audit.neutrino_q_max", "audit.quark_q", "audit.neutrino_qmax_scan_corners", "audit.free_rotor_grid", "audit.rotor_degeneracy",
    "audit.rotor_spectrum_convergence", "audit.free_rotor_all_modes", "audit.rotor_spectrum_doubling",
    "audit.wall_tension", "audit.wall_tension_scaling", "audit.wall_equality_counterexample", "audit.wall_slice_bound", "audit.derrick_virial", "audit.derrick_scaling_profiles", "audit.equal_k_isotropy", "audit.frank_oseen_dispersion",
    "audit.k123_anisotropy", "audit.photon_bounds_conditional", "audit.scale_iteration_record", "audit.delta_closed_form", "audit.hopf_preimage_charge",
    "audit.z3_limits", "audit.vortex_blob_fraction", "audit.marcus_width", "audit.marcus_reference_comparison",
    "audit.ermakov_width_minimum", "audit.madelung_free_gaussian", "audit.water_horizon_derivation",
    "audit.water_ray_separatrix", "audit.water_dispersive_horizon", "audit.hydrogen_2p_vortex", "audit.two_branch_node_defect",
    "audit.hydrogen_1s_coulomb_balance", "audit.radial_node_split", "audit.nelson_stochastic_kinematics",
    "audit.osmotic_closure_no_go", "audit.ritz_width_selection", "audit.ritz_saddle_2d",
    "audit.variational_dynamics", "audit.yasue_dynamics", "audit.center_width_coemergence", "audit.gaussian_bridge", "audit.yasue_center_dynamics", "audit.yasue_pinney_family", "audit.yasue_action_stationarity", "audit.ho1_finite_core",
    "audit.coherent_moving_center", "audit.water_capillary_validity", "audit.water_horizon_blocking",
    "audit.water_electron_cavity", "audit.water_born_well", "audit.water_bound_free_absorption",
    "audit.water_vde_inversion", "audit.water_soft_wall", "audit.water_pressure_balance",
    "audit.water_reorganization", "audit.water_born_cavity", "audit.water_temperature_dependence",
    "audit.water_temperature_residual",
    "audit.radial_shell_scale", "audit.radial_shell_singular_slope", "audit.radial_shell_phase",
    "audit.radial_shell_quantum_pressure", "audit.radial_shell_gates",
    "audit.multi_radial_shell_nodes", "audit.multi_radial_shell_singular",
    "audit.multi_radial_shell_phase", "audit.multi_radial_shell_quantum_pressure",
    "audit.multi_radial_shell_gates", "audit.radial_shell_core_legs", "audit.multi_radial_shell_core_legs", "audit.single_model_search_coverage",
    "audit.single_model_known_labels", "audit.single_model_exists",
    "audit.single_model_witness_su17", "audit.single_model_witness_su23",
    "audit.single_model_inverse_search", "audit.single_model_witness_su7",
    "audit.fundamental_pair_center_selection",
    "audit.su3_four_point_dimensions",
    "audit.fundamental_pair_target_no_go",
    "audit.fundamental_pair_monodromy_no_go",
    "audit.su2_higher_spin_monodromy",
    "audit.su2_higher_spin_minimal_level",
    "audit.su2_minimal_common_orientation_spin",
    "audit.su2_minimal_independent_orientation_spin",
    "audit.su2_sm_conformal_embedding",
    "audit.su2_sm_current_capacity",
    "audit.su2_decoupled_gauge_extension",
    "audit.monodromy_denominator_bound",
    "audit.grid_homotopy_hemisphere",
    "audit.single_model_relaxed_inverse", "audit.lower_rank_inverse_search",
    "audit.minimal_level_inverse_search", "audit.minimal_witness_search",
    "audit.minimal_witness_canonical", "audit.su7_conformal_weights",
    "audit.su7_quantum_dimensions", "audit.sm_conformal_embedding",
    "audit.sm_coset_central_charge", "audit.all_hosts_sm_embedding", "audit.su7_block_sm_coset",
    "audit.su7_hypercharge_census", "audit.su7_nonabelian_branching", "audit.su7_local_cubic_anomaly",
    "audit.su7_su2_doublet_parity", "audit.su7_subgroup_local_anomalies",
];

#[derive(Clone, Debug)]
pub struct Verification {
    pub run1: String,
    pub run2: String,
    pub checks: usize,
    pub agree: bool,
}

impl Verification {
    pub fn line(&self) -> String {
        format!(
            "In-process determinism check (not G-001 evidence): {} checks, run1={}, run2={}, agreement={}",
            self.checks,
            self.run1,
            self.run2,
            if self.agree { "PASS" } else { "FAIL" }
        )
    }
}

/// Re-derive all checks twice in the same process. Useful as a cheap determinism
/// smoke test; the binary's `verify` compares audit records from two processes.
/// NOT valid G-001 evidence: both derivations share one process.
/// The `verify` subcommand must spawn two child processes instead.
pub fn verify_in_process() -> Verification {
    let first = all_checks();
    let second = all_checks();
    let run1 = fingerprint(&first);
    let run2 = fingerprint(&second);
    let agree = run1 == run2;
    Verification { run1, run2, checks: first.len(), agree }
}

/// Compare two externally produced fingerprints. No hidden state, no mutation.
pub fn compare(run1: &str, run2: &str) -> bool {
    run1 == run2
}

/// Compare complete, uniquely identified audit records without relying on hashes.
pub fn compare_audit_records(first: &str, second: &str) -> Result<usize, String> {
    fn validate(input: &str) -> Result<usize, String> {
        let mut ids = std::collections::HashSet::new();
        if input.is_empty() || !input.ends_with('\n') {
            return Err("empty or incomplete audit output".into());
        }
        for line in input.lines() {
            let mut fields = line.splitn(3, '\t');
            let id = fields.next().unwrap_or("");
            let bits = fields.next().unwrap_or("");
            let detail = fields.next().unwrap_or("");
            if !id.starts_with("audit.") || id.len() <= 6 || bits.len() != 16
                || !bits.bytes().all(|b| b.is_ascii_hexdigit()) || detail.is_empty()
                || !ids.insert(id)
            {
                return Err(format!("malformed or duplicate audit record: {id}"));
            }
            let value_bits = u64::from_str_radix(bits, 16)
                .map_err(|_| format!("malformed audit value: {id}"))?;
            if !f64::from_bits(value_bits).is_finite() {
                return Err(format!("nonfinite audit value: {id}"));
            }
        }
        Ok(ids.len())
    }
    let count = validate(first)?;
    validate(second)?;
    if first != second {
        return Err("audit records differ between processes".into());
    }
    Ok(count)
}

/// Require both exact agreement and the complete expected ordered ID list.
pub fn compare_expected_audit_records(first: &str, second: &str, expected: &[&str]) -> Result<usize, String> {
    let count = compare_audit_records(first, second)?;
    if expected.is_empty() || !first.lines().map(|line| line.split('\t').next().unwrap_or(""))
        .eq(expected.iter().copied()) {
        return Err("audit record IDs do not match the expected manifest".into());
    }
    Ok(count)
}

/// Run a caller-supplied derivation twice and report whether it is reproducible.
pub fn verify_with(derive: impl Fn() -> Vec<Check>) -> Verification {
    let first = derive();
    let second = derive();
    let run1 = fingerprint(&first);
    let run2 = fingerprint(&second);
    let agree = run1 == run2;
    Verification { run1, run2, checks: first.len(), agree }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Check;

    #[test]
    fn identical_runs_agree() {
        let v = verify_with(|| vec![Check::new("x", 1.0, "constant")]);
        assert!(v.agree);
        assert!(v.line().contains("PASS"));
    }

    #[test]
    fn different_runs_disagree() {
        assert!(!compare("abc", "abd"));
    }

    #[test]
    fn audit_records_require_unique_complete_exact_matches() {
        let first = "audit.a\t3ff0000000000000\tPROVEN | a\naudit.b\t4000000000000000\tNUMERIC | b\n";
        assert_eq!(compare_audit_records(first, first), Ok(2));
        assert!(compare_audit_records(first, &first.replace("NUMERIC", "UNVERIFIED")).is_err());
        assert!(compare_audit_records(first, first.lines().next().unwrap()).is_err());
        assert!(compare_audit_records("", "").is_err());
        let duplicate = "audit.a\t3ff0000000000000\tx\naudit.a\t3ff0000000000000\tx\n";
        assert!(compare_audit_records(duplicate, duplicate).is_err());
        assert!(compare_audit_records("audit.a\tbad\tx\n", "audit.a\tbad\tx\n").is_err());
    }

    #[test]
    fn matching_nonfinite_audit_values_are_not_valid_evidence() {
        for bits in ["7ff8000000000000", "7ff0000000000000", "fff0000000000000"] {
            let record = format!("audit.a\t{bits}\tNUMERIC | failed calculation\n");
            assert!(compare_audit_records(&record, &record).is_err(), "accepted {bits}");
            assert!(compare_expected_audit_records(&record, &record, &["audit.a"]).is_err());
        }
        for bits in ["8000000000000000", "0000000000000001", "7fefffffffffffff"] {
            let record = format!("audit.a\t{bits}\tNUMERIC | finite value\n");
            assert_eq!(compare_audit_records(&record, &record), Ok(1));
        }
    }

    #[test]
    fn identical_partial_or_substituted_records_are_rejected() {
        let expected = ["audit.a", "audit.b"];
        let both = "audit.a\t3ff0000000000000\tx\naudit.b\t4000000000000000\ty\n";
        assert_eq!(compare_expected_audit_records(both, both, &expected), Ok(2));
        let partial = "audit.a\t3ff0000000000000\tx\n";
        assert!(compare_expected_audit_records(partial, partial, &expected).is_err());
        let substituted = both.replace("audit.b", "audit.c");
        assert!(compare_expected_audit_records(&substituted, &substituted, &expected).is_err());
    }

    #[test]
    fn fingerprint_is_order_sensitive() {
        let a = vec![Check::new("a", 1.0, "x"), Check::new("b", 2.0, "y")];
        let b = vec![Check::new("b", 2.0, "y"), Check::new("a", 1.0, "x")];
        assert_ne!(fingerprint(&a), fingerprint(&b));
    }
}
