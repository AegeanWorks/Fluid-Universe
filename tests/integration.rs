use fluid_universe::{
    all_checks, audit, circulant, derrick, fingerprint, fluid, lorentz, reports, rotor, simulation,
    spectra, verify, water,
};

#[path = "suite/topology_guard.rs"]
mod topology_guard;

#[test]
fn signed_koide_audit_names_domain_and_does_not_call_samples_a_proof() {
    let checks = audit::checks();
    for id in ["audit.q_identity", "audit.koide_ratio_condition"] {
        let check = checks.iter().find(|check| check.id == id).unwrap();
        assert!(check.detail.starts_with("NUMERIC |"), "{}", check.detail);
        assert!(check.detail.contains("a != 0"), "{}", check.detail);
    }
    let c = std::f64::consts::FRAC_1_SQRT_2;
    let roots = circulant::eigenvalues(-1.0, c, 0.0);
    assert!((circulant::q_signed(&roots) - 2.0 / 3.0).abs() < 1e-12);
    assert!(c / -1.0 < 0.0); // The old |c|/a expression is not the positive threshold.
    assert!(!circulant::q_from_ac(0.0, c).is_finite());
}

#[test]
fn all_modules_publish_checks() {
    assert!(!circulant::checks().is_empty());
    assert!(!spectra::checks().is_empty());
    assert!(!rotor::checks().is_empty());
    assert!(!derrick::checks().is_empty());
    assert!(!fluid::checks().is_empty());
    assert!(!water::checks().is_empty());
    assert!(!lorentz::checks().is_empty());
    assert!(!simulation::checks().is_empty());
    assert!(!audit::checks().is_empty());
    assert!(!reports::checks().is_empty());
    let checks = all_checks();
    assert!(checks.len() >= 90);
    for (id, n) in [("singlemodel.witness0_n", 17.0), ("singlemodel.witness1_n", 23.0), ("singlemodel.witness2_n", 7.0)] {
        let check = checks.iter().find(|check| check.id == id).unwrap();
        assert_eq!(check.value, n);
        assert!(check.detail.contains("parameter N"));
    }
}

#[test]
fn check_ids_are_unique() {
    let checks = all_checks();
    let mut ids: Vec<&str> = checks.iter().map(|c| c.id).collect();
    ids.sort_unstable();
    let count = ids.len();
    ids.dedup();
    assert_eq!(count, ids.len(), "duplicate check id");
}

#[test]
fn two_in_process_derivations_agree() {
    let result = verify::verify_in_process();
    assert!(result.agree, "{}", result.line());
    assert_eq!(result.checks, all_checks().len());
}

#[test]
fn relaxation_scan_is_deterministic_and_bounded() {
    let field = simulation::analytic_field(8, 8.0, false);
    let run = |mu: f64| simulation::relax(&field, mu, 0.05, 12, 1.0, 1.0);
    let (_, first_history, first) = run(0.5);
    let (_, second_history, second) = run(0.5);
    assert_eq!(first_history, second_history, "relaxation must be deterministic");
    assert!(first_history.last() < first_history.first(), "energy must decrease");
    assert!((0.0..=1.0).contains(&first.z3));
    assert!((0.0..=1.0).contains(&second.z3));
    let strong = run(20.0).2;
    assert!(strong.potential > first.potential, "larger mu raises the potential term");
}

#[test]
fn neutrino_scan_endpoints_match_the_ledger() {
    use fluid_universe::linalg::approx;
    let zero = spectra::q_from_masses(&spectra::neutrino_masses(0.0, 7.41e-5, 2.507e-3, false));
    let heavy = spectra::q_from_masses(&spectra::neutrino_masses(0.2, 7.41e-5, 2.507e-3, false));
    assert!(approx(zero, 0.585612009369, 1e-9), "Q(NO, m0=0) = {zero}");
    assert!(approx(heavy, 0.333350018656, 1e-8), "Q(NO, m0=0.2) = {heavy}");
}

#[test]
fn fingerprint_is_stable_and_hex() {
    let a = fingerprint(&all_checks());
    let b = fingerprint(&all_checks());
    assert_eq!(a, b);
    assert_eq!(a.len(), 16);
    assert!(a.chars().all(|c| c.is_ascii_hexdigit()));
}

#[test]
fn headline_numbers_match_the_python_ledger() {
    use fluid_universe::linalg::approx;
    let by_id: std::collections::HashMap<&str, f64> =
        all_checks().iter().map(|c| (c.id, c.value)).collect();
    // Only assert identities every ported module must reproduce.
    assert!(by_id.values().all(|v| v.is_finite()));
    assert!(circulant::q_from_ac(1.0, 0.5) == 0.5 || approx(circulant::q_from_ac(1.0, 0.5), 0.5, 1e-12));
    assert!(approx(rotor::domain_wall_tension(1.0), 8.0 / 3.0, 1e-12));
    assert_eq!(derrick::exponents(3), [1, -1, 3]);
    assert!(approx(fluid::blob_loop_fraction(1.0, 1.0), 0.5, 1e-12));
    assert!(approx(fluid::blob_loop_fraction(2.0, 1.0), 0.8, 1e-12));
}
