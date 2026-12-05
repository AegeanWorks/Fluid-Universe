//! Cross-check the ordered positive-root fit against the independent Koide quadratic.
use fluid_universe::{circulant, unified_model};

fn main() {
    for ratio in [1.0_f64, 1.001, 14.377, 1e5, 1e100] {
        let p = unified_model::fit_p_to_ratio(ratio).expect("valid ordered ratio");
        let (recovered, high) = unified_model::ratios_of_cubic(p);
        let conditional = unified_model::held_out_tau_over_mu(ratio).expect("valid ordered ratio");
        let muon_mass = ratio * ratio;
        let tau_mass = circulant::koide_tau_prediction(1.0, muon_mass).expect("finite mass");
        let independent = (tau_mass / muon_mass).sqrt();
        assert!((recovered / ratio - 1.0).abs() < 1e-9);
        assert!((conditional / independent - 1.0).abs() < 1e-12);
        assert!((high / independent - 1.0).abs() < 1e-9);
        println!("input={ratio:.9e} p={p:.12e} recovered={recovered:.9e} conditional={conditional:.12} quadratic={independent:.12}");
    }
    for invalid in [f64::NAN, f64::INFINITY, 0.0, 0.999] {
        assert!(unified_model::fit_p_to_ratio(invalid).is_none());
    }
    println!("invalid_inputs=rejected");
}
