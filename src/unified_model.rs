//! ONE falsifiable model: Z3-circulant charged-lepton mass matrix.
//!
//! Symmetry: the three charged leptons form a Z3 triplet with a Hermitian
//! circulant mass matrix M = circ(a, c e^{i delta}, c e^{-i delta}). No charges
//! are fitted; the model has one scale a and two shape parameters r=c/a, delta.
//!
//! Conditional model and algebra:
//!   1. Eigenvalues of M: lambda_k = a[1 + 2 r cos(delta + 2 pi k/3)].
//!   2. For ANY delta, sum(lambda)=3a and sum_{i<j}=3a^2(1-r^2) -> with r=1/sqrt2
//!      these are 3a and (3/2)a^2 (verified numerically). The signed Koide
//!      identity Q_signed = 1/3 + 2r^2/3 then gives Q=2/3 for r=1/sqrt2.
//!   3. Equivalently Q=2/3 <=> CV=1 <=> the sqrt-mass vector lies at 45 deg to (1,1,1).
//!   4. Physical Q=2/3 holds over a range of phases with positive roots. It does
//!      not select delta. Choosing the root product p=1/18 is an additional,
//!      post-hoc assumption; delta_star is not exactly 2/9.
//!   5. With that choice, the model gives two hierarchy ratios. Fitting p to
//!      one ratio permits a conditional check of the other under Q=2/3.
//!   6. The level-spacing ratio is a function of those same two ratios, not a
//!      further independent observable.
//!
//! The numerical comparisons are conditional on the stated assumptions.

use crate::Check;

/// The Koide ratio r = |c|/a forced by Q=2/3.
pub fn r_koide() -> f64 { 2.0_f64.powf(-0.5) }

/// The root product p(delta) = -1/2 + cos(3 delta)/sqrt(2) at r=1/sqrt2.
pub fn root_product(r: f64, delta: f64) -> f64 {
    symmetric(&roots(r, delta)).2
}

/// Conditional choice of root product = 1/18, not fixed by the Z3 cubic. Solving
/// -1/2 + cos(3 delta)/sqrt(2) = 1/18 gives delta ~ 2/9.
pub fn delta_star() -> f64 {
    let target = 1.0 / 18.0;
    let cos3 = 2.0_f64.sqrt() * (target + 0.5);
    (cos3.clamp(-1.0, 1.0)).acos() / 3.0
}

/// Three signed circulant roots at scale a=1.
pub fn roots(r: f64, delta: f64) -> [f64; 3] {
    [0, 1, 2].map(|k| 1.0 + 2.0 * r * (delta + 2.0 * std::f64::consts::PI * k as f64 / 3.0).cos())
}

/// Signed Koide Q of the roots (independent of delta).
pub fn q_signed(x: &[f64; 3]) -> f64 {
    let s: f64 = x.iter().sum();
    let sq: f64 = x.iter().map(|v| v * v).sum();
    sq / (s * s)
}

/// Physical Koide Q of the masses m_k = lambda_k^2.
pub fn q_physical(r: f64, delta: f64) -> f64 {
    let x = roots(r, delta);
    let m = x.map(|v| v * v);
    let s: f64 = m.iter().sum();
    let roots_sum: f64 = m.iter().map(|v| v.sqrt()).sum();
    s / (roots_sum * roots_sum)
}

/// Symmetric functions of the roots; for r=1/sqrt2 they are 3 and 3/2 for all delta.
pub fn symmetric(x: &[f64; 3]) -> (f64, f64, f64) {
    let (a, b, c) = (x[0], x[1], x[2]);
    (a + b + c, a * b + a * c + b * c, a * b * c)
}

/// Two hierarchy ratios sqrt(m2/m1), sqrt(m3/m2) with roots sorted ascending.
pub fn hierarchy_ratios(r: f64, delta: f64) -> (f64, f64) {
    let mut x = roots(r, delta);
    x.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    if x[0] <= 0.0 { return (f64::NAN, f64::NAN); }
    // The roots lambda_k ARE the signed square roots of the masses, so the
    // sqrt-mass ratios are just ratios of the (positive) roots.
    (x[1] / x[0], x[2] / x[1])
}

// With ordered positive roots [small, 1, large], Q=2/3 fixes the larger
// quadratic root. Scaling by the middle root avoids overflow at large ratios.
fn ordered_shape(target_mu_e: f64) -> Option<(f64, f64)> {
    if !target_mu_e.is_finite() || target_mu_e < 1.0 { return None; }
    let small = 1.0 / target_mu_e;
    let large = 2.0 * (1.0 + small) + (3.0 * (1.0 + 4.0*small + small*small)).sqrt();
    Some((small, large))
}

/// Fit the normalized root product p under Q=2/3 for a finite ordered ratio >= 1.
/// The Koide condition is an additional assumption, not a prediction of Z3.
pub fn fit_p_to_ratio(target_mu_e: f64) -> Option<f64> {
    let (small, large) = ordered_shape(target_mu_e)?;
    let p = 27.0 * small * large / (small + 1.0 + large).powi(3);
    let max_p = 1.0 / 2.0_f64.sqrt() - 0.5;
    if p > 0.0 && p.is_finite() { Some(p.min(max_p)) } else { None }
}

/// The two root ratios obtained from the cubic with the given product p.
/// Returns (NaN, NaN) outside 0 < p <= 1/sqrt(2)-1/2 or if ratios overflow.
pub fn ratios_of_cubic(p: f64) -> (f64, f64) {
    let max_p = 1.0 / 2.0_f64.sqrt() - 0.5;
    if !p.is_finite() || p <= 0.0 || p > max_p { return (f64::NAN, f64::NAN); }
    // acos(1-d)=2 asin(sqrt(d/2)); computing d from max_p avoids loss
    // of the split between the two small roots close to the double root.
    let theta = 2.0 * ((max_p - p) * 2.0_f64.sqrt() / 2.0).sqrt().asin() / 3.0;
    let mut x = [0, 1, 2].map(|k|
        1.0 + 2.0_f64.sqrt() * (theta + std::f64::consts::TAU * k as f64 / 3.0).cos());
    x.sort_by(f64::total_cmp);
    // Vieta avoids catastrophic subtraction for the smallest root as p -> 0.
    x[0] = p / (x[1] * x[2]);
    let ratios = (x[1] / x[0], x[2] / x[1]);
    if ratios.0.is_finite() && ratios.1.is_finite() { ratios } else { (f64::NAN, f64::NAN) }
}

/// Conditional held-out comparison: fit p to mu/e and return tau/mu.
pub fn held_out_tau_over_mu(observed_mu_e: f64) -> Option<f64> {
    Some(ordered_shape(observed_mu_e)?.1)
}

/// Level-spacing ratio (x2-x1)/(x3-x2) for p fitted to mu/e. This is an
/// algebraic function of the two hierarchy ratios, not independent evidence.
pub fn held_out_spacing_from_mu_e(observed_mu_e: f64) -> Option<f64> {
    let (small, large) = ordered_shape(observed_mu_e)?;
    Some((1.0 - small) / (large - 1.0))
}

pub fn checks() -> Vec<Check> {
    let (lo, hi) = hierarchy_ratios(r_koide(), delta_star());
    let sym = symmetric(&roots(r_koide(), delta_star()));
    vec![
        Check::new("unified_model.r", r_koide(), "shape ratio forced by Q=2/3"),
        Check::new("unified_model.delta", delta_star(), "phase derived from root-product=1/18"),
        Check::new("unified_model.root_product", root_product(r_koide(), delta_star()),
                   "root product (target 1/18)"),
        Check::new("unified_model.q_signed", q_signed(&roots(r_koide(), delta_star())),
                   "signed Q (target 2/3)"),
        Check::new("unified_model.q_physical", q_physical(r_koide(), delta_star()),
                   "physical Q (target 2/3)"),
        Check::new("unified_model.sum_roots", sym.0, "sum of roots (target 3)"),
        Check::new("unified_model.pairwise", sym.1, "pairwise sum (target 3/2)"),
        Check::new("unified_model.ratio_mu_e", lo, "predicted sqrt(m_mu/m_e)"),
        Check::new("unified_model.ratio_tau_mu", hi, "predicted sqrt(m_tau/m_mu)"),
        Check::new("unified_model.held_out_tau_mu",
                   held_out_tau_over_mu(14.377).unwrap_or(f64::NAN),
                   "held-out tau/mu predicted from fitting p to mu/e only"),
        Check::new("unified_model.held_out_spacing",
                   held_out_spacing_from_mu_e(14.377).unwrap_or(f64::NAN),
                   "correlated level-spacing ratio from p fitted to mu/e"),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::approx;

    #[test]
    fn hierarchy_fit_handles_degeneracy_and_wide_positive_domain() {
        for ratio in [1.0, 1.01, 14.377, 1e5, 1e100] {
            let p = fit_p_to_ratio(ratio).expect("valid ordered ratio");
            let (lo, hi) = ratios_of_cubic(p);
            assert!((lo / ratio - 1.0).abs() < 1e-9, "ratio={ratio} p={p} recovered={lo}");
            let x = [1.0 / ratio, 1.0, hi];
            assert!((q_signed(&x) - 2.0 / 3.0).abs() < 1e-12);
            assert!((held_out_tau_over_mu(ratio).unwrap() - hi).abs() < 1e-9);
        }
    }

    #[test]
    fn hierarchy_fit_rejects_invalid_or_unordered_inputs() {
        for ratio in [f64::NAN, f64::INFINITY, -1.0, 0.0, 0.999] {
            assert!(fit_p_to_ratio(ratio).is_none());
            assert!(held_out_tau_over_mu(ratio).is_none());
        }
        for p in [f64::NAN, f64::INFINITY, -0.1, 0.0, 0.21] {
            let (lo, hi) = ratios_of_cubic(p);
            assert!(lo.is_nan() && hi.is_nan(), "p={p}");
        }
        assert!(fit_p_to_ratio(f64::MAX).is_some());
        assert!(held_out_tau_over_mu(f64::MAX).unwrap().is_finite());
    }

    #[test]
    fn hierarchy_prediction_matches_independent_koide_quadratic() {
        for ratio in [1.0_f64, 1.01, 14.377, 1e5, 1e100] {
            let muon_mass = ratio * ratio;
            let tau_mass = crate::circulant::koide_tau_prediction(1.0, muon_mass).unwrap();
            let expected = (tau_mass / muon_mass).sqrt();
            let actual = held_out_tau_over_mu(ratio).unwrap();
            assert!((actual / expected - 1.0).abs() < 1e-12, "ratio={ratio}");
        }
    }

    #[test]
    fn symmetry_gives_fixed_sums_for_all_delta() {
        for delta in [0.0, 0.1, 2.0 / 9.0, 0.7, 1.5] {
            let s = symmetric(&roots(r_koide(), delta));
            assert!(approx(s.0, 3.0, 1e-12), "delta={delta} sum={}", s.0);
            assert!(approx(s.1, 1.5, 1e-12), "delta={delta} pairwise={}", s.1);
        }
    }

    #[test]
    fn signed_koide_is_two_thirds_for_all_delta() {
        for delta in [0.0, 0.1, 2.0 / 9.0, 0.7, 1.5] {
            assert!(approx(q_signed(&roots(r_koide(), delta)), 2.0 / 3.0, 1e-12));
        }
    }

    #[test]
    fn physical_koide_depends_on_root_signs() {
        // At the chosen delta_star all roots are positive, so physical Q equals signed Q.
        assert!(q_physical(r_koide(), delta_star()) > 0.6);
        // For larger delta a root goes negative and physical Q leaves 2/3.
        assert!((q_physical(r_koide(), 0.5) - 2.0 / 3.0).abs() > 0.05);
    }

    #[test]
    fn assumed_root_product_gives_both_ratios() {
        let (lo, hi) = hierarchy_ratios(r_koide(), delta_star());
        assert!((lo - 14.377).abs() / 14.377 < 0.01, "mu/e ratio = {lo}");
        assert!((hi - 4.098).abs() / 4.098 < 0.01, "tau/mu ratio = {hi}");
    }

    #[test]
    fn held_out_tau_over_mu_is_conditional_on_koide() {
        // The held-out comparison tests imposed Q=2/3, not Z3 alone.
        let predicted = held_out_tau_over_mu(14.377).unwrap();
        assert!((predicted - 4.098).abs() / 4.098 < 0.01,
                "predicted tau/mu = {predicted}, observed 4.098");
        // The fitted p is close to 1/18 but not forced to it.
        let p = fit_p_to_ratio(14.377).unwrap();
        assert!((p - 1.0 / 18.0).abs() < 0.001, "fitted p = {p}");
    }

    #[test]
    fn correlated_spacing_ratio() {
        // A correlated transformation of the two ratios, compared with PDG.
        let predicted = held_out_spacing_from_mu_e(14.377).unwrap();
        let pdg = crate::shape_freedom::pdg_spacing_ratio();
        assert!((predicted - pdg).abs() / pdg < 0.01,
                "predicted spacing = {predicted}, PDG = {pdg}");
    }

    #[test]
    fn spacing_is_fixed_by_the_two_hierarchy_ratios() {
        for p in [0.02, 0.05, 0.12] {
            let (lo, hi) = ratios_of_cubic(p);
            let x = [1.0, lo, lo * hi];
            let spacing = (x[1] - x[0]) / (x[2] - x[1]);
            assert!(approx(spacing, (lo - 1.0) / (lo * (hi - 1.0)), 1e-12));
        }
        for delta in [0.1, 0.2] {
            assert!(approx(q_physical(r_koide(), delta), 2.0 / 3.0, 1e-12));
        }
    }
}
