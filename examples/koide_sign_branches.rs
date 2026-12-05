//! Eight signed circulants for one exact physical Koide spectrum.
//! Run twice as separate processes and compare their complete output.

use fluid_universe::circulant::{eigenvalues, extract_ac_delta, q_physical_from_roots};

struct Case {
    signs: [i32; 3],
    mixed: bool,
    physical_q: f64,
    ratio: f64,
    predicted_ratio: f64,
    reconstruction_error: f64,
}

fn evaluate() -> Vec<Case> {
    // For (1, 2, x), 3 sum(m) = 2 (sum(sqrt(m)))^2 gives x^2-12x-3=0.
    evaluate_roots([1.0, 2.0, 6.0 + 39.0_f64.sqrt()])
}

fn evaluate_roots(magnitudes: [f64; 3]) -> Vec<Case> {
    (0..8).map(|mask| {
        let signs = std::array::from_fn(|i| if mask & (1 << i) == 0 { 1 } else { -1 });
        let roots: [f64; 3] = std::array::from_fn(|i| f64::from(signs[i]) * magnitudes[i]);
        let (a, c, phase) = extract_ac_delta(&roots).expect("finite exact-spectrum roots");
        let reconstructed = eigenvalues(a, c, phase);
        let error = roots.iter().zip(reconstructed).map(|(x, y)| (x - y).abs())
            .fold(0.0_f64, f64::max);
        let signed_sum: f64 = roots.iter().sum();
        let absolute_sum: f64 = roots.iter().map(|x| x.abs()).sum();
        // An independent route uses the physical Q and the signed trace.
        let physical_q = q_physical_from_roots(&roots);
        let sum_squares: f64 = magnitudes.iter().map(|x| x * x).sum();
        let independent_q = sum_squares / absolute_sum.powi(2);
        let predicted_ratio = ((3.0 * independent_q * (absolute_sum / signed_sum).powi(2) - 1.0) / 2.0).sqrt();
        Case {
            signs, mixed: signs.iter().any(|s| *s != signs[0]), physical_q,
            ratio: c / a.abs(), predicted_ratio, reconstruction_error: error,
        }
    }).collect()
}

struct PoleBranch {
    central: f64,
    low: f64,
    high: f64,
    q_spread: f64,
    reconstruction_error: f64,
    formula_error: f64,
    pair_error: f64,
}

fn pole_branches() -> Vec<PoleBranch> {
    // Frozen project/PDG 2025 inputs and quoted uncertainties, in MeV.
    let mass = [0.51099895_f64, 105.6583755, 1776.93];
    let error = [1.5e-10, 2.3e-6, 0.09];
    let central = evaluate_roots(mass.map(f64::sqrt));
    let mut branches: Vec<PoleBranch> = central.iter().take(4).enumerate().map(|(i, c)| PoleBranch {
        central: c.ratio, low: c.ratio, high: c.ratio,
        q_spread: (c.physical_q - central[0].physical_q).abs()
            .max((central[7 - i].physical_q - central[0].physical_q).abs()),
        reconstruction_error: c.reconstruction_error.max(central[7 - i].reconstruction_error),
        formula_error: (c.ratio - c.predicted_ratio).abs().max(
            (central[7 - i].ratio - central[7 - i].predicted_ratio).abs()),
        pair_error: (c.ratio - central[7 - i].ratio).abs(),
    }).collect();
    for corner in 0..8 {
        let roots = std::array::from_fn(|i| {
            let sign = if corner & (1 << i) == 0 { -1.0 } else { 1.0 };
            (mass[i] + sign * error[i]).sqrt()
        });
        let fits = evaluate_roots(roots);
        let reference_q = fits[0].physical_q;
        for (i, branch) in branches.iter_mut().enumerate() {
            let c = &fits[i];
            let paired = &fits[7 - i];
            branch.low = branch.low.min(c.ratio);
            branch.high = branch.high.max(c.ratio);
            branch.q_spread = branch.q_spread.max((c.physical_q - reference_q).abs())
                .max((paired.physical_q - reference_q).abs());
            branch.reconstruction_error = branch.reconstruction_error.max(c.reconstruction_error)
                .max(paired.reconstruction_error);
            branch.formula_error = branch.formula_error.max((c.ratio - c.predicted_ratio).abs())
                .max((paired.ratio - paired.predicted_ratio).abs());
            branch.pair_error = branch.pair_error.max((c.ratio - paired.ratio).abs());
        }
    }
    branches
}

struct PhaseScan {
    total: usize,
    mixed: usize,
    min_q: f64,
    max_q: f64,
    formula_error: f64,
}

fn phase_q(phase: f64) -> f64 {
    let roots = eigenvalues(1.0, 1.0 / 2.0_f64.sqrt(), phase);
    q_physical_from_roots(&roots)
}

fn scan_phase_circle() -> PhaseScan {
    let total = 12_000;
    let mut scan = PhaseScan { total, mixed: 0, min_q: f64::INFINITY,
        max_q: f64::NEG_INFINITY, formula_error: 0.0 };
    for i in 0..total {
        // Midpoints avoid sampling the exact zero-root boundaries.
        let phase = std::f64::consts::TAU * (i as f64 + 0.5) / total as f64;
        let roots = eigenvalues(1.0, 1.0 / 2.0_f64.sqrt(), phase);
        let negative: f64 = roots.iter().filter(|x| **x < 0.0).map(|x| -x).sum();
        scan.mixed += usize::from(negative > 0.0);
        let q = q_physical_from_roots(&roots);
        let from_negative_root = 6.0 / (3.0 + 2.0 * negative).powi(2);
        scan.min_q = scan.min_q.min(q);
        scan.max_q = scan.max_q.max(q);
        scan.formula_error = scan.formula_error.max((q - from_negative_root).abs());
    }
    scan
}

fn main() {
    for case in evaluate() {
        assert!((case.physical_q - 2.0 / 3.0).abs() < 1e-12);
        assert!((case.ratio - case.predicted_ratio).abs() < 1e-12);
        assert!(case.reconstruction_error < 1e-12);
        assert!(!case.mixed || case.ratio > 1.0 / 2.0_f64.sqrt());
        println!("{:?} mixed={} Q={:.15} |c|/|a|={:.15} formula={:.15} residual={:.3e}",
            case.signs, case.mixed, case.physical_q, case.ratio,
            case.predicted_ratio, case.reconstruction_error);
    }
    let scan = scan_phase_circle();
    assert_eq!(scan.mixed * 4, scan.total * 3);
    assert!(scan.formula_error < 1e-12);
    println!("phase_midpoints={} mixed={} min_Q={:.15} max_Q={:.15} formula_error={:.3e}",
        scan.total, scan.mixed, scan.min_q, scan.max_q, scan.formula_error);
    println!("exact_min_Q={:.15} boundary_Q={:.15}", phase_q(std::f64::consts::PI),
        phase_q(3.0 * std::f64::consts::PI / 4.0));
    for (i, branch) in pole_branches().iter().enumerate() {
        assert!(branch.reconstruction_error < 1e-12 && branch.formula_error < 1e-12
            && branch.pair_error < 1e-12 && branch.q_spread < 1e-14);
        println!("pole_mask={} ratio={:.15} corners=[{:.15},{:.15}] q_spread={:.3e} reconstruction={:.3e} formula_error={:.3e} pair_error={:.3e}",
            i, branch.central, branch.low, branch.high, branch.q_spread,
            branch.reconstruction_error, branch.formula_error, branch.pair_error);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn physical_koide_survives_sign_flip_but_signed_condition_does_not() {
        let cases = evaluate();
        assert_eq!(cases.len(), 8);
        for case in &cases {
            assert!((case.physical_q - 2.0 / 3.0).abs() < 1e-12);
            assert!((case.ratio - case.predicted_ratio).abs() < 1e-12);
            assert!(case.reconstruction_error < 1e-12);
            if case.mixed {
                assert!(case.ratio > 1.0 / 2.0_f64.sqrt());
            } else {
                assert!((case.ratio - 1.0 / 2.0_f64.sqrt()).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn controls_separate_zero_trace_and_non_koide_spectrum() {
        assert!((q_physical_from_roots(&[1.0, 1.0, -2.0]) - 0.375).abs() < 1e-15);
        let x = 7.0 + 39.0_f64.sqrt();
        assert!((q_physical_from_roots(&[1.0, 2.0, x]) - 2.0 / 3.0).abs() > 1e-3);
    }

    #[test]
    fn fixed_ratio_phase_scan_has_expected_bounds_and_sign_fraction() {
        let scan = scan_phase_circle();
        assert_eq!(scan.mixed, 9000);
        assert_eq!(scan.total, 12000);
        assert!(scan.formula_error < 1e-12);
        assert!(scan.max_q <= 2.0 / 3.0 + 1e-12);
        assert!(scan.min_q >= 6.0 / (1.0 + 2.0 * 2.0_f64.sqrt()).powi(2) - 1e-12);
        let minimum = phase_q(std::f64::consts::PI);
        assert!((minimum - 6.0 / (1.0 + 2.0 * 2.0_f64.sqrt()).powi(2)).abs() < 1e-12);
        let boundary = phase_q(3.0 * std::f64::consts::PI / 4.0);
        assert!((boundary - 2.0 / 3.0).abs() < 1e-12);
    }

    #[test]
    fn pole_mass_sign_fits_preserve_q_and_have_separated_ratio_ranges() {
        let branches = pole_branches();
        assert_eq!(branches.len(), 4);
        let target = 1.0 / 2.0_f64.sqrt();
        assert!((branches[0].central - 0.7071044442808646).abs() < 1e-12);
        assert!((branches[1].central - 0.745686626260826).abs() < 1e-12);
        for branch in &branches {
            assert!(branch.low <= branch.central && branch.central <= branch.high);
            assert!(branch.q_spread < 1e-14);
            assert!(branch.reconstruction_error < 1e-12);
            assert!(branch.formula_error < 1e-12);
            assert!(branch.pair_error < 1e-12);
        }
        assert!(branches[0].low < target && branches[0].high > target);
        assert!(branches[1..].iter().all(|b| b.low > target + 0.03));
    }
}
