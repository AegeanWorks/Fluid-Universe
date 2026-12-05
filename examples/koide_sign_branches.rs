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
    let magnitudes = [1.0, 2.0, 6.0 + 39.0_f64.sqrt()];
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
}
