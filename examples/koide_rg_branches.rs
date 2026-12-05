//! Local running of sign-branch ratios in the project's diagonal truncation.
use fluid_universe::circulant::{extract_ac_delta, q_physical_from_roots};
use std::f64::consts::PI;

struct Row {
    signs: [f64; 3],
    ratio: f64,
    physical_q: f64,
    analytic: f64,
    finite_zero: f64,
    finite_common: f64,
}

fn roots(y: [f64; 3], signs: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| signs[i] * y[i].sqrt())
}

pub(crate) fn ratio(y: [f64; 3], signs: [f64; 3]) -> f64 {
    let (a, c, _) = extract_ac_delta(&roots(y, signs)).expect("finite positive Yukawas");
    c / a.abs()
}

// The common term cancels exactly from the derivative of the ratio.
pub(crate) fn analytic_rate(y: [f64; 3], signs: [f64; 3]) -> f64 {
    let x = roots(y, signs);
    let s: f64 = x.iter().sum();
    let n: f64 = y.iter().sum();
    let k = 3.0 / (64.0 * PI * PI);
    let n_prime = 2.0 * k * y.iter().map(|v| v.powi(3)).sum::<f64>();
    let s_prime = k * (0..3).map(|i| x[i] * y[i] * y[i]).sum::<f64>();
    let r = ((3.0 * n / (s * s) - 1.0) / 2.0).sqrt();
    3.0 / (4.0 * r) * (n_prime / (s * s) - 2.0 * n * s_prime / s.powi(3))
}

// Independent finite-difference path: integrate the lepton equations directly.
// `common` is held fixed only for this infinitesimal local cross-check.
fn rk4(y: [f64; 3], step: f64, common: f64) -> [f64; 3] {
    let beta = |v: [f64; 3]| v.map(|z| z * (common + 1.5 * z * z) / (16.0 * PI * PI));
    let shift = |v: [f64; 3], k: [f64; 3], h: f64| std::array::from_fn(|i| v[i] + h * k[i]);
    let k1 = beta(y);
    let k2 = beta(shift(y, k1, step / 2.0));
    let k3 = beta(shift(y, k2, step / 2.0));
    let k4 = beta(shift(y, k3, step));
    std::array::from_fn(|i| y[i] + step * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]) / 6.0)
}

fn finite_rate(y: [f64; 3], signs: [f64; 3], common: f64) -> f64 {
    let h = 0.01;
    (ratio(rk4(y, h, common), signs) - ratio(rk4(y, -h, common), signs)) / (2.0 * h)
}

fn evaluate() -> Vec<Row> {
    // Same M_Z input and convention as src/rg_crosscheck.rs; masses in GeV.
    let y = [0.00048307_f64, 0.101766, 1.72856].map(|mass| 2.0_f64.sqrt() * mass / 246.0);
    (0..4).map(|mask| {
        let signs = std::array::from_fn(|i| if mask & (1 << i) == 0 { 1.0 } else { -1.0 });
        Row { signs, ratio: ratio(y, signs), physical_q: q_physical_from_roots(&roots(y, signs)),
            analytic: analytic_rate(y, signs), finite_zero: finite_rate(y, signs, 0.0),
            finite_common: finite_rate(y, signs, 0.7) }
    }).collect()
}

fn main() {
    let rows = evaluate();
    for row in &rows {
        assert!((row.analytic - row.finite_zero).abs() < 5e-13);
        assert!((row.analytic - row.finite_common).abs() < 5e-13);
        assert!((row.physical_q - rows[0].physical_q).abs() < 1e-14);
        println!("signs={:?} r={:.12} Q={:.12} dr_dt={:.12e} fd0={:.12e} fd_common={:.12e}",
            row.signs, row.ratio, row.physical_q, row.analytic, row.finite_zero, row.finite_common);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn branch_rates_match_independent_local_steps_and_cancel_common_term() {
        let rows = evaluate();
        assert_eq!(rows.len(), 4);
        for row in &rows {
            assert!((row.analytic - row.finite_zero).abs() < 5e-13);
            assert!((row.analytic - row.finite_common).abs() < 5e-13);
        }
        assert!(rows[0].analytic > 0.0 && rows[1].analytic > 0.0);
        assert!(rows[2].analytic < 0.0 && rows[3].analytic < 0.0);
        assert!((rows[0].analytic - 9.9236562565e-8).abs() < 1e-18);
    }
}
