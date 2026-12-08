//! Provenance check of the recorded Huang-Zhou widths.
//!
//! The three-set table uses the widths recorded in src/amplitude_seesaw.rs
//! (A^2 = 2.00000 +/- 0.00010, 2.48999 +/- 0.04005, 3.32550 +/- 0.00830) and
//! src/fibonacci_phase.rs (delta_down = 0.0999 +/- 0.0060,
//! delta_up = 0.0518 +/- 0.0008). Their generating script
//! (scratch/index_uncertainty.py, quoted in src/index_uncertainty.rs) is absent,
//! so this program re-derives what they imply.
//!
//! Two facts decide the table.
//!
//! 1. The recorded quantity is A^2 with A = sqrt(6 (Q - 1/3)) = sqrt2 * rho
//!    (src/mass_convention.rs::amplitude), so sigma(A^2) = 2 sigma(rho^2).
//!    Using the A^2 widths directly as sigma_rho2 doubles them.
//!
//! 2. For independent per-mass errors the pair (sigma_rho2, sigma_delta) obeys
//!    sigma_rho2 / sigma_delta = ||c_r . sigma|| / ||c_d . sigma|| with
//!    c_i = d obs / d ln m_i and sigma >= 0, which is a weighted average of the
//!    per-mass ratios |c_ri / c_di|. It therefore lies between their minimum
//!    and maximum. A recorded pair outside that interval cannot come from any
//!    independent per-mass error model.
//!
//! The program prints the bound, the recorded ratio before and after the
//! factor-2 conversion, the PDG-2024 propagation and the per-sector inflation
//! factor. It promotes no constant: the verdict is "recorded, not reproducible
//! from the published inputs" unless the converted widths match.

fn koide_params(mut m: [f64; 3]) -> (f64, f64) {
    m.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let x: Vec<f64> = m.iter().map(|v| v.sqrt()).collect();
    let mean = (x[0] + x[1] + x[2]) / 3.0;
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in x.iter().enumerate() {
        let th = -2.0 * std::f64::consts::PI * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let re = 2.0 * re / 3.0;
    let im = 2.0 * im / 3.0;
    let rho = (re * re + im * im).sqrt() / (2.0_f64).sqrt() / mean;
    let mut delta = im.atan2(re);
    while delta > std::f64::consts::PI / 3.0 {
        delta -= 2.0 * std::f64::consts::PI / 3.0;
    }
    while delta <= -std::f64::consts::PI / 3.0 {
        delta += 2.0 * std::f64::consts::PI / 3.0;
    }
    (rho * rho, delta.abs())
}

/// Sensitivities d(rho^2)/d ln m_i and d(delta)/d ln m_i.
fn sensitivities(m: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let (mut cr, mut cd) = ([0.0; 3], [0.0; 3]);
    for i in 0..3 {
        let h = m[i] * 1.0e-6;
        let mut plus = m;
        let mut minus = m;
        plus[i] += h;
        minus[i] -= h;
        let (rp, dp) = koide_params(plus);
        let (rm, dm) = koide_params(minus);
        cr[i] = (rp - rm) / (2.0 * h) * m[i];
        cd[i] = (dp - dm) / (2.0 * h) * m[i];
    }
    (cr, cd)
}

fn propagate(m: [f64; 3], rel: [f64; 3]) -> (f64, f64) {
    let (cr, cd) = sensitivities(m);
    let (mut vr, mut vd) = (0.0, 0.0);
    for i in 0..3 {
        vr += (cr[i] * rel[i]) * (cr[i] * rel[i]);
        vd += (cd[i] * rel[i]) * (cd[i] * rel[i]);
    }
    (vr.sqrt(), vd.sqrt())
}

fn main() {
    let down = [2.67e-3_f64, 53.16e-3, 2.839];
    let up = [1.23e-3_f64, 0.620, 168.26];
    // Recorded widths: sigma(A^2) and sigma(delta), from src/amplitude_seesaw.rs
    // and src/fibonacci_phase.rs.
    let recorded = [("down", down, 0.04005_f64, 6.0e-3, [0.0696, 0.0643, 0.00167]),
                    ("up", up, 0.00830, 8.0e-4, [0.1737, 0.00361, 0.0110])];

    for (name, m, sig_a2, sig_delta, rel) in recorded {
        let (cr, cd) = sensitivities(m);
        let ratios: Vec<f64> = (0..3).map(|i| (cr[i] / cd[i]).abs()).collect();
        let lo = ratios.iter().cloned().fold(f64::INFINITY, f64::min);
        let hi = ratios.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let raw = sig_a2 / sig_delta;
        let converted = sig_a2 / 2.0;
        let ratio2 = converted / sig_delta;
        let (sr, sd) = propagate(m, rel);
        println!(
            "sector={name} per_mass_ratio_bounds=[{lo:.3},{hi:.3}] recorded_ratio_raw={raw:.3} feasible_raw={} recorded_ratio_after_A2_over_2={ratio2:.3} feasible_converted={}",
            raw >= lo && raw <= hi,
            ratio2 >= lo && ratio2 <= hi
        );
        println!(
            "  recorded_sigma_rho2_converted={converted:.3e} pdg_sigma_rho2={sr:.3e} inflation_rho2={:.3}",
            converted / sr
        );
        println!(
            "  recorded_sigma_delta={sig_delta:.3e} pdg_sigma_delta={sd:.3e} inflation_delta={:.3}",
            sig_delta / sd
        );
    }
}