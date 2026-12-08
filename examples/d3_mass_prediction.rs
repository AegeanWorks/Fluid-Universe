//! Do the d=3 amplitude and phase rules predict the nine charged-fermion masses?
//!
//! The Koide parametrisation of a mass triple (heaviest first) is
//!   sqrt(m_k) = M (1 + sqrt2 * rho * cos(delta + 2*pi*k/3)),  k = 0,1,2.
//! Then Q = (1 + rho^2)/3 and the complex Fourier mode of sqrt(m) gives
//!   z = (2/3) sum_k sqrt(m_k) e^{-i 2*pi*k/3} = sqrt2 * M * rho * e^{i delta},
//! so rho and delta are measured directly from data.
//!
//! The d=3 rule states, with m0 = d^2 - d = 6 and n = 1,2,3:
//!   rho^2(n) = (d^2 - d - 1)/(d^2 - d - n) = 5/(6-n)  -> {1, 5/4, 5/3}
//!   delta(n) = 2/9, 1/10, 2/39
//! This example measures (rho, delta) per sector, compares them to the rule,
//! and reconstructs all nine masses from the rule values alone (only the
//! per-sector overall scale is taken from data).

use fluid_universe::mass_convention::{down_masses_mz, up_masses_mz};

fn koide_params(mut m: [f64; 3]) -> (f64, f64, f64) {
    m.sort_by(|a, b| b.partial_cmp(a).unwrap()); // heaviest first: k = 0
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
    // delta is defined modulo 2*pi/3 (permuting k); bring it to (-pi/3, pi/3].
    let mut delta = im.atan2(re);
    while delta > std::f64::consts::PI / 3.0 { delta -= 2.0 * std::f64::consts::PI / 3.0; }
    while delta <= -std::f64::consts::PI / 3.0 { delta += 2.0 * std::f64::consts::PI / 3.0; }
    (rho, delta, mean)
}

fn reconstruct(rho: f64, delta: f64, mean: f64) -> [f64; 3] {
    let mut out = [0.0; 3];
    for k in 0..3 {
        let c = (delta + 2.0 * std::f64::consts::PI * k as f64 / 3.0).cos();
        let s = mean * (1.0 + (2.0_f64).sqrt() * rho * c);
        out[k] = s * s;
    }
    out
}

fn main() {
    let leptons = [0.00051099895_f64, 0.1056583755, 1.776932]; // pole masses, GeV
    let sectors: [(&str, [f64; 3], f64, f64); 3] = [
        ("lepton", leptons, 1.0, 2.0 / 9.0),
        ("down", down_masses_mz(), 5.0 / 4.0, 1.0 / 10.0),
        ("up", up_masses_mz(), 5.0 / 3.0, 2.0 / 39.0),
    ];
    println!("# measured Koide amplitude and phase vs the d=3 rule");
    // Relative mass uncertainties. Leptons: PDG (electron 3e-10, muon 2.2e-9,
    // tau 6.8e-5). Quarks: PDG-2024 symmetrised half-widths, sigma=(|+d|+|-d|)/2
    // (u +22.7/-12.0% -> 0.1737, d +10.3/-3.6% -> 0.0696, s +9.2/-3.6% ->
    // 0.0643, c 0.36%, b 0.17%, t 1.1% MS-bar), carried to M_Z because the shape
    // observables are RGE-stable. See examples/d3_pdg_uncertainty_audit.rs for
    // the propagation and the m_t-convention sweep; the earlier table used
    // assumed scheme spreads (4.7/2.4/0.6% and 30/0.6/0.12%).
    let unc: [[f64; 3]; 3] = [
        [3.0e-10, 2.2e-9, 6.8e-5],
        [0.0696, 0.0643, 0.00167],
        [0.1737, 0.00361, 0.0110],
    ];
    for (s, (name, masses, rho2_rule, delta_rule)) in sectors.into_iter().enumerate() {
        let (rho, delta, mean) = koide_params(masses);
        println!(
            "{name:6} rho2_meas={:.6} rho2_rule={rho2_rule:.6} rel={:+.2e}  delta_meas={:.7} delta_rule={delta_rule:.7} rel={:+.2e}",
            rho * rho,
            rho * rho / rho2_rule - 1.0,
            delta.abs(),
            delta.abs() / delta_rule - 1.0
        );
        // The heaviest-first ordering fixes the sign of the phase.
        let pred = reconstruct(rho2_rule.sqrt(), -delta_rule, mean);
        let mut worst = 0.0_f64;
        let mut sorted = masses;
        sorted.sort_by(|a, b| b.partial_cmp(a).unwrap());
        for k in 0..3 {
            let rel = pred[k] / sorted[k] - 1.0;
            worst = worst.max(rel.abs());
            print!("   m{k} pred={:.6e} meas={:.6e} rel={rel:+.2e}", pred[k], sorted[k]);
        }
        println!("\n   worst_rel_error={worst:.2e}");
        // Error budget: propagate the mass uncertainties onto (rho^2, delta).
        let (mut var_r, mut var_d) = (0.0_f64, 0.0_f64);
        for i in 0..3 {
            let h = masses[i] * 1.0e-4;
            let mut plus = masses;
            let mut minus = masses;
            plus[i] += h;
            minus[i] -= h;
            let (rp, dp, _) = koide_params(plus);
            let (rm, dm, _) = koide_params(minus);
            let sr = (rp * rp - rm * rm) / (2.0 * h) * masses[i] * unc[s][i];
            let sd = (dp - dm) / (2.0 * h) * masses[i] * unc[s][i];
            var_r += sr * sr;
            var_d += sd * sd;
        }
        let zr = (rho * rho - rho2_rule) / var_r.sqrt();
        let zd = (delta.abs() - delta_rule) / var_d.sqrt();
        println!(
            "   sigma_rho2={:.2e} sigma_delta={:.2e} z_rho2={zr:+.3} z_delta={zd:+.3}",
            var_r.sqrt(),
            var_d.sqrt()
        );
        // Amplification: the rule's small deviations in (rho, delta) are not
        // the small deviations in the mass ratios they produce.
        let rho_m = rho;
        let d_rho = rho2_rule.sqrt() - rho_m;
        let d_delta = -delta_rule - delta;
        for k in 0..3 {
            let phi = delta + 2.0 * std::f64::consts::PI * k as f64 / 3.0;
            let den = 1.0 + (2.0_f64).sqrt() * rho_m * phi.cos();
            let g_rho = 2.0 * (2.0_f64).sqrt() * phi.cos() / den;
            let g_del = -2.0 * (2.0_f64).sqrt() * rho_m * phi.sin() / den;
            println!(
                "   m{k} dlnm/drho={g_rho:+.1} dlnm/ddelta={g_del:+.1} predicted_shift={:+.2e}",
                g_rho * d_rho + g_del * d_delta
            );
        }
    }
}
