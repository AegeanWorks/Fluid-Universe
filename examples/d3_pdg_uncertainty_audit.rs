//! Dependence of the d=3 z-scores on the mass-uncertainty input.
//!
//! The amplitude and phase z-scores (and hence the discriminating-power table)
//! were computed from assumed scheme spreads: 30% on m_u, 0.12% on m_t, 4.7%
//! on m_d. This example propagates the published PDG-2024 relative
//! uncertainties instead, using the same finite-difference budget as
//! examples/d3_mass_prediction.rs, and sweeps the two dominant widths so no
//! single convention drives the conclusion.
//!
//! Assumptions stated up front:
//!  * the light-quark PDG errors are quoted at 2 GeV; the shape observables
//!    (rho^2, delta) are RGE-stable (Q drifts ~4e-6 over 32 e-folds), so the
//!    relative uncertainty is carried to the M_Z masses unchanged;
//!  * asymmetric PDG errors are symmetrised to half the total width,
//!    sigma = (|+d| + |-d|)/2;
//!  * m_t is quoted as the MS-bar mass (162.5 +2.1/-1.5 GeV, 1.1% half-width);
//!    the direct-measurement 172.57 +/- 0.29 GeV is a different convention and
//!    the 0.12% assumed spread was optimistic, so the sweep spans 0.12-2%.
//!
//! The masses are the repository's Huang & Zhou M_Z set
//! (src/mass_convention.rs); only the uncertainties change.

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

/// sigma_rho2 and sigma_delta from per-mass relative half-widths.
fn propagate(masses: [f64; 3], rel: [f64; 3]) -> (f64, f64) {
    let (mut vr, mut vd) = (0.0, 0.0);
    for i in 0..3 {
        let h = masses[i] * 1.0e-4;
        let mut plus = masses;
        let mut minus = masses;
        plus[i] += h;
        minus[i] -= h;
        let (rp, dp) = koide_params(plus);
        let (rm, dm) = koide_params(minus);
        let sr = (rp - rm) / (2.0 * h) * masses[i] * rel[i];
        let sd = (dp - dm) / (2.0 * h) * masses[i] * rel[i];
        vr += sr * sr;
        vd += sd * sd;
    }
    (vr.sqrt(), vd.sqrt())
}

fn main() {
    let up = [1.23e-3_f64, 0.620, 168.26];
    let down = [2.67e-3_f64, 53.16e-3, 2.839];
    let lepton = [0.00051099895_f64, 0.1056583755, 1.776932];
    let rules = [(1.0_f64, 1.0_f64, 1.0, 2.0 / 9.0), (5.0, 4.0, 1.25, 0.1), (5.0, 3.0, 1.6666666666666667, 2.0 / 39.0)];
    // Assumed scheme spreads used by examples/d3_mass_prediction.rs.
    let assumed = [
        [3.0e-10_f64, 2.2e-9, 6.8e-5],
        [0.047, 0.024, 0.006],
        [0.30, 0.006, 0.0012],
    ];
    // PDG-2024 symmetrised relative half-widths.
    let pdg = [
        [3.0e-10_f64, 2.2e-9, 6.8e-5],
        [0.0696, 0.0643, 0.00167],
        [0.1737, 0.00361, 0.0110],
    ];
    let names = ["lepton", "down", "up"];
    let masses = [lepton, down, up];
    for set in 0..2 {
        let table = if set == 0 { assumed } else { pdg };
        let label = if set == 0 { "assumed" } else { "pdg" };
        for s in 0..3 {
            let (sr, sd) = propagate(masses[s], table[s]);
            let (rule_rho2, rule_delta) = (rules[s].2, rules[s].3);
            let (rho2, delta) = {
                let (r, d) = koide_params(masses[s]);
                (r, d)
            };
            println!(
                "set={label} sector={} sigma_rho2={sr:.3e} sigma_delta={sd:.3e} z_rho2={:+.3} z_delta={:+.3}",
                names[s],
                (rule_rho2 - rho2) / sr,
                (rule_delta - delta) / sd
            );
        }
    }

    // Sweep the two dominant widths for the up sector.
    println!("# up-sector sweep: m_u half-width x m_t half-width -> z_rho2, z_delta");
    for mu in [0.10_f64, 0.1737, 0.30] {
        for mt in [0.0012_f64, 0.003, 0.011, 0.02] {
            let rel = [mu, 0.00361, mt];
            let (sr, sd) = propagate(up, rel);
            let (rho2, delta) = koide_params(up);
            println!(
                "mu={mu:.3} mt={mt:.4} sigma_rho2={sr:.3e} sigma_delta={sd:.3e} z_rho2={:+.3} z_delta={:+.3}",
                (5.0 / 3.0 - rho2) / sr,
                (2.0 / 39.0 - delta) / sd
            );
        }
    }

    // The PDG point and the m_t width at which the up amplitude reaches 2 sigma.
    let (rho2, delta) = koide_params(up);
    let (sr_pdg, sd_pdg) = propagate(up, [0.1737, 0.00361, 0.0110]);
    let z_rho2_pdg = (5.0 / 3.0 - rho2).abs() / sr_pdg;
    let z_delta_pdg = (2.0 / 39.0 - delta).abs() / sd_pdg;
    println!(
        "pdg_point z_rho2={z_rho2_pdg:.3} z_delta={z_delta_pdg:.3} within_2sigma={}",
        z_rho2_pdg < 2.0 && z_delta_pdg < 2.0
    );
    // Bisect the m_t half-width (m_u fixed at the PDG value) for |z_rho2| = 2.
    let (mut lo, mut hi) = (0.0005_f64, 0.05_f64);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        let (sr, _) = propagate(up, [0.1737, 0.00361, mid]);
        if (5.0 / 3.0 - rho2).abs() / sr > 2.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    println!(
        "mt_halfwidth_for_z_rho2_2={:.4} (m_t relative uncertainty {:.2}%)",
        0.5 * (lo + hi),
        50.0 * (lo + hi)
    );
}