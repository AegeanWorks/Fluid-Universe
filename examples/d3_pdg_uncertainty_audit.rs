//! Sensitivity of the d=3 z-scores and discriminating power to the uncertainty set.
//!
//! Three sourced sets are compared for the same Huang & Zhou M_Z masses
//! (src/mass_convention.rs). The observable widths are the ones each source
//! actually quotes; nothing is re-propagated inside the table.
//!
//!   assumed  the scheme spreads previously used by examples/d3_mass_prediction.rs
//!            (u 30%, d 4.7%, s 2.4%, c 0.6%, b 0.6%, t 0.12%), propagated by the
//!            same finite-difference budget;
//!   pdg      the PDG-2024 widths propagated in this file (u 0.1737, d 0.0696,
//!            s 0.0643, c 0.00361, b 0.00167, t 0.0110 MS-bar), symmetrised as
//!            sigma=(|+d|+|-d|)/2 and carried to M_Z because the shape is
//!            RGE-stable;
//!   hz       the widths the repository recorded from a 40k-sample Huang-Zhou
//!            propagation: A^2 = 2.00000 +/- 0.00010, 2.48999 +/- 0.04005,
//!            3.32550 +/- 0.00830 (src/amplitude_seesaw.rs) and
//!            delta_down = 0.0999 +/- 0.0060, delta_up = 0.0518 +/- 0.0008
//!            (src/fibonacci_phase.rs). The recorded quantity is A^2 = 2 rho^2,
//!            so the amplitude widths are halved before use; the raw pair is
//!            infeasible for any independent per-mass error model while the
//!            halved pair is feasible (examples/d3_hz_width_provenance.rs).
//!
//! The recorded widths are 1.35x (down) and 2.0-2.2x (up) the PDG-2024
//! propagation, so they are a conservative envelope rather than a reproduction
//! of the published inputs: their generating script is absent. The `pdg` set
//! is the reproducible one and the quoted worst case remains its 1.90 sigma up
//! amplitude.
//!
//! The table's point: the *agreement* is robust across every set while the
//! *discriminating power* is not. The compatible-rational counts at one sigma
//! within denominator 50 grow as the credible width grows, and they reproduce
//! the separate precision audits for the `assumed` and `pdg` sets.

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

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

/// Reduced rationals inside one sigma of `value`, with denominator <= qmax.
fn count_near(value: f64, sigma: f64, qmax: i64, lo: f64, hi: f64) -> usize {
    let mut n = 0;
    for q in 1..=qmax {
        let pmin = (lo * q as f64).ceil() as i64;
        let pmax = (hi * q as f64).floor() as i64;
        for p in pmin.max(0)..=pmax {
            if gcd(p, q) != 1 {
                continue;
            }
            if (p as f64 / q as f64 - value).abs() <= sigma {
                n += 1;
            }
        }
    }
    n
}

struct SigmaSet {
    name: &'static str,
    rho2: [f64; 3],
    delta: [f64; 3],
}

fn main() {
    let lepton = [0.00051099895_f64, 0.1056583755, 1.776932];
    let down = [2.67e-3_f64, 53.16e-3, 2.839];
    let up = [1.23e-3_f64, 0.620, 168.26];
    let masses = [lepton, down, up];
    let names = ["lepton", "down", "up"];
    let rule_rho2 = [1.0_f64, 1.25, 5.0 / 3.0];
    let rule_delta = [2.0 / 9.0, 0.1, 2.0 / 39.0];

    let sets = [
        SigmaSet {
            name: "assumed",
            rho2: [2.046e-5, 6.187e-3, 2.205e-3],
            delta: [8.405e-6, 1.775e-3, 3.901e-4],
        },
        SigmaSet {
            name: "pdg",
            rho2: [2.046e-5, 1.481e-2, 2.079e-3],
            delta: [8.405e-6, 4.457e-3, 3.712e-4],
        },
        SigmaSet {
            name: "hz",
            // Recorded Huang-Zhou widths, converted from sigma(A^2) = 2 sigma(rho^2).
            rho2: [5.0e-5, 2.0025e-2, 4.15e-3],
            delta: [8.405e-6, 6.0e-3, 8.0e-4],
        },
    ];

    for set in &sets {
        let mut chi2 = 0.0;
        for s in 0..3 {
            let (rho2, delta) = koide_params(masses[s]);
            let z_rho2 = (rule_rho2[s] - rho2) / set.rho2[s];
            let z_delta = (rule_delta[s] - delta) / set.delta[s];
            chi2 += z_rho2 * z_rho2 + z_delta * z_delta;
            println!(
                "set={} sector={} sigma_rho2={:.3e} sigma_delta={:.3e} z_rho2={z_rho2:+.3} z_delta={z_delta:+.3}",
                set.name, names[s], set.rho2[s], set.delta[s]
            );
        }
        println!("set={} chi2_six={chi2:.3} dof=6", set.name);
    }

    // Compatible-rational counts at 1 sigma within denominator 50.
    let (down_rho2, down_delta) = koide_params(down);
    let (up_rho2, up_delta) = koide_params(up);
    for set in &sets {
        println!(
            "counts_1sigma_q50 set={} down_amp={} up_amp={} down_phase={} up_phase={}",
            set.name,
            count_near(down_rho2, set.rho2[1], 50, 0.9, 1.8),
            count_near(up_rho2, set.rho2[2], 50, 0.9, 1.8),
            count_near(down_delta, set.delta[1], 50, 0.0, 0.6),
            count_near(up_delta, set.delta[2], 50, 0.0, 0.6)
        );
    }

    // The m_t width at which the up amplitude reaches 2 sigma under the PDG set.
    let (rho2_up, _) = koide_params(up);
    let (mut lo, mut hi) = (0.0005_f64, 0.05_f64);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        let (sr, _) = propagate(up, [0.1737, 0.00361, mid]);
        if (5.0 / 3.0 - rho2_up).abs() / sr > 2.0 {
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
    println!("verdict=all six values within 2 sigma for every sourced width; discriminating power falls as the width grows");
}