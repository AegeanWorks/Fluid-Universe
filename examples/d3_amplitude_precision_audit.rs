//! Discriminating power of the three d=3 amplitude values.
//!
//! The companion of examples/d3_phase_precision_audit.rs. The amplitude rule
//! is rho^2 = 5/(6-n) = 1, 5/4, 5/3 for n = 1, 2, 3. This program enumerates
//! reduced rationals p/q inside k standard deviations of each measured
//! amplitude and reports how many are compatible, the lowest-denominator one,
//! and the denominator-bound growth, so the six rule values can be compared on
//! one scale.
//!
//! The measured amplitudes and sigma_rho2 are the ones printed by
//! examples/d3_mass_prediction.rs at this tree (2.05e-5, 1.48e-2 and 2.08e-3
//! for lepton, down and up), propagated from the PDG-2024 symmetrised relative
//! mass uncertainties (see examples/d3_pdg_uncertainty_audit.rs).

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

/// Abramowitz-Stegun 7.1.26, |error| < 1.5e-7.
fn erfc(z: f64) -> f64 {
    let t = 1.0 / (1.0 + 0.3275911 * z);
    let poly = t * (0.254829592
        + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    1.0 - (1.0 - poly * (-z * z).exp())
}

struct Sector {
    name: &'static str,
    value: f64,
    sigma: f64,
    rule_p: i64,
    rule_q: i64,
}

fn main() {
    let sectors = [
        Sector { name: "lepton", value: 0.999994, sigma: 2.05e-5, rule_p: 1, rule_q: 1 },
        Sector { name: "down", value: 1.244195, sigma: 1.48e-2, rule_p: 5, rule_q: 4 },
        Sector { name: "up", value: 1.662708, sigma: 2.08e-3, rule_p: 5, rule_q: 3 },
    ];
    let qmaxes = [50_i64, 100, 200];

    for s in &sectors {
        let rule = s.rule_p as f64 / s.rule_q as f64;
        println!(
            "sector={} rho2={:.6} sigma={:.2e} rel_precision={:.2e} rule_deviation_sigma={:+.3}",
            s.name,
            s.value,
            s.sigma,
            s.sigma / s.value,
            (rule - s.value) / s.sigma
        );
        for qmax in qmaxes {
            for k in [1_i64, 2] {
                let mut hits: Vec<(i64, i64, f64)> = Vec::new();
                for q in 1..=qmax {
                    // rho^2 lies in (0.9, 1.8) for the three sectors.
                    let pmin = (0.9 * q as f64).ceil() as i64;
                    let pmax = (1.8 * q as f64).floor() as i64;
                    for p in pmin..=pmax {
                        if gcd(p, q) != 1 {
                            continue;
                        }
                        let z = (p as f64 / q as f64 - s.value).abs() / s.sigma;
                        if z <= k as f64 {
                            hits.push((p, q, z));
                        }
                    }
                }
                hits.sort_by(|a, b| a.1.cmp(&b.1).then(a.0.cmp(&b.0)));
                let lowest = hits
                    .first()
                    .map(|(p, q, z)| format!("{p}/{q} (z={z:+.2})"))
                    .unwrap_or_else(|| "none".to_string());
                let rule_hit = hits.iter().any(|(p, q, _)| *p == s.rule_p && *q == s.rule_q);
                println!(
                    "  qmax={qmax} k={k} compatible={} lowest_denominator={lowest} rule_in_band={rule_hit}",
                    hits.len()
                );
            }
        }
        let z = (rule - s.value) / s.sigma;
        println!("  amplitude_chi2={:.3}", z * z);
    }

    let chi2: f64 = (0..3)
        .map(|i| {
            let s = &sectors[i];
            let z = (s.rule_p as f64 / s.rule_q as f64 - s.value) / s.sigma;
            z * z
        })
        .sum();
    println!("amplitude_chi2_total={chi2:.3} dof=3");
    let p3 = erfc((0.5 * chi2).sqrt())
        + (2.0 * chi2 / std::f64::consts::PI).sqrt() * (-0.5 * chi2).exp();
    println!("amplitude_chi2_p={p3:.3}");
}