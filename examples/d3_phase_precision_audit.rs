//! Discriminating power of the three d=3 phase values.
//!
//! The amplitude rule fixes rho^2 = 5/(6-n) and the three phase values are
//! claimed as the rationals 2/9, 1/10 and 2/39. The status note says only that
//! "only the lepton one is distinguished". This program quantifies that: for
//! each sector it enumerates reduced rationals p/q inside k standard
//! deviations of the measured phase and reports how many are compatible, the
//! lowest-denominator one, and how the count grows when the denominator bound
//! is raised.
//!
//! The measured phases and sigma_delta are the ones printed by
//! examples/d3_mass_prediction.rs at this tree (phase propagated from the
//! PDG-2024 symmetrised relative mass uncertainties: leptons 3e-10/2.2e-9/6.8e-5,
//! down 0.0696/0.0643/0.00167, up 0.1737/0.00361/0.0110; see
//! examples/d3_pdg_uncertainty_audit.rs). Phases follow the heaviest-first
//! ordering, so they are positive.

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}

/// Abramowitz-Stegun 7.1.26, |error| < 1.5e-7.
fn erfc(z: f64) -> f64 {
    let t = 1.0 / (1.0 + 0.3275911 * z);
    let poly = t * (0.254829592
        + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    let erf = 1.0 - poly * (-z * z).exp();
    1.0 - erf
}

struct Sector {
    name: &'static str,
    delta: f64,
    sigma: f64,
    rule: f64,
    rule_p: i64,
    rule_q: i64,
}

fn main() {
    let sectors = [
        Sector { name: "lepton", delta: 0.2222246, sigma: 8.41e-6, rule: 2.0 / 9.0, rule_p: 2, rule_q: 9 },
        Sector { name: "down", delta: 0.1000175, sigma: 4.46e-3, rule: 1.0 / 10.0, rule_p: 1, rule_q: 10 },
        Sector { name: "up", delta: 0.0518263, sigma: 3.71e-4, rule: 2.0 / 39.0, rule_p: 2, rule_q: 39 },
    ];
    let qmaxes = [50_i64, 100, 200];

    for s in &sectors {
        println!(
            "sector={} delta={:.7} sigma={:.2e} rel_precision={:.2e} rule_deviation_sigma={:+.3}",
            s.name,
            s.delta,
            s.sigma,
            s.sigma / s.delta,
            (s.rule - s.delta) / s.sigma
        );
        for qmax in qmaxes {
            for k in [1_i64, 2] {
                let mut hits: Vec<(i64, i64, f64)> = Vec::new();
                for q in 1..=qmax {
                    let pmax = (0.6 * q as f64).floor() as i64;
                    for p in 0..=pmax {
                        if gcd(p, q) != 1 {
                            continue;
                        }
                        let z = (p as f64 / q as f64 - s.delta).abs() / s.sigma;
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
        let z = (s.rule - s.delta) / s.sigma;
        println!("  phase_chi2={:.3}", z * z);
    }

    let chi2: f64 = [
        (2.0 / 9.0 - 0.2222246) / 8.41e-6,
        (1.0 / 10.0 - 0.1000175) / 4.46e-3,
        (2.0 / 39.0 - 0.0518263) / 3.71e-4,
    ]
    .iter()
    .map(|z| z * z)
    .sum();
    println!("phase_chi2_total={chi2:.3} dof=3");
    // Surviving probability for 3 dof: erfc(sqrt(x/2)) + sqrt(2x/pi) e^(-x/2).
    let p3 = erfc((0.5 * chi2).sqrt())
        + (2.0 * chi2 / std::f64::consts::PI).sqrt() * (-0.5 * chi2).exp();
    println!("phase_chi2_p={p3:.3}");
}