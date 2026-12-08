//! Hierarchy mechanism for the three sector scales.
//!
//! The family operator gives M_k = A + omega^k B, whose sector scales are
//! |a_k| = |1 + omega^k b| with the fitted b. These are 0.891, 1.781, 0.930, a
//! largest ratio of 2.0, while the observed mean sqrt(m) scales 0.5519, 0.6558,
//! 4.5980 GeV^(1/2) have a largest ratio of 8.33. A flavon grading
//! M_k -> lambda_k M_k can supply the missing hierarchy. This example asks how
//! many grading parameters are needed and counts the total against the eight
//! observables (two scale ratios plus six shapes).

fn main() {
    let b = (-0.408176_f64, -0.666138_f64);
    let observed = [0.5519_f64, 0.6558, 4.5980];
    let obs_ratio: Vec<f64> = observed.iter().map(|s| s / observed[0]).collect();
    let mut base = [0.0_f64; 3];
    for k in 0..3 {
        let ang = 2.0 * std::f64::consts::PI * k as f64 / 3.0;
        let (ca, sa) = (ang.cos(), ang.sin());
        let ak = (1.0 + ca * b.0 - sa * b.1, ca * b.1 + sa * b.0);
        base[k] = (ak.0 * ak.0 + ak.1 * ak.1).sqrt();
    }
    let base_ratio: Vec<f64> = base.iter().map(|s| s / base[0]).collect();
    println!("# base ratios (no grading): {:?}", base_ratio);
    println!("# observed scale ratios:     {:?}", obs_ratio);

    // One-parameter geometric grading lambda_k = rho^k: fit rho by least squares
    // on the log ratios.
    let mut best = (f64::INFINITY, 0.0_f64);
    let mut rho = 0.01_f64;
    while rho <= 20.0 {
        let mut err = 0.0;
        for k in 1..3 {
            let model = rho.powi(k as i32) * base_ratio[k];
            let e = (model / obs_ratio[k]).ln();
            err += e * e;
        }
        if err < best.0 { best = (err, rho); }
        rho += 0.0005;
    }
    println!("# one-parameter grading rho^k: best rho={:.4} rms log error {:.4}", best.1, (best.0 / 2.0).sqrt());
    for k in 0..3 {
        let model = best.1.powi(k as i32) * base_ratio[k];
        println!("  k={k} model={:.4} observed={:.4} ratio={:.4}", model, obs_ratio[k], model / obs_ratio[k]);
    }

    // Two-parameter grading lambda_k = rho1^k rho2^(k^2): solve exactly for the
    // two ratios.
    let a1 = (obs_ratio[1] / base_ratio[1]).ln();
    let a2 = (obs_ratio[2] / base_ratio[2]).ln();
    // u + v = a1 ; 2u + 4v = a2
    let v = (a2 - 2.0 * a1) / 2.0;
    let u = a1 - v;
    let rho1 = u.exp();
    let rho2 = v.exp();
    println!("# two-parameter grading: rho1={:.6} rho2={:.6} (fits the two ratios exactly)", rho1, rho2);
    for k in 0..3 {
        let model = rho1.powi(k as i32) * rho2.powi((k * k) as i32) * base_ratio[k];
        println!("  k={k} model={:.4} observed={:.4}", model, obs_ratio[k]);
    }
    println!("# parameter count: 6 shape + 2 hierarchy = 8 for 8 observables");
}
