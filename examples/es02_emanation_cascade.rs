//! ES-02 Emanation cascade: the measured multifractal spectrum against the
//! binomial closed form.

use fluid_universe::esoteric::emanation_cascade::{cascade, tau_analytic, tau_measured};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let levels: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(14);
    let p = 0.6;
    // Box-counting scale: half the depth, so the estimate stays comparable.
    let depth = levels / 2;
    let mass = cascade(levels, p, 0.0, 20261209);
    let noisy = cascade(levels, p, 0.05, 20261209);
    println!("# ES-02 emanation cascade levels={levels} p={p}");
    let mut worst = 0.0f64;
    let mut worst_q = 0.0;
    for k in 0..=10 {
        let q = -1.5 + 0.45 * k as f64;
        let measured = tau_measured(&mass, q, depth);
        let analytic = tau_analytic(q, p);
        let d = (measured - analytic).abs();
        if d > worst { worst = d; worst_q = q; }
        println!(
            "experiment=ES-02 version=1 q={q:.2} tau_measured={measured:.6} tau_analytic={analytic:.6}"
        );
    }
    let mut noisy_worst = 0.0f64;
    for k in 0..=3 {
        let q = 0.5 + 0.5 * k as f64;
        noisy_worst = noisy_worst.max((tau_measured(&noisy, q, depth) - tau_analytic(q, p)).abs());
    }
    println!("chi2_kind=multifractal worst_abs_diff={worst:.6} at_q={worst_q:.2} noisy_worst={noisy_worst:.6}");
}