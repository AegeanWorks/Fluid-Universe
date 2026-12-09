//! ES-09 Cosmic command: rule 184's current against min(rho, 1-rho).

use fluid_universe::esoteric::cosmic_command::{analytic_current, steady_current};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(2000);
    let steps: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(1000);
    println!("# ES-09 cosmic command rule 184 N={n} steps={steps}");
    let mut worst: f64 = 0.0;
    let mut at = 0.0;
    for k in 1..10 {
        let rho = k as f64 / 10.0;
        let measured = steady_current(n, rho, steps, 20261209 + k as u64);
        let analytic = analytic_current(rho);
        worst = worst.max((measured - analytic).abs());
        if (measured - analytic).abs() >= worst { at = rho; }
        println!(
            "experiment=ES-09 version=1 rho={rho:.1} current_measured={measured:.6} current_analytic={analytic:.6}"
        );
    }
    println!("chi2_kind=fundamental_diagram worst_abs_diff={worst:.6} at_rho={at:.1}");
}