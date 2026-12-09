//! ES-11 Cyclic creation: bounce recurrence and its step-size check.
//!
//! Scans the initial scalar phase and reports bounces, the minimum scale factor
//! and the constraint drift. The falsifier is fine-tuning: if only a narrow band
//! of phases bounces, the cycle is not generic. A step-halving check tests
//! whether `a_min` survives the continuum limit (a singular bounce would shrink
//! with dt).

use fluid_universe::esoteric::cyclic_creation::run;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let count: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(12);
    let phi_lo: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(0.1);
    let phi_hi: f64 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(5.05);
    let bounce = 0.5;
    let steps = 8000;
    let dt = 1e-3;
    println!("# ES-11 cyclic creation bounce={bounce} steps={steps} dt={dt}");
    let mut bounced = 0;
    let mut total = 0;
    for k in 0..count {
        let frac = k as f64 / (count.max(2) - 1) as f64;
        let phi0 = phi_lo + (phi_hi - phi_lo) * frac;
        total += 1;
        match run(phi0, bounce, steps, dt) {
            Some((b, a_min, worst, a)) => {
                if b > 0 { bounced += 1; }
                println!(
                    "experiment=ES-11 version=1 phi0={phi0:.2} bounces={b} a_min={a_min:.6} a_final={a:.6} constraint={worst:.2e}"
                );
            }
            None => println!("experiment=ES-11 version=1 phi0={phi0:.2} no_solution"),
        }
    }
    println!("chi2_kind=bounce_fraction bounced={bounced} total={total}");
    // Same final time: twice the steps at half the step size.
    let half = run(4.60, bounce, steps * 2, dt / 2.0).map(|(b, a_min, worst, _)| (b, a_min, worst));
    let full = run(4.60, bounce, steps, dt).map(|(b, a_min, worst, _)| (b, a_min, worst));
    println!("step_halving dt={dt} -> {:?}  dt/2 -> {:?}", full, half);
}