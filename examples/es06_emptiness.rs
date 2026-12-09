//! ES-06 Emptiness: a KdV soliton as a persistent pattern with no substrate.

use fluid_universe::esoteric::emptiness::{exact_soliton, Kdv};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(512);
    let length: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(100.0);
    let run_time: f64 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(20.0);
    let (delta, amp) = (1.0, 1.0);
    let mut s = Kdv::soliton(n, length, delta, amp, 20.0);
    let (m0, e0) = s.invariants();
    let c0 = s.center();
    s.run(run_time, 0.01);
    let c1 = s.center();
    let speed = (c1 - c0) / run_time;
    let (m1, e1) = s.invariants();
    let u = s.field();
    let dx = length / n as f64;
    let mut worst = 0.0f64;
    for i in 0..n {
        let want = exact_soliton(i as f64 * dx, amp, delta, c1);
        worst = worst.max((u[i] - want).abs());
    }
    println!("# ES-06 emptiness KdV N={n} L={length} delta={delta} A={amp}");
    println!(
        "experiment=ES-06 version=1 speed_measured={speed:.6} speed_exact={:.6} amplitude_final={:.6} profile_max_error={worst:.6}",
        amp / 3.0,
        s.amplitude()
    );
    println!(
        "invariants mass_drift={:.3e} energy_drift={:.3e}",
        m1 / m0 - 1.0,
        e1 / e0 - 1.0
    );

    // Null: the same data without the nonlinear term.
    let mut linear = Kdv::soliton(n, length, delta, amp, 20.0);
    linear.nonlinear = false;
    let l0 = linear.amplitude();
    linear.run(40.0, 0.01);
    let mut sol = Kdv::soliton(n, length, delta, amp, 20.0);
    sol.run(40.0, 0.01);
    println!(
        "null linear_amplitude_ratio={:.6} soliton_amplitude_ratio={:.6} at_t=40",
        linear.amplitude() / l0,
        sol.amplitude() / amp
    );
    println!("chi2_kind=soliton speed_ratio={:.6} profile_max_error={worst:.6}", speed / (amp / 3.0));
}