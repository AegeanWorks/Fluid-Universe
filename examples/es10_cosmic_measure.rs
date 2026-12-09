//! ES-10 Cosmic measure: the log-gas equilibrium against the Wigner semicircle.

use fluid_universe::esoteric::cosmic_measure::LogGas;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(400);
    let mut g = LogGas::new(n, 20261209);
    let e0 = g.energy();
    for _ in 0..20000 { g.step(2e-4); }
    let v = g.variance() / n as f64;
    let r = (2.0 * n as f64).sqrt();
    println!("# ES-10 cosmic measure log-gas N={n}");
    println!(
        "experiment=ES-10 version=1 N={n} energy_t0={e0:.4} energy_final={:.4} variance_over_N={v:.6} max_abs={:.6} sqrt_2N={r:.6} radius_ratio={:.4}",
        g.energy(),
        g.max_abs(),
        g.max_abs() / r
    );
    println!("chi2_kind=semicircle variance_over_N={v:.6} target=0.5");
}