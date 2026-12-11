//! The relaxation rate at a chosen grid: is `lambda ~ N^-2.76` still true where
//! the ordering time is measured?
//!
//! ES-19 measured the reconstruction rate at N = 24..48 and extrapolated eight
//! grid octaves to compare it with `t_ord ~ N^2.99`. The programme's only
//! derivation, `t_ord * lambda = const`, depends on that extrapolation, so the
//! rate has to be measured where it is used rather than where it is cheap.
//!
//! The window matters: the perturbation must decay through the fast modes before
//! the exponential rate is visible, and it must not run so long that the error
//! reaches order unity. `steps_long` should be about `2 / lambda` in time units,
//! i.e. `2 / (lambda * dt)` steps.
//!
//! Usage: ordering_rate <N> <steps_short> <steps_long> [eps]
//!
//! Cost at dt = 5e-4: one RK4 step is four force evaluations, and `error_at` runs
//! the flow forward and backward, so the run is
//! `8 * (steps_short + steps_long)` force evaluations at the chosen grid.

use fluid_universe::esoteric::refused_cosmology::{error_at, DT};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(48);
    let short: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(0);
    let long: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(2000);
    let eps: f64 = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(1e-6);
    let started = std::time::Instant::now();
    let m1 = error_at(n, short, eps);
    let m2 = error_at(n, long, eps);
    // Reuse the two errors already measured; calling rate_at/amplitude_at would
    // repeat the same forward/backward integrations.
    let lambda = (m2 / m1).ln() / ((long - short) as f64 * DT);
    let amp = m2 / eps / (lambda * long as f64 * DT).exp();
    let window = (long - short) as f64 * DT;
    println!("n={n} t_short={:.4} t_long={:.4} m_short={m1:.6e} m_long={m2:.6e}",
             short as f64 * DT, long as f64 * DT);
    println!("n={n} lambda={lambda:.6} A={amp:.4} gain={:.4} lambda*T={:.4} elapsed_s={:.1}",
             m2 / m1, lambda * window, started.elapsed().as_secs_f64());
    // The programme's only derivation: t_ord * lambda = const.
    for &(grid, t_ord) in &[(96usize, 4.776_f64), (112, 7.557), (128, 11.29)] {
        if grid == n {
            println!("n={n} t_ord={t_ord:.3} t_ord*lambda={:.4}", t_ord * lambda);
        }
    }
}