//! ES-18 Re-creation each instant: nothing persists, yet the relaxation is exact.

use fluid_universe::esoteric::recreation::{
    correlation_length, equilibrium_overlap, glauber_rate, measure_relaxation_rate, Chain, Rng,
};

fn main() {
    let n = 4000;
    let seeds = 6;
    println!("# ES-18 re-creation each instant (Glauber chain) N={n} seeds={seeds}");
    let mut worst = 0.0f64;
    for &k in &[0.35f64, 0.5, 0.7] {
        let measured = -measure_relaxation_rate(n, k, 60, 20261209, seeds);
        let analytic = glauber_rate(k);
        let d = (measured / analytic - 1.0).abs();
        if d > worst { worst = d; }
        println!(
            "experiment=ES-18 version=1 coupling_K={k} lambda_measured={measured:.6} lambda_analytic={analytic:.6} xi_analytic={:.4}",
            correlation_length(k)
        );
    }
    // A single free sweep: every site is attempted once on average, so the
    // overlap is the fraction never attempted, 1/e.
    let mut chain = Chain::new(n, 0.0, 11);
    let mut rng = Rng::new(12);
    let past = chain.snapshot();
    chain.run(1, &mut rng);
    let one_sweep = chain.overlap(&past);
    chain.run(8, &mut rng);
    let nine_sweeps = chain.overlap(&past);
    // Equilibrium microstate: slow polarised decay, no memory between states.
    let eq = equilibrium_overlap(n, 0.35, 5, 20261209);
    println!(
        "experiment=ES-18 version=2 overlap_one_free_sweep={one_sweep:.6} one_over_e={:.6} overlap_nine_sweeps={nine_sweeps:.6} equilibrium_overlap_after_5={eq:.6}",
        1.0f64 / std::f64::consts::E
    );
    println!(
        "chi2_kind=recreation worst_rate_deviation={worst:.4} lambda_analytic_K035={:.6}",
        glauber_rate(0.35)
    );
}