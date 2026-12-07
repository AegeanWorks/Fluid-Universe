//! Dense Newton polish of the widened squared-Hermite trial (claim 59).
//!
//! The audit's L-BFGS ladder stops at grad ~3e-3 for K=2 and does not reach
//! the 1e-6 gate for K=4/6. This example applies a finite-difference
//! Hessian Newton with backtracking, starting from the recorded starts.
//! Usage: widened_newton_polish <k 2|4|6> <start gauss|c2_bump> <steps>

use fluid_universe::audit::widened_newton_probe;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(), 4, "usage: widened_newton_polish <k> <start> <steps>");
    let k: usize = args[1].parse().expect("k");
    let start = args[2].as_str();
    let steps: usize = args[3].parse().expect("steps");
    let bank = -0.3906340559_f64;
    let t = Instant::now();
    let (j, grad, max_ck, converged, min_eig) = widened_newton_probe(k, start, steps);
    println!(
        "k={k} start={start} J={j:.12} J_minus_bank={:.3e} grad_inf={grad:.3e} max_ck={max_ck:.6} min_eig={min_eig:.6} converged={converged} elapsed_s={:.1}",
        j - bank,
        t.elapsed().as_secs_f64()
    );
}
