//! Saddle-escape probe for the widened squared-Hermite trial (claim 59).
//! Usage: widened_saddle_escape <k> <start> <steps> <eps>

use fluid_universe::audit::widened_saddle_probe;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert_eq!(args.len(), 5, "usage: widened_saddle_escape <k> <start> <steps> <eps>");
    let k: usize = args[1].parse().expect("k");
    let start = args[2].as_str();
    let steps: usize = args[3].parse().expect("steps");
    let eps: f64 = args[4].parse().expect("eps");
    let bank = -0.3906340559_f64;
    let t = Instant::now();
    let (j0, min_eig, j_kick, j_after, grad, max_ck) =
        widened_saddle_probe(k, start, steps, eps);
    println!(
        "k={k} start={start} eps={eps} J0_minus_bank={:.3e} min_eig={min_eig:.6} kick_minus_bank={:.3e} J_after_minus_bank={:.3e} grad_after={grad:.3e} max_ck_after={max_ck:.6} elapsed_s={:.1}",
        j0 - bank,
        j_kick - bank,
        j_after - bank,
        t.elapsed().as_secs_f64()
    );
}
