//! D6: irreversibility of the core dynamics - the precision needed to run time
//! backwards.

use fluid_universe::reversibility::{mismatch, perturb, relax};
use fluid_universe::simulation::analytic_field;

fn main() {
    let (n, mu, dt, steps) = (32usize, 20.0, 5e-4, 120usize);
    let start = analytic_field(n, 10.0, false);
    let mut fwd = start.clone();
    relax(&mut fwd, steps, dt, mu);
    println!("# D6 irreversibility N={n} steps={steps} dt={dt}");
    for &eps in &[0.0f64, 1e-4, 1e-3, 1e-2, 1e-1] {
        let mut back = fwd.clone();
        if eps > 0.0 {
            perturb(&mut back, eps, 7);
        }
        relax(&mut back, steps, -dt, mu);
        let m = mismatch(&back, &start);
        println!("experiment=D6 version=1 eps={eps:.1e} recovery_mismatch={m:.6e}");
    }
    // Two forward runs from the perturbed seed give the decay of the same
    // perturbation; the backward growth should match it.
    let mut a = start.clone();
    perturb(&mut a, 1e-3, 7);
    relax(&mut a, steps, dt, mu);
    let fwd_m = mismatch(&a, &fwd);
    let mut b = fwd.clone();
    perturb(&mut b, 1e-3, 7);
    relax(&mut b, steps, -dt, mu);
    let back_m = mismatch(&b, &start);
    println!(
        "experiment=D6 version=2 forward_decay={fwd_m:.6e} backward_growth={back_m:.6e} ratio={:.4}",
        back_m / fwd_m
    );
    println!(
        "chi2_kind=irreversibility backward_growth={back_m:.6e} forward_decay={fwd_m:.6e}"
    );
}