//! Boundary test: is the Z3 resolution law a wall effect?
//!
//! Every recorded run uses fixed vacuum faces: the relax loop skips the outer
//! layer, so the phase is pinned at the box walls. `simulation::force_field`
//! already wraps its neighbours, so a periodic run is the same force with no
//! skipped layers. If the smoothed Z3 ratio between N=64 and N=96 goes to ~1
//! under periodic boundaries, the N^-2.87 law is a wall artefact; if it stays
//! near 0.33 it is intrinsic.
//!
//! Usage: boundary_test <N> <steps> <fixed|periodic>

use fluid_universe::simulation::{analytic_field, force_field, normalize_field, z3_order, Field3};
use std::time::Instant;

const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;

fn relax(field: &mut Field3, steps: usize, periodic: bool) {
    let n = field.n;
    for _ in 0..steps {
        let force = force_field(field, MU, 1.0, 1.0);
        for site in 0..field.data.len() {
            if !periodic {
                let i = site / (n * n);
                let j = (site / n) % n;
                let k = site % n;
                if i == 0 || j == 0 || k == 0 || i == n - 1 || j == n - 1 || k == n - 1 {
                    continue;
                }
            }
            let nv = field.data[site];
            let radial = force[site][0] * nv[0] + force[site][1] * nv[1] + force[site][2] * nv[2];
            for c in 0..3 {
                field.data[site][c] -= DT * (force[site][c] - radial * nv[c]);
            }
        }
        normalize_field(field);
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() >= 4, "usage: boundary_test <N> <steps> <fixed|periodic>");
    let n: usize = args[1].parse().expect("N");
    let steps: usize = args[2].parse().expect("steps");
    let boundary = args[3].clone();
    let periodic = boundary == "periodic";
    let started = Instant::now();
    let mut field = analytic_field(n, LENGTH, false);
    normalize_field(&mut field);
    let z3_0 = z3_order(&field);
    relax(&mut field, steps, periodic);
    println!(
        "boundary={boundary} N={n} steps={steps} t={:.2} z3_t0={z3_0:.6} z3={:.9} elapsed_s={:.1}",
        steps as f64 * DT,
        z3_order(&field),
        started.elapsed().as_secs_f64()
    );
}