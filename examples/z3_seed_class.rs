//! Is the Z3 resolution decay universal across seed classes?
//!
//! The closure note (paper/z3_negative_closure.md) lists four mechanisms that
//! would reopen the negative; this tests the fourth: whether the decay is a
//! property of the analytic Hopfion texture or of the dynamics. Three seeds at
//! t = 1.5, N = 64 and N = 96:
//!
//!   base     the recorded analytic H=1 field (a = b = 0)
//!   reflect  the mirrored analytic field
//!   noise    the analytic field plus a deterministic random transverse phase
//!
//! If all three share the exponent, the decay is universal in the seed; if the
//! noise seed differs strongly, the texture is doing the work.
//!
//! Usage: z3_seed_class <N> <steps> <base|reflect|noise> [length]
//! The optional `length` (default 10.0) supports the box-size scan: N=192 with
//! length 20.0 holds dx at the N=96 default value.

use fluid_universe::simulation::{
    analytic_field, force_field, hopf_charge_spectral, normalize_field, z3_order, Field3,
};
use std::time::Instant;

const LENGTH_DEFAULT: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;
const NOISE: f64 = 0.15;

fn hash01(x: usize, y: usize, z: usize) -> f64 {
    let s = (x as f64 * 12.9898 + y as f64 * 78.233 + z as f64 * 37.719).sin() * 43758.5453;
    s - s.floor()
}

fn build(n: usize, class: &str, length: f64) -> Field3 {
    let mut f = analytic_field(n, length, class == "reflect");
    if class == "noise" {
        for x in 0..n {
            for y in 0..n {
                for z in 0..n {
                    let site = (x * n + y) * n + z;
                    let th = 2.0 * std::f64::consts::PI * hash01(x, y, z);
                    f.data[site][0] += NOISE * th.cos();
                    f.data[site][1] += NOISE * th.sin();
                }
            }
        }
    }
    normalize_field(&mut f);
    f
}

fn relax(field: &mut Field3, steps: usize) {
    let n = field.n;
    for _ in 0..steps {
        let force = force_field(field, MU, 1.0, 1.0);
        for site in 0..field.data.len() {
            let i = site / (n * n);
            let j = (site / n) % n;
            let k = site % n;
            if i == 0 || j == 0 || k == 0 || i == n - 1 || j == n - 1 || k == n - 1 {
                continue;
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
    assert!(args.len() >= 4, "usage: z3_seed_class <N> <steps> <base|reflect|noise> [length] [dump]");
    let n: usize = args[1].parse().expect("N");
    let steps: usize = args[2].parse().expect("steps");
    let class = args[3].clone();
    let started = Instant::now();
    let length: f64 = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(LENGTH_DEFAULT);
    let mut field = build(n, &class, length);
    let z0 = z3_order(&field);
    relax(&mut field, steps);
    // Z3 and the Hopf charge together: a rising Z3 with a collapsing H is the
    // texture unwinding (a trivial ordering), not the field ordering.
    println!(
        "class={class} N={n} steps={steps} t={:.2} z3_t0={z0:.6} z3={:.9} hopf={:.9} elapsed_s={:.1}",
        steps as f64 * DT,
        z3_order(&field),
        hopf_charge_spectral(&field),
        started.elapsed().as_secs_f64()
    );
    if args.get(5).map(|s| s == "dump").unwrap_or(false) {
        // Phase field for the preimage-linking estimator: psi = 3 phi.
        let path = format!("z3_psi_n{n}_s{steps}.bin");
        let mut out = Vec::with_capacity(8 + 8 * n * n * n);
        out.extend_from_slice(&(n as u64).to_le_bytes());
        for site in 0..field.data.len() {
            let psi = 3.0 * field.data[site][1].atan2(field.data[site][0]);
            out.extend_from_slice(&psi.to_le_bytes());
        }
        std::fs::write(&path, &out).expect("write dump");
        println!("dump={path} bytes={}", out.len());
    }
}