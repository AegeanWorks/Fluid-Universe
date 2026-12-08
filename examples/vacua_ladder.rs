//! Does the number of vacua matter? Z3 versus Z4 and Z7.
//!
//! The recorded potential is mu rho^2 (1 - cos 3 phi): three vacua. Visionary
//! corpora disagree on the number of fundamental distinctions (three in the
//! d=3 pattern, four in the mandala / Ezekiel, seven in the tibaq "seven
//! heavens"). This program replaces the 3-fold potential by an n-fold one,
//! everything else unchanged, and measures the resolution ratio of the
//! corresponding order parameter |sum rho^2 e^{i n phi}| / sum rho^2.
//!
//! The analytic potential force is exact:
//!   V = mu rho^2 (1 - cos n phi)
//!   F_a = -2 mu (1 - cos n phi) a + mu n sin(n phi) b
//!   F_b = -2 mu (1 - cos n phi) b - mu n sin(n phi) a
//! and the base force_field already contains the n = 3 term, so
//!   F_total = F_base - F_pot(3) + F_pot(n).
//!
//! Usage: vacua_ladder <N> <steps> <n>

use fluid_universe::simulation::{analytic_field, force_field, normalize_field, Field3};
use std::f64::consts::PI;
use std::time::Instant;

const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;

fn pot_force(v: [f64; 3], k: f64) -> [f64; 3] {
    let (a, b) = (v[0], v[1]);
    let rho2 = a * a + b * b;
    if rho2 < 1e-18 {
        return [0.0; 3];
    }
    let phi = b.atan2(a);
    let c = (k * phi).cos();
    let s = (k * phi).sin();
    [
        -2.0 * MU * (1.0 - c) * a + MU * k * s * b,
        -2.0 * MU * (1.0 - c) * b - MU * k * s * a,
        0.0,
    ]
}

/// |sum rho^2 e^{i n phi}| / sum rho^2
fn order_n(field: &Field3, n: f64) -> f64 {
    let (mut re, mut im, mut wt) = (0.0, 0.0, 0.0);
    for v in &field.data {
        let a = v[0];
        let b = v[1];
        let rho2 = a * a + b * b;
        if rho2 < 1e-12 {
            continue;
        }
        let phi = b.atan2(a);
        re += rho2 * (n * phi).cos();
        im += rho2 * (n * phi).sin();
        wt += rho2;
    }
    if wt > 0.0 { (re * re + im * im).sqrt() / wt } else { 0.0 }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() >= 4, "usage: vacua_ladder <N> <steps> <n>");
    let n: usize = args[1].parse().expect("N");
    let steps: usize = args[2].parse().expect("steps");
    let k: f64 = args[3].parse().expect("n");
    let started = Instant::now();
    let mut field = analytic_field(n, LENGTH, false);
    normalize_field(&mut field);
    let o0 = order_n(&field, k);
    for _ in 0..steps {
        let force = force_field(&field, MU, 1.0, 1.0);
        for site in 0..field.data.len() {
            let i = site / (n * n);
            let j = (site / n) % n;
            let z = site % n;
            if i == 0 || j == 0 || z == 0 || i == n - 1 || j == n - 1 || z == n - 1 {
                continue;
            }
            let nv = field.data[site];
            let f3 = pot_force(nv, 3.0);
            let fk = pot_force(nv, k);
            let total = [
                force[site][0] - f3[0] + fk[0],
                force[site][1] - f3[1] + fk[1],
                force[site][2] - f3[2] + fk[2],
            ];
            let radial = total[0] * nv[0] + total[1] * nv[1] + total[2] * nv[2];
            for c in 0..3 {
                field.data[site][c] -= DT * (total[c] - radial * nv[c]);
            }
        }
        normalize_field(&mut field);
    }
    println!(
        "n={k:.0} N={n} steps={steps} t={:.2} order_t0={o0:.6} order={:.9} z3_estimator={:.9} elapsed_s={:.1}",
        steps as f64 * DT,
        order_n(&field, k),
        {
            let (mut re, mut im, mut wt) = (0.0, 0.0, 0.0);
            for v in &field.data {
                let (a, b) = (v[0], v[1]);
                let rho2 = a * a + b * b;
                if rho2 < 1e-12 { continue; }
                let phi = b.atan2(a);
                re += rho2 * (3.0 * phi).cos();
                im += rho2 * (3.0 * phi).sin();
                wt += rho2;
            }
            if wt > 0.0 { (re * re + im * im).sqrt() / wt } else { 0.0 }
        },
        started.elapsed().as_secs_f64()
    );
    let _ = PI;
}