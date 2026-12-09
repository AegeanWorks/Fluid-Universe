//! Where does the Z3 phase contrast go: the weighting or the phase field?
//!
//! After four failed explanations (flat amplitude, vortex gas, local
//! decorrelation, global twist) the surviving description is a uniform loss of
//! phase contrast at every spatial mode. Z3 is weighted by rho^2, so the loss
//! could sit in the weighting (high-amplitude regions carrying different
//! phases) or in the phase field itself. This program measures, in the same
//! run, the weighted and unweighted coherence and the weight fraction that is
//! anti-aligned:
//!
//!   Z3_w = |sum rho^2 e^{i3phi}| / sum rho^2      (the recorded estimator)
//!   Z3_u = |sum e^{i3phi}| / N                    (no weighting)
//!   anti = sum_{cos3phi<0} rho^2 / sum rho^2      (weight on the other phase)
//!
//! If Z3_w ~= Z3_u the phase field itself broadens; if Z3_w << Z3_u the
//! oscillator is weighted, i.e. amplitude and phase are correlated.
//!
//! Usage: z3_weighting_test <N> <steps>
//! mu = 20, K = kappa = 1, dt = 5e-4, L = 10, analytic seed, fixed faces.

use fluid_universe::simulation::{analytic_field, force_field, normalize_field, Field3};
use std::time::Instant;

const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;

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
    assert!(args.len() >= 3, "usage: z3_weighting_test <N> <steps>");
    let n: usize = args[1].parse().expect("N");
    let steps: usize = args[2].parse().expect("steps");
    let started = Instant::now();
    let mut field = analytic_field(n, LENGTH, false);
    normalize_field(&mut field);
    relax(&mut field, steps);
    let (mut wr, mut wi, mut wsum) = (0.0, 0.0, 0.0);
    let (mut ur, mut ui) = (0.0, 0.0);
    let mut anti = 0.0;
    for v in &field.data {
        let (a, b) = (v[0], v[1]);
        let rho2 = a * a + b * b;
        let phi = b.atan2(a);
        let c = (3.0 * phi).cos();
        let s = (3.0 * phi).sin();
        wr += rho2 * c;
        wi += rho2 * s;
        wsum += rho2;
        ur += c;
        ui += s;
        if c < 0.0 { anti += rho2; }
    }
    let z3_w = (wr * wr + wi * wi).sqrt() / wsum;
    let z3_u = (ur * ur + ui * ui).sqrt() / field.data.len() as f64;
    println!(
        "N={n} steps={steps} t={:.2} z3_weighted={z3_w:.9} z3_unweighted={z3_u:.9} weight_fraction_anti={:.6} ratio={:.4} elapsed_s={:.1}",
        steps as f64 * DT,
        anti / wsum,
        z3_w / z3_u,
        started.elapsed().as_secs_f64()
    );
}