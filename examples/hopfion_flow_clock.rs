//! Compare the initial FN+Z3 relaxation on grids at matched flow time.
//! The historical update uses the discrete energy gradient, which includes
//! dx^3. Dividing by dx^3 gives the gradient for the volume-weighted metric.
//! Keep the mask, update and initial field fixed while changing the clock.

use fluid_universe::simulation::{
    Field3, analytic_field, energy_terms, force_field, hopf_charge_spectral, normalize_field,
    z3_order,
};

const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const FLOW_TIME: f64 = 1.0 / 256.0;
const REFERENCE_N: f64 = 64.0;

fn energy(field: &Field3) -> f64 {
    energy_terms(field, MU, 1.0, 1.0).total
}

fn flow(initial: &Field3, steps: usize, raw_dt: f64) -> Field3 {
    let mut field = initial.clone();
    let n = field.n;
    let mut previous = energy(&field);
    for step in 1..=steps {
        let force = force_field(&field, MU, 1.0, 1.0);
        for (site, (v, g)) in field.data.iter_mut().zip(force).enumerate() {
            let i = site / (n * n);
            let j = (site / n) % n;
            let k = site % n;
            if [i, j, k].iter().any(|&x| x == 0 || x == n - 1) {
                continue;
            }
            let normal: f64 = v.iter().zip(g).map(|(a, b)| a * b).sum();
            for c in 0..3 {
                v[c] -= raw_dt * (g[c] - normal * v[c]);
            }
        }
        normalize_field(&mut field);
        let next = energy(&field);
        assert!(
            next.is_finite() && next <= previous + 1e-10,
            "N={n} step={step}: energy {previous} -> {next}"
        );
        previous = next;
    }
    field
}

fn snapshot(field: &Field3, clock: &str, steps: usize, raw_dt: f64) {
    let e = energy(field);
    let h = hopf_charge_spectral(field);
    let z3 = z3_order(field);
    let mean_weight = field
        .data
        .iter()
        .map(|v| v[0] * v[0] + v[1] * v[1])
        .sum::<f64>()
        / field.data.len() as f64;
    let raw_time = raw_dt * steps as f64;
    let flow_time = raw_time * field.dx.powi(3);
    assert!([e, h, z3, mean_weight].iter().all(|v| v.is_finite()));
    println!(
        "{},{clock},{steps},{raw_time:.9},{flow_time:.9},{e:.9},{h:.9},{z3:.9},{mean_weight:.9}",
        field.n
    );
}

fn main() {
    println!("n,clock,steps,raw_time,flow_time,energy,hopf_spectral,z3,mean_transverse_weight");
    for n in [32, 64, 128] {
        let mut initial = analytic_field(n, LENGTH, false);
        normalize_field(&mut initial);
        snapshot(&initial, "initial", 0, 0.0);
        for steps in [8, 16] {
            let raw_dt = FLOW_TIME / (steps as f64 * initial.dx.powi(3));
            snapshot(&flow(&initial, steps, raw_dt), "matched", steps, raw_dt);
        }
        if n == 128 {
            // Same raw step size and step count as the fine N=64 leg.
            let raw_dt = FLOW_TIME / (16.0 * (LENGTH / REFERENCE_N).powi(3));
            snapshot(&flow(&initial, 16, raw_dt), "raw_control", 16, raw_dt);
        }
    }
}
