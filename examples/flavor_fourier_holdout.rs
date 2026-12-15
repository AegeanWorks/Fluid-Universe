//! Leave one sector out of the shared off-diagonal Fourier model.
//! Uses the repository's recorded M_Z inputs; no fit uses the held-out mass.

use fluid_universe::{
    circulant::{eigenvalues, q_from_ac},
    mass_convention::{down_masses_mz, q_from_masses, required_delta, up_masses_mz},
};
use std::f64::consts::TAU;

type Complex = [f64; 2];

#[derive(Clone, Copy)]
struct Shape {
    q: f64,
    phase: f64,
}

fn rotate([x, y]: Complex, angle: f64) -> Complex {
    let (s, c) = angle.sin_cos();
    [c * x - s * y, s * x + c * y]
}

// If w_k = a + b exp(i*orientation*k*TAU/3), the opposite Fourier
// coefficient vanishes: sum_k w_k exp(i*orientation*k*TAU/3) = 0.
fn missing_reciprocal(holdout: usize, training: [(usize, Complex); 2], orientation: f64) -> Complex {
    let [u, v] = training.map(|(k, w)| {
        rotate(w, orientation * TAU * (k as f64 - holdout as f64) / 3.0)
    });
    [-u[0] - v[0], -u[1] - v[1]]
}

fn reciprocal(shape: Shape) -> Complex {
    let r = ((shape.q - 1.0 / 3.0) * 1.5).sqrt();
    rotate([1.0 / r, 0.0], -shape.phase)
}

fn canonical_phase(phi: f64) -> f64 {
    let period = TAU / 3.0;
    let shifted = phi.rem_euclid(period);
    shifted.min(period - shifted)
}

fn from_reciprocal([x, y]: Complex) -> Shape {
    let r = 1.0 / x.hypot(y);
    Shape { q: q_from_ac(1.0, r), phase: canonical_phase(-y.atan2(x)) }
}

fn emit(sector: &str, name: &str, shape: Shape, observed: Shape) {
    let r2 = (shape.q - 1.0 / 3.0) * 1.5;
    let minimum_root = if r2.is_finite() && r2 >= 0.0 {
        Some(eigenvalues(1.0, r2.sqrt(), shape.phase).into_iter().fold(f64::INFINITY, f64::min))
    } else {
        None
    };
    let physical = minimum_root.is_some_and(|r| r > 0.0);
    let root = minimum_root.map_or_else(String::new, |r| format!("{r:.9}"));
    println!(
        "{sector},{name},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{root},{physical}",
        observed.q, observed.phase, shape.q, shape.phase,
        (shape.q - observed.q).abs(), (shape.phase - observed.phase).abs(),
    );
}

fn main() {
    // Same lepton inputs as examples/d3_scale_dependence.rs, in GeV at M_Z.
    let masses = [[0.00048307, 0.101766, 1.72856], down_masses_mz(), up_masses_mz()];
    let targets = masses.map(|m| Shape { q: q_from_masses(m), phase: required_delta(m) });
    println!("holdout,model,q_observed,phase_observed_rad,q_predicted,phase_predicted_rad,abs_q_error,abs_phase_error_rad,min_normalized_root,positive_roots");
    for (h, sector) in ["lepton", "down", "up"].into_iter().enumerate() {
        let [j, k] = match h {
            0 => [1, 2],
            1 => [0, 2],
            _ => [0, 1],
        };
        let training = [(j, reciprocal(targets[j])), (k, reciprocal(targets[k]))];
        for (label, orientation) in [("fourier_plus", 1.0), ("fourier_minus", -1.0)] {
            emit(sector, label, from_reciprocal(missing_reciprocal(h, training, orientation)), targets[h]);
        }
        let t = (h as f64 - j as f64) / (k as f64 - j as f64);
        for (name, fraction) in [("mean", 0.5), ("linear", t)] {
            let q = targets[j].q + fraction * (targets[k].q - targets[j].q);
            let phase = canonical_phase(targets[j].phase + fraction * (targets[k].phase - targets[j].phase));
            emit(sector, name, Shape { q, phase }, targets[h]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn missing_mode_recovers_synthetic_triplets() {
        for orientation in [-1.0, 1.0] {
            let w: [Complex; 3] = std::array::from_fn(|k| {
                let [x, y] = rotate([0.3, 0.5], orientation * TAU * k as f64 / 3.0);
                [1.2 + x, -0.4 + y]
            });
            for h in 0..3 {
                let predicted = missing_reciprocal(h, [((h + 1) % 3, w[(h + 1) % 3]), ((h + 2) % 3, w[(h + 2) % 3])], orientation);
                for (a, b) in predicted.into_iter().zip(w[h]) {
                    assert!((a - b).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn mass_shapes_round_trip() {
        for masses in [[0.00048307, 0.101766, 1.72856], down_masses_mz(), up_masses_mz()] {
            let q = q_from_masses(masses);
            let phase = required_delta(masses);
            let r = ((q - 1.0 / 3.0) * 1.5).sqrt();
            let mut roots = eigenvalues(1.0, r, phase);
            roots.sort_by(f64::total_cmp);
            let total: f64 = masses.into_iter().map(f64::sqrt).sum();
            for (root, mass) in roots.into_iter().zip(masses) {
                assert!((root - 3.0 * mass.sqrt() / total).abs() < 1e-12);
            }
        }
    }
}
