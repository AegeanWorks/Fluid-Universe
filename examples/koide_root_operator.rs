//! Matrix-level test of sign choices for a fixed square-root spectrum.
use fluid_universe::circulant::extract_ac_delta;
use std::f64::consts::TAU;

type Complex = (f64, f64);
type Matrix = [[Complex; 3]; 3];

fn product(a: &Matrix, b: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| {
        (0..3).fold((0.0, 0.0), |(re, im), k| {
            (re + a[i][k].0 * b[k][j].0 - a[i][k].1 * b[k][j].1,
             im + a[i][k].0 * b[k][j].1 + a[i][k].1 * b[k][j].0)
        })
    }))
}

fn dagger(a: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (a[j][i].0, -a[j][i].1)))
}

fn distance(a: &Matrix, b: &Matrix) -> f64 {
    (0..3).flat_map(|i| (0..3).map(move |j|
        (a[i][j].0 - b[i][j].0).hypot(a[i][j].1 - b[i][j].1)))
        .fold(0.0_f64, f64::max)
}

// Build the root matrix from fitted circulant entries, not a Fourier product.
fn root_matrix(roots: [f64; 3]) -> Matrix {
    let (a, c, phase) = extract_ac_delta(&roots).expect("finite input roots");
    let first = [(a, 0.0), (c * phase.cos(), c * phase.sin()),
        (c * phase.cos(), -c * phase.sin())];
    std::array::from_fn(|i| std::array::from_fn(|j| first[(j + 3 - i) % 3]))
}

// Independently build U diag(signs) U-dagger by summing Fourier projectors.
fn sign_matrix(signs: [f64; 3]) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| {
        (0..3).fold((0.0, 0.0), |(re, im), k| {
            let angle = TAU * (i as f64 - j as f64) * k as f64 / 3.0;
            (re + signs[k] * angle.cos() / 3.0, im + signs[k] * angle.sin() / 3.0)
        })
    }))
}

struct MatrixChecks {
    square_error: f64,
    sign_map_error: f64,
    unitary_error: f64,
    nontrivial_change: f64,
    wrong_sign_control: f64,
    changed_mass_control: f64,
}

fn matrix_checks(magnitudes: [f64; 3]) -> MatrixChecks {
    let positive = root_matrix(magnitudes);
    let physical = product(&positive, &positive);
    let identity: Matrix = std::array::from_fn(|i| std::array::from_fn(|j|
        (if i == j { 1.0 } else { 0.0 }, 0.0)));
    let mut result = MatrixChecks { square_error: 0.0, sign_map_error: 0.0,
        unitary_error: 0.0, nontrivial_change: 0.0, wrong_sign_control: 0.0,
        changed_mass_control: 0.0 };
    for mask in 0..8 {
        let signs = std::array::from_fn(|i| if mask & (1 << i) == 0 { 1.0 } else { -1.0 });
        let roots = std::array::from_fn(|i| magnitudes[i] * signs[i]);
        let matrix = root_matrix(roots);
        let sign_map = sign_matrix(signs);
        result.square_error = result.square_error.max(distance(&product(&matrix, &matrix), &physical));
        result.sign_map_error = result.sign_map_error.max(distance(&product(&sign_map, &positive), &matrix));
        result.unitary_error = result.unitary_error.max(distance(&product(&dagger(&sign_map), &sign_map), &identity));
        result.nontrivial_change = result.nontrivial_change.max(distance(&matrix, &positive));
    }
    let altered = root_matrix([magnitudes[0], magnitudes[1], -magnitudes[2]]);
    result.wrong_sign_control = distance(&product(&identity, &positive), &altered);
    let changed = root_matrix([magnitudes[0], magnitudes[1], magnitudes[2] + 1.0]);
    result.changed_mass_control = distance(&product(&changed, &changed), &physical);
    result
}

fn main() {
    let toy = [1.0, 2.0, 6.0 + 39.0_f64.sqrt()];
    let pole = [0.51099895_f64, 105.6583755, 1776.93].map(f64::sqrt);
    for (name, roots) in [("toy", toy), ("pole", pole)] {
        let r = matrix_checks(roots);
        assert!(r.square_error < 1e-10 && r.sign_map_error < 1e-11 && r.unitary_error < 1e-12);
        assert!(r.nontrivial_change > 1.0 && r.wrong_sign_control > 1.0 && r.changed_mass_control > 1.0);
        println!("{} square_error={:.3e} sign_map_error={:.3e} unitary_error={:.3e} root_difference={:.6} wrong_sign_control={:.6} changed_mass_control={:.6}",
            name, r.square_error, r.sign_map_error, r.unitary_error, r.nontrivial_change,
            r.wrong_sign_control, r.changed_mass_control);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sign_choices_preserve_the_full_mass_operator() {
        for roots in [[1.0, 2.0, 6.0 + 39.0_f64.sqrt()],
            [0.51099895_f64, 105.6583755, 1776.93].map(f64::sqrt)] {
            let result = matrix_checks(roots);
            assert!(result.square_error < 1e-10);
            assert!(result.sign_map_error < 1e-11);
            assert!(result.unitary_error < 1e-12);
            assert!(result.nontrivial_change > 1.0);
            assert!(result.wrong_sign_control > 1.0);
            assert!(result.changed_mass_control > 1.0);
        }
    }
}
