//! D5: the black-hole interior as a Kantowski-Sachs cosmology.

use fluid_universe::bh_interior::Interior;

fn survives(lambda: f64, f: f64, steps: usize) -> bool {
    let mut m = Interior::planckian(lambda, f);
    for _ in 0..steps {
        m.step(1e-3);
        if m.theta <= 0.0 {
            return false;
        }
    }
    true
}

fn threshold(lambda: f64) -> f64 {
    let (mut lo, mut hi) = (0.001f64, 1.2f64);
    for _ in 0..14 {
        let mid = 0.5 * (lo + hi);
        if survives(lambda, mid, 60000) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

fn main() {
    let lambda: f64 = 0.3;
    println!("# D5 Kantowski-Sachs interior Lambda={lambda} de_sitter={:.6}", (3.0 * lambda).sqrt());
    for &f in &[0.001f64, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0] {
        let ok = survives(lambda, f, 60000);
        let mut m = Interior::planckian(lambda, f);
        for _ in 0..60000 {
            m.step(1e-3);
        }
        println!(
            "experiment=D5 version=1 lambda={lambda} shear_fraction={f} survived={ok} e_folds={:.2} theta={:.6} anisotropy={:.3e}",
            m.n,
            m.theta,
            m.anisotropy()
        );
    }
    let fs = threshold(lambda);
    println!("experiment=D5 version=2 lambda={lambda} survival_threshold={fs:.4}");
    for &lam in &[0.075f64, 1.2] {
        println!(
            "experiment=D5 version=3 lambda={lam} survival_threshold={:.4}",
            threshold(lam)
        );
    }
    println!("chi2_kind=kantowski_sachs threshold_lambda03={fs:.4} de_sitter={:.6}", (3.0 * lambda).sqrt());
}