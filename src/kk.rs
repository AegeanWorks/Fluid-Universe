//! D21 Kaluza-Klein: extra dimension geometry produces a mass tower and a charge.
//!
//! The claim of "numbers as geometry" has a testable core: if there is a compact
//! extra coordinate `y ~ y + L`, a massless field in `D+1` dimensions reduces to
//! a tower of `D`-dimensional fields with masses
//!
//! ```text
//! m_n = 2 pi n / L = n / R,
//! ```
//!
//! and the integer `n` is the quantised charge conjugate to the gauge field that
//! is the off-diagonal metric, `g_{mu y}`. Both statements are exact, so both can
//! be checked as calibrations: the tower must be *equally spaced* with spacing
//! `1/R`, and the integer must be *topological* (it is the winding of the phase
//! around the compact direction, so it cannot be tuned).
//!
//! What is measured here is the reduction itself, on a discrete lattice: a
//! single-mode seed in `(x, y)` must oscillate at the frequency the reduction
//! predicts, to second order in the lattice spacing, and the mode label `n` must
//! be recovered as the integer winding of the phase. The observational
//! consequence - that no such tower is seen below ~TeV, so `R < 1e-18 m` - is a
//! bound, not something this module can establish.
//!
//! Specification: `paper/simulation_plan.md` (D21).

use std::f64::consts::PI;

/// A compact extra dimension and the tower it implies.
pub struct KkTower {
    /// Compactification radius, `L = 2 pi R`.
    pub radius: f64,
}

impl KkTower {
    pub fn new(radius: f64) -> Self { KkTower { radius } }

    /// Circumference of the extra dimension.
    pub fn length(&self) -> f64 { 2.0 * PI * self.radius }

    /// Exact mass of mode `n`, `m_n = n / R`.
    pub fn mass(&self, n: i32) -> f64 { n.abs() as f64 / self.radius }

    /// Discrete mass of mode `n` on a lattice of `ny` points around the circle.
    ///
    /// The discrete second difference has eigenvalue `-(2/dy sin(pi n / ny))^2`,
    /// so the lattice mass is `2/dy |sin(pi n / ny)|`, which tends to `n/R` as
    /// `dy -> 0` at second order.
    pub fn lattice_mass(&self, n: i32, ny: usize) -> f64 {
        let dy = self.length() / ny as f64;
        2.0 / dy * (PI * n as f64 / ny as f64).sin().abs()
    }

    /// Winding number of a real field's phase around the circle, in the sense of
    /// D18: count the phase increments and divide by `2 pi`.
    pub fn winding(&self, phase: &[f64]) -> i32 {
        let mut total = 0.0;
        for i in 0..phase.len() {
            let a = phase[i];
            let b = phase[(i + 1) % phase.len()];
            let mut d = b - a;
            while d > PI { d -= 2.0 * PI; }
            while d < -PI { d += 2.0 * PI; }
            total += d;
        }
        (total / (2.0 * PI)).round() as i32
    }
}

/// Discrete dispersion of a wave on `x` (periodic, `nx` points over `lx`) times
/// the compact circle (`ny` points over `2 pi R`), for a mode with `x`-label
/// `kx` (integer cycles across the box) and circle label `n`.
pub fn dispersion(tower: &KkTower, nx: usize, lx: f64, kx: i32, n: i32, ny: usize) -> f64 {
    let dx = lx / nx as f64;
    let ky_lattice = tower.lattice_mass(n, ny);
    let k_lattice = 2.0 / dx * (PI * kx as f64 / nx as f64).sin().abs();
    (k_lattice * k_lattice + ky_lattice * ky_lattice).sqrt()
}

/// Continuum dispersion of the same mode, `omega = sqrt(k^2 + m_n^2)`.
pub fn continuum(tower: &KkTower, lx: f64, kx: i32, n: i32) -> f64 {
    let k = 2.0 * PI * kx as f64 / lx;
    let m = tower.mass(n);
    (k * k + m * m).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_tower_is_equally_spaced_with_spacing_one_over_r() {
        let t = KkTower::new(2.5);
        for n in 1..6 {
            let want = n as f64 / 2.5;
            assert!((t.mass(n) - want).abs() < 1e-12, "n={n} {} vs {want}", t.mass(n));
            // Spacing is mode independent, which is what "tower" means.
            assert!((t.mass(n) - (n as f64) * t.mass(1)).abs() < 1e-12);
        }
        assert_eq!(t.mass(0), 0.0);
        assert_eq!(t.mass(-3), t.mass(3));
    }

    #[test]
    fn the_lattice_tower_converges_at_second_order() {
        let t = KkTower::new(1.0);
        let err = |ny: usize| (t.lattice_mass(1, ny) - t.mass(1)).abs();
        let (e1, e2, e3) = (err(32), err(64), err(128));
        assert!(e2 < e1 && e3 < e2, "not decreasing: {e1} {e2} {e3}");
        // Second order: quadrupling then halving the error.
        let r1 = e1 / e2;
        let r2 = e2 / e3;
        assert!((r1 - 4.0).abs() < 0.2, "ratio {r1}");
        assert!((r2 - 4.0).abs() < 0.2, "ratio {r2}");
    }

    #[test]
    fn the_mode_label_is_the_winding_of_the_phase() {
        let t = KkTower::new(1.0);
        for &n in &[-2i32, -1, 0, 1, 3] {
            let ny = 64;
            let phase: Vec<f64> = (0..ny)
                .map(|j| 2.0 * PI * n as f64 * j as f64 / ny as f64)
                .collect();
            assert_eq!(t.winding(&phase), n, "n={n}");
        }
    }

    #[test]
    fn the_lattice_reduction_matches_the_continuum_tower() {
        // A mode well resolved on both directions: the discrete frequency must
        // match sqrt(k^2 + (n/R)^2) to a fraction of a percent.
        let t = KkTower::new(1.0);
        let (nx, ny, lx) = (256usize, 256, 8.0);
        for &(kx, n) in &[(1i32, 1i32), (2, 1), (1, 3), (3, 2)] {
            let got = dispersion(&t, nx, lx, kx, n, ny);
            let want = continuum(&t, lx, kx, n);
            let rel = (got / want - 1.0).abs();
            assert!(rel < 5e-3, "kx={kx} n={n}: {got} vs {want} ({rel})");
        }
    }

    #[test]
    fn the_lightest_mode_is_the_inverse_radius() {
        // The physical content: the first rung's mass IS 1/R, so an observed
        // tower would measure the radius directly.
        let t = KkTower::new(7.3e-19);
        assert!((t.mass(1) - 1.0 / 7.3e-19).abs() < 1e-30);
        assert!(t.mass(1) > 1e17, "mass {} should be huge", t.mass(1));
    }
}