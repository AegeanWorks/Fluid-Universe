//! ES-03 Primordial contraction: a constraint that forces structure.
//!
//! Source: *tzimtzum*, the contraction that makes room for a world, read as a
//! constraint on a field. Translation: the 1-D phi^4 model
//!   E = int [ (1/2) phi'^2 + (1/4)(phi^2 - 1)^2 ] dx
//! with the total "charge" fixed at zero. The unconstrained minimum is the
//! uniform vacuum phi = +1 (E = 0); the mean-zero state instead contains a
//! domain wall (kink) phi = tanh(x/sqrt2), whose exact energy is
//!   E_kink = 2 sqrt2 / 3 = 0.942809.
//! So the constraint *forces* a structure, and the structure has a closed-form
//! energy. In a periodic box the zero-mean state necessarily contains a
//! kink-antikink **pair**, whose exact energy is 4 sqrt2 / 3 = 1.885618; that
//! is the target. The control is quantitative.
//!
//! Falsifier: the relaxed kink energy misses 2 sqrt2 / 3, or the unconstrained
//! vacuum does not relax to zero energy.

/// A real scalar on a periodic 1-D grid.
pub struct Scalar1D {
    pub n: usize,
    pub dx: f64,
    pub phi: Vec<f64>,
}

impl Scalar1D {
    /// A step from -1 to +1 (mean ~ 0) or the uniform vacuum.
    pub fn step_field(n: usize, length: f64, uniform: bool) -> Self {
        let dx = length / n as f64;
        let x0 = 0.5 * length;
        let phi = (0..n)
            .map(|i| {
                let x = i as f64 * dx;
                if uniform { 1.0 } else { -((x - x0) / 0.5).tanh() }
            })
            .collect();
        Scalar1D { n, dx, phi }
    }

    /// A single up-region bounded by two walls, with the prescribed mean.
    ///
    /// For `|mean| < 1` the minimiser still has an even number of walls, so the
    /// energy should be `2 * KINK_ENERGY` whatever the mean: the bulk phases
    /// contribute nothing and two walls are always present. That is the control.
    pub fn with_mean(n: usize, length: f64, mean: f64) -> Self {
        let dx = length / n as f64;
        let x0 = 0.5 * length * (1.0 - mean);
        let width = 0.5;
        let phi = (0..n)
            .map(|i| ((i as f64 * dx - x0) / width).tanh())
            .collect();
        Scalar1D { n, dx, phi }
    }

    /// Gradient flow of E: phi_t = phi_xx - phi (phi^2 - 1).
    pub fn relax(&mut self, steps: usize, dt: f64) {
        let n = self.n;
        for _ in 0..steps {
            let old = self.phi.clone();
            for i in 0..n {
                let lap = (old[(i + n - 1) % n] - 2.0 * old[i] + old[(i + 1) % n]) / (self.dx * self.dx);
                let v = old[i];
                self.phi[i] = v + dt * (lap - v * (v * v - 1.0));
            }
        }
    }

    /// Gradient flow **constrained** to keep the mean fixed.
    ///
    /// The plain `relax` does not conserve the mean: at a large mean the two
    /// walls annihilate and the field runs to the uniform vacuum (measured: mean
    /// 0.8 becomes 1.0 and the energy falls to zero). The constrained flow
    /// subtracts the spatial average of the functional derivative, which enforces
    /// `d(mean)/dt = 0` exactly.
    pub fn relax_constrained(&mut self, steps: usize, dt: f64) {
        let n = self.n;
        let inv_dx2 = 1.0 / (self.dx * self.dx);
        for _ in 0..steps {
            let old = self.phi.clone();
            let mut g = vec![0.0f64; n];
            for i in 0..n {
                let lap = (old[(i + n - 1) % n] - 2.0 * old[i] + old[(i + 1) % n]) * inv_dx2;
                let v = old[i];
                g[i] = lap - v * (v * v - 1.0);
            }
            let gm = g.iter().sum::<f64>() / n as f64;
            for i in 0..n {
                self.phi[i] = old[i] + dt * (g[i] - gm);
            }
        }
    }

    pub fn energy(&self) -> f64 {
        let n = self.n;
        let mut e = 0.0;
        for i in 0..n {
            let d = (self.phi[(i + 1) % n] - self.phi[i]) / self.dx;
            let v = self.phi[i];
            e += 0.5 * d * d + 0.25 * (v * v - 1.0) * (v * v - 1.0);
        }
        e * self.dx
    }

    pub fn mean(&self) -> f64 {
        self.phi.iter().sum::<f64>() / self.n as f64
    }
}

/// Exact single-kink energy 2 sqrt2 / 3.
pub const KINK_ENERGY: f64 = 0.942_809_041_3;
/// Exact kink-antikink pair energy 4 sqrt2 / 3. A periodic box with zero mean
/// necessarily contains a pair, so this is the target for the box.

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constrained_kink_has_the_analytic_energy() {
        let mut s = Scalar1D::step_field(512, 40.0, false);
        s.relax(40000, 2e-3);
        let e = s.energy();
        let pair = 2.0 * KINK_ENERGY;
        assert!(
            (e / pair - 1.0).abs() < 0.01,
            "pair energy {e} vs {pair}"
        );
        assert!(s.mean().abs() < 0.02, "mean {}", s.mean());
    }

    #[test]
    fn a_non_zero_mean_keeps_two_walls() {
        for &q in &[0.3f64, 0.5, 0.8] {
            let mut s = Scalar1D::with_mean(512, 40.0, q);
            s.relax_constrained(40000, 2e-3);
            let pair = 2.0 * KINK_ENERGY;
            assert!(
                (s.energy() / pair - 1.0).abs() < 0.03,
                "q={q} energy {} vs {pair}",
                s.energy()
            );
            assert!((s.mean() - q).abs() < 0.02, "q={q} mean {}", s.mean());
        }
    }

    #[test]
    fn unconstrained_vacuum_relaxes_to_zero_energy() {
        let mut s = Scalar1D::step_field(512, 40.0, true);
        s.relax(4000, 2e-3);
        assert!(s.energy() < 1e-3, "vacuum energy {}", s.energy());
    }

    #[test]
    fn the_constraint_costs_the_kink_energy() {
        let mut wall = Scalar1D::step_field(512, 40.0, false);
        wall.relax(40000, 2e-3);
        let mut vacuum = Scalar1D::step_field(512, 40.0, true);
        vacuum.relax(4000, 2e-3);
        assert!(wall.energy() - vacuum.energy() > 0.9);
    }
}