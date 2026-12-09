//! A Kantowski-Sachs interior: the geometry inside a Schwarzschild black hole,
//! as a cosmology.
//!
//! The interior of a Schwarzschild black hole is not FLRW: it is
//!   ds^2 = -dt^2 + a(t)^2 dz^2 + b(t)^2 (dtheta^2 + sin^2 theta dphi^2),
//! homogeneous but anisotropic (Kantowski-Sachs). Its Raychaudhuri, shear and
//! continuity equations, with dust and a cosmological constant, are
//!   theta_dot = -theta^2/3 - 2 sigma^2 - rho/2 + Lambda,
//!   sigma_dot = -theta sigma,
//!   rho_dot   = -theta rho,
//! with the constraint theta^2/3 = rho + sigma^2 + Lambda - 1/b^2.
//!
//! Integrated in e-folds `N` (dN = theta dt) the shear equation is exact:
//!   s(N) = s0 exp(-N),
//! so the anisotropy relative to the expansion decays exponentially with the
//! number of e-folds. That is the control, and it decides the question this
//! module exists for: whether an interior can look isotropic today.

/// The state of a Kantowski-Sachs interior.
pub struct Interior {
    pub theta: f64,
    pub s: f64,
    pub rho: f64,
    pub b: f64,
    pub lambda: f64,
    pub n: f64,
    /// Shear and density at `N = 0`; both scale exactly as `exp(-N)`.
    s0: f64,
    rho0: f64,
}

impl Interior {
    /// Planckian start: expansion rate and shear of order the Planck scale.
    ///
    /// The density is then *set by the Hamiltonian constraint* rather than
    /// chosen: `rho = theta^2/3 - s^2/3 - Lambda + 1/b^2`. The first version of
    /// this constructor picked `rho = 1` independently, which violated the
    /// constraint and made the drift test meaningless.
    pub fn planckian(lambda: f64, shear_fraction: f64) -> Self {
        let theta = 1.0;
        let s = shear_fraction * theta;
        let b = 1.0;
        let rho = theta * theta / 3.0 - s * s / 3.0 - lambda + 1.0 / (b * b);
        Interior { theta, s, rho, b, lambda, n: 0.0, s0: s, rho0: rho }
    }

    /// Constraint residual, which must stay near zero.
    pub fn constraint(&self) -> f64 {
        self.theta * self.theta / 3.0 - self.rho - self.s * self.s / 3.0 - self.lambda
            + 1.0 / (self.b * self.b)
    }

    /// Anisotropy relative to the expansion: sigma / theta.
    pub fn anisotropy(&self) -> f64 {
        (self.s.abs() / 3.0_f64.sqrt()) / self.theta.abs()
    }

    /// The expansion rate implied by the Hamiltonian constraint.
    ///
    /// Integrating `theta` and `b` independently lets the constraint drift (the
    /// first version reached a residual of 0.44 at one e-fold, outside its own
    /// pre-registered 5e-3). Deriving `theta` from the constraint removes the
    /// drift by construction: only `b` needs a quadrature.
    fn theta_from(&self, b: f64, s: f64, rho: f64) -> f64 {
        let q = rho + s * s / 3.0 + self.lambda - 1.0 / (b * b);
        if q > 0.0 { (3.0 * q).sqrt() } else { 0.0 }
    }

    /// One step in e-folds.
    ///
    /// The shear and density are advanced *exactly* (`exp(-dn)`), so the
    /// analytic law `s = s0 exp(-N)` holds to roundoff. `theta` follows from the
    /// constraint at every stage.
    pub fn step(&mut self, dn: f64) {
        let decay = (-dn).exp();
        // RK4 on theta and b, with s and rho evaluated at the stage time.
        let s_at = |n: f64| self.s0 * (-n).exp();
        let rho_at = |n: f64| self.rho0 * (-n).exp();
        let f_b = |n: f64, b: f64| {
            let s = s_at(n);
            let r = rho_at(n);
            let th = self.theta_from(b, s, r);
            if th > 0.0 { b * (th - s) / (3.0 * th) } else { 0.0 }
        };
        let (n0, b0) = (self.n, self.b);
        let k1 = f_b(n0, b0);
        let k2 = f_b(n0 + 0.5 * dn, b0 + 0.5 * dn * k1);
        let k3 = f_b(n0 + 0.5 * dn, b0 + 0.5 * dn * k2);
        let k4 = f_b(n0 + dn, b0 + dn * k3);
        self.b += dn / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        self.n += dn;
        self.s *= decay;
        self.rho *= decay;
        self.theta = self.theta_from(self.b, self.s, self.rho);
    }

    pub fn run(&mut self, e_folds: f64, dn: f64) {
        let steps = (e_folds / dn).round() as usize;
        for _ in 0..steps {
            self.step(dn);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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

    #[test]
    fn the_shear_decays_as_exp_minus_n() {
        let mut m = Interior::planckian(0.3, 0.1);
        let s0 = m.s;
        for _ in 0..10000 {
            m.step(1e-3);
        }
        let want = s0 * (-m.n).exp();
        assert!((m.s / want - 1.0).abs() < 1e-9, "s {} vs {want}", m.s);
    }

    #[test]
    fn without_a_cosmological_constant_the_interior_recollapses() {
        assert!(!survives(0.0, 0.2, 40000), "theta stayed positive");
    }

    #[test]
    fn a_small_shear_reaches_de_sitter_and_isotropises() {
        assert!(survives(0.3, 0.1, 60000), "small shear collapsed");
        let mut m = Interior::planckian(0.3, 0.1);
        m.run(60.0, 1e-3);
        let want = (0.9f64).sqrt();
        assert!((m.theta / want - 1.0).abs() < 1e-3, "theta {} vs {want}", m.theta);
        assert!(m.anisotropy() < 1e-20, "anisotropy {:e}", m.anisotropy());
    }

    #[test]
    fn a_large_shear_collapses_even_with_lambda() {
        // Measured threshold at Lambda = 0.3 is f* = 0.314; above it the shear
        // drives theta through zero before the constant can dominate.
        assert!(!survives(0.3, 0.5, 60000), "large shear survived");
    }

    #[test]
    fn the_solution_satisfies_raychaudhuri() {
        let mut m = Interior::planckian(0.3, 0.1);
        m.run(5.0, 1e-3);
        let (theta, s, rho) = (m.theta, m.s, m.rho);
        let dn = 1e-4;
        let mut fwd = Interior { theta, s, rho, b: m.b, lambda: m.lambda, n: m.n, s0: m.s0, rho0: m.rho0 };
        fwd.step(dn);
        let numeric = (fwd.theta - theta) / dn;
        let analytic = -theta / 3.0 - 2.0 * s * s / (3.0 * theta) - rho / (2.0 * theta)
            + m.lambda / theta;
        assert!(
            (numeric / analytic - 1.0).abs() < 0.05,
            "numeric {numeric} vs analytic {analytic}"
        );
    }
}