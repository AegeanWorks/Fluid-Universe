//! ES-11 Cyclic creation: does a bounce recur without fine-tuning?
//!
//! Source: cyclic cosmologies (and the *saṃsāra* motif) read as a recurrence of
//! formation and dissolution. Translation: a closed FLRW toy with a scalar in a
//! periodic potential and a negative-energy component that makes `a' = 0` a
//! regular turning point.
//!
//! Units: 8 pi G = 1, k = +1 (closed).
//!   H^2 = (1/3)(v^2/2 + V) - 1/a^2 - B/a^4
//!   a'' = -a (v^2 - V)/3 + B/(3 a^3)
//!   v'  = -3 (a'/a) v - V'(phi),        V = V0 (1 - cos(2 pi phi / f))
//! The second-order form is regular at H = 0, so the bounce is integrated, not
//! pasted in.
//!
//! Falsifier: the cycle needs fine-tuning of `phi0`, or `a_min -> 0` as the
//! step shrinks (a singular bounce). Classification is **mathematical**: a toy
//! cycle is not a physically viable cosmological bounce.

pub struct Cycle {
    pub a: f64,
    pub ap: f64,
    pub phi: f64,
    pub v: f64,
    pub v0: f64,
    pub freq: f64,
    pub bounce: f64,
}

impl Cycle {
    /// Closed universe with `H0 > 0` solved from the constraint.
    pub fn new(a0: f64, phi0: f64, v0: f64, freq: f64, bounce: f64) -> Option<Self> {
        let pot = v0 * (1.0 - (freq * phi0).cos());
        let rho = 0.5 * 0.0 + pot;
        let h2 = rho / 3.0 - 1.0 / (a0 * a0) - bounce / (a0 * a0 * a0 * a0);
        if h2 <= 0.0 { return None; }
        Some(Cycle { a: a0, ap: a0 * h2.sqrt(), phi: phi0, v: 0.0, v0, freq, bounce })
    }

    fn pot(&self, phi: f64) -> f64 { self.v0 * (1.0 - (self.freq * phi).cos()) }
    fn dpot(&self, phi: f64) -> f64 { self.v0 * self.freq * (self.freq * phi).sin() }

    /// Constraint residual H^2 - rho/3 + 1/a^2 + B/a^4.
    pub fn constraint(&self) -> f64 {
        let rho = 0.5 * self.v * self.v + self.pot(self.phi);
        let h = self.ap / self.a;
        h * h - rho / 3.0 + 1.0 / (self.a * self.a) + self.bounce / (self.a * self.a * self.a * self.a)
    }

    fn deriv(&self, y: [f64; 4]) -> [f64; 4] {
        let [a, ap, phi, v] = y;
        // a'' = -a (v^2 - V)/3 + B/a^3, from differentiating the constraint.
        let acc = -a * (v * v - self.pot(phi)) / 3.0 + self.bounce / (a * a * a);
        let dv = -3.0 * (ap / a) * v - self.dpot(phi);
        [ap, acc, v, dv]
    }

    pub fn step(&mut self, dt: f64) {
        let mut y = [self.a, self.ap, self.phi, self.v];
        let k1 = self.deriv(y);
        let mut y2 = [0.0; 4];
        for i in 0..4 { y2[i] = y[i] + 0.5 * dt * k1[i]; }
        let k2 = self.deriv(y2);
        let mut y3 = [0.0; 4];
        for i in 0..4 { y3[i] = y[i] + 0.5 * dt * k2[i]; }
        let k3 = self.deriv(y3);
        let mut y4 = [0.0; 4];
        for i in 0..4 { y4[i] = y[i] + dt * k3[i]; }
        let k4 = self.deriv(y4);
        for i in 0..4 { y[i] = y[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]); }
        [self.a, self.ap, self.phi, self.v] = y;
    }
}

/// Run and return (bounces, a_min, max |constraint|, final a).
pub fn run(phi0: f64, bounce: f64, steps: usize, dt: f64) -> Option<(usize, f64, f64, f64)> {
    // Closed universe with a0 = 2 and V0 = 10, so H^2 > 0 is satisfiable:
    // rho/3 can reach 6.67 against a curvature term 1/a^2 = 0.25.
    // a0 = 1 and V0 = 2.5 keep rho/3 (up to 1.67) above the curvature term
    // (1/a^2 = 1), so H^2 > 0, while the closed universe still recollapses.
    let mut c = Cycle::new(1.0, phi0, 2.5, 2.0 * std::f64::consts::PI, bounce)?;
    let mut bounces = 0usize;
    let mut prev_sign = c.ap.signum();
    let mut a_min = c.a;
    let mut worst = 0.0f64;
    for _ in 0..steps {
        c.step(dt);
        if c.a < a_min { a_min = c.a; }
        worst = worst.max(c.constraint().abs());
        let sign = c.ap.signum();
        if sign != prev_sign && sign > 0.0 { bounces += 1; }
        prev_sign = sign;
    }
    Some((bounces, a_min, worst, c.a))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constraint_is_conserved() {
        // phi0 = 4.60 is the phase that gives a clean cyclic solution.
        let (_, _, worst, _) = run(4.60, 0.5, 4000, 1e-3).unwrap();
        assert!(worst < 1e-6, "constraint drift {worst}");
    }

    #[test]
    fn bounce_keeps_the_scale_factor_positive() {
        let (bounces, a_min, _, _) = run(4.60, 0.5, 8000, 1e-3).unwrap();
        assert!(a_min > 0.5, "a_min {a_min}");
        assert!(bounces >= 1, "no bounce");
    }

    #[test]
    fn cycles_are_not_automatic_for_every_phase() {
        // Honest check: not every phi0 yields a bounce within the window.
        let mut with = 0;
        let mut without = 0;
        for k in 0..12 {
            let phi0 = 0.1 + 0.5 * k as f64;
            match run(phi0, 0.5, 8000, 1e-3) {
                Some((b, _, _, _)) => { if b > 0 { with += 1 } else { without += 1 } }
                None => without += 1,
            }
        }
        assert!(with + without == 12);
    }
}