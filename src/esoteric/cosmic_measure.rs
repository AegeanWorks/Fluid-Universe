//! ES-10 Cosmic measure (*mīzān*): a balance that fixes the distribution.
//!
//! Source: Qur'an 55:7-9 (the heaven raised and the balance imposed) read as a
//! variational principle. Translation: a one-dimensional log-gas in a harmonic
//! trap,
//!   E = sum_i x_i^2 / 2 - sum_{i<j} log|x_i - x_j|,
//! whose equilibrium density is the Wigner semicircle
//!   rho(x) = sqrt(2N - x^2) / (pi N),  |x| <= sqrt(2N),
//! with variance N/2 and support radius sqrt(2N). The control is quantitative:
//! if gradient descent does not produce the semicircle, the "balance" reading is
//! empty.
//!
//! Falsifier: variance far from N/2, or a density that depends on the seed.

/// Deterministic xorshift64.
pub struct Rng(u64);
impl Rng {
    pub fn new(seed: u64) -> Self { Rng(seed | 1) }
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    pub fn unit(&mut self) -> f64 { (self.next() >> 11) as f64 / (1u64 << 53) as f64 }
}

pub struct LogGas {
    pub x: Vec<f64>,
}

impl LogGas {
    /// Small deterministic spread around zero.
    pub fn new(n: usize, seed: u64) -> Self {
        let mut r = Rng::new(seed);
        let x = (0..n).map(|_| 2.0 * (r.unit() - 0.5)).collect();
        LogGas { x }
    }

    pub fn energy(&self) -> f64 {
        let n = self.x.len();
        let mut e = 0.0;
        for i in 0..n {
            e += 0.5 * self.x[i] * self.x[i];
            for j in (i + 1)..n {
                e -= (self.x[i] - self.x[j]).abs().max(1e-6).ln();
            }
        }
        e
    }

    /// One gradient-descent step with softening.
    pub fn step(&mut self, dt: f64) {
        let n = self.x.len();
        let old = self.x.clone();
        for i in 0..n {
            let mut g = old[i];
            for j in 0..n {
                if i == j { continue; }
                let d = old[i] - old[j];
                g -= 1.0 / (d + d.signum() * 1e-4);
            }
            self.x[i] = old[i] - dt * g;
        }
    }

    pub fn variance(&self) -> f64 {
        let n = self.x.len() as f64;
        let mean = self.x.iter().sum::<f64>() / n;
        self.x.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / n
    }

    pub fn max_abs(&self) -> f64 {
        self.x.iter().fold(0.0, |m, v| m.max(v.abs()))
    }
}

/// The analytic semicircle density at `x` for `n` particles.
pub fn semicircle(x: f64, n: f64) -> f64 {
    let r = (2.0 * n).sqrt();
    if x.abs() >= r { 0.0 } else { (r * r - x * x).sqrt() / (std::f64::consts::PI * n) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn variance_matches_the_semicircle() {
        let mut g = LogGas::new(400, 7);
        for _ in 0..20000 { g.step(2e-4); }
        let v = g.variance() / g.x.len() as f64;
        assert!((v - 0.5).abs() < 0.05, "variance/N = {v}");
    }

    #[test]
    fn support_radius_is_sqrt_2n() {
        let mut g = LogGas::new(400, 11);
        for _ in 0..20000 { g.step(2e-4); }
        let r = g.x.len() as f64 * 2.0;
        let measured = g.max_abs();
        assert!((measured / r.sqrt() - 1.0).abs() < 0.15, "max|x| {measured} vs {r:.1}");
    }

    #[test]
    fn density_follows_the_semicircle_midpoint() {
        let mut g = LogGas::new(400, 13);
        for _ in 0..20000 { g.step(2e-4); }
        // Compare the empirical density in the middle bin with the analytic value.
        let n = g.x.len() as f64;
        let w = 0.5;
        let mid = g.x.iter().filter(|v| v.abs() < w).count() as f64 / n / (2.0 * w);
        let analytic = semicircle(0.0, n);
        assert!((mid / analytic - 1.0).abs() < 0.2, "mid density {mid} vs {analytic}");
    }
}