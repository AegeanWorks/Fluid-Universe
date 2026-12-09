//! ES-02 Emanation cascade: a hierarchy of scales with an exact spectrum.
//!
//! Source: the sefirotic chain / emanation as successive levels from one
//! source. Translation: a binomial multiplicative cascade. Starting from unit
//! mass, each level splits every interval by fractions `p` and `1-p`; the
//! limiting measure has the exact multifractal spectrum
//!   tau(q) = -log2(p^q + (1-p)^q).
//! The simulation builds the cascade, measures `tau(q)` from the realized
//! masses by box counting, and compares with the closed form.
//!
//! Falsifier: the measured `tau(q)` misses the closed form, or the estimate is
//! not stable across box scales.

/// Deterministic xorshift64, for the noisy variant.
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

/// Leaf masses of the binomial cascade; `2^levels` values summing to 1.
/// `noise` perturbs each split fraction by (1 + noise * u), u in [-1, 1].
pub fn cascade(levels: usize, p: f64, noise: f64, seed: u64) -> Vec<f64> {
    let mut r = Rng::new(seed);
    let mut mass = vec![1.0f64];
    for _ in 0..levels {
        let mut next = Vec::with_capacity(mass.len() * 2);
        for &m in &mass {
            let mut pl = p;
            if noise > 0.0 {
                pl = (p * (1.0 + noise * (2.0 * r.unit() - 1.0))).clamp(0.02, 0.98);
            }
            next.push(m * pl);
            next.push(m * (1.0 - pl));
        }
        mass = next;
    }
    mass
}

/// Exact tau(q) for the deterministic binomial cascade.
pub fn tau_analytic(q: f64, p: f64) -> f64 {
    -(p.powf(q) + (1.0 - p).powf(q)).log2()
}

/// `tau(q)` measured by box counting at scale 2^-k from the finest masses.
pub fn tau_measured(mass: &[f64], q: f64, k: usize) -> f64 {
    let width = 1usize << k;
    let m = mass.len() / width;
    let mut z = 0.0;
    for b in 0..m {
        let s: f64 = mass[b * width..(b + 1) * width].iter().sum();
        z += s.powf(q);
    }
    -z.log2() / k as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn q_one_normalises() {
        let mass = cascade(12, 0.6, 0.0, 3);
        let t = tau_measured(&mass, 1.0, 6);
        assert!(t.abs() < 0.01, "tau(1) = {t}");
    }

    #[test]
    fn q_zero_gives_minus_one() {
        let mass = cascade(12, 0.6, 0.0, 3);
        let t = tau_measured(&mass, 0.0, 6);
        assert!((t + 1.0).abs() < 0.01, "tau(0) = {t}");
    }

    #[test]
    fn spectrum_matches_the_binomial_formula() {
        let mass = cascade(14, 0.6, 0.0, 5);
        for &q in &[-1.0_f64, 0.5, 1.5, 2.0, 3.0] {
            let measured = tau_measured(&mass, q, 7);
            let analytic = tau_analytic(q, 0.6);
            assert!(
                (measured - analytic).abs() < 0.02,
                "q={q} measured {measured} analytic {analytic}"
            );
        }
    }

    #[test]
    fn noise_keeps_the_spectrum_close() {
        let mass = cascade(14, 0.6, 0.05, 9);
        for &q in &[0.5_f64, 1.5, 2.0] {
            let measured = tau_measured(&mass, q, 7);
            let analytic = tau_analytic(q, 0.6);
            assert!(
                (measured - analytic).abs() < 0.15,
                "q={q} measured {measured} analytic {analytic}"
            );
        }
    }
}