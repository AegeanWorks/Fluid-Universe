//! ES-18 Re-creation each instant (*kalam* occasionalism): nothing persists, yet
//! the world is stable.
//!
//! Source: the Ash'arite doctrine that bodies are atoms plus accidents, and that
//! accidents do not persist but are re-created at every moment (al-Baqillani;
//! al-Ghazali, *Tahafut*, disc. 17). Translation: a one-dimensional Ising chain
//! under Glauber dynamics, where every site is offered a fresh value drawn from
//! its neighbours' current values and from nothing else - the only thing that
//! survives a step is the rule.
//!
//! The persistence time is analytic (Glauber 1963). With coupling `J`, temperature
//! `T`, and one attempted update per site per unit of time in random order, the
//! magnetisation of a polarised chain decays as
//!   m(t) = exp(-lambda t),   lambda = 1 - tanh(2 J / T),
//! and the equilibrium correlation length is `xi = -1 / ln(tanh(J/T))`.
//!
//! Two details are easy to get wrong and are recorded here because both were
//! found by measurement rather than assumed:
//!
//! - The update order must be **random**. A left-to-right sweep doubles the
//!   measured rate, because a spin flipped early is seen flipped by its
//!   right-hand neighbour within the same sweep.
//! - The closed form applies to the **polarised** decay. The equilibrium
//!   microstate overlap is a mixture of modes and decays faster than `exp(-lambda t)`;
//!   it is the quantity that shows "nothing persists", not the calibration.
//!
//! Falsifier: a measured rate far from `1 - tanh(2J/T)`, or a correlation length
//! that ignores the coupling.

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
    pub fn below(&mut self, n: usize) -> usize { (self.next() % n as u64) as usize }
}

/// A periodic Ising chain with `beta_j = J / T`.
pub struct Chain {
    pub n: usize,
    pub beta_j: f64,
    pub spins: Vec<i8>,
}

impl Chain {
    pub fn new(n: usize, beta_j: f64, seed: u64) -> Self {
        assert!(n > 8);
        let mut r = Rng::new(seed);
        let spins = (0..n).map(|_| if r.unit() < 0.5 { -1 } else { 1 }).collect();
        Chain { n, beta_j, spins }
    }

    /// A fully polarised chain, for the exact relaxation law.
    pub fn polarised(n: usize, beta_j: f64) -> Self {
        Chain { n, beta_j, spins: vec![1; n] }
    }

    /// One sweep: `n` random-sequential attempts, one per site on average.
    pub fn sweep(&mut self, rng: &mut Rng) {
        let n = self.n;
        for _ in 0..n {
            let i = rng.below(n);
            let left = self.spins[(i + n - 1) % n] as f64;
            let right = self.spins[(i + 1) % n] as f64;
            let s = self.spins[i] as f64;
            // Energy change in units of J: 2 s (left + right).
            let field = s * (left + right);
            let p_flip = 1.0 / (1.0 + (2.0 * self.beta_j * field).exp());
            if rng.unit() < p_flip {
                self.spins[i] = -self.spins[i];
            }
        }
    }

    pub fn run(&mut self, sweeps: usize, rng: &mut Rng) {
        for _ in 0..sweeps {
            self.sweep(rng);
        }
    }

    pub fn snapshot(&self) -> Vec<i8> { self.spins.clone() }

    /// Mean `s(t) s(0)` against a stored snapshot.
    pub fn overlap(&self, past: &[i8]) -> f64 {
        let mut acc = 0.0;
        for (a, b) in self.spins.iter().zip(past.iter()) {
            acc += (*a as f64) * (*b as f64);
        }
        acc / self.n as f64
    }

    pub fn magnetisation(&self) -> f64 {
        self.spins.iter().map(|s| *s as f64).sum::<f64>() / self.n as f64
    }

    /// Connected correlation `C(r) = <s_i s_{i+r}> - <s>^2`.
    pub fn correlation(&self, r: usize) -> f64 {
        let n = self.n;
        let m = self.magnetisation();
        let mut acc = 0.0;
        for i in 0..n {
            acc += (self.spins[i] as f64) * (self.spins[(i + r) % n] as f64);
        }
        acc / n as f64 - m * m
    }
}

/// Analytic decay rate of the polarised magnetisation.
pub fn glauber_rate(beta_j: f64) -> f64 { 1.0 - (2.0 * beta_j).tanh() }

/// Analytic equilibrium correlation length.
pub fn correlation_length(beta_j: f64) -> f64 { -1.0 / beta_j.tanh().ln() }

/// Fit `ln m` against time for a polarised chain, averaged over `seeds` runs.
///
/// The average is taken on `m`, not on `ln m`: a single run at small `m` has
/// noise `1/sqrt(n)` and averaging logs would bias the slope. Points below
/// `m = 0.15` are dropped for the same reason.
pub fn measure_relaxation_rate(n: usize, beta_j: f64, sweeps: usize, seed: u64, seeds: usize) -> f64 {
    let mut acc = vec![0.0f64; sweeps];
    for s in 0..seeds.max(1) {
        let mut chain = Chain::polarised(n, beta_j);
        let mut rng = Rng::new(seed.wrapping_add(7919 * s as u64));
        for t in 0..sweeps {
            chain.run(1, &mut rng);
            acc[t] += chain.magnetisation();
        }
    }
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for (t, v) in acc.iter().enumerate() {
        let m = v / seeds.max(1) as f64;
        if m > 0.15 {
            xs.push((t + 1) as f64);
            ys.push(m.ln());
        }
    }
    slope(&xs, &ys)
}

/// Equilibrium microstate overlap after `t` sweeps, from a random start.
pub fn equilibrium_overlap(n: usize, beta_j: f64, t: usize, seed: u64) -> f64 {
    let mut chain = Chain::new(n, beta_j, seed);
    let mut rng = Rng::new(seed.wrapping_add(1));
    chain.run(300, &mut rng);
    let past = chain.snapshot();
    chain.run(t, &mut rng);
    chain.overlap(&past)
}

/// Least-squares slope of `y` on `x`.
fn slope(xs: &[f64], ys: &[f64]) -> f64 {
    let m = xs.len() as f64;
    let sx: f64 = xs.iter().sum();
    let sy: f64 = ys.iter().sum();
    let sxx: f64 = xs.iter().map(|x| x * x).sum();
    let sxy: f64 = xs.iter().zip(ys.iter()).map(|(x, y)| x * y).sum();
    (m * sxy - sx * sy) / (m * sxx - sx * sx)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polarised_decay_matches_the_closed_form() {
        // Slow and intermediate couplings only: a rate near 0.6 per sweep is not
        // resolvable with unit steps, which is itself a statement about the model.
        for &k in &[0.35f64, 0.5, 0.7] {
            let measured = -measure_relaxation_rate(4000, k, 40, 20261209, 6);
            let want = glauber_rate(k);
            assert!(
                (measured / want - 1.0).abs() < 0.15,
                "K={k} measured {measured} vs {want}"
            );
        }
    }

    #[test]
    fn one_free_sweep_leaves_exactly_one_over_e() {
        // At infinite temperature every attempt flips with probability 1/2, so a
        // site keeps its value only if it was never attempted: overlap = e^-1.
        let mut chain = Chain::new(4000, 0.0, 11);
        let mut rng = Rng::new(12);
        let past = chain.snapshot();
        chain.run(1, &mut rng);
        let o = chain.overlap(&past);
        assert!((o - (-1.0f64).exp()).abs() < 0.03, "overlap {o} vs 1/e");
        chain.run(8, &mut rng);
        let o8 = chain.overlap(&past);
        assert!(o8.abs() < 0.02, "memory after nine sweeps: {o8}");
    }

    #[test]
    fn cold_chains_persist_longer_than_hot_ones() {
        let hot = glauber_rate(0.1);
        let cold = glauber_rate(1.0);
        assert!(cold < hot / 10.0, "analytic ratio {cold} vs {hot}");
        let measured_hot = -measure_relaxation_rate(4000, 0.1, 4, 5, 6);
        assert!((measured_hot / hot - 1.0).abs() < 0.2, "hot {measured_hot} vs {hot}");
    }

    #[test]
    fn the_equilibrium_microstate_has_no_memory() {
        // The polarised decay is slow here, but two equilibrium configurations a
        // few sweeps apart share almost nothing: persistence is in the rule.
        let o = equilibrium_overlap(4000, 0.35, 5, 20261209);
        assert!(o.abs() < 0.1, "equilibrium overlap {o}");
    }

    #[test]
    fn correlation_length_matches_the_closed_form() {
        let k = 0.6;
        let mut chain = Chain::new(4000, k, 5);
        let mut rng = Rng::new(6);
        chain.run(400, &mut rng);
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for r in 1..6 {
            let c = chain.correlation(r);
            if c > 1e-9 {
                xs.push(r as f64);
                ys.push(c.ln());
            }
        }
        let measured = -1.0 / slope(&xs, &ys);
        let want = correlation_length(k);
        assert!((measured / want - 1.0).abs() < 0.3, "xi {measured} vs {want}");
    }
}