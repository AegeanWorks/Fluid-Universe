//! ES-09 Cosmic command: a generative rule with an exact conservation law.
//!
//! Source: *kun fa-yakun* (Q 36:82), the command that makes a thing, read as a
//! rule-based generative dynamics. Translation: elementary cellular automaton
//! rule 184 (the "traffic" rule), in which a particle moves one cell right when
//! the cell is empty. It conserves the particle number and has an exact
//! fundamental diagram: the steady current is `J(rho) = min(rho, 1 - rho)`.
//!
//! The control is exact, so a failure is diagnostic: if the measured current
//! misses min(rho, 1-rho), the rule has been mis-implemented, not "interpreted".
//!
//! Falsifier: current missing the analytic curve, or particle number not
//! conserved.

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

/// Random binary state with the given density.
///
/// The count is binomial, so the *realised* density differs from the nominal
/// one by O(1/sqrt(n)); since the current is `min(rho, 1-rho)` of the realised
/// density, that fluctuation appears directly as a false current error (at
/// N = 8192 it is up to 64/8192 = 0.0078). Use `initial_exact` for measurements.
pub fn initial(n: usize, density: f64, seed: u64) -> Vec<u8> {
    let mut r = Rng::new(seed);
    (0..n).map(|_| if r.unit() < density { 1 } else { 0 }).collect()
}

/// Random binary state with **exactly** `round(density * n)` particles.
pub fn initial_exact(n: usize, density: f64, seed: u64) -> Vec<u8> {
    let mut r = Rng::new(seed);
    let m = (density * n as f64).round() as usize;
    let mut idx: Vec<usize> = (0..n).collect();
    let mut cells = vec![0u8; n];
    for i in 0..m.min(n) {
        let j = i + r.below(n - i);
        idx.swap(i, j);
        cells[idx[i]] = 1;
    }
    cells
}

/// One rule-184 step; returns the number of moves (the current per step).
pub fn step(cells: &mut [u8]) -> usize {
    let n = cells.len();
    let old = cells.to_vec();
    let mut moved = 0;
    for i in 0..n {
        let next = (i + 1) % n;
        if old[i] == 1 && old[next] == 0 {
            cells[i] = 0;
            cells[next] = 1;
            moved += 1;
        }
    }
    moved
}

/// Steady-state current at the given density.
pub fn steady_current(n: usize, density: f64, steps: usize, seed: u64) -> f64 {
    let mut cells = initial_exact(n, density, seed);
    // Relax, then average the current.
    for _ in 0..steps / 2 { step(&mut cells); }
    let mut total = 0.0;
    let measure = (steps / 2).max(1);
    for _ in 0..measure {
        total += step(&mut cells) as f64;
    }
    total / (measure as f64 * n as f64)
}

/// Analytic current.
pub fn analytic_current(density: f64) -> f64 { density.min(1.0 - density) }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn particle_number_is_conserved() {
        let mut cells = initial(500, 0.37, 7);
        let before = cells.iter().filter(|c| **c == 1).count();
        for _ in 0..300 { step(&mut cells); }
        let after = cells.iter().filter(|c| **c == 1).count();
        assert_eq!(before, after);
    }

    #[test]
    fn current_matches_the_fundamental_diagram() {
        for &rho in &[0.2_f64, 0.4, 0.6, 0.8] {
            let measured = steady_current(2000, rho, 1000, 20261209);
            let analytic = analytic_current(rho);
            assert!(
                (measured - analytic).abs() < 0.03,
                "rho={rho} measured {measured} analytic {analytic}"
            );
        }
    }

    #[test]
    fn current_is_symmetric_about_one_half() {
        let a = steady_current(2000, 0.3, 1000, 11);
        let b = steady_current(2000, 0.7, 1000, 12);
        assert!((a - b).abs() < 0.02, "J(0.3) {a} vs J(0.7) {b}");
    }
}