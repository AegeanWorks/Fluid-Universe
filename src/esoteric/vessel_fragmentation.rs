//! ES-04 Vessel fragmentation (*shevirat ha-kelim*): breaking and repair.
//!
//! Source: Luria's breaking of the vessels and the subsequent *tikkun*, read as
//! a network that fragments under random failure and is then repaired.
//! Translation: an Erdos-Renyi network with mean degree `c`, edges removed at
//! random. The giant component fraction follows the analytic percolation law
//!   S = 1 - exp(-c(1-f) S),
//! and vanishes at `f_c = 1 - 1/c`. Repair re-adds the removed edges and must
//! restore `S`.
//!
//! Controls: the analytic `S(f)` and the reversibility of repair.
//! Falsifier: the measured `S` misses the analytic curve, or repair does not
//! restore the giant component.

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

pub struct Network {
    pub n: usize,
    pub edges: Vec<(usize, usize)>,
    pub alive: Vec<bool>,
}

impl Network {
    pub fn erdos(n: usize, mean_degree: f64, seed: u64) -> Self {
        let mut r = Rng::new(seed);
        let p = mean_degree / (n as f64 - 1.0);
        let mut edges = Vec::new();
        for a in 0..n {
            for b in (a + 1)..n {
                if r.unit() < p { edges.push((a, b)); }
            }
        }
        let alive = vec![true; edges.len()];
        Network { n, edges, alive }
    }

    /// Fraction of nodes in the largest component over the alive edges.
    pub fn giant_fraction(&self) -> f64 {
        let mut parent: Vec<usize> = (0..self.n).collect();
        fn find(p: &mut Vec<usize>, x: usize) -> usize {
            let mut r = x;
            while p[r] != r { r = p[r]; }
            let mut c = x;
            while p[c] != c { let n = p[c]; p[c] = r; c = n; }
            r
        }
        for (k, &(a, b)) in self.edges.iter().enumerate() {
            if !self.alive[k] { continue; }
            let ra = find(&mut parent, a);
            let rb = find(&mut parent, b);
            if ra != rb { parent[ra.max(rb)] = ra.min(rb); }
        }
        let mut size = vec![0usize; self.n];
        for v in 0..self.n {
            let r = find(&mut parent, v);
            size[r] += 1;
        }
        *size.iter().max().unwrap() as f64 / self.n as f64
    }

    pub fn remove(&mut self, k: usize) { self.alive[k] = false; }
    pub fn add(&mut self, k: usize) { self.alive[k] = true; }
}

/// Solve `S = 1 - exp(-c(1-f) S)` by fixed-point iteration.
pub fn analytic_giant(c: f64, f: f64) -> f64 {
    let lam = c * (1.0 - f);
    if lam <= 1.0 { return 0.0; }
    let mut s = 1.0 - 1.0 / lam;
    for _ in 0..200 {
        let next = 1.0 - (-lam * s).exp();
        if (next - s).abs() < 1e-12 { break; }
        s = next;
    }
    s
}

/// Scan the removal fraction and return (f, measured S, analytic S).
pub fn scan(n: usize, mean_degree: f64, steps: usize, seed: u64) -> Vec<(f64, f64, f64)> {
    let mut net = Network::erdos(n, mean_degree, seed);
    let total = net.edges.len();
    let mut r = Rng::new(seed.wrapping_add(999));
    let mut order: Vec<usize> = (0..total).collect();
    // Partial Fisher-Yates shuffle.
    for i in (1..total).rev() {
        let j = r.below(i + 1);
        order.swap(i, j);
    }
    let mut out = Vec::new();
    for s in 0..=steps {
        let frac = s as f64 / steps as f64;
        let target = (frac * total as f64).round() as usize;
        while order.len() > 0 && total - order.len() < target {
            let k = order.pop().unwrap();
            net.remove(k);
        }
        out.push((frac, net.giant_fraction(), analytic_giant(mean_degree, frac)));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn giant_component_follows_the_analytic_curve() {
        let pts = scan(4000, 4.0, 10, 20261209);
        for (f, measured, analytic) in pts {
            assert!(
                (measured - analytic).abs() < 0.06,
                "f={f} measured {measured} analytic {analytic}"
            );
        }
    }

    #[test]
    fn total_removal_fragments_everything() {
        let pts = scan(2000, 4.0, 10, 5);
        let (_, measured, _) = pts.last().unwrap();
        // Every node isolated: the largest component is a single node, 1/n.
        assert!(*measured <= 1.1 / 2000.0, "giant at full removal {measured}");
    }

    #[test]
    fn repair_restores_the_giant_component() {
        let mut net = Network::erdos(3000, 4.0, 99);
        let total = net.edges.len();
        let mut r = Rng::new(1234);
        let mut order: Vec<usize> = (0..total).collect();
        for i in (1..total).rev() {
            let j = r.below(i + 1);
            order.swap(i, j);
        }
        // 80% removal puts the remainder below the c=4 threshold (lam = 0.8).
        let cut = (total as f64 * 0.8) as usize;
        for k in order.iter().take(cut) { net.remove(*k); }
        let broken = net.giant_fraction();
        for k in order.iter().take(cut) { net.add(*k); }
        let repaired = net.giant_fraction();
        assert!(broken < 0.2, "not fragmented: {broken}");
        assert!(repaired > 0.9, "repair {repaired}");
    }
}