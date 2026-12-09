//! ES-01 Primordial potential: can a dimension emerge without assuming a space?
//!
//! Source: *Ein Sof* (the unbounded, undetermined source) read as a state space
//! with no metric. Translation: a finite graph with no embedding, a scalar per
//! node, and the quadratic action `E = sum_{(u,v)} (x_u - x_v)^2 = x^T L x`.
//! The only "geometry" is the graph Laplacian; the emergent dimension is the
//! **spectral dimension** from the heat kernel
//!   `P(s) = sum_k exp(-lambda_k s)`,  `d_s = -2 d log P / d log s`.
//!
//! Controls: a 1-D ring (d_s = 1), a 2-D torus (d_s = 2) and an Erdos-Renyi
//! graph. If the estimator does not recover 1 and 2 on the lattices, it cannot
//! be trusted on the relational graph.
//!
//! Falsifier: no plateau in `d_s`, or a plateau that does not match the lattice
//! values.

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

/// Undirected graph as adjacency lists (simple, no self-loops).
pub struct Graph {
    pub n: usize,
    pub adj: Vec<Vec<usize>>,
}

impl Graph {
    fn add(&mut self, a: usize, b: usize) {
        if a != b && !self.adj[a].contains(&b) {
            self.adj[a].push(b);
            self.adj[b].push(a);
        }
    }

    /// 1-D periodic ring.
    pub fn ring(n: usize) -> Self {
        let mut g = Graph { n, adj: vec![Vec::new(); n] };
        for v in 0..n { g.add(v, (v + 1) % n); }
        g
    }

    /// 2-D periodic torus, side = sqrt(n).
    pub fn torus(n: usize) -> Self {
        let side = (n as f64).sqrt() as usize;
        assert_eq!(side * side, n, "torus needs a square n");
        let mut g = Graph { n, adj: vec![Vec::new(); n] };
        for y in 0..side {
            for x in 0..side {
                let v = y * side + x;
                g.add(v, y * side + (x + 1) % side);
                g.add(v, ((y + 1) % side) * side + x);
            }
        }
        g
    }

    /// Erdos-Renyi with edge probability p.
    pub fn erdos(n: usize, p: f64, seed: u64) -> Self {
        let mut g = Graph { n, adj: vec![Vec::new(); n] };
        let mut rng = Rng::new(seed);
        for a in 0..n {
            for b in (a + 1)..n {
                if rng.unit() < p { g.add(a, b); }
            }
        }
        g
    }

    /// Graph Laplacian as a dense symmetric matrix.
    pub fn laplacian(&self) -> Vec<Vec<f64>> {
        let n = self.n;
        let mut l = vec![vec![0.0; n]; n];
        for v in 0..n {
            l[v][v] = self.adj[v].len() as f64;
            for &u in &self.adj[v] { l[v][u] = -1.0; }
        }
        l
    }
}

/// Cyclic Jacobi eigenvalues of a symmetric matrix.
pub fn eigenvalues(mut a: Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    for _ in 0..60 {
        let mut off = 0.0;
        for i in 0..n {
            for j in (i + 1)..n { off += a[i][j] * a[i][j]; }
        }
        if off < 1e-22 { break; }
        for p in 0..n {
            for q in (p + 1)..n {
                if a[p][q].abs() < 1e-15 { continue; }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    (0..n).map(|i| a[i][i]).collect()
}

/// `d_s = -2 d log P / d log s` at each `s`, from the Laplacian spectrum.
pub fn spectral_dimension(evals: &[f64], s_values: &[f64]) -> Vec<f64> {
    let p = |s: f64| evals.iter().map(|l| (-l * s).exp()).sum::<f64>() / evals.len() as f64;
    let mut out = Vec::with_capacity(s_values.len());
    for &s in s_values {
        let h = s * 1e-3;
        let dlnp = (p(s + h).ln() - p((s - h).max(1e-9)).ln()) / (2.0 * h);
        out.push(-2.0 * s * dlnp);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ring_has_spectral_dimension_one() {
        let g = Graph::ring(128);
        let ev = eigenvalues(g.laplacian());
        let s = vec![20.0];
        let d = spectral_dimension(&ev, &s)[0];
        assert!((d - 1.0).abs() < 0.2, "ring d_s = {d}");
    }

    #[test]
    fn torus_has_spectral_dimension_two() {
        let g = Graph::torus(256);
        let ev = eigenvalues(g.laplacian());
        let s = vec![8.0];
        let d = spectral_dimension(&ev, &s)[0];
        assert!((d - 2.0).abs() < 0.35, "torus d_s = {d}");
    }

    #[test]
    fn erdos_graph_differs_from_a_lattice() {
        let ev = eigenvalues(Graph::erdos(256, 0.05, 7).laplacian());
        let d = spectral_dimension(&ev, &[4.0])[0];
        assert!(d > 2.6 || d < 1.4, "ER d_s = {d} looks lattice-like");
    }
}