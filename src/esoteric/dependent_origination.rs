//! ES-05 Dependent origination: can entities persist when only relations exist?
//!
//! Source: *pratītyasamutpāda* (SN 12; Nāgārjuna, *MMK* 26): things have no
//! independent essence; they are patterns of dependence. Translation: the graph
//! is primary and a node has no property except its incident edges.
//!
//! An "entity" here is a **community** found by label propagation, not a
//! connected component: in a dense rewiring graph the giant component keeps a
//! stable node set while its internal structure churns, so components are the
//! wrong observable. A community persists when its Jaccard overlap with a
//! community in the previous sample is at least 0.5; its age is the number of
//! consecutive samples in which it persists.
//!
//! Dynamics: pick a node, drop one of its edges, add an edge to a partner
//! chosen by preferential attachment (tournament of three). Nulls: `static`
//! (no rewiring), `random` (uniform partner) and `swap` (degree-preserving
//! edge swap). The model is only interesting if communities persist longer than
//! under random rewiring and less trivially than in a static graph.
//!
//! Falsifier: model persistence indistinguishable from `random`, or ages set
//! entirely by the observation window.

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
    pub fn below(&mut self, n: usize) -> usize { (self.next() % n as u64) as usize }
}

#[derive(Clone, Copy, PartialEq)]
pub enum Mode { Static, Random, Preferential, Swap }

pub struct Relational {
    pub n: usize,
    pub adj: Vec<Vec<usize>>,
    pub rng: Rng,
}

impl Relational {
    /// Ring lattice of degree 4, so the initial state is connected but local.
    pub fn new(n: usize, seed: u64) -> Self {
        let mut adj = vec![Vec::new(); n];
        for v in 0..n {
            for d in [-1i64, -2, 1, 2] {
                let u = ((v as i64 + d).rem_euclid(n as i64)) as usize;
                if u != v && !adj[v].contains(&u) {
                    adj[v].push(u);
                    adj[u].push(v);
                }
            }
        }
        Relational { n, adj, rng: Rng::new(seed) }
    }

    fn add(&mut self, a: usize, b: usize) {
        if a != b && !self.adj[a].contains(&b) {
            self.adj[a].push(b);
            self.adj[b].push(a);
        }
    }

    fn remove(&mut self, a: usize, b: usize) {
        self.adj[a].retain(|x| *x != b);
        self.adj[b].retain(|x| *x != a);
    }

    pub fn step(&mut self, mode: Mode) {
        let n = self.n;
        match mode {
            Mode::Static => {}
            Mode::Swap => {
                // Degree-preserving swap; abort unless both new edges are free,
                // otherwise the degrees would silently change.
                let a = self.rng.below(n);
                if self.adj[a].is_empty() { return; }
                let b = self.adj[a][self.rng.below(self.adj[a].len())];
                let c = self.rng.below(n);
                if c == a || c == b || self.adj[c].is_empty() { return; }
                let d = self.adj[c][self.rng.below(self.adj[c].len())];
                if d == a || d == b || d == c { return; }
                if self.adj[a].contains(&d) || self.adj[c].contains(&b) { return; }
                self.remove(a, b);
                self.remove(c, d);
                self.add(a, d);
                self.add(c, b);
            }
            _ => {
                let v = self.rng.below(n);
                if !self.adj[v].is_empty() {
                    let u = self.adj[v][self.rng.below(self.adj[v].len())];
                    self.remove(v, u);
                }
                let u = if mode == Mode::Random {
                    self.rng.below(n)
                } else {
                    let mut best = self.rng.below(n);
                    for _ in 0..2 {
                        let c = self.rng.below(n);
                        if self.adj[c].len() > self.adj[best].len() { best = c; }
                    }
                    best
                };
                self.add(v, u);
            }
        }
    }

    /// Label propagation: each node adopts the most frequent neighbour label.
    pub fn communities(&self, iterations: usize) -> Vec<usize> {
        let n = self.n;
        let mut label: Vec<usize> = (0..n).collect();
        for _ in 0..iterations {
            let mut changed = false;
            let mut next = label.clone();
            for v in 0..n {
                if self.adj[v].is_empty() { continue; }
                let mut counts: Vec<(usize, usize)> = Vec::new();
                for &u in &self.adj[v] {
                    let l = label[u];
                    match counts.iter_mut().find(|(x, _)| *x == l) {
                        Some((_, c)) => *c += 1,
                        None => counts.push((l, 1)),
                    }
                }
                counts.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
                if counts[0].0 != label[v] {
                    next[v] = counts[0].0;
                    changed = true;
                }
            }
            label = next;
            if !changed { break; }
        }
        label
    }
}

/// Communities as sorted node lists.
pub fn partition(labels: &[usize]) -> Vec<Vec<usize>> {
    let mut map: Vec<Vec<usize>> = Vec::new();
    for (v, &l) in labels.iter().enumerate() {
        if l >= map.len() { map.resize(l + 1, Vec::new()); }
        map[l].push(v);
    }
    map.retain(|c| c.len() >= 3);
    for c in map.iter_mut() { c.sort_unstable(); }
    map
}

fn jaccard(a: &[usize], b: &[usize]) -> f64 {
    let (mut i, mut j, mut inter) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        if a[i] == b[j] { inter += 1; i += 1; j += 1; }
        else if a[i] < b[j] { i += 1; } else { j += 1; }
    }
    inter as f64 / (a.len() + b.len() - inter) as f64
}

/// Community ages over `steps`, sampled every `sample` steps.
pub fn community_ages(n: usize, steps: usize, sample: usize, mode: Mode, seed: u64) -> Vec<usize> {
    let mut g = Relational::new(n, seed);
    let mut prev = partition(&g.communities(10));
    let mut prev_age = vec![1usize; prev.len()];
    for step in 0..steps {
        g.step(mode);
        if (step + 1) % sample == 0 {
            let cur = partition(&g.communities(10));
            let mut age = vec![1usize; cur.len()];
            for (ci, c) in cur.iter().enumerate() {
                let mut best = (0.0, None);
                for (pi, p) in prev.iter().enumerate() {
                    let j = jaccard(c, p);
                    if j > best.0 { best = (j, Some(pi)); }
                }
                if best.0 >= 0.5 {
                    if let Some(pi) = best.1 { age[ci] = prev_age[pi] + 1; }
                }
            }
            prev = cur;
            prev_age = age;
        }
    }
    prev_age
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mean(v: &[usize]) -> f64 {
        if v.is_empty() { return 0.0; }
        v.iter().sum::<usize>() as f64 / v.len() as f64
    }

    #[test]
    fn static_graph_has_permanent_communities() {
        let a = community_ages(128, 400, 20, Mode::Static, 1);
        assert!(mean(&a) >= 18.0, "static mean age {}", mean(&a));
    }

    #[test]
    fn random_rewiring_churns_communities() {
        let a = community_ages(128, 400, 20, Mode::Random, 2);
        assert!(mean(&a) <= 8.0, "random mean age {}", mean(&a));
    }

    #[test]
    fn preferential_rewiring_persists_longer_than_random() {
        // The effect needs a large enough graph: at N=128/800 steps the sample
        // is too small and the ordering is noise (the example reports the size
        // dependence).
        let a = community_ages(512, 4000, 20, Mode::Random, 3);
        let b = community_ages(512, 4000, 20, Mode::Preferential, 3);
        assert!(mean(&b) > mean(&a), "model {} vs random {}", mean(&b), mean(&a));
    }


    #[test]
    fn degree_sequence_is_preserved_by_swap() {
        let mut g = Relational::new(64, 4);
        let before: Vec<usize> = g.adj.iter().map(|v| v.len()).collect();
        for _ in 0..500 { g.step(Mode::Swap); }
        let after: Vec<usize> = g.adj.iter().map(|v| v.len()).collect();
        assert_eq!(before, after);
    }
}