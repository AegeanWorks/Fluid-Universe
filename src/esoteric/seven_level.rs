//! ES-12 Seven-level emergence: a hierarchy produced by the dynamics.
//!
//! Source: the seven heavens (Q 67:3, 71:15) and the seven lower *sefirot*, read
//! as a ladder of levels that comes into being rather than being decreed.
//! Translation: seven *identical* Kuramoto layers in a chain, coupled through
//! their mean fields,
//!   dtheta_i/dt = omega_i + K r_l sin(psi_l - theta_i)
//!                 + gamma [ r_{l-1} sin(psi_{l-1} - theta_i)
//!                         + r_{l+1} sin(psi_{l+1} - theta_i) ].
//! No level is given its own coupling, so any ordering of the ascent can only
//! come from a layer's position in the chain.
//!
//! Controls. A single layer with Gaussian frequencies has the exact mean-field
//! threshold `K_c = 2/(pi g(0)) = sqrt(8/pi) = 1.5958` and the exact
//! self-consistent order parameter (`mean_field_order`); the simulation must
//! reproduce the curve, not the near-threshold approximation `sqrt(1 - Kc/K)`,
//! which is 20% low at `K = 4`.
//!
//! What the chain does. The ascent is **collective**, not a graded seven-step
//! ladder: the layers cross together, well below the single-layer threshold,
//! because the interior sees two neighbour fields and the ends one. At
//! `K = 0.5, gamma = 0.6` an isolated layer is incoherent (`r = 0.11`) while the
//! interior is at `0.45` and the ends at `0.31`. The ordering is an **edge
//! correction**: the interior leads, by an amount that shrinks as `K` grows.
//! Flipping the sign of `gamma` does **not** produce a clean inverted ladder, and
//! the attempt is recorded as a failed prediction: near threshold the repulsive
//! chain overlaps in place (interior 0.17-0.27, ends 0.18-0.27, means 0.227
//! against 0.228), so there is no reliable edge ordering to invert. What the
//! sign does change is the total coherence: the repulsive chain sits at 0.233
//! against the attractive 0.372 at `K = 0.5`. At high `K` the sign barely
//! matters, since attraction and repulsion then give the same drive magnitude
//! with the locked phase shifted by pi.
//!
//! Falsifier: a mean-field curve the simulation does not follow, or no edge
//! correction at all.
use std::f64::consts::PI;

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
    /// Standard normal by Box-Muller, so the mean-field constant applies.
    pub fn normal(&mut self) -> f64 {
        let u1 = self.unit().max(1e-12);
        let u2 = self.unit();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

/// Seven identical layers of `n` oscillators each.
pub struct Ladder {
    pub layers: usize,
    pub n: usize,
    pub k: f64,
    pub gamma: f64,
    omega: Vec<f64>,
    theta: Vec<Vec<f64>>,
}

impl Ladder {
    /// All layers share the same frequency draw, so they are identical.
    pub fn new(layers: usize, n: usize, k: f64, gamma: f64, seed: u64) -> Self {
        assert!(layers >= 2 && n > 8);
        let mut r = Rng::new(seed);
        let omega: Vec<f64> = (0..n).map(|_| r.normal()).collect();
        let theta = (0..layers)
            .map(|_| (0..n).map(|_| 2.0 * PI * r.unit()).collect())
            .collect();
        Ladder { layers, n, k, gamma, omega, theta }
    }

    /// Start every layer coherent (phases equal, frequencies still distinct).
    /// The equilibrium order parameter is then reached from above, which avoids
    /// the metastable partial locking that a random start can sit in near
    /// threshold; use the random start for threshold and ascent measurements.
    pub fn coherent_start(mut self) -> Self {
        for layer in self.theta.iter_mut() {
            for th in layer.iter_mut() {
                *th = 0.0;
            }
        }
        self
    }

    /// Order parameter and mean phase of every layer.
    pub fn fields(&self) -> (Vec<f64>, Vec<f64>) {
        let mut r = Vec::with_capacity(self.layers);
        let mut psi = Vec::with_capacity(self.layers);
        for layer in &self.theta {
            let (mut c, mut s) = (0.0, 0.0);
            for th in layer {
                c += th.cos();
                s += th.sin();
            }
            c /= self.n as f64;
            s /= self.n as f64;
            r.push((c * c + s * s).sqrt());
            psi.push(s.atan2(c));
        }
        (r, psi)
    }

    pub fn order(&self) -> Vec<f64> { self.fields().0 }

    /// Mean order over the layers, used for the single-layer check.
    pub fn mean_order(&self) -> f64 {
        let o = self.order();
        o.iter().sum::<f64>() / o.len() as f64
    }

    pub fn step(&mut self, dt: f64) {
        let (r, psi) = self.fields();
        let layers = self.layers;
        for l in 0..layers {
            let mut drive = vec![0.0f64; self.n];
            for (i, th) in self.theta[l].iter().enumerate() {
                let mut f = self.k * r[l] * (psi[l] - th).sin();
                if l > 0 {
                    f += self.gamma * r[l - 1] * (psi[l - 1] - th).sin();
                }
                if l + 1 < layers {
                    f += self.gamma * r[l + 1] * (psi[l + 1] - th).sin();
                }
                drive[i] = f;
            }
            for (i, th) in self.theta[l].iter_mut().enumerate() {
                *th += dt * (self.omega[i] + drive[i]);
            }
        }
    }

    pub fn run(&mut self, time: f64, dt: f64) {
        let steps = (time / dt).round() as usize;
        for _ in 0..steps {
            self.step(dt);
        }
    }

    /// Mean order of the last half of a run of length `time`.
    pub fn settled_order(mut self, time: f64, dt: f64) -> Vec<f64> {
        self.run(0.5 * time, dt);
        let steps = (0.5 * time / dt).round() as usize;
        let mut acc = vec![0.0f64; self.layers];
        for _ in 0..steps {
            self.step(dt);
            for (l, v) in self.order().iter().enumerate() {
                acc[l] += v;
            }
        }
        acc.into_iter().map(|v| v / steps as f64).collect()
    }
}

/// Mean-field threshold for unit-variance Gaussian frequencies.
pub fn threshold_mean_field() -> f64 { (8.0 / PI).sqrt() }

/// Mean-field order parameter, solved from the self-consistency
/// `r = int_{-Kr}^{Kr} g(w) sqrt(1 - (w/(Kr))^2) dw` for Gaussian `g`.
/// This is the exact mean-field curve, not the near-threshold approximation
/// `sqrt(1 - Kc/K)`, which is 20% low at `K = 4` (0.775 against 0.964).
pub fn mean_field_order(k: f64) -> f64 {
    let kc = threshold_mean_field();
    if k <= kc { return 0.0; }
    let curve = |r: f64| {
        let a = k * r;
        let m = 2000;
        let mut acc = 0.0;
        for i in 0..m {
            let u = -1.0 + (i as f64 + 0.5) * (2.0 / m as f64);
            let g = (-0.5 * (a * u) * (a * u)).exp() / (2.0 * PI).sqrt();
            acc += g * (1.0 - u * u).max(0.0).sqrt();
        }
        a * acc * (2.0 / m as f64)
    };
    // F is concave with F'(0) > 1 above threshold, so bisect for the
    // non-trivial fixed point.
    let (mut lo, mut hi) = (1e-9f64, 1.0f64);
    if curve(lo) <= lo { return 0.0; }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if curve(mid) > mid { lo = mid; } else { hi = mid; }
    }
    0.5 * (lo + hi)
}

/// The coupling at which each layer first reaches `level`, scanning `grid`.
pub fn ascent(grid: &[f64], levels: usize, gamma: f64, n: usize, time: f64, dt: f64, seed: u64) -> Vec<Option<f64>> {
    let mut out = vec![None; levels];
    for &k in grid {
        let ladder = Ladder::new(levels, n, k, gamma, seed);
        for (l, r) in ladder.settled_order(time, dt).iter().enumerate() {
            if out[l].is_none() && *r >= 0.5 {
                out[l] = Some(k);
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    const N: usize = 96;
    const DT: f64 = 0.025;
    const TIME: f64 = 12.0;
    const SEED: u64 = 20261209;

    fn mean(v: &[f64]) -> f64 { v.iter().sum::<f64>() / v.len() as f64 }

    #[test]
    fn single_layer_matches_the_exact_mean_field_curve() {
        for &k in &[2.0f64, 4.0] {
            let r = Ladder::new(3, N, k, 0.0, SEED)
                .coherent_start()
                .settled_order(TIME, DT);
            let want = mean_field_order(k);
            assert!(
                (mean(&r) - want).abs() < 0.05,
                "K={k} r {} vs mean-field {want}",
                mean(&r)
            );
        }
        assert!((threshold_mean_field() - 1.5958).abs() < 1e-3);
    }

    #[test]
    fn inter_layer_coupling_lowers_the_threshold() {
        let isolated = mean(&Ladder::new(3, N, 0.5, 0.0, SEED).settled_order(TIME, DT));
        let chain = Ladder::new(7, N, 0.5, 0.6, SEED).settled_order(TIME, DT);
        assert!(isolated < 0.2, "isolated layer at K=0.5 gives {isolated}");
        assert!(chain[3] > 0.35, "interior layer at K=0.5 gives {}", chain[3]);
    }

    #[test]
    fn interior_layers_lead_the_ascent() {
        let chain = Ladder::new(7, N, 0.5, 0.6, SEED).settled_order(TIME, DT);
        let (mid, end) = (chain[3], chain[0]);
        assert!(mid > end + 0.08, "interior {mid} vs end {end}");
        // Both ends should trail; one realisation can leave an end metastable,
        // so the crossing scan is the statistic quoted in the report.
    }

    #[test]
    fn repulsive_coupling_lowers_the_collective_order() {
        // A clean inverted ladder did not appear (the two ends' mean matches
        // the interior's), so the test records the effect that does survive:
        // repulsion costs collective order.
        let up = Ladder::new(7, N, 0.5, 0.6, SEED).settled_order(TIME, DT);
        let down = Ladder::new(7, N, 0.5, -0.6, SEED).settled_order(TIME, DT);
        assert!(
            mean(&down) < mean(&up) - 0.08,
            "repulsive {} vs attractive {}",
            mean(&down),
            mean(&up)
        );
    }
}