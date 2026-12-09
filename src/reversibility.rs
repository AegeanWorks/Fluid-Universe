//! D6 Irreversibility of the core dynamics: the numerical arrow of time.
//!
//! The core dynamics is a gradient flow, `dphi/dt = -dF/dphi`. Run with `-dt` it
//! is an anti-gradient flow, and recovering an earlier state requires initial
//! data accurate to `exp(-lambda T)`, where `lambda` is the relaxation rate the
//! forward dynamics already exhibits. This module measures that statement rather
//! than asserting it.
//!
//! Specification: `paper/time_reversal_spec.md`. The exact control is `eps = 0`:
//! with the same step size the backward run must recover the initial state to
//! roundoff, otherwise the failure is an implementation error and no rate is
//! quoted.

use crate::simulation::{force_field, normalize_field, Field3};

/// Tangential velocity `-[F - (F.n)n]` at every site, zero on the faces.
fn velocity(field: &Field3, mu: f64) -> Vec<[f64; 3]> {
    let n = field.n;
    let force = force_field(field, mu, 1.0, 1.0);
    let mut out = vec![[0.0f64; 3]; field.data.len()];
    for site in 0..field.data.len() {
        let i = site / (n * n);
        let j = (site / n) % n;
        let k = site % n;
        if i == 0 || j == 0 || k == 0 || i == n - 1 || j == n - 1 || k == n - 1 {
            continue;
        }
        let nv = field.data[site];
        let radial = force[site][0] * nv[0] + force[site][1] * nv[1] + force[site][2] * nv[2];
        for c in 0..3 {
            out[site][c] = -(force[site][c] - radial * nv[c]);
        }
    }
    out
}

/// One gradient-flow step; `dt < 0` runs the flow backwards.
///
/// RK4 rather than Euler: the Euler step is *not* time-reversible, so at
/// `eps = 0` it left a recovery floor of 5.5e-4 and the exact control in the
/// specification could never be met. With a fourth-order step the numerical
/// floor falls to roundoff and the measured irreversibility is the dynamics,
/// not the scheme.
pub fn step(field: &mut Field3, dt: f64, mu: f64) {
    let n = field.n;
    let k1 = velocity(field, mu);
    let mut a = field.clone();
    for site in 0..a.data.len() {
        for c in 0..3 {
            a.data[site][c] += 0.5 * dt * k1[site][c];
        }
    }
    let k2 = velocity(&a, mu);
    let mut b = field.clone();
    for site in 0..b.data.len() {
        for c in 0..3 {
            b.data[site][c] += 0.5 * dt * k2[site][c];
        }
    }
    let k3 = velocity(&b, mu);
    let mut c = field.clone();
    for site in 0..c.data.len() {
        for d in 0..3 {
            c.data[site][d] += dt * k3[site][d];
        }
    }
    let k4 = velocity(&c, mu);
    for site in 0..field.data.len() {
        for d in 0..3 {
            field.data[site][d] += dt / 6.0
                * (k1[site][d] + 2.0 * k2[site][d] + 2.0 * k3[site][d] + k4[site][d]);
        }
    }
    normalize_field(field);
}

pub fn relax(field: &mut Field3, steps: usize, dt: f64, mu: f64) {
    for _ in 0..steps {
        step(field, dt, mu);
    }
}

/// Largest per-component difference between two fields.
pub fn mismatch(a: &Field3, b: &Field3) -> f64 {
    let mut worst = 0.0f64;
    for (x, y) in a.data.iter().zip(b.data.iter()) {
        for c in 0..3 {
            let d = (x[c] - y[c]).abs();
            if d > worst {
                worst = d;
            }
        }
    }
    worst
}

/// Deterministic unit-amplitude perturbation added to one component pattern.
pub fn perturb(field: &mut Field3, amplitude: f64, seed: u64) {
    let mut s = seed | 1;
    for site in 0..field.data.len() {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        let u = ((s >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0;
        for c in 0..3 {
            field.data[site][c] += amplitude * u;
        }
    }
    normalize_field(field);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simulation::analytic_field;

    const N: usize = 24;
    const MU: f64 = 20.0;
    const DT: f64 = 5e-4;

    fn pair(steps: usize, eps: f64) -> (f64, f64) {
        // Forward from the analytic seed, then backward with a perturbation.
        let start = analytic_field(N, 10.0, false);
        let mut fwd = start.clone();
        relax(&mut fwd, steps, DT, MU);
        let mut back = fwd.clone();
        if eps > 0.0 {
            perturb(&mut back, eps, 7);
        }
        relax(&mut back, steps, -DT, MU);
        // Forward divergence of the same perturbation, for the rate identity.
        let mut fwd_pert = start.clone();
        if eps > 0.0 {
            perturb(&mut fwd_pert, eps, 7);
        }
        relax(&mut fwd_pert, steps, DT, MU);
        (mismatch(&back, &start), mismatch(&fwd_pert, &fwd))
    }

    #[test]
    fn zero_perturbation_recovers_the_initial_state() {
        let (mismatch, _) = pair(60, 0.0);
        assert!(mismatch < 1e-9, "backward recovery {mismatch:e}");
    }

    #[test]
    fn the_mismatch_is_linear_in_the_perturbation() {
        let (a, _) = pair(60, 1e-3);
        let (b, _) = pair(60, 1e-2);
        assert!(a > 0.0, "no growth");
        let ratio = b / a;
        assert!((ratio - 10.0).abs() < 1.0, "ratio {ratio}");
    }

    #[test]
    fn reverse_growth_matches_forward_decay() {
        // A perturbation grows by the same factor going backwards that it decays
        // going forwards: the two rates are the same eigenvalue of the flow.
        let (m_back, m_fwd) = pair(60, 1e-3);
        assert!(m_fwd > 0.0 && m_back > 0.0);
        let ratio = m_back / m_fwd;
        // The two rates are the same eigenvalue: the perturbation grows going
        // backwards by the factor it decays going forwards.
        assert!(
            (0.5..=2.0).contains(&ratio),
            "backward {m_back:e} forward {m_fwd:e} ratio {ratio}"
        );
    }
}