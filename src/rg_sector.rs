//! Truncated one-loop running of the circulant phase and ratio.
//!
//! The SU(3)-symmetric construction fixes |c|/a=1/sqrt(2) at a high scale. This
//! module asks whether the RG supplies the second parameter-free number, delta,
//! by driving a symmetric high-scale phase to the empirically preferred 2/9.
//! This illustrative model omits bottom, lighter quark and lepton mixing
//! effects, uses unnormalized hypercharge and clips nonpositive seed roots.
//! Requested seed phases can therefore differ from the actual initial phases.

use crate::Check;
use std::f64::consts::PI;

type State = [f64; 7]; // y_e, y_mu, y_tau, y_t, g1, g2, g3

const C: f64 = 1.0 / (16.0 * PI * PI);

fn deriv(s: &State) -> State {
    let [ye, ymu, ytau, yt, g1, g2, g3] = s;
    let t = 3.0 * yt * yt + ye * ye + ymu * ymu + ytau * ytau;
    let common = t - 2.25 * g2 * g2 - 3.75 * g1 * g1;
    [
        C * ye * (1.5 * ye * ye + common),
        C * ymu * (1.5 * ymu * ymu + common),
        C * ytau * (1.5 * ytau * ytau + common),
        C * yt * (1.5 * yt * yt + t - 8.0 * g3 * g3
                  - 17.0 / 12.0 * g1 * g1 - 2.25 * g2 * g2),
        C * (41.0 / 6.0) * g1 * g1 * g1,
        C * (-19.0 / 6.0) * g2 * g2 * g2,
        C * (-7.0) * g3 * g3 * g3,
    ]
}

fn advance(s: &State, step: f64) -> State {
    let shifted = |k: &State, factor: f64| -> State {
        let mut out = *s;
        for i in 0..7 {
            out[i] += factor * step * k[i];
        }
        out
    };
    let k1 = deriv(s);
    let k2 = deriv(&shifted(&k1, 0.5));
    let k3 = deriv(&shifted(&k2, 0.5));
    let k4 = deriv(&shifted(&k3, 1.0));
    let mut out = *s;
    for i in 0..7 {
        out[i] += step / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    out
}

/// Construct the seed and report whether a signed root was clipped.
pub fn initial_state(delta0: f64, ratio: f64) -> (State, bool) {
    let roots = [0usize, 1, 2].map(|k| 1.0 + 2.0 * ratio * (delta0 + 2.0 * PI * k as f64 / 3.0).cos());
    let clipped = roots.iter().any(|&root| root < 1e-6);
    let squared = roots.map(|v| v.max(1e-6) * v.max(1e-6));
    let scale = 2.7770900226649226e-6 / squared[0];
    ([squared[0] * scale, squared[1] * scale, squared[2] * scale,
        0.90, 0.50, 0.50, 0.40], clipped)
}

/// Run the truncated system from 10^16 GeV down to M_Z using fixed-step RK4.
pub fn run_high_to_mz(delta0: f64, ratio: f64) -> State {
    let (mut state, _) = initial_state(delta0, ratio);
    let steps = 2000usize;
    let step = (91.1876_f64.ln() - 1e16_f64.ln()) / steps as f64;
    for _ in 0..steps {
        state = advance(&state, step);
    }
    state
}

/// Signed shortest angular displacement from `from` to `to`.
pub fn phase_difference(from: f64, to: f64) -> f64 {
    (to - from + PI).rem_euclid(2.0 * PI) - PI
}

/// Circulant phase of the three Yukawa square roots, wrapped to [0, 2pi).
pub fn phase(state: &State) -> f64 {
    let x = [state[0].sqrt(), state[1].sqrt(), state[2].sqrt()];
    let mut re = 0.0;
    let mut im = 0.0;
    for k in 0..3 {
        let angle = -2.0 * PI * k as f64 / 3.0;
        re += x[k] * angle.cos();
        im += x[k] * angle.sin();
    }
    let angle = im.atan2(re).rem_euclid(2.0 * PI);
    if angle > 2.0 * PI - 1e-12 { 0.0 } else { angle }
}

/// Effective ratio |c|/a recovered from the running Yukawas.
pub fn effective_ratio(state: &State) -> f64 {
    let x = [state[0].sqrt(), state[1].sqrt(), state[2].sqrt()];
    let mean = (x[0] + x[1] + x[2]) / 3.0;
    let mut re = 0.0;
    let mut im = 0.0;
    for k in 0..3 {
        let angle = -2.0 * PI * k as f64 / 3.0;
        re += x[k] * angle.cos();
        im += x[k] * angle.sin();
    }
    ((re * re + im * im).sqrt() / 3.0 / mean).abs()
}

pub fn checks() -> Vec<Check> {
    let r = 2.0_f64.powf(-0.5);
    let (seed, clipped) = initial_state(2.0 / 9.0, r);
    let state = run_high_to_mz(2.0 / 9.0, r);
    vec![
        Check::new("rg.delta_at_mz", phase(&state), "MZ phase for delta0=2/9 at 1e16 GeV"),
        Check::new("rg.ratio_at_mz", effective_ratio(&state), "|c|/a at MZ"),
        Check::new("rg.delta_drift", phase_difference(phase(&seed), phase(&state)).abs(),
                   "absolute phase change from actual seed; truncated model"),
        Check::new("rg.seed_clipped", if clipped { 1.0 } else { 0.0 },
                   "whether any requested seed root was clipped"),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::approx;

    #[test]
    fn gauge_only_step_matches_exact_one_loop_solution() {
        let mut state = [0.0; 7];
        state[4] = 0.36;
        let step = 10.0;
        let exact = state[4] / (1.0 - 2.0*(41.0/6.0)*C*state[4]*state[4]*step).sqrt();
        assert!((advance(&state, step)[4] - exact).abs() < 5e-8);
    }

    #[test]
    fn truncated_yukawa_trace_has_color_factor() {
        let state = [1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0];
        let beta = deriv(&state);
        assert!((beta[0]/C - 5.5).abs() < 1e-12);
        assert!((beta[3]/C - 5.5).abs() < 1e-12);
    }

    #[test]
    fn symmetric_phase_is_nearly_running_invariant() {
        let state = run_high_to_mz(2.0 / 9.0, 2.0_f64.powf(-0.5));
        assert!((phase(&state) - 2.0 / 9.0).abs() < 1e-8, "phase = {}", phase(&state));
    }

    #[test]
    fn ratio_stays_near_the_symmetric_value() {
        let state = run_high_to_mz(0.1, 2.0_f64.powf(-0.5));
        let ratio = effective_ratio(&state);
        assert!((ratio - 2.0_f64.powf(-0.5)).abs() < 1e-3, "ratio = {ratio}");
        assert!(ratio.is_finite() && ratio > 0.0);
    }

    #[test]
    fn no_phase_attractor_at_small_delta() {
        for delta in [0.05_f64, 0.1, 2.0 / 9.0] {
            let state = run_high_to_mz(delta, 2.0_f64.powf(-0.5));
            assert!(approx(phase(&state), delta, 1e-7));
        }
    }

    #[test]
    fn clipped_seed_shift_is_not_rg_drift() {
        let (seed, clipped) = initial_state(0.4, 2.0_f64.powf(-0.5));
        assert!(clipped);
        let state = run_high_to_mz(0.4, 2.0_f64.powf(-0.5));
        assert!((phase(&state) - 0.4).abs() > 1e-3);
        assert!(phase_difference(0.4, phase(&seed)).abs() > 1e-3);
        assert!(phase_difference(phase(&seed), phase(&state)).abs() < 1e-5);
    }
}
