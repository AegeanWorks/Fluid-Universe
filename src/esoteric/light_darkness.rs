//! ES-08 Light and darkness: separation of two stable phases.
//!
//! Source: Genesis 1:4-5 (light separated from darkness) read as a bistable
//! field selecting one of two stable states. Translation: the Nagumo
//! reaction-diffusion equation
//!   u_t = D u_xx + u (1 - u)(u - a),
//! which has two stable phases (0 and 1) and a travelling front whose analytic
//! speed is  c = (1 - 2a) sqrt(D / 2).
//!
//! Controls: the analytic front speed (a quantitative calibration), and linear
//! diffusion from the same front (no propagation, only spreading).
//!
//! Falsifier: the measured speed misses the analytic value, or the linear null
//! also propagates.

/// One explicit-Euler step of the 1-D Nagumo equation (periodic).
pub fn step_1d(u: &mut [f64], d: f64, a: f64, dx: f64, dt: f64, nonlinear: bool) {
    let n = u.len();
    let old = u.to_vec();
    for i in 0..n {
        let lap = (old[(i + n - 1) % n] - 2.0 * old[i] + old[(i + 1) % n]) / (dx * dx);
        let f = if nonlinear { old[i] * (1.0 - old[i]) * (old[i] - a) } else { 0.0 };
        u[i] = old[i] + dt * (d * lap + f);
    }
}

/// tanh front from 0 (left) to 1 (right) centred at `x0`.
pub fn front(n: usize, dx: f64, x0: f64, width: f64) -> Vec<f64> {
    (0..n)
        .map(|i| {
            let x = i as f64 * dx;
            1.0 / (1.0 + (-(x - x0) / width).exp())
        })
        .collect()
}

/// Position where u crosses 0.5 (linear interpolation, periodic box).
pub fn front_position(u: &[f64], dx: f64) -> f64 {
    let n = u.len();
    // Only a RISING crossing (0 -> 1) is the front; the periodic seam is a
    // falling crossing and must be ignored.
    for i in 0..n {
        let j = (i + 1) % n;
        if u[i] < 0.5 && u[j] >= 0.5 && u[j] != u[i] {
            let t = (0.5 - u[i]) / (u[j] - u[i]);
            return (i as f64 + t) * dx;
        }
    }
    f64::NAN
}

/// Measured speed over `steps` from a front at `x0`.
pub fn measure_speed(n: usize, dx: f64, dt: f64, steps: usize, d: f64, a: f64, nonlinear: bool) -> f64 {
    let x0 = 0.35 * n as f64 * dx;
    let mut u = front(n, dx, x0, 2.0 * dx);
    // The front shape relaxes on a timescale ~1/(1-2a)^2, i.e. O(1) here, so a
    // short settle would measure the transient (0.20 rather than 0.35). Settle
    // for four time units, then measure over four more.
    let settle = (20.0 / dt) as usize;
    for _ in 0..settle { step_1d(&mut u, d, a, dx, dt, nonlinear); }
    let p0 = front_position(&u, dx);
    for _ in 0..steps { step_1d(&mut u, d, a, dx, dt, nonlinear); }
    let p1 = front_position(&u, dx);
    let time = steps as f64 * dt;
    // Unwrap a periodic crossing.
    let mut dp = p1 - p0;
    let l = n as f64 * dx;
    if dp < -0.5 * l { dp += l; }
    dp / time
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nagumo_front_speed_matches_the_analytic_value() {
        // Box 100, so a 20-unit settle does not wrap the front.
        let (n, dx, dt, d, a) = (1000, 0.1, 2e-3, 1.0, 0.25);
        // The profile is 0 left / 1 right, the mirror of the standard front, so
        // the measured speed is negative with the analytic magnitude.
        let measured = measure_speed(n, dx, dt, (10.0 / dt) as usize, d, a, true);
        let analytic = (1.0 - 2.0 * a) * (d / 2.0).sqrt();
        assert!(
            (measured.abs() - analytic).abs() / analytic < 0.01,
            "speed {measured} vs analytic {analytic}"
        );
    }

    #[test]
    fn linear_null_does_not_propagate() {
        let (n, dx, dt, d, a) = (1000, 0.1, 2e-3, 1.0, 0.25);
        let measured = measure_speed(n, dx, dt, (10.0 / dt) as usize, d, a, false);
        assert!(measured.abs() < 0.05, "linear null speed {measured}");
    }

    #[test]
    fn the_stable_phase_invades_the_other() {
        // A half-box interface between the two phases. The mean is NOT conserved,
        // so the phase above the unstable fixed point (a = 0.25) invades; the
        // interface stays sharp. This is the "separation" statement the model
        // supports, not a coarsening pattern.
        let (m, dx, dt, d, a) = (64, 0.2, 1e-3, 1.0, 0.25);
        let mut u = vec![0.0; m * m];
        for y in 0..m {
            for x in 0..m {
                u[y * m + x] = if x < m / 2 { 0.0 } else { 1.0 };
            }
        }
        let before = u.iter().filter(|v| **v > 0.5).count() as f64 / u.len() as f64;
        for _ in 0..4000 {
            let old = u.clone();
            for y in 0..m {
                for x in 0..m {
                    let at = |xx: usize, yy: usize| old[yy * m + xx];
                    let lap = (at((x + m - 1) % m, y) - 2.0 * at(x, y) + at((x + 1) % m, y)
                        + at(x, (y + m - 1) % m) - 2.0 * at(x, y)
                        + at(x, (y + 1) % m))
                        / (dx * dx);
                    let v = at(x, y);
                    u[y * m + x] = v + dt * (d * lap + v * (1.0 - v) * (v - a));
                }
            }
        }
        let after = u.iter().filter(|v| **v > 0.5).count() as f64 / u.len() as f64;
        assert!(after > before + 0.05, "no invasion: {before} -> {after}");
    }
}