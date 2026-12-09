//! D4 Analog gravity: the acoustic metric of a moving medium.
//!
//! A medium with background flow `v(x)` and wave speed `c_s` gives small
//! perturbations a propagation governed by Unruh's acoustic metric
//!   ds^2 = -(c_s^2 - v^2) dt^2 - 2 v dx dt + dx^2.
//! The physical content is the dispersion: for a plane wave the linearised
//! equation `(d_t + v d_x)^2 phi = c_s^2 d_xx phi` gives
//!   omega = v k + / - c_s k,
//! so a right-moving packet travels at `v + c_s` and a left-moving one at
//! `v - c_s`. Where `|v|` reaches `c_s` the counter-propagating mode has zero
//! group velocity: that is the horizon.
//!
//! This is a statement about an effective metric for perturbations, not about
//! the origin of gravity: there is no back-reaction, and `c_s` is a medium
//! parameter. The specification is `paper/analog_gravity_spec.md`.

use crate::fft::fft1d;
use std::f64::consts::PI;

/// A one-dimensional medium with a prescribed flow.
pub struct Medium {
    pub n: usize,
    pub length: f64,
    pub c_s: f64,
    pub v: Vec<f64>,
    pub dv: Vec<f64>,
}

/// The perturbation: `phi` and its time derivative.
pub struct Field1 {
    pub phi: Vec<f64>,
    pub psi: Vec<f64>,
}

fn wavenumbers(n: usize, length: f64) -> Vec<f64> {
    (0..n)
        .map(|m| {
            let s = if m <= n / 2 { m as f64 } else { m as f64 - n as f64 };
            2.0 * PI * s / length
        })
        .collect()
}

impl Medium {
    pub fn uniform(n: usize, length: f64, c_s: f64, v: f64) -> Self {
        Medium { n, length, c_s, v: vec![v; n], dv: vec![0.0; n] }
    }

    /// A smooth ramp from `v_left` to `v_right` centred at `x0`.
    pub fn ramp(n: usize, length: f64, c_s: f64, v_left: f64, v_right: f64, width: f64, x0: f64) -> Self {
        let dx = length / n as f64;
        let mut v = Vec::with_capacity(n);
        let mut dv = Vec::with_capacity(n);
        for i in 0..n {
            let x = i as f64 * dx;
            let t = ((x - x0) / width).tanh();
            v.push(0.5 * (v_left + v_right) + 0.5 * (v_right - v_left) * t);
            // d/dx of the ramp.
            let sech2 = 1.0 - t * t;
            dv.push(0.5 * (v_right - v_left) * sech2 / width);
        }
        Medium { n, length, c_s, v, dv }
    }

    /// Acoustic metric `(g_tt, g_tx, g_xx)` at site `i`.
    pub fn metric(&self, i: usize) -> [f64; 3] {
        let v = self.v[i];
        [-(self.c_s * self.c_s - v * v), -v, 1.0]
    }

    fn spectral_d(&self, f: &[f64]) -> Vec<f64> {
        let n = self.n;
        let k = wavenumbers(n, self.length);
        let mut re = f.to_vec();
        let mut im = vec![0.0; n];
        fft1d(&mut re, &mut im, false);
        for m in 0..n {
            let (r, i) = (re[m], im[m]);
            re[m] = -i * k[m];
            im[m] = r * k[m];
        }
        fft1d(&mut re, &mut im, true);
        re
    }

    fn spectral_d2(&self, f: &[f64]) -> Vec<f64> {
        let d = self.spectral_d(f);
        self.spectral_d(&d)
    }

    /// Right-hand side of the linearised system.
    fn rhs(&self, phi: &[f64], psi: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let n = self.n;
        let dphi = self.spectral_d(phi);
        let dpsi = self.spectral_d(psi);
        let d2phi = self.spectral_d2(phi);
        let mut out_phi = vec![0.0; n];
        let mut out_psi = vec![0.0; n];
        for i in 0..n {
            let v = self.v[i];
            let dv = self.dv[i];
            out_phi[i] = psi[i];
            out_psi[i] = (self.c_s * self.c_s - v * v) * d2phi[i]
                - 2.0 * v * dpsi[i]
                - v * dv * dphi[i]
                - dv * psi[i];
        }
        (out_phi, out_psi)
    }

    /// One classical RK4 step.
    pub fn step(&self, f: &mut Field1, dt: f64) {
        let (k1p, k1s) = self.rhs(&f.phi, &f.psi);
        let (p2, s2) = add(&f.phi, &f.psi, &k1p, &k1s, 0.5 * dt);
        let (k2p, k2s) = self.rhs(&p2, &s2);
        let (p3, s3) = add(&f.phi, &f.psi, &k2p, &k2s, 0.5 * dt);
        let (k3p, k3s) = self.rhs(&p3, &s3);
        let (p4, s4) = add(&f.phi, &f.psi, &k3p, &k3s, dt);
        let (k4p, k4s) = self.rhs(&p4, &s4);
        for i in 0..self.n {
            f.phi[i] += dt / 6.0 * (k1p[i] + 2.0 * k2p[i] + 2.0 * k3p[i] + k4p[i]);
            f.psi[i] += dt / 6.0 * (k1s[i] + 2.0 * k2s[i] + 2.0 * k3s[i] + k4s[i]);
        }
    }

    pub fn run(&self, f: &mut Field1, time: f64, dt: f64) {
        let steps = (time / dt).round() as usize;
        for _ in 0..steps {
            self.step(f, dt);
        }
    }

    /// Centre of the perturbation energy, periodic.
    pub fn centre(&self, f: &Field1) -> f64 {
        let n = self.n;
        let dx = self.length / n as f64;
        let w: Vec<f64> = f
            .phi
            .iter()
            .zip(f.psi.iter())
            .map(|(a, b)| a * a + b * b)
            .collect();
        let total: f64 = w.iter().sum();
        if total <= 0.0 {
            return f64::NAN;
        }
        // Unwrap relative to the argmax to avoid the periodic seam.
        let peak = (0..n).max_by(|a, b| w[*a].partial_cmp(&w[*b]).unwrap()).unwrap();
        let mut acc = 0.0;
        for i in 0..n {
            let mut off = i as f64 - peak as f64;
            if off > (n as f64) / 2.0 {
                off -= n as f64;
            } else if off < -(n as f64) / 2.0 {
                off += n as f64;
            }
            acc += off * w[i];
        }
        let mean_off = acc / total;
        ((peak as f64 + mean_off) * dx).rem_euclid(self.length)
    }

    /// A one-sided Gaussian packet centred at `x0`.
    ///
    /// The initial `psi` must satisfy the *moving-medium* relation
    /// `psi = -(v + / - c_s) dphi`, not the rest-frame `psi = -/+ c_s dphi`:
    /// the rest-frame choice excites both modes, the packet splits, and the
    /// measured speed comes out between the two (1.31 instead of 1.5 for
    /// `v = 0.5`). That was the first version of this function.
    pub fn packet(&self, x0: f64, sigma: f64, amplitude: f64, right: bool) -> Field1 {
        let n = self.n;
        let dx = self.length / n as f64;
        let k0 = 8.0 * PI / self.length; // carrier, well resolved
        let v_at = self.v[(x0 / dx).round() as usize % n];
        let mut phi = vec![0.0; n];
        let mut psi = vec![0.0; n];
        for i in 0..n {
            let x = i as f64 * dx;
            let g = (-0.5 * ((x - x0) / sigma).powi(2)).exp();
            phi[i] = amplitude * g * (k0 * x).cos();
            let dphi = -amplitude * g * k0 * (k0 * x).sin()
                - amplitude * g * (x - x0) / (sigma * sigma) * (k0 * x).cos();
            psi[i] = if right {
                -(v_at + self.c_s) * dphi
            } else {
                -(v_at - self.c_s) * dphi
            };
        }
        Field1 { phi, psi }
    }
}

fn add(phi: &[f64], psi: &[f64], dp: &[f64], ds: &[f64], h: f64) -> (Vec<f64>, Vec<f64>) {
    let p = phi.iter().zip(dp.iter()).map(|(a, b)| a + h * b).collect();
    let s = psi.iter().zip(ds.iter()).map(|(a, b)| a + h * b).collect();
    (p, s)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn measure_speed(v: f64, right: bool) -> f64 {
        let n = 512;
        let length = 200.0;
        let c_s = 1.0;
        let m = Medium::uniform(n, length, c_s, v);
        let mut f = m.packet(80.0, 6.0, 1.0, right);
        let x0 = m.centre(&f);
        let t = 20.0;
        m.run(&mut f, t, 0.01);
        let x1 = m.centre(&f);
        let mut dx = x1 - x0;
        if dx > length / 2.0 {
            dx -= length;
        } else if dx < -length / 2.0 {
            dx += length;
        }
        dx / t
    }

    #[test]
    fn at_rest_the_packet_moves_at_the_wave_speed() {
        let s = measure_speed(0.0, true);
        assert!((s - 1.0).abs() < 0.03, "speed {s}");
    }

    #[test]
    fn flow_doppler_shifts_both_directions() {
        let v = 0.5;
        let right = measure_speed(v, true);
        let left = measure_speed(v, false);
        assert!((right - 1.5).abs() < 0.05, "right {right}");
        assert!((left + 0.5).abs() < 0.05, "left {left}");
    }

    #[test]
    fn the_metric_is_amplitude_independent() {
        let n = 512;
        let m = Medium::uniform(n, 200.0, 1.0, 0.3);
        let measure = |amp: f64| {
            let mut f = m.packet(80.0, 6.0, amp, true);
            let x0 = m.centre(&f);
            m.run(&mut f, 20.0, 0.01);
            let x1 = m.centre(&f);
            (x1 - x0) / 20.0
        };
        let (a, b) = (measure(1.0), measure(0.1));
        assert!((a - b).abs() < 0.02, "amplitude dependence {a} vs {b}");
    }

    #[test]
    fn the_metric_components_have_the_acoustic_form() {
        let m = Medium::uniform(8, 10.0, 2.0, 0.5);
        let [g_tt, g_tx, g_xx] = m.metric(0);
        assert!((g_tt + (4.0 - 0.25)).abs() < 1e-12, "g_tt {g_tt}");
        assert!((g_tx + 0.5).abs() < 1e-12, "g_tx {g_tx}");
        assert!((g_xx - 1.0).abs() < 1e-12, "g_xx {g_xx}");
    }
}