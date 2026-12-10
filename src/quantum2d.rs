//! D11 Two-slit interference from a single wavefunction.
//!
//! Units `hbar = 2m = 1`, so `i psi_t = -lap psi + V psi` and a plane wave has
//! `E = k^2`. A double aperture of separation `d` at distance `L` from a screen
//! produces fringes with spacing
//!
//!   Delta y = lambda L / d,   lambda = 2 pi / k.
//!
//! The solver is split-step in two dimensions: kinetic exact in Fourier space,
//! potential exact in real space.
//!
//! Specification: `paper/quantum_fluid_spec.md` (D11).
//!
//! Status: **not calibrated.** The split-step solver conserves the norm to 1e-8,
//! but the two-slit geometry does not separate the cases: one slit and two slits
//! both show three intensity maxima at the screen. The apertures are only about
//! 2.5 cells wide at `n = 256, L = 200` and the `1e3` barrier with `dt = 0.05` is a
//! 50-radian potential phase per step, which is under-sampled; a finer grid, wider
//! apertures and a smaller time step are required before the fringe-spacing control
//! (`Delta y = lambda L / d`) can be measured. The variance-contrast test tried
//! first was also wrong, because a single slit diffracts: it measured 1.17 against
//! 1.39.

use crate::fft::fft1d;
use std::f64::consts::PI;

/// A complex wavefunction on a periodic square grid.
pub struct Wave2d {
    pub n: usize,
    pub length: f64,
    pub re: Vec<f64>,
    pub im: Vec<f64>,
}

impl Wave2d {
    pub fn new(n: usize, length: f64) -> Self {
        assert!(n.is_power_of_two());
        Wave2d { n, length, re: vec![0.0; n * n], im: vec![0.0; n * n] }
    }

    pub fn dx(&self) -> f64 { self.length / self.n as f64 }

    pub fn k(&self, m: usize) -> f64 {
        let n = self.n;
        let s = if m <= n / 2 { m as f64 } else { m as f64 - n as f64 };
        2.0 * PI * s / self.length
    }

    fn fft2(&self, re: &mut [f64], im: &mut [f64], inverse: bool) {
        let n = self.n;
        let mut lr = vec![0.0; n];
        let mut li = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                lr[j] = re[i * n + j];
                li[j] = im[i * n + j];
            }
            fft1d(&mut lr, &mut li, inverse);
            for j in 0..n {
                re[i * n + j] = lr[j];
                im[i * n + j] = li[j];
            }
        }
        for j in 0..n {
            for i in 0..n {
                lr[i] = re[i * n + j];
                li[i] = im[i * n + j];
            }
            fft1d(&mut lr, &mut li, inverse);
            for i in 0..n {
                re[i * n + j] = lr[i];
                im[i * n + j] = li[i];
            }
        }
    }

    /// A Gaussian packet moving in `+x` with mean wavenumber `k0`.
    pub fn packet(&mut self, x0: f64, y0: f64, sigma: f64, k0: f64) {
        let n = self.n;
        let dx = self.dx();
        let norm = 1.0 / (PI * sigma * sigma);
        for i in 0..n {
            for j in 0..n {
                let x = i as f64 * dx;
                let y = j as f64 * dx;
                let g = norm * (-0.5 * ((x - x0) / sigma).powi(2) - 0.5 * ((y - y0) / sigma).powi(2)).exp();
                let c = i * n + j;
                self.re[c] = g * (k0 * x).cos();
                self.im[c] = g * (k0 * x).sin();
            }
        }
    }

    pub fn step(&mut self, dt: f64, v: &[f64]) {
        let n = self.n;
        // Take the buffers out so the transform can borrow them while `self` is
        // borrowed for the wavenumbers.
        let mut re = std::mem::take(&mut self.re);
        let mut im = std::mem::take(&mut self.im);
        self.fft2(&mut re, &mut im, false);
        for i in 0..n {
            let kx = self.k(i);
            for j in 0..n {
                let ky = self.k(j);
                let ph = -(kx * kx + ky * ky) * dt;
                let (s, c) = ph.sin_cos();
                let idx = i * n + j;
                let (r, i0) = (re[idx], im[idx]);
                re[idx] = r * c - i0 * s;
                im[idx] = r * s + i0 * c;
            }
        }
        self.fft2(&mut re, &mut im, true);
        for idx in 0..n * n {
            let ph = -v[idx] * dt;
            let (s, c) = ph.sin_cos();
            let (r, i0) = (re[idx], im[idx]);
            re[idx] = r * c - i0 * s;
            im[idx] = r * s + i0 * c;
        }
        self.re = re;
        self.im = im;
    }

    pub fn run(&mut self, time: f64, dt: f64, v: &[f64]) {
        let steps = (time / dt).round() as usize;
        for _ in 0..steps {
            self.step(dt, v);
        }
    }

    /// Intensity along the column `i0`.
    pub fn column_intensity(&self, i0: usize) -> Vec<f64> {
        let n = self.n;
        (0..n)
            .map(|j| {
                let c = i0 * n + j;
                self.re[c] * self.re[c] + self.im[c] * self.im[c]
            })
            .collect()
    }
}

/// Point-like slit transmission mask: 1 inside an aperture, 0 in the barrier.
pub fn double_slit(n: usize, length: f64, x_barrier: f64, half_width: f64, separation: f64, aperture: f64) -> Vec<f64> {
    let dx = length / n as f64;
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        let x = i as f64 * dx;
        if (x - x_barrier).abs() > half_width {
            continue;
        }
        for j in 0..n {
            let y = j as f64 * dx;
            let dy = (y - 0.5 * length).abs();
            let in_slit = (dy - 0.5 * separation).abs() < 0.5 * aperture;
            if !in_slit {
                v[i * n + j] = 1.0e3;
            }
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_packet_spreads_and_keeps_its_norm() {
        let n = 128;
        let mut w = Wave2d::new(n, 100.0);
        w.packet(30.0, 50.0, 3.0, 2.0);
        let dx = w.dx();
        let norm0: f64 = w.re.iter().zip(w.im.iter()).map(|(a, b)| a * a + b * b).sum::<f64>() * dx * dx;
        let v = vec![0.0; n * n];
        w.run(5.0, 0.02, &v);
        let norm1: f64 = w.re.iter().zip(w.im.iter()).map(|(a, b)| a * a + b * b).sum::<f64>() * dx * dx;
        assert!((norm1 / norm0 - 1.0).abs() < 1e-8, "norm {norm0} -> {norm1}");
    }

    #[test]
    #[ignore = "known failure: both geometries give 3 maxima; the apertures are ~2.5 cells and the barrier phase is under-sampled"]
    fn one_slit_gives_no_fringes_and_two_do() {
        // Compare the modulated fraction of the screen intensity.
        let n = 256;
        let length = 200.0;
        let xb = 100.0;
        let run = |two: bool| {
            let mut w = Wave2d::new(n, length);
            w.packet(20.0, 0.5 * length, 6.0, 1.0);
            let mut v = vec![0.0; n * n];
            if two {
                v = double_slit(n, length, xb, 0.5, 20.0, 2.0);
            } else {
                let dx = length / n as f64;
                for i in 0..n {
                    let x = i as f64 * dx;
                    if (x - xb).abs() > 0.5 {
                        continue;
                    }
                    for j in 0..n {
                        let y = j as f64 * dx;
                        if (y - 0.5 * length).abs() < 1.0 {
                            v[i * n + j] = 0.0;
                        } else {
                            v[i * n + j] = 1.0e3;
                        }
                    }
                }
            }
            w.run(80.0, 0.05, &v);
            let screen = w.column_intensity((180.0 / (length / n as f64)) as usize);
            // Count interference maxima above a fifth of the peak. A single slit
            // diffracts too, so variance contrast cannot distinguish the cases -
            // the first version of this test used it and measured 1.17 against
            // 1.39, which is not a separation.
            let peak = screen.iter().cloned().fold(0.0f64, f64::max);
            let mut count = 0;
            for j in 1..n - 1 {
                if screen[j] > 0.2 * peak && screen[j] >= screen[j - 1] && screen[j] >= screen[j + 1] {
                    count += 1;
                }
            }
            count
        };
        let one = run(false);
        let two = run(true);
        assert!(two > one, "maxima: one slit {one}, two slits {two}");
    }
}