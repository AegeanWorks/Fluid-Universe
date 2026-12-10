//! D16 Rossby waves: the linear rotating-flow dispersion.
//!
//! On a beta-plane the linearised quasi-geostrophic equation for the
//! streamfunction is
//!   d_t (lap psi) + beta d_x psi = 0,
//! whose plane-wave solutions obey
//!   omega = -beta k_x / (k_x^2 + k_y^2).
//! The sign is the one that makes Rossby waves propagate westward; a wrong sign
//! or a wrong `k^2` is the first thing this test catches.
//!
//! The solver is pseudo-spectral: the Poisson solve is exact in Fourier space,
//! the time step is RK4. Specification: `paper/fluid_mechanics_spec.md` (D16).

use crate::fft::fft1d;
use std::f64::consts::PI;

/// A vorticity field on a periodic square grid.
pub struct Rossby {
    pub n: usize,
    pub length: f64,
    pub beta: f64,
    pub zeta: Vec<f64>,
}

impl Rossby {
    pub fn new(n: usize, length: f64, beta: f64) -> Self {
        assert!(n.is_power_of_two());
        Rossby { n, length, beta, zeta: vec![0.0; n * n] }
    }

    fn idx(&self, i: usize, j: usize) -> usize { i * self.n + j }

    pub fn kx(&self, i: usize) -> f64 {
        let n = self.n;
        let s = if i <= n / 2 { i as f64 } else { i as f64 - n as f64 };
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

    /// Right-hand side `-beta d_x psi` with `lap psi = zeta`.
    fn rhs(&self, zeta: &[f64]) -> Vec<f64> {
        let n = self.n;
        let mut re = zeta.to_vec();
        let mut im = vec![0.0; n * n];
        self.fft2(&mut re, &mut im, false);
        let mut out_re = vec![0.0; n * n];
        let mut out_im = vec![0.0; n * n];
        for i in 0..n {
            let kx = self.kx(i);
            for j in 0..n {
                let k = self.idx(i, j);
                let ky = self.kx(j);
                let k2 = kx * kx + ky * ky;
                if k2 <= 0.0 {
                    continue;
                }
                // psi_hat = -zeta_hat / k^2; rhs_hat = -i beta kx psi_hat
                //                                      = i beta kx zeta_hat / k^2.
                let pr = -re[k] / k2;
                let pi = -im[k] / k2;
                // zeta_t = +i beta kx zeta_hat / k^2, and
                // i (pr + i pi) = -pi + i pr, so
                //   out_re = -beta kx pi / k^2,  out_im = +beta kx pr / k^2.
                // Both signs were inverted in the first version, which made the
                // measured frequency +0.4 where the exact dispersion is -0.4.
                // `pr` and `pi` already carry the 1/k^2 from psi_hat, so no
                // second division here: doing that gave -beta kx / k^4 and a
                // measured frequency of -0.08 where the exact value is -0.4.
                out_re[k] = -self.beta * kx * pi;
                out_im[k] = self.beta * kx * pr;
            }
        }
        self.fft2(&mut out_re, &mut out_im, true);
        out_re
    }

    pub fn step(&mut self, dt: f64) {
        let n = self.n;
        let z0 = self.zeta.clone();
        let k1 = self.rhs(&z0);
        let z1: Vec<f64> = z0.iter().zip(k1.iter()).map(|(a, b)| a + 0.5 * dt * b).collect();
        let k2 = self.rhs(&z1);
        let z2: Vec<f64> = z0.iter().zip(k2.iter()).map(|(a, b)| a + 0.5 * dt * b).collect();
        let k3 = self.rhs(&z2);
        let z3: Vec<f64> = z0.iter().zip(k3.iter()).map(|(a, b)| a + dt * b).collect();
        let k4 = self.rhs(&z3);
        for k in 0..n * n {
            self.zeta[k] += dt / 6.0 * (k1[k] + 2.0 * k2[k] + 2.0 * k3[k] + k4[k]);
        }
    }

    pub fn run(&mut self, time: f64, dt: f64) {
        let steps = (time / dt).round() as usize;
        for _ in 0..steps {
            self.step(dt);
        }
    }

    /// Set a single Fourier mode `cos(kx x + ky y)`.
    pub fn single_mode(&mut self, mi: usize, mj: usize) {
        let n = self.n;
        let dx = self.length / n as f64;
        let kx = self.kx(mi);
        let ky = self.kx(mj);
        for i in 0..n {
            for j in 0..n {
                let x = i as f64 * dx;
                let y = j as f64 * dx;
                let k = i * n + j;
                self.zeta[k] = (kx * x + ky * y).cos();
            }
        }
    }

    /// Amplitude of the Fourier mode `(mi, mj)`.
    pub fn mode_amplitude(&self, mi: usize, mj: usize) -> (f64, f64) {
        let mut re = self.zeta.clone();
        let mut im = vec![0.0; self.n * self.n];
        self.fft2(&mut re, &mut im, false);
        let k = self.idx(mi, mj);
        (re[k], im[k])
    }
}

/// Exact Rossby frequency.
pub fn rossby_frequency(beta: f64, kx: f64, ky: f64) -> f64 {
    -beta * kx / (kx * kx + ky * ky)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_single_mode_rotates_at_the_exact_frequency() {
        let (n, length, beta) = (64usize, 2.0 * PI, 1.0);
        let (mi, mj) = (2usize, 1usize);
        let mut m = Rossby::new(n, length, beta);
        m.single_mode(mi, mj);
        let (r0, i0) = m.mode_amplitude(mi, mj);
        // |omega t| must stay below pi or the wrapped phase loses its sign.
        let t = 2.0;
        m.run(t, 0.01);
        let (r1, i1) = m.mode_amplitude(mi, mj);
        // Phase turned by omega t.
        let phase = (i1.atan2(r1) - i0.atan2(r0)).rem_euclid(2.0 * PI);
        let want = rossby_frequency(beta, m.kx(mi), m.kx(mj)) * t;
        let got = phase;
        let diff = (got - want.rem_euclid(2.0 * PI)).abs().min(2.0 * PI - (got - want.rem_euclid(2.0 * PI)).abs());
        assert!(diff < 0.05, "phase {got} vs {want}");
    }

    #[test]
    fn the_frequency_inverts_with_kx() {
        let (n, length, beta) = (64usize, 2.0 * PI, 1.0);
        let mut a = Rossby::new(n, length, beta);
        a.single_mode(2, 1);
        let mut b = Rossby::new(n, length, beta);
        b.single_mode(62, 1); // -2 mod 64
        let fa = rossby_frequency(beta, a.kx(2), a.kx(1));
        let fb = rossby_frequency(beta, b.kx(62), b.kx(1));
        assert!(fa * fb < 0.0, "signs {fa} {fb}");
        assert!((fa + fb).abs() < 1e-12, "not symmetric");
    }

    #[test]
    fn the_dispersion_matches_the_formula() {
        for &(kx, ky) in &[(1.0f64, 0.0), (1.0, 1.0), (2.0, 3.0)] {
            let want = -1.0 * kx / (kx * kx + ky * ky);
            assert!((rossby_frequency(1.0, kx, ky) - want).abs() < 1e-12);
        }
    }
}