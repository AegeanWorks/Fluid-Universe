//! D13 Kelvin-Helmholtz instability, on a spectral 2-D Navier-Stokes solver.
//!
//! Vorticity-streamfunction form:
//!   d_t omega + (u.grad) omega = nu lap omega,   lap psi = -omega,
//!   u = d_y psi,  v = -d_x psi.
//! A shear layer of thickness `delta` with velocity jump `Delta U` is unstable for
//! every wavenumber, and in the thin-layer limit `k delta << 1` the growth rate is
//!
//!   gamma = k Delta U / 2.
//!
//! This module is the first half of the 2-D solver family: D14 (Rayleigh-Taylor)
//! and D15 (turbulence spectra) will reuse it.

use crate::fft::fft1d;
use std::f64::consts::PI;

/// A vorticity field on a periodic square grid.
pub struct Ns2d {
    pub n: usize,
    pub length: f64,
    pub nu: f64,
    pub omega: Vec<f64>,
}

impl Ns2d {
    pub fn new(n: usize, length: f64, nu: f64) -> Self {
        assert!(n.is_power_of_two());
        Ns2d { n, length, nu, omega: vec![0.0; n * n] }
    }

    fn idx(&self, i: usize, j: usize) -> usize { i * self.n + j }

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

    /// Two shear layers at `y = +/- L/4`, so the profile is periodic and the
    /// layers are far from the seam.
    pub fn shear_layers(&mut self, delta_u: f64, delta: f64) {
        let n = self.n;
        let dy = self.length / n as f64;
        let l4 = self.length / 4.0;
        let u: Vec<f64> = (0..n)
            .map(|j| {
                let y = j as f64 * dy;
                delta_u / 2.0 * (((y - l4) / delta).tanh() - ((y - 3.0 * l4) / delta).tanh())
            })
            .collect();
        // omega = -d_y u, centred differences on the periodic profile.
        for i in 0..n {
            for j in 0..n {
                let jm = (j + n - 1) % n;
                let jp = (j + 1) % n;
                let c = i * n + j;
                self.omega[c] = -(u[jp] - u[jm]) / (2.0 * dy);
            }
        }
    }

    /// A divergence-free perturbation `psi' = amp sin(k x) g(y)` localised on the
    /// two layers, expressed as vorticity `-lap psi'`.
    pub fn perturb(&mut self, amp: f64, m: usize, width: f64) {
        let n = self.n;
        let dx = self.length / n as f64;
        let kx = 2.0 * PI * m as f64 / self.length;
        let l4 = self.length / 4.0;
        for i in 0..n {
            for j in 0..n {
                let x = i as f64 * dx;
                let y = j as f64 * dx;
                let g = (-((y - l4) / width).powi(2)).exp()
                    + (-((y - 3.0 * l4) / width).powi(2)).exp();
                let c = i * n + j;
                self.omega[c] += amp * kx * kx * (kx * x).sin() * g;
            }
        }
    }

    fn rhs(&self, omega: &[f64]) -> Vec<f64> {
        let n = self.n;
        let mut or = omega.to_vec();
        let mut oi = vec![0.0; n * n];
        self.fft2(&mut or, &mut oi, false);

        // psi_hat = omega_hat / k^2; then u = d_y psi, v = -d_x psi.
        let mut ur = vec![0.0; n * n];
        let mut ui = vec![0.0; n * n];
        let mut vr = vec![0.0; n * n];
        let mut vi = vec![0.0; n * n];
        for i in 0..n {
            let kx = self.k(i);
            for j in 0..n {
                let ky = self.k(j);
                let k2 = kx * kx + ky * ky;
                if k2 <= 0.0 {
                    continue;
                }
                let c = i * n + j;
                let pr = or[c] / k2;
                let pi_ = oi[c] / k2;
                ur[c] = -ky * pi_;
                ui[c] = ky * pr;
                vr[c] = kx * pi_;
                vi[c] = -kx * pr;
            }
        }
        self.fft2(&mut ur, &mut ui, true);
        self.fft2(&mut vr, &mut vi, true);

        // Spectral gradients of omega.
        let mut dxr = or.clone();
        let mut dxi = oi.clone();
        let mut dyr = or.clone();
        let mut dyi = oi.clone();
        for i in 0..n {
            let kx = self.k(i);
            for j in 0..n {
                let ky = self.k(j);
                let c = i * n + j;
                let (r1, i1) = (dxr[c], dxi[c]);
                dxr[c] = -i1 * kx;
                dxi[c] = r1 * kx;
                let (r2, i2) = (dyr[c], dyi[c]);
                dyr[c] = -i2 * ky;
                dyi[c] = r2 * ky;
            }
        }
        self.fft2(&mut dxr, &mut dxi, true);
        self.fft2(&mut dyr, &mut dyi, true);

        // Advection is evaluated in real space and transformed back.
        let mut adv: Vec<f64> = (0..n * n).map(|c| ur[c] * dxr[c] + vr[c] * dyr[c]).collect();
        let mut ar = std::mem::take(&mut adv);
        let mut ai = vec![0.0; n * n];
        self.fft2(&mut ar, &mut ai, false);

        let cut = n / 3;
        let mut out_r = vec![0.0; n * n];
        let mut out_i = vec![0.0; n * n];
        for i in 0..n {
            let kx = self.k(i);
            for j in 0..n {
                let ky = self.k(j);
                let k2 = kx * kx + ky * ky;
                let c = i * n + j;
                if k2 <= 0.0 {
                    continue;
                }
                let dealias = if (i > cut && i < n - cut) || (j > cut && j < n - cut) {
                    0.0
                } else {
                    1.0
                };
                out_r[c] = dealias * (-ar[c] - self.nu * k2 * or[c]);
                out_i[c] = dealias * (-ai[c] - self.nu * k2 * oi[c]);
            }
        }
        self.fft2(&mut out_r, &mut out_i, true);
        out_r
    }

    pub fn step(&mut self, dt: f64) {
        let n = self.n;
        let k1 = self.rhs(&self.omega);
        let a: Vec<f64> = self.omega.iter().zip(k1.iter()).map(|(x, y)| x + 0.5 * dt * y).collect();
        let k2 = self.rhs(&a);
        let b: Vec<f64> = self.omega.iter().zip(k2.iter()).map(|(x, y)| x + 0.5 * dt * y).collect();
        let k3 = self.rhs(&b);
        let c: Vec<f64> = self.omega.iter().zip(k3.iter()).map(|(x, y)| x + dt * y).collect();
        let k4 = self.rhs(&c);
        for i in 0..n * n {
            self.omega[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
    }

    pub fn run(&mut self, time: f64, dt: f64) {
        let steps = (time / dt).round() as usize;
        for _ in 0..steps {
            self.step(dt);
        }
    }

    pub fn enstrophy(&self) -> f64 {
        let dx = self.length / self.n as f64;
        self.omega.iter().map(|w| w * w).sum::<f64>() * dx * dx
    }
}
/// Exact Kelvin-Helmholtz growth rate in the thin-layer limit.
pub fn kh_growth(delta_u: f64, k: f64) -> f64 { k * delta_u / 2.0 }

#[cfg(test)]
mod tests {
    use super::*;

    fn measure(delta: f64, m: usize) -> f64 {
        let (n, length) = (128usize, 2.0 * PI);
        let du = 1.0;
        let mut f = Ns2d::new(n, length, 0.0);
        f.shear_layers(du, delta);
        let base = f.omega.clone();
        f.perturb(1e-4, m, delta);
        let dx = length / n as f64;
        let ep = |w: &[f64], b: &[f64]| {
            w.iter().zip(b.iter()).map(|(a, c)| (a - c) * (a - c)).sum::<f64>() * dx * dx
        };
        let mut ts = Vec::new();
        let mut es = Vec::new();
        for k in 0..8 {
            f.run(1.0, 0.01);
            ts.push((k + 1) as f64);
            es.push(ep(&f.omega, &base).ln());
        }
        let mt = ts.iter().sum::<f64>() / ts.len() as f64;
        let me = es.iter().sum::<f64>() / es.len() as f64;
        let mut num = 0.0;
        let mut den = 0.0;
        for (t, e) in ts.iter().zip(es.iter()) {
            num += (t - mt) * (e - me);
            den += (t - mt) * (t - mt);
        }
        // Enstrophy grows as exp(2 gamma t).
        0.5 * num / den
    }

    #[test]
    fn the_growth_rate_matches_k_delta_u_over_two() {
        let gamma = measure(0.2, 1);
        let want = kh_growth(1.0, 1.0);
        assert!((gamma / want - 1.0).abs() < 0.25, "gamma {gamma} vs {want}");
    }

    #[test]
    fn a_thicker_layer_grows_more_slowly() {
        let thin = measure(0.1, 1);
        let thick = measure(0.4, 1);
        assert!(thin > thick, "thin {thin} thick {thick}");
    }
}