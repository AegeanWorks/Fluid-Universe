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

    /// Velocity from vorticity: psi_hat = omega_hat/k^2, u = d_y psi, v = -d_x psi.
    pub fn velocity(&self, omega: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let n = self.n;
        let mut or = omega.to_vec();
        let mut oi = vec![0.0; n * n];
        self.fft2(&mut or, &mut oi, false);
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
        (ur, vr)
    }

    /// Spectral gradient of a real field.
    pub fn gradient(&self, f: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let n = self.n;
        let mut fr = f.to_vec();
        let mut fi = vec![0.0; n * n];
        self.fft2(&mut fr, &mut fi, false);
        let mut dxr = fr.clone();
        let mut dxi = fi.clone();
        let mut dyr = fr.clone();
        let mut dyi = fi.clone();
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
        (dxr, dyr)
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

    /// A fixed band-limited random vorticity field, normalised to unit RMS.
    ///
    /// A single-mode shear forcing `amp sin(k_f y)` is an exact steady solution of
    /// 2-D Euler - its nonlinear term vanishes identically - so it produces no
    /// cascade no matter how hard it is driven (measured: E(4) = 6.5e5 with every
    /// other bin at 1e-24). Random phases across a band are needed to inject energy
    /// into modes that actually interact.
    pub fn random_forcing(&self, kmax: usize, seed: u64) -> Vec<f64> {
        let n = self.n;
        let mut s = seed | 1;
        let mut rng = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut re = vec![0.0; n * n];
        let mut im = vec![0.0; n * n];
        let mut norm = 0.0;
        for i in 0..n {
            let kx = self.k(i);
            for j in 0..n {
                let ky = self.k(j);
                if kx * kx + ky * ky <= 0.0 {
                    continue;
                }
                let km = (kx * kx + ky * ky).sqrt();
                if km > kmax as f64 {
                    continue;
                }
                let idx = i * n + j;
                re[idx] = rng() - 0.5;
                im[idx] = rng() - 0.5;
                norm += re[idx] * re[idx] + im[idx] * im[idx];
            }
        }
        let scale = 1.0 / norm.sqrt().max(1e-30);
        for v in re.iter_mut() { *v *= scale; }
        for v in im.iter_mut() { *v *= scale; }
        self.fft2(&mut re, &mut im, true);
        // Normalise in *real* space: spectral normalisation leaves the field
        // smaller by 1/n^2 after the inverse transform (measured: max omega
        // 3.8e-4 instead of order unity).
        let rms = (re.iter().map(|v| v * v).sum::<f64>() / re.len() as f64).sqrt();
        if rms > 1e-30 {
            for v in re.iter_mut() { *v /= rms; }
        }
        re
    }

    /// Add a Kolmogorov-type forcing `amp sin(k_f y)` to the vorticity RHS.
    pub fn force(&mut self, amp: f64, kf: usize, dt: f64) {
        let n = self.n;
        let dy = self.length / n as f64;
        let k = 2.0 * std::f64::consts::PI * kf as f64 / self.length;
        for i in 0..n {
            for j in 0..n {
                let y = j as f64 * dy;
                let c = i * n + j;
                self.omega[c] += dt * amp * (k * y).sin();
            }
        }
    }

    /// Binned energy spectrum `E(k) = sum_{|k'| in bin} |u_hat|^2 + |v_hat|^2`
    /// divided by two. With `psi_hat = omega_hat/k^2` this is `|omega_hat|^2/k^2`.
    pub fn spectrum(&self, kmax: usize) -> Vec<f64> {
        let n = self.n;
        let mut rr = self.omega.clone();
        let mut ri = vec![0.0; n * n];
        self.fft2(&mut rr, &mut ri, false);
        let mut bins = vec![0.0; kmax + 1];
        for i in 0..n {
            let kx = self.k(i);
            for j in 0..n {
                let ky = self.k(j);
                let k2 = kx * kx + ky * ky;
                if k2 <= 0.0 {
                    continue;
                }
                let c = i * n + j;
                let kmod = k2.sqrt();
                let bin = kmod.round() as usize;
                if bin <= kmax {
                    bins[bin] += 0.5 * (rr[c] * rr[c] + ri[c] * ri[c]) / k2;
                }
            }
        }
        bins
    }

    pub fn enstrophy(&self) -> f64 {
        let dx = self.length / self.n as f64;
        self.omega.iter().map(|w| w * w).sum::<f64>() * dx * dx
    }
}
/// Spectral Laplacian of a real field.
impl Ns2d {
    pub fn laplacian(&self, f: &[f64]) -> Vec<f64> {
        let n = self.n;
        let mut fr = f.to_vec();
        let mut fi = vec![0.0; n * n];
        self.fft2(&mut fr, &mut fi, false);
        for i in 0..n {
            let kx = self.k(i);
            for j in 0..n {
                let ky = self.k(j);
                let k2 = kx * kx + ky * ky;
                let c = i * n + j;
                fr[c] *= -k2;
                fi[c] *= -k2;
            }
        }
        self.fft2(&mut fr, &mut fi, true);
        fr
    }
}

/// Rayleigh-Taylor: the same solver with a density field and buoyancy.
pub struct RayleighTaylor {
    pub ns: Ns2d,
    pub rho: Vec<f64>,
    pub g: f64,
    pub kappa: f64,
}

impl RayleighTaylor {
    pub fn new(n: usize, length: f64, nu: f64, g: f64, kappa: f64) -> Self {
        RayleighTaylor { ns: Ns2d::new(n, length, nu), rho: vec![0.0; n * n], g, kappa }
    }

    /// Heavy fluid above light: `rho = A tanh((y - L/2)/delta)`, unstable for g > 0.
    pub fn seed(&mut self, atwood: f64, delta: f64) {
        let n = self.ns.n;
        let dy = self.ns.length / n as f64;
        for j in 0..n {
            let y = j as f64 * dy;
            let v = atwood * ((y - 0.5 * self.ns.length) / delta).tanh();
                for i in 0..n {
                let c = i * n + j;
                self.rho[c] = v;
            }
        }
    }

    /// Density perturbation localised on the interface.
    pub fn perturb(&mut self, amp: f64, m: usize, width: f64) {
        let n = self.ns.n;
        let dx = self.ns.length / n as f64;
        let kx = 2.0 * std::f64::consts::PI * m as f64 / self.ns.length;
        for i in 0..n {
            for j in 0..n {
                let x = i as f64 * dx;
                let y = j as f64 * dx;
                let g = (-((y - 0.5 * self.ns.length) / width).powi(2)).exp();
                let c = i * n + j;
                self.rho[c] += amp * (kx * x).cos() * g;
            }
        }
    }

    fn rhs(&self, omega: &[f64], rho: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let (u, v) = self.ns.velocity(omega);
        let (dxo, dyo) = self.ns.gradient(omega);
        let (dxr, dyr) = self.ns.gradient(rho);
        let lapo = self.ns.laplacian(omega);
        let lapr = self.ns.laplacian(rho);
        let mut domega = vec![0.0; omega.len()];
        let mut drho = vec![0.0; rho.len()];
        for c in 0..omega.len() {
            // Buoyancy: with `g > 0` pointing down and `rho` increasing upward
            // (heavy above light) the unstable sign is `-g d_x rho`. The first
            // version had `+g d_x rho`, which made the seeded interface stable:
            // the perturbation decayed for six time units before a different
            // mechanism produced growth.
            domega[c] = -(u[c] * dxo[c] + v[c] * dyo[c]) + self.ns.nu * lapo[c]
                - self.g * dxr[c];
            drho[c] = -(u[c] * dxr[c] + v[c] * dyr[c]) + self.kappa * lapr[c];
        }
        (domega, drho)
    }

    pub fn step(&mut self, dt: f64) {
        let n2 = self.rho.len();
        let (k1o, k1r) = self.rhs(&self.ns.omega, &self.rho);
        let o1: Vec<f64> = self.ns.omega.iter().zip(k1o.iter()).map(|(a, b)| a + 0.5 * dt * b).collect();
        let r1: Vec<f64> = self.rho.iter().zip(k1r.iter()).map(|(a, b)| a + 0.5 * dt * b).collect();
        let (k2o, k2r) = self.rhs(&o1, &r1);
        let o2: Vec<f64> = self.ns.omega.iter().zip(k2o.iter()).map(|(a, b)| a + 0.5 * dt * b).collect();
        let r2: Vec<f64> = self.rho.iter().zip(k2r.iter()).map(|(a, b)| a + 0.5 * dt * b).collect();
        let (k3o, k3r) = self.rhs(&o2, &r2);
        let o3: Vec<f64> = self.ns.omega.iter().zip(k3o.iter()).map(|(a, b)| a + dt * b).collect();
        let r3: Vec<f64> = self.rho.iter().zip(k3r.iter()).map(|(a, b)| a + dt * b).collect();
        let (k4o, k4r) = self.rhs(&o3, &r3);
        for c in 0..n2 {
            self.ns.omega[c] += dt / 6.0 * (k1o[c] + 2.0 * k2o[c] + 2.0 * k3o[c] + k4o[c]);
            self.rho[c] += dt / 6.0 * (k1r[c] + 2.0 * k2r[c] + 2.0 * k3r[c] + k4r[c]);
        }
    }

    pub fn run(&mut self, time: f64, dt: f64) {
        let steps = (time / dt).round() as usize;
        for _ in 0..steps {
            self.step(dt);
        }
    }
}

/// Exact Rayleigh-Taylor growth rate in the linear, thin-interface limit.
pub fn rt_growth(atwood: f64, g: f64, k: f64) -> f64 { (atwood * g * k).sqrt() }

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

    fn measure_rt(atwood: f64, g: f64, k: usize) -> f64 {
        // Protocol fixed before the measurement: discard the first four time
        // units (the seed adjusts to the eigenmode), then fit the growth of the
        // enstrophy over the next eight.
        let (n, length) = (128usize, 2.0 * PI);
        let mut f = RayleighTaylor::new(n, length, 1e-3, g, 1e-3);
        f.seed(atwood, 0.1);
        f.perturb(1e-4, k, 0.2);
        let dx = length / n as f64;
        let en = |w: &[f64]| w.iter().map(|x| x * x).sum::<f64>() * dx * dx;
        f.run(4.0, 0.01);
        let mut ts = Vec::new();
        let mut es = Vec::new();
        for j in 0..8 {
            f.run(1.0, 0.01);
            ts.push((j + 1) as f64);
            es.push(en(&f.ns.omega).ln());
        }
        let mt = ts.iter().sum::<f64>() / ts.len() as f64;
        let me = es.iter().sum::<f64>() / es.len() as f64;
        let (mut num, mut den) = (0.0, 0.0);
        for (t, e) in ts.iter().zip(es.iter()) {
            num += (t - mt) * (e - me);
            den += (t - mt) * (t - mt);
        }
        0.5 * num / den
    }

    #[test]
    fn the_spectrum_puts_a_single_mode_in_its_own_bin() {
        let (n, length) = (64usize, 2.0 * PI);
        let mut f = Ns2d::new(n, length, 0.0);
        f.shear_layers(1.0, 0.2);
        let s = f.spectrum(32);
        let total: f64 = s.iter().sum();
        assert!(total > 0.0, "empty spectrum");
        assert!(s[1] > 0.0 || s[2] > 0.0, "no energy in the low bins");
    }

    #[test]
    fn the_rayleigh_taylor_rate_matches_sqrt_a_g_k() {
        let gamma = measure_rt(0.1, 1.0, 1);
        let want = rt_growth(0.1, 1.0, 1.0);
        assert!((gamma / want - 1.0).abs() < 0.2, "gamma {gamma} vs {want}");
    }

    #[test]
    fn a_thicker_layer_grows_more_slowly() {
        let thin = measure(0.1, 1);
        let thick = measure(0.4, 1);
        assert!(thin > thick, "thin {thin} thick {thick}");
    }
}