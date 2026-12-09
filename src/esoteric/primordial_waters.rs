//! ES-07 Primordial waters: Cahn-Hilliard phase separation.
//!
//! Source: Genesis 1:6-8 (the waters separated by the raqia) and Job 38:8-11
//! (the sea confined by doors). Translation: an initially mixed conserved
//! field separates into two coexisting phases with a characteristic domain
//! scale that coarsens.
//!
//! Model:  d phi/dt = lap( f'(phi) - kappa lap phi ),  f = (phi^2 - 1)^2 / 4,
//! on a periodic N x N grid, solved by a semi-implicit Fourier scheme. The
//! order parameter phi is conserved; the known asymptotics is the
//! Lifshitz-Slyozov growth L(t) ~ t^(1/3).
//!
//! Falsifiers (programme section 5): if L(t) is not a power law, if the
//! exponent moves with N or kappa, if a linear-diffusion null shows the same
//! domains, or if mass is not conserved, the experiment is inconclusive.

use crate::fft::{fft1d, signed_k};

/// A conserved scalar field on a periodic 2-D grid.
pub struct Waters {
    pub n: usize,
    pub length: f64,
    pub phi: Vec<f64>,
}

/// Deterministic LCG, so the initial condition is reproducible.
fn lcg(state: &mut u64) -> f64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*state >> 11) as f64) / ((1u64 << 53) as f64)
}

impl Waters {
    /// Small noise around `mean`; `amp` is the half-width.
    pub fn new(n: usize, length: f64, mean: f64, amp: f64, seed: u64) -> Self {
        let mut state = seed;
        let phi = (0..n * n).map(|_| mean + amp * (2.0 * lcg(&mut state) - 1.0)).collect();
        Waters { n, length, phi }
    }

    fn k_values(&self) -> Vec<f64> {
        let dk = 2.0 * std::f64::consts::PI / self.length;
        (0..self.n)
            .map(|i| signed_k(i, self.n) as f64 * dk)
            .collect()
    }

    fn fft2(&self, re: &mut [f64], im: &mut [f64], inverse: bool) {
        let n = self.n;
        let mut line_r = vec![0.0; n];
        let mut line_i = vec![0.0; n];
        for row in 0..n {
            for c in 0..n {
                line_r[c] = re[row * n + c];
                line_i[c] = im[row * n + c];
            }
            fft1d(&mut line_r, &mut line_i, inverse);
            for c in 0..n {
                re[row * n + c] = line_r[c];
                im[row * n + c] = line_i[c];
            }
        }
        for col in 0..n {
            for r in 0..n {
                line_r[r] = re[r * n + col];
                line_i[r] = im[r * n + col];
            }
            fft1d(&mut line_r, &mut line_i, inverse);
            for r in 0..n {
                re[r * n + col] = line_r[r];
                im[r * n + col] = line_i[r];
            }
        }
    }

    /// One semi-implicit step. `chemical` = 1 selects the Cahn-Hilliard
    /// nonlinearity; 0 makes it linear diffusion (the null control).
    pub fn step(&mut self, dt: f64, kappa: f64, chemical: bool) {
        let n = self.n;
        let k = self.k_values();
        let mut r = vec![0.0; n * n];
        let mut im = vec![0.0; n * n];
        for (i, v) in self.phi.iter().enumerate() {
            r[i] = if chemical { v * v * v - v } else { *v };
        }
        self.fft2(&mut r, &mut im, false);
        let mut pr = vec![0.0; n * n];
        let mut pi = vec![0.0; n * n];
        for (j, v) in self.phi.iter().enumerate() {
            pr[j] = *v;
        }
        self.fft2(&mut pr, &mut pi, false);
        for iy in 0..n {
            for ix in 0..n {
                let idx = iy * n + ix;
                let k2 = k[ix] * k[ix] + k[iy] * k[iy];
                let den = 1.0 + dt * kappa * k2 * k2;
                pr[idx] = (pr[idx] - dt * k2 * r[idx]) / den;
                pi[idx] = (pi[idx] - dt * k2 * im[idx]) / den;
            }
        }
        self.fft2(&mut pr, &mut pi, true);
        for (j, v) in self.phi.iter_mut().enumerate() {
            *v = pr[j];
        }
    }

    pub fn mass(&self) -> f64 {
        self.phi.iter().sum::<f64>() / self.phi.len() as f64
    }

    pub fn free_energy(&self, kappa: f64) -> f64 {
        let n = self.n;
        let dk = 2.0 * std::f64::consts::PI / self.length;
        let k = self.k_values();
        let mut r = vec![0.0; n * n];
        let mut im = vec![0.0; n * n];
        for (i, v) in self.phi.iter().enumerate() {
            r[i] = *v;
        }
        self.fft2(&mut r, &mut im, false);
        let mut els = vec![0.0; n * n];
        for iy in 0..n {
            for ix in 0..n {
                let idx = iy * n + ix;
                let k2 = k[ix] * k[ix] + k[iy] * k[iy];
                els[idx] = 0.5 * kappa * k2 * (r[idx] * r[idx] + im[idx] * im[idx]);
            }
        }
        let _ = dk;
        let local: f64 = self
            .phi
            .iter()
            .map(|v| 0.25 * (v * v - 1.0) * (v * v - 1.0))
            .sum::<f64>()
            / (n * n) as f64;
        let grad: f64 = els.iter().sum::<f64>() / ((n * n) as f64 * (n * n) as f64);
        local + grad
    }

    /// Domain scale from the first moment of the structure factor: 2 pi / <k>.
    pub fn domain_size(&self) -> f64 {
        let n = self.n;
        let dk = 2.0 * std::f64::consts::PI / self.length;
        let k = self.k_values();
        let mut r = self.phi.clone();
        let mut im = vec![0.0; n * n];
        self.fft2(&mut r, &mut im, false);
        let mean = self.mass();
        let mut num = 0.0;
        let mut den = 0.0;
        for iy in 0..n {
            for ix in 0..n {
                if ix == 0 && iy == 0 {
                    continue;
                }
                let idx = iy * n + ix;
                let s = r[idx] * r[idx] + im[idx] * im[idx];
                let km = (k[ix] * k[ix] + k[iy] * k[iy]).sqrt();
                num += km * s;
                den += s;
            }
        }
        let _ = mean;
        if den <= 0.0 { f64::NAN } else { 2.0 * std::f64::consts::PI / (num / den) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mass_is_conserved() {
        let mut w = Waters::new(32, 100.0, 0.05, 0.2, 7);
        let m0 = w.mass();
        for _ in 0..200 {
            w.step(0.05, 1.0, true);
        }
        assert!((w.mass() - m0).abs() < 1e-10);
    }

    #[test]
    fn free_energy_decreases() {
        let mut w = Waters::new(32, 100.0, 0.05, 0.2, 11);
        let e0 = w.free_energy(1.0);
        for _ in 0..200 {
            w.step(0.05, 1.0, true);
        }
        assert!(w.free_energy(1.0) <= e0 + 1e-9, "energy increased");
    }

    #[test]
    fn linear_null_does_not_form_domains() {
        let mut w = Waters::new(64, 100.0, 0.0, 0.2, 3);
        for _ in 0..2000 {
            w.step(0.05, 1.0, false);
        }
        // Linear diffusion smooths the field: its variance must collapse.
        let var = w.phi.iter().map(|v| (v - w.mass()).powi(2)).sum::<f64>() / w.phi.len() as f64;
        assert!(var < 1e-2, "linear null kept structure: var={var}");
    }

    #[test]
    fn domains_coarsen_as_a_power_law() {
        let mut w = Waters::new(128, 100.0, 0.0, 0.2, 5);
        for _ in 0..500 {
            w.step(0.05, 1.0, true);
        }
        let l1 = w.domain_size();
        for _ in 0..1500 {
            w.step(0.05, 1.0, true);
        }
        let l2 = w.domain_size();
        // 500 -> 2000 is a factor 4 in time; L ~ t^(1/3) predicts 1.587.
        let ratio = l2 / l1;
        assert!(
            (1.2..2.2).contains(&ratio),
            "domain growth ratio {ratio} far from 1.59"
        );
    }
}