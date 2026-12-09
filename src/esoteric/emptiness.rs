//! ES-06 Emptiness (*shunyata*): an entity that is a pattern, not a thing.
//!
//! Source: the Buddhist register reads liberation as the absence of any
//! independent substrate, with entities as persistent patterns of change
//! (*anitya*). Translation: a one-soliton solution of the KdV equation
//!   u_t + u u_x + delta u_xxx = 0
//! which has no preferred rest state and no potential well: small disturbances
//! disperse. The soliton is nevertheless a persistent localised entity, with the
//! exact profile and speed law
//!   u(x,t) = A sech^2( sqrt(A / 12 delta) (x - (A/3) t) ),   c = A/3,
//! so the speed-amplitude relation and the width-amplitude relation are exact
//! predictions.
//!
//! Controls: the measured propagation speed against A/3, the profile against
//! sech^2, and the two KdV invariants (mass, energy). Null: the same initial
//! data with the nonlinear term switched off must disperse, so persistence is
//! not an artefact of the initial condition.
//!
//! Falsifier: a speed that misses A/3, a profile that departs from sech^2, or a
//! null that does not spread.

use crate::fft::fft1d;
use std::f64::consts::PI;

/// A periodic KdV field stored in the integrating-factor variable
/// `w = uhat * exp(-i delta k^3 t)`, so the dispersive term is exact.
#[derive(Clone)]
pub struct Kdv {
    pub n: usize,
    pub length: f64,
    pub delta: f64,
    pub nonlinear: bool,
    re: Vec<f64>,
    im: Vec<f64>,
    k: Vec<f64>,
    pub t: f64,
}

fn wavenumbers(n: usize, length: f64) -> Vec<f64> {
    (0..n)
        .map(|m| {
            let s = if m <= n / 2 { m as f64 } else { m as f64 - n as f64 };
            2.0 * PI * s / length
        })
        .collect()
}

impl Kdv {
    /// A one-soliton of amplitude `amplitude` centred at `center`.
    pub fn soliton(n: usize, length: f64, delta: f64, amplitude: f64, center: f64) -> Self {
        assert!(n.is_power_of_two() && n > 8, "n must be a power of two");
        let dx = length / n as f64;
        let half = 0.5 * length;
        let width = (amplitude / (12.0 * delta)).sqrt();
        let mut re: Vec<f64> = (0..n)
            .map(|i| {
                let x = i as f64 * dx;
                let mut d = x - center;
                if d > half {
                    d -= length;
                } else if d < -half {
                    d += length;
                }
                amplitude / (width * d).cosh().powi(2)
            })
            .collect();
        let mut im = vec![0.0f64; n];
        fft1d(&mut re, &mut im, false);
        let k = wavenumbers(n, length);
        Kdv { n, length, delta, nonlinear: true, re, im, k, t: 0.0 }
    }

    /// The physical field at time `t`.
    pub fn field_at(&self, t: f64) -> Vec<f64> {
        let mut re = self.re.clone();
        let mut im = self.im.clone();
        for m in 0..self.n {
            let (s, c) = (self.delta * self.k[m].powi(3) * t).sin_cos();
            let (r0, i0) = (re[m], im[m]);
            re[m] = r0 * c - i0 * s;
            im[m] = r0 * s + i0 * c;
        }
        fft1d(&mut re, &mut im, true);
        re
    }

    pub fn field(&self) -> Vec<f64> { self.field_at(self.t) }

    /// Right-hand side of the integrating-factor equation at `t`.
    fn rhs_at(&self, t: f64, add_re: &[f64], add_im: &[f64], scale: f64) -> (Vec<f64>, Vec<f64>) {
        let n = self.n;
        let mut re = self.re.clone();
        let mut im = self.im.clone();
        for m in 0..n {
            re[m] += scale * add_re[m];
            im[m] += scale * add_im[m];
        }
        // u at this stage.
        let mut ure = vec![0.0f64; n];
        let mut uim = vec![0.0f64; n];
        for m in 0..n {
            let (s, c) = (self.delta * self.k[m].powi(3) * t).sin_cos();
            let (r0, i0) = (re[m], im[m]);
            ure[m] = r0 * c - i0 * s;
            uim[m] = r0 * s + i0 * c;
        }
        fft1d(&mut ure, &mut uim, true);
        // q = u^2.
        let mut qre: Vec<f64> = ure.iter().map(|v| v * v).collect();
        let mut qim = vec![0.0f64; n];
        fft1d(&mut qre, &mut qim, false);
        // 2/3 dealiasing.
        let cut = n / 3;
        for m in (cut + 1)..(n - cut) {
            qre[m] = 0.0;
            qim[m] = 0.0;
        }
        let mut out_re = vec![0.0f64; n];
        let mut out_im = vec![0.0f64; n];
        for m in 0..n {
            let kk = self.k[m];
            let gain = if self.nonlinear { 0.5 } else { 0.0 };
            // -i k q / 2: real = k q_im / 2, imag = -k q_re / 2.
            let ar = gain * kk * qim[m];
            let ai = -gain * kk * qre[m];
            let (s, c) = (-self.delta * kk.powi(3) * t).sin_cos();
            out_re[m] = ar * c - ai * s;
            out_im[m] = ar * s + ai * c;
        }
        (out_re, out_im)
    }

    /// Classical RK4 step on the integrating-factor variable.
    pub fn step(&mut self, dt: f64) {
        let n = self.n;
        let (k1r, k1i) = self.rhs_at(self.t, &vec![0.0; n], &vec![0.0; n], 0.0);
        let (k2r, k2i) = self.rhs_at(self.t + 0.5 * dt, &k1r, &k1i, 0.5 * dt);
        let (k3r, k3i) = self.rhs_at(self.t + 0.5 * dt, &k2r, &k2i, 0.5 * dt);
        let (k4r, k4i) = self.rhs_at(self.t + dt, &k3r, &k3i, dt);
        for m in 0..n {
            let w_scale = dt / 6.0;
            self.re[m] += w_scale * (k1r[m] + 2.0 * k2r[m] + 2.0 * k3r[m] + k4r[m]);
            self.im[m] += w_scale * (k1i[m] + 2.0 * k2i[m] + 2.0 * k3i[m] + k4i[m]);
        }
        self.t += dt;
    }

    pub fn run(&mut self, time: f64, dt: f64) {
        let steps = (time / dt).round() as usize;
        for _ in 0..steps {
            self.step(dt);
        }
    }

    pub fn amplitude(&self) -> f64 {
        self.field().iter().fold(0.0f64, |m, v| m.max(*v))
    }

    /// Peak position with parabolic interpolation, in physical units.
    pub fn center(&self) -> f64 {
        let u = self.field();
        let n = self.n;
        let mut best = 0usize;
        for i in 0..n {
            if u[i] > u[best] {
                best = i;
            }
        }
        let left = u[(best + n - 1) % n];
        let right = u[(best + 1) % n];
        let denom = left - 2.0 * u[best] + right;
        let shift = if denom.abs() > 1e-15 { 0.5 * (left - right) / denom } else { 0.0 };
        let dx = self.length / n as f64;
        (best as f64 + shift) * dx
    }

    /// Mass `int u dx` and energy `int u^2 dx`, both exact KdV invariants.
    pub fn invariants(&self) -> (f64, f64) {
        let u = self.field();
        let dx = self.length / self.n as f64;
        let mass: f64 = u.iter().sum::<f64>() * dx;
        let energy: f64 = u.iter().map(|v| v * v).sum::<f64>() * dx;
        (mass, energy)
    }
}

/// Exact one-soliton profile.
pub fn exact_soliton(x: f64, amplitude: f64, delta: f64, center: f64) -> f64 {
    let width = (amplitude / (12.0 * delta)).sqrt();
    amplitude / (width * (x - center)).cosh().powi(2)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reference() -> Kdv {
        Kdv::soliton(512, 100.0, 1.0, 1.0, 20.0)
    }

    #[test]
    fn speed_matches_the_exact_law() {
        let mut s = reference();
        let c0 = s.center();
        s.run(20.0, 0.01);
        let travelled = s.center() - c0;
        let measured = travelled / 20.0;
        assert!(
            (measured - 1.0 / 3.0).abs() < 0.004,
            "speed {measured} vs 1/3"
        );
    }

    #[test]
    fn profile_stays_a_soliton() {
        let mut s = reference();
        s.run(20.0, 0.01);
        let u = s.field();
        let dx = s.length / s.n as f64;
        let c = s.center();
        let mut worst = 0.0f64;
        for i in 0..s.n {
            let x = i as f64 * dx;
            let want = exact_soliton(x, 1.0, 1.0, c);
            worst = worst.max((u[i] - want).abs());
        }
        assert!(worst < 0.01, "max profile error {worst}");
        assert!((s.amplitude() - 1.0).abs() < 0.01, "amplitude {}", s.amplitude());
    }

    #[test]
    fn invariants_are_conserved() {
        let mut s = reference();
        let (m0, e0) = s.invariants();
        s.run(20.0, 0.01);
        let (m1, e1) = s.invariants();
        assert!((m1 / m0 - 1.0).abs() < 1e-6, "mass drift {}", m1 / m0 - 1.0);
        assert!((e1 / e0 - 1.0).abs() < 1e-6, "energy drift {}", e1 / e0 - 1.0);
    }

    #[test]
    fn width_scales_as_the_inverse_sqrt_delta() {
        // sech^2 has a finite second moment, so the width is measurable.
        let width = |s: &Kdv| {
            let u = s.field();
            let dx = s.length / s.n as f64;
            let c = s.center();
            let mut w = 0.0;
            let mut m = 0.0;
            for i in 0..s.n {
                let x = i as f64 * dx;
                let v = u[i] / 1.0;
                w += v * (x - c) * (x - c);
                m += v;
            }
            (w / m).sqrt()
        };
        let narrow = Kdv::soliton(512, 100.0, 1.0, 1.0, 50.0);
        let wide = Kdv::soliton(512, 100.0, 4.0, 1.0, 50.0);
        let ratio = width(&wide) / width(&narrow);
        assert!((ratio - 2.0).abs() < 0.02, "width ratio {ratio} vs sqrt(4)");
    }

    #[test]
    fn linear_null_disperses_while_the_soliton_persists() {
        let mut linear = reference();
        linear.nonlinear = false;
        linear.run(40.0, 0.01);
        let mut nonlinear = reference();
        nonlinear.run(40.0, 0.01);
        let lr = linear.amplitude();
        let nr = nonlinear.amplitude();
        assert!(lr < 0.8, "linear amplitude {lr} did not disperse");
        assert!(nr > 0.95, "soliton amplitude {nr} decayed");
    }
}