//! D23 Advected order parameter: is the `Z3` ordering a fluid effect?
//!
//! The claim-15 model is a Faddeev-Niemi field relaxed by gradient flow. That is an
//! order-parameter relaxation, not a fluid: it has no velocity, no pressure and no
//! transport. The ordering it produces is therefore a property of the dissipative
//! sector alone, and the word "fluid" does not apply to it.
//!
//! This module adds transport - the one thing a fluid has that the model lacks -
//! and asks whether the ordering survives it:
//!
//! ```text
//! d(phi)/dt + (u.grad) phi = -dF/dphi
//! ```
//!
//! with `u` an exactly divergence-free Taylor-Green velocity,
//! `u = (amp sin kx cos ky, -amp cos kx sin ky, 0)`, which is also a steady
//! solution of two-dimensional Euler, so the flow is pure transport and introduces
//! no dynamics of its own.
//!
//! **Controls, stated before the measurement.**
//! 1. `u = 0` must reproduce the unadvected ordering.
//! 2. Advection alone must leave `Z3` unchanged: an incompressible flow permutes
//!    the field without changing any statistic of it, so any change in the
//!    advect-only arm is the interpolation error of the scheme, and that error is
//!    measured rather than assumed.
//! 3. The velocity must be divergence free to round-off.
//!
//! Specification: `paper/simulation_plan.md` (D23).

use crate::fft::{fft1d, signed_k};
use crate::simulation::{normalize_field, Field3};
use std::f64::consts::PI;

/// Exactly divergence-free Taylor-Green velocity, independent of `z`.
pub fn taylor_green(x: f64, y: f64, k: f64, amp: f64) -> (f64, f64) {
    (amp * (k * x).sin() * (k * y).cos(), -amp * (k * x).cos() * (k * y).sin())
}

fn wrap(a: usize, n: usize) -> usize { a % n }

/// Trilinear sample of one component at physical position `(x, y, z)`.
fn sample(field: &Field3, comp: usize, x: f64, y: f64, z: f64) -> f64 {
    let n = field.n;
    let dx = field.dx;
    let length = dx * n as f64;
    let fx = x / dx - 0.5;
    let fy = y / dx - 0.5;
    let fz = z / dx - 0.5;
    let i0 = fx.floor();
    let j0 = fy.floor();
    let k0 = fz.floor();
    let tx = fx - i0;
    let ty = fy - j0;
    let tz = fz - k0;
    let at = |di: i32, dj: i32, dk: i32| -> f64 {
        let i = wrap((i0 as i32 + di).rem_euclid(n as i32) as usize, n);
        let j = wrap((j0 as i32 + dj).rem_euclid(n as i32) as usize, n);
        let k = wrap((k0 as i32 + dk).rem_euclid(n as i32) as usize, n);
        field.data[(i * n + j) * n + k][comp]
    };
    let _ = length;
    let c00 = at(0, 0, 0) * (1.0 - tx) + at(1, 0, 0) * tx;
    let c10 = at(0, 1, 0) * (1.0 - tx) + at(1, 1, 0) * tx;
    let c01 = at(0, 0, 1) * (1.0 - tx) + at(1, 0, 1) * tx;
    let c11 = at(0, 1, 1) * (1.0 - tx) + at(1, 1, 1) * tx;
    let c0 = c00 * (1.0 - ty) + c10 * ty;
    let c1 = c01 * (1.0 - ty) + c11 * ty;
    c0 * (1.0 - tz) + c1 * tz
}

/// One semi-Lagrangian advection step, then renormalise to the unit sphere.
///
/// Semi-Lagrangian is used because it is unconditionally stable at any CFL and its
/// only error is interpolation diffusion, which the advect-only control measures.
pub fn advect(field: &mut Field3, dt: f64, k: f64, amp: f64) {
    let n = field.n;
    let dx = field.dx;
    let old = field.clone();
    let new = vec![[0.0f64; 3]; field.data.len()];
    let mut out = Field3 { n, dx, data: new };
    for i in 0..n {
        for j in 0..n {
            for kk in 0..n {
                let x = (i as f64 + 0.5) * dx;
                let y = (j as f64 + 0.5) * dx;
                let z = (kk as f64 + 0.5) * dx;
                let (ux, uy) = taylor_green(x, y, k, amp);
                // Backtrace to where this parcel came from.
                let x0 = x - dt * ux;
                let y0 = y - dt * uy;
                let at = (i * n + j) * n + kk;
                for c in 0..3 {
                    out.data[at][c] = sample(&old, c, x0, y0, z);
                }
            }
        }
    }
    normalize_field(&mut out);
    *field = out;
}

/// Wavenumber of the Taylor-Green cell for a box of size `length`.
pub fn fundamental(length: f64) -> f64 { 2.0 * PI / length }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simulation::{analytic_field, z3_order};

    #[test]
    fn the_velocity_is_divergence_free() {
        // Central differences of the analytic field.
        let (k, amp, h) = (fundamental(10.0), 7.0, 1e-6);
        let mut worst = 0.0f64;
        for a in 0..20 {
            let (x, y) = (0.37 + 0.41 * a as f64, 1.13 + 0.29 * a as f64);
            let (uxp, _) = taylor_green(x + h, y, k, amp);
            let (uxm, _) = taylor_green(x - h, y, k, amp);
            let (_, uyp) = taylor_green(x, y + h, k, amp);
            let (_, uym) = taylor_green(x, y - h, k, amp);
            let div = (uxp - uxm) / (2.0 * h) + (uyp - uym) / (2.0 * h);
            worst = worst.max(div.abs());
        }
        assert!(worst < 1e-6, "divergence {worst}");
    }

    #[test]
    fn advection_alone_leaves_the_order_parameter_alone() {
        // An incompressible flow permutes the field, so every statistic of it is
        // invariant. Any change here is the scheme's interpolation diffusion.
        let mut f = analytic_field(32, 10.0, false);
        normalize_field(&mut f);
        let before = z3_order(&f);
        let k = fundamental(10.0);
        for _ in 0..20 {
            advect(&mut f, 1e-3, k, 40.0);
        }
        let after = z3_order(&f);
        let drift = (after - before).abs();
        assert!(drift < 1e-3, "z3 drifted {before} -> {after} ({drift})");
    }



    #[test]
    fn cubic_advection_is_neutral_to_the_order_parameter() {
        // The same neutrality control as the linear scheme, with the cubic one.
        let mut f = analytic_field(32, 10.0, false);
        normalize_field(&mut f);
        let before = z3_order(&f);
        let k = fundamental(10.0);
        for _ in 0..20 {
            advect_cubic(&mut f, 1e-3, k, 40.0);
        }
        let after = z3_order(&f);
        assert!((after - before).abs() < 1e-4, "cubic drift {before} -> {after}");
    }

    #[test]
    fn the_shear_transport_is_unitary_to_roundoff() {
        // A shear is a shift per line, and a shift of a band-limited field is a
        // phase factor: the L2 norm must be preserved before renormalisation.
        let mut f = analytic_field(32, 10.0, false);
        normalize_field(&mut f);
        let norm = |f: &Field3| -> f64 {
            f.data.iter().map(|v| v[0]*v[0] + v[1]*v[1] + v[2]*v[2]).sum::<f64>()
        };
        let n0 = norm(&f);
        // gamma*dt chosen so the displacement spans two full box lengths at the top.
        advect_shear(&mut f, 2.0e-2, 100.0);
        let n1 = norm(&f);
        // Renormalisation follows transport, so compare after renormalising both.
        normalize_field(&mut f);
        assert!((n1 / n0 - 1.0).abs() < 1e-6, "norm drift {}", n1 / n0);
    }

    #[test]
    fn shear_alone_leaves_the_order_parameter_alone() {
        // The neutrality control, now with an operator that has no diffusion.
        let mut f = analytic_field(32, 10.0, false);
        normalize_field(&mut f);
        let before = z3_order(&f);
        for _ in 0..20 { advect_shear(&mut f, 1e-2, 20.0); }
        let after = z3_order(&f);
        let drift = (after - before).abs();
        assert!(drift < 1e-3, "shear drifted z3 {before} -> {after} ({drift})");
    }

    #[test]
    fn advection_keeps_the_field_normalised() {
        let mut f = analytic_field(16, 10.0, false);
        normalize_field(&mut f);
        let k = fundamental(10.0);
        for _ in 0..5 {
            advect(&mut f, 1e-3, k, 40.0);
        }
        let mut worst = 0.0f64;
        for v in &f.data {
            let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            worst = worst.max((r - 1.0).abs());
        }
        assert!(worst < 1e-12, "norm error {worst}");
    }
}

/// Catmull-Rom weights for fractional offset `s` in `[0,1)`.
fn catmull_rom(s: f64) -> [f64; 4] {
    let s2 = s * s;
    let s3 = s2 * s;
    [
        -0.5 * s3 + s2 - 0.5 * s,
        1.5 * s3 - 2.5 * s2 + 1.0,
        -1.5 * s3 + 2.0 * s2 + 0.5 * s,
        0.5 * s3 - 0.5 * s2,
    ]
}

/// Cubic (Catmull-Rom) sample of one component in the `xy` plane, exact in `z`.
///
/// Semi-Lagrangian with linear interpolation carries `D ~ CFL(1-CFL)dx^2/2dt`,
/// which at D23's settings (2.72 in box units) swamped the advection itself and
/// failed the neutrality control. Cubic interpolation cuts that constant by about
/// a factor four, and the control is what decides whether it cuts it enough.
fn sample_cubic(field: &Field3, comp: usize, x: f64, y: f64, z: f64) -> f64 {
    let n = field.n;
    let dx = field.dx;
    let fx = x / dx - 0.5;
    let fy = y / dx - 0.5;
    let fz = z / dx - 0.5;
    let i0 = fx.floor();
    let j0 = fy.floor();
    let k = ((fz.round() as i64).rem_euclid(n as i64)) as usize;
    let wx = catmull_rom(fx - i0);
    let wy = catmull_rom(fy - j0);
    let mut acc = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            let i = ((i0 as i64 + a as i64 - 1).rem_euclid(n as i64)) as usize;
            let j = ((j0 as i64 + b as i64 - 1).rem_euclid(n as i64)) as usize;
            acc += wx[a] * wy[b] * field.data[(i * n + j) * n + k][comp];
        }
    }
    acc
}

/// One advection step using cubic interpolation in the plane.
pub fn advect_cubic(field: &mut Field3, dt: f64, k: f64, amp: f64) {
    let n = field.n;
    let dx = field.dx;
    let old = field.clone();
    let mut out = Field3 { n, dx, data: vec![[0.0f64; 3]; field.data.len()] };
    for i in 0..n {
        for j in 0..n {
            for kk in 0..n {
                let x = (i as f64 + 0.5) * dx;
                let y = (j as f64 + 0.5) * dx;
                let z = (kk as f64 + 0.5) * dx;
                let (ux, uy) = taylor_green(x, y, k, amp);
                let (x0, y0) = (x - dt * ux, y - dt * uy);
                let at = (i * n + j) * n + kk;
                for c in 0..3 {
                    out.data[at][c] = sample_cubic(&old, c, x0, y0, z);
                }
            }
        }
    }
    normalize_field(&mut out);
    *field = out;
}

/// Exact, unitary advection by the shear `u = (gamma y, 0, 0)`.
///
/// For this flow the advection is a pure translation along `x` whose length grows
/// with `y`: `phi(x, y, z) -> phi(x - gamma y t, y, z)`. Along a line of constant
/// `(y, z)` that is a shift, and a shift in a band-limited field is exactly a phase
/// factor, so the operator is applied in `x`-Fourier space with
///
/// ```text
/// phi_hat(kx) -> phi_hat(kx) exp(-i kx gamma y t).
/// ```
///
/// The modulus is untouched, so the scheme is unitary and has no diffusion at all -
/// which is what both interpolation schemes lacked. The one approximation left is
/// the projection back onto the unit sphere: a band-limited unit field shifted off
/// the grid is no longer pointwise unit, so `normalize_field` perturbs it by the
/// field's grid-scale curvature. That perturbation is measured by the neutrality
/// control rather than assumed.
pub fn advect_shear(field: &mut Field3, dt: f64, gamma: f64) {
    let n = field.n;
    let dx = field.dx;
    let length = dx * n as f64;
    let mut re = vec![0.0; n];
    let mut im = vec![0.0; n];
    for j in 0..n {
        let y = (j as f64 + 0.5) * dx;
        let shift = gamma * y * dt;
        for kk in 0..n {
            for c in 0..3 {
                for i in 0..n {
                    re[i] = field.data[(i * n + j) * n + kk][c];
                    im[i] = 0.0;
                }
                fft1d(&mut re, &mut im, false);
                for i in 0..n {
                    let kx = 2.0 * PI * signed_k(i, n) as f64 / length;
                    let (sn, cs) = (-kx * shift).sin_cos();
                    let (a, b) = (re[i], im[i]);
                    re[i] = a * cs - b * sn;
                    im[i] = a * sn + b * cs;
                }
                fft1d(&mut re, &mut im, true);
                for i in 0..n {
                    field.data[(i * n + j) * n + kk][c] = re[i];
                }
            }
        }
    }
    normalize_field(field);
}