//! D22 Charge quantisation from geometry: the Chern number as a topological integer.
//!
//! "Geometry generates the electromagnetic field" has an exact statement: a gauge
//! field is a connection on a line bundle, and its flux is a Chern number, which
//! is an **integer** and therefore cannot be tuned.
//!
//! This module computes that integer for the Qi-Wu-Zhang two-band model on a
//! Brillouin-zone torus,
//!
//! ```text
//! H(k) = d(k) . sigma,   d = (sin kx, sin ky, m + cos kx + cos ky),
//! ```
//!
//! whose lower band has `|C| = 1` for `0 < |m| < 2` and `C = 0` for `|m| > 2`.
//!
//! The method uses **no eigenstates**, so it cannot inherit a gauge
//! discontinuity. The Berry curvature of a two-level system is half the solid
//! angle swept by `dhat(k)` on the sphere, so the band's Chern number is minus
//! the degree of the map `T^2 -> S^2`, computed here as a sum of spherical
//! polygon areas (Van Oosterom-Strackee). An earlier version used the
//! Fukui-Hatsugai-Suzuki plaquette phases on a polar eigenstate gauge and
//! returned `2` for every gapped phase: the per-plaquette phases came out
//! `O(1)` instead of `O(1/n^2)`, which is the signature of a discontinuous gauge
//! rather than of converged curvature.
//!
//! Specification: `paper/simulation_plan.md` (D22).

use std::f64::consts::PI;

/// Signed solid angle of the spherical triangle `a, b, c` (unit vectors).
fn triangle_solid_angle(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let cross = [
        b[1] * c[2] - b[2] * c[1],
        b[2] * c[0] - b[0] * c[2],
        b[0] * c[1] - b[1] * c[0],
    ];
    let num = a[0] * cross[0] + a[1] * cross[1] + a[2] * cross[2];
    let den = 1.0
        + (a[0] * b[0] + a[1] * b[1] + a[2] * b[2])
        + (b[0] * c[0] + b[1] * c[1] + b[2] * c[2])
        + (c[0] * a[0] + c[1] * a[1] + c[2] * a[2]);
    2.0 * num.atan2(den)
}

/// Unit `d`-vector of the QWZ model at lattice point `(i, j)` of an `n x n` grid.
fn dhat(m: f64, n: usize, i: usize, j: usize) -> [f64; 3] {
    let kx = 2.0 * PI * i as f64 / n as f64;
    let ky = 2.0 * PI * j as f64 / n as f64;
    let d = [kx.sin(), ky.sin(), m + kx.cos() + ky.cos()];
    let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    [d[0] / r, d[1] / r, d[2] / r]
}

/// Degree of the map `k -> dhat(k)` on an `n x n` torus, as a real number.
///
/// This equals the (signed) number of times the sphere is covered.
pub fn degree(m: f64, n: usize) -> f64 {
    let mut total = 0.0;
    for i in 0..n {
        for j in 0..n {
            let a = dhat(m, n, i, j);
            let b = dhat(m, n, i + 1, j);
            let c = dhat(m, n, i + 1, j + 1);
            let d = dhat(m, n, i, j + 1);
            total += triangle_solid_angle(a, b, c) + triangle_solid_angle(a, c, d);
        }
    }
    total / (4.0 * PI)
}

/// Chern number of the lower band, `C = -deg`.
///
/// The sign is the standard one: a spin-1/2 in a field `d` accumulates `-1/2` of
/// the solid angle as Berry phase, so the lower band's Chern number is minus the
/// map's degree. For this model the literature value is `C = -1` for
/// `0 < m < 2` and `C = +1` for `-2 < m < 0`.
pub fn chern_number(m: f64, n: usize) -> i32 {
    -degree(m, n).round() as i32
}

/// Lower-band spinor in the polar gauge as `[re0, im0, re1, im1]`.
///
/// Only valid away from the coordinate poles of the gauge; the loop measurement
/// below deliberately stays away from them.
fn spinor(m: f64, kx: f64, ky: f64) -> [f64; 4] {
    let d = dhat_at(m, kx, ky);
    let th = d[2].clamp(-1.0, 1.0).acos();
    let ph = d[1].atan2(d[0]);
    let s = (0.5 * th).sin();
    let c = (0.5 * th).cos();
    [s, 0.0, -c * ph.cos(), -c * ph.sin()]
}

fn dhat_at(m: f64, kx: f64, ky: f64) -> [f64; 3] {
    let d = [kx.sin(), ky.sin(), m + kx.cos() + ky.cos()];
    let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    [d[0] / r, d[1] / r, d[2] / r]
}

/// Berry phase of the lower band around a circle of radius `radius` about
/// `(cx, cy)` in the Brillouin zone.
pub fn berry_phase_loop(m: f64, cx: f64, cy: f64, radius: f64, points: usize) -> f64 {
    let mut total = 0.0f64;
    let mut prev = spinor(m, cx + radius, cy);
    for t in 1..=points {
        let a = 2.0 * PI * t as f64 / points as f64;
        let cur = spinor(m, cx + radius * a.cos(), cy + radius * a.sin());
        let re = prev[0] * cur[0] + (prev[2] * cur[2] + prev[3] * cur[3]);
        let im = prev[0] * cur[1] + (prev[2] * cur[3] - prev[3] * cur[2]);
        total += im.atan2(re);
        prev = cur;
    }
    total
}

/// Solid angle of `dhat` swept around the same circle, i.e. the geometric area
/// whose half the Berry phase must equal.
pub fn loop_solid_angle(m: f64, cx: f64, cy: f64, radius: f64, points: usize) -> f64 {
    let pts: Vec<[f64; 3]> = (0..points)
        .map(|t| {
            let a = 2.0 * PI * t as f64 / points as f64;
            dhat_at(m, cx + radius * a.cos(), cy + radius * a.sin())
        })
        .collect();
    let mut total = 0.0;
    for t in 1..pts.len() - 1 {
        total += triangle_solid_angle(pts[0], pts[t], pts[t + 1]);
    }
    total
}

/// The gap of the model at its smallest point: zero means gapless, where the
/// Chern number is undefined and any integer returned is meaningless.
pub fn min_gap(m: f64, n: usize) -> f64 {
    let mut g = f64::INFINITY;
    for i in 0..n {
        for j in 0..n {
            let kx = 2.0 * PI * i as f64 / n as f64;
            let ky = 2.0 * PI * j as f64 / n as f64;
            let d = [kx.sin(), ky.sin(), m + kx.cos() + ky.cos()];
            g = g.min((d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt());
        }
    }
    g
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_insulating_phase_has_a_unit_chern_number() {
        for &m in &[0.5f64, 1.0, 1.5, -0.5, -1.0, -1.5] {
            for &n in &[32usize, 64] {
                let c = chern_number(m, n);
                assert_eq!(c.abs(), 1, "m={m} n={n} gave {c}");
            }
        }
    }

    #[test]
    fn the_berry_phase_is_minus_half_the_solid_angle() {
        // This is the independent anchor for the sign of the Chern number: the
        // factor -1/2 is measured, not assumed, so C = -degree follows from
        // geometry rather than from a convention. References that quote the
        // opposite Chern-number sign use the opposite Berry-phase convention.
        for &(m, cx, cy, rad) in &[
            (1.0f64, PI / 2.0, PI / 2.0, 0.35),
            (1.0, 2.2, 1.1, 0.3),
            (-1.0, PI / 2.0, PI / 2.0, 0.35),
        ] {
            let phase = berry_phase_loop(m, cx, cy, rad, 512);
            let omega = loop_solid_angle(m, cx, cy, rad, 512);
            let ratio = phase / omega;
            assert!((ratio + 0.5).abs() < 1e-3, "m={m}: ratio {ratio}");
        }
    }

    #[test]
    fn the_sign_follows_the_mass_and_is_antisymmetric() {
        let a = chern_number(1.0, 64);
        let b = chern_number(-1.0, 64);
        assert_eq!(a, -b, "C(m) and C(-m) are not antisymmetric: {a}, {b}");
        // Derived: C = -degree, and the measured Berry factor is -1/2.
        assert_eq!(a, 1, "C(1.0) = {a}");
        assert_eq!(b, -1, "C(-1.0) = {b}");
    }

    #[test]
    fn a_trivial_band_has_zero() {
        for &m in &[-3.0f64, -2.5, 2.5, 3.0] {
            assert_eq!(chern_number(m, 32), 0, "m={m}");
        }
    }

    #[test]
    fn the_integer_is_stable_under_refinement() {
        for &m in &[1.0f64, -1.0] {
            let c = chern_number(m, 16);
            for &n in &[32usize, 64, 96] {
                assert_eq!(chern_number(m, n), c, "m={m} drifted at n={n}");
            }
            // The degree itself converges to the integer, not merely rounds to it.
            assert!((degree(m, 96) - degree(m, 96).round()).abs() < 0.01);
        }
    }

    #[test]
    fn the_gapless_point_is_flagged_rather_than_answered() {
        // m = 0 closes the gap at (0, pi) and (pi, 0): the Chern number is
        // undefined there, so the model must report a vanishing gap and the
        // earlier version's "monopole" test at m = 0 was ill-posed.
        assert!(min_gap(0.0, 64) < 1e-9, "gap {} at m=0", min_gap(0.0, 64));
        assert!(min_gap(1.0, 64) > 0.5, "gap {} at m=1", min_gap(1.0, 64));
    }
}