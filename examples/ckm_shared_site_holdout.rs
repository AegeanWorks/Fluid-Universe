//! Fit only |V_us| in a shared rank-one site breaking model.

use fluid_universe::mass_convention::{down_masses_mz, up_masses_mz};
use std::f64::consts::TAU;

type C = (f64, f64);
type Mixing = [[C; 3]; 3];
const V_US: f64 = 0.2243;
const V_CB: f64 = 0.0422;
const V_UB: f64 = 0.00394;

fn bisect(mut lo: f64, mut hi: f64, negative: impl Fn(f64) -> bool) -> f64 {
    for _ in 0..60 {
        let mid = (lo + hi) / 2.0;
        if mid == lo || mid == hi {
            return mid;
        }
        if negative(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

// Columns, stored as an array of vectors, in ascending eigenvalue order.
// For D + g/3 * 11^T the secular function is strictly increasing between
// its poles; the eigenvalues interlace D for positive g.
fn eigensystem(d: [f64; 3], g: f64) -> ([f64; 3], [[f64; 3]; 3]) {
    if g == 0.0 {
        return (d, std::array::from_fn(|i| std::array::from_fn(|j| f64::from(i == j))));
    }
    let lambda = std::array::from_fn(|i| {
        let lo = d[i];
        let hi = if i < 2 { d[i + 1] } else { d[2] + g };
        bisect(lo, hi, |x| 1.0 + g / 3.0 * d.iter().map(|m| 1.0 / (m - x)).sum::<f64>() < 0.0)
    });
    let vectors = lambda.map(|x| {
        let a = d.map(|m| 1.0 / (x - m));
        let norm = a[0].hypot(a[1]).hypot(a[2]);
        a.map(|v| v / norm)
    });
    (lambda, vectors)
}

fn predictions(up: [f64; 3], down: [f64; 3], strengths: [f64; 2], offset: usize) -> (Mixing, f64) {
    let (u_mass, u) = eigensystem(up, strengths[0]);
    let (d_mass, d) = eigensystem(down, strengths[1]);
    let phases: [(f64, f64); 3] = std::array::from_fn(|j| (TAU * (offset * j) as f64 / 3.0).sin_cos());
    let mixing = std::array::from_fn(|i| std::array::from_fn(|k| {
        (0..3).fold((0.0, 0.0), |(re, im), j| {
            let p = u[i][j] * d[k][j];
            let (s, c) = phases[j];
            (re + p * c, im + p * s)
        })
    }));
    let drift = u_mass.into_iter().chain(d_mass).zip(up.into_iter().chain(down))
        .map(|(actual, input)| (actual / input - 1.0).abs())
        .fold(0.0, f64::max);
    (mixing, drift)
}

fn abs((x, y): C) -> f64 { x.hypot(y) }

fn mul((a, b): C, (c, d): C) -> C { (a * c - b * d, a * d + b * c) }

fn jarlskog(v: Mixing) -> f64 {
    let (re, im) = mul(v[0][1], v[1][0]);
    mul(mul(v[0][0], v[1][1]), (re, -im)).1
}

fn first_crossing(train: impl Fn(f64) -> f64) -> Option<f64> {
    let mut lo = 0.0;
    for i in 1..=1024 {
        let hi = 0.1 * f64::from(i) / 1024.0;
        if train(hi) >= V_US {
            return Some(bisect(lo, hi, |g| train(g) < V_US));
        }
        lo = hi;
    }
    None
}

fn main() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    println!("scale_law,site_offset,fit_status,strength_up_gev,strength_down_gev,v_us_fit,v_cb_pred,v_cb_target,v_ub_pred,v_ub_target,abs_j,max_relative_mass_shift");
    for (law, scales) in [("equal_gev", [down[2]; 2]), ("equal_heavy_fraction", [up[2], down[2]])] {
        for offset in [0, 1] {
            let evaluate = |g| predictions(up, down, scales.map(|s| s * g), offset);
            let Some(g) = first_crossing(|g| abs(evaluate(g).0[0][1])) else {
                println!("{law},{offset},no_bracket,,,,,{V_CB},,{V_UB},,");
                continue;
            };
            let (v, drift) = evaluate(g);
            let us = abs(v[0][1]);
            assert!((us - V_US).abs() < 1e-10);
            println!("{law},{offset},fit,{:.12},{:.12},{us:.12},{:.12},{V_CB},{:.12},{V_UB},{:.12e},{drift:.12}",
                g * scales[0], g * scales[1], abs(v[1][2]), abs(v[0][2]), jarlskog(v).abs());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eigensystem_satisfies_original_matrix_and_is_orthonormal() {
        for d in [up_masses_mz(), down_masses_mz()] {
            let g = 0.01 * d[2];
            let (lambda, u) = eigensystem(d, g);
            for (i, v) in u.iter().enumerate() {
                for (j, w) in u.iter().enumerate() {
                    assert!((v.iter().zip(w).map(|(a, b)| a * b).sum::<f64>() - f64::from(i == j)).abs() < 1e-11);
                }
                for j in 0..3 {
                    let row_product: f64 = (0..3).map(|k| (f64::from(j == k) * d[j] + g / 3.0) * v[k]).sum();
                    assert!((row_product - lambda[i] * v[j]).abs() < 1e-10);
                }
            }
        }
    }

    #[test]
    fn zero_breaking_has_no_mixing_and_opposite_sites_are_cp_conjugates() {
        let (zero, drift) = predictions(up_masses_mz(), down_masses_mz(), [0.0; 2], 1);
        assert_eq!(drift, 0.0);
        for (i, row) in zero.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                assert!((abs(v) - f64::from(i == j)).abs() < 1e-15);
            }
        }
        let get = |offset| predictions(up_masses_mz(), down_masses_mz(), [0.03, 0.02], offset).0;
        let j = jarlskog(get(1));
        assert!(j.abs() > 1e-10);
        assert!((j + jarlskog(get(2))).abs() < 1e-15);
        assert_eq!(jarlskog(get(0)), 0.0);
    }
}
