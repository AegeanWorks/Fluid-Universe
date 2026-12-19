//! DH-4 two-way (back-reaction) test: let the 3D texture respond to the family
//! anisotropy and compare the family response with the frozen-texture one-way
//! result of ADR-368.
//!
//! Literal combined action (same units as dh4_coupling_budget.rs):
//!     E = E_n(n) + E_lam(lam) + E_c
//!     E_n     simulation::energy_terms(n, mu, 1, 1)   (includes vol = dx^3)
//!     E_lam   sum_x [ (kappa_l/4) sum_nb (lam - lam_nb)^2 + (mu2/2) d^2 + (u/4) d^4 ]
//!             with d = lam_k - target_k  (target_k = A + 2 c cos(2 pi k/3))
//!     E_c = g sum_x T(n(x)) S(lam(x)),  T = grad2(n) (mean squared neighbour
//!             difference, as in the op2 operator), S = l0^2 + l1^2 + l2^2.
//! Gradients:
//!     dE_c/dlam_k(x) = 2 g T(x) lam_k(x)
//!     dE_c/dn(x)     = (g/3) sum_{y~x} (n(x)-n(y)) (S(x)+S(y))
//!
//! The lambda fields are relaxed with the same fixed-step gradient rule as
//! dh4_transfer_trajectory.rs (DT = 0.05); the texture moves with normalised
//! gradient descent on E_n + E_c, n <- normalize(n - (dt_n/||G||) G), i.e. the
//! same rule as simulation::relax but with an explicit step length dt_n.
//!
//! Modes per background and g:
//!   frozen : n fixed at the snapshot; lambda relaxed 200 sweeps  (one-way)
//!   ctrl   : g = 0; lambda sweeps interleaved with n steps       (drift baseline)
//!   coupled: g > 0; same interleaving with the coupling          (two-way)
//!
//! Usage:
//!   dh4_two_way <N> <mu> <dt_n> <rounds> <sweeps_per_round> <n_steps_per_round> <gs_csv> <label|dir|chunk>...
//! Prints CSV rows; stdout is results/dh4_two_way.csv.

use fluid_universe::simulation::{energy_terms, force_field, normalize_field, Field3};
use std::f64::consts::PI;

const LENGTH: f64 = 10.0;
const A_VAC: f64 = 0.803018;
const R_VAC: f64 = 0.70710;
const DT_L: f64 = 0.05;
const KAPPA_L: f64 = 0.5;
const MU2_L: f64 = 1.0;
const U_L: f64 = 5.0;
const SWEEPS_FROZEN: usize = 200;

fn load_checkpoint(path: &str, n: usize) -> Field3 {
    let bytes = std::fs::read(path).expect("read checkpoint");
    let count = n * n * n;
    assert_eq!(bytes.len(), count * 3 * 8, "checkpoint size mismatch");
    let mut data = vec![[0.0; 3]; count];
    for (i, slot) in data.iter_mut().enumerate() {
        for c in 0..3 {
            let off = (i * 3 + c) * 8;
            slot[c] = f64::from_le_bytes(bytes[off..off + 8].try_into().unwrap());
        }
    }
    Field3 { n, dx: LENGTH / n as f64, data }
}

#[inline]
fn idx(n: usize, x: usize, y: usize, z: usize) -> usize {
    (x * n + y) * n + z
}

fn vacuum_label(a: f64, b: f64) -> usize {
    let phi = b.atan2(a);
    let step = 2.0 * PI / 3.0;
    let shifted = (phi + PI / 3.0).rem_euclid(2.0 * PI);
    ((shifted / step).floor() as i64 % 3) as usize
}

/// Per-site local measures, identical to dh4_transfer_trajectory.rs:
/// z3w = 6-neighbour local triadic order, wall = differing-label fraction,
/// grad2 = mean squared neighbour difference.
fn texture_measures(field: &Field3, z3w: &mut [f64], wall: &mut [f64], grad2: &mut [f64]) {
    let n = field.n;
    for x in 0..n {
        let xp = (x + 1) % n;
        let xm = (x + n - 1) % n;
        for y in 0..n {
            let yp = (y + 1) % n;
            let ym = (y + n - 1) % n;
            for z in 0..n {
                let zp = (z + 1) % n;
                let zm = (z + n - 1) % n;
                let i = idx(n, x, y, z);
                let nb = [
                    idx(n, xp, y, z),
                    idx(n, xm, y, z),
                    idx(n, x, yp, z),
                    idx(n, x, ym, z),
                    idx(n, x, y, zp),
                    idx(n, x, y, zm),
                ];
                let here = field.data[i];
                let l0 = vacuum_label(here[0], here[1]);
                let mut re = 0.0;
                let mut im = 0.0;
                let mut wsum = 0.0;
                let mut differing = 0.0;
                let mut g2 = 0.0;
                for &o in &nb {
                    let v = field.data[o];
                    let rho2 = v[0] * v[0] + v[1] * v[1];
                    let phi = v[1].atan2(v[0]);
                    re += rho2 * (3.0 * phi).cos();
                    im += rho2 * (3.0 * phi).sin();
                    wsum += rho2;
                    if vacuum_label(v[0], v[1]) != l0 {
                        differing += 1.0;
                    }
                    for c in 0..3 {
                        let d = here[c] - v[c];
                        g2 += d * d;
                    }
                }
                z3w[i] = if wsum > 0.0 { (re * re + im * im).sqrt() / wsum } else { 0.0 };
                wall[i] = differing / 6.0;
                grad2[i] = g2 / 6.0;
            }
        }
    }
}

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

fn lambda_fields(n: usize) -> ([Vec<f64>; 3], [Vec<f64>; 3]) {
    let count = n * n * n;
    let c0 = R_VAC * A_VAC;
    let mut lam: [Vec<f64>; 3] = std::array::from_fn(|_| vec![0.0; count]);
    let mut target: [Vec<f64>; 3] = std::array::from_fn(|_| vec![0.0; count]);
    for k in 0..3 {
        let value = A_VAC + 2.0 * c0 * (2.0 * PI * k as f64 / 3.0).cos();
        lam[k].iter_mut().for_each(|v| *v = value);
        target[k].iter_mut().for_each(|v| *v = value);
    }
    (lam, target)
}

fn relax_lambda(
    lam: &mut [Vec<f64>; 3],
    target: &[Vec<f64>; 3],
    n: usize,
    tfield: &[f64],
    g: f64,
    sweeps: usize,
) {
    for _ in 0..sweeps {
        for k in 0..3 {
            let mut next = vec![0.0; n * n * n];
            for x in 0..n {
                let xp = (x + 1) % n;
                let xm = (x + n - 1) % n;
                for y in 0..n {
                    let yp = (y + 1) % n;
                    let ym = (y + n - 1) % n;
                    for z in 0..n {
                        let zp = (z + 1) % n;
                        let zm = (z + n - 1) % n;
                        let i = idx(n, x, y, z);
                        let l = lam[k][i];
                        let nsum = lam[k][idx(n, xp, y, z)]
                            + lam[k][idx(n, xm, y, z)]
                            + lam[k][idx(n, x, yp, z)]
                            + lam[k][idx(n, x, ym, z)]
                            + lam[k][idx(n, x, y, zp)]
                            + lam[k][idx(n, x, y, zm)];
                        let lap = nsum - 6.0 * l;
                        let d = l - target[k][i];
                        let grad = -KAPPA_L * lap
                            + MU2_L * d
                            + U_L * d * d * d
                            + 2.0 * g * tfield[i] * l;
                        next[i] = l - DT_L * grad;
                    }
                }
            }
            lam[k] = next;
        }
    }
}

/// One normalised gradient-descent step on E_n + E_c.
fn texture_step(field: &mut Field3, lam: &[Vec<f64>; 3], g: f64, dt_n: f64, mu: f64) -> f64 {
    let n = field.n;
    let count = n * n * n;
    let mut grad = force_field(field, mu, 1.0, 1.0);
    if g != 0.0 {
        let mut s = vec![0.0; count];
        for i in 0..count {
            s[i] = lam[0][i] * lam[0][i] + lam[1][i] * lam[1][i] + lam[2][i] * lam[2][i];
        }
        for x in 0..n {
            let xp = (x + 1) % n;
            let xm = (x + n - 1) % n;
            for y in 0..n {
                let yp = (y + 1) % n;
                let ym = (y + n - 1) % n;
                for z in 0..n {
                    let zp = (z + 1) % n;
                    let zm = (z + n - 1) % n;
                    let i = idx(n, x, y, z);
                    let nb = [
                        idx(n, xp, y, z),
                        idx(n, xm, y, z),
                        idx(n, x, yp, z),
                        idx(n, x, ym, z),
                        idx(n, x, y, zp),
                        idx(n, x, y, zm),
                    ];
                    let here = field.data[i];
                    let si = s[i];
                    let mut acc = [0.0; 3];
                    for &o in &nb {
                        let w = si + s[o];
                        let there = field.data[o];
                        for c in 0..3 {
                            acc[c] += w * (here[c] - there[c]);
                        }
                    }
                    for c in 0..3 {
                        grad[i][c] += (g / 3.0) * acc[c];
                    }
                }
            }
        }
    }
    let gnorm = grad
        .iter()
        .map(|v| v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
        .sum::<f64>()
        .sqrt();
    if gnorm > 1e-15 {
        let step = dt_n / gnorm;
        for (v, gv) in field.data.iter_mut().zip(grad.iter()) {
            for c in 0..3 {
                v[c] -= step * gv[c];
            }
        }
        normalize_field(field);
    }
    gnorm
}

/// Shape from the k-DFT over interior sites (identical to dh4_transfer_trajectory.rs).
fn read_shape(lam: &[Vec<f64>; 3], n: usize) -> (f64, f64, f64, f64) {
    let mut sum_a = 0.0;
    let mut sum_re = 0.0;
    let mut sum_im = 0.0;
    let mut used = 0.0;
    for x in 2..n - 2 {
        for y in 2..n - 2 {
            for z in 2..n - 2 {
                let i = idx(n, x, y, z);
                sum_a += (lam[0][i] + lam[1][i] + lam[2][i]) / 3.0;
                let mut re = 0.0;
                let mut im = 0.0;
                for k in 0..3 {
                    let angle = -2.0 * PI * k as f64 / 3.0;
                    re += lam[k][i] * angle.cos();
                    im += lam[k][i] * angle.sin();
                }
                sum_re += re / 3.0;
                sum_im += im / 3.0;
                used += 1.0;
            }
        }
    }
    let a = sum_a / used;
    let re = sum_re / used;
    let im = sum_im / used;
    let c = (re * re + im * im).sqrt();
    (c / a, a, c, im.atan2(re))
}

/// RMS of the coupling gradient dE_c/dn per site at the Koide-point lambda and g=1.
fn coupling_force_rms(field: &Field3) -> f64 {
    let n = field.n;
    let count = n * n * n;
    let (lam, _) = lambda_fields(n);
    let s0: f64 = (0..count)
        .map(|i| lam[0][i] * lam[0][i] + lam[1][i] * lam[1][i] + lam[2][i] * lam[2][i])
        .sum::<f64>()
        / count as f64;
    let mut acc = 0.0;
    for x in 0..n {
        let xp = (x + 1) % n;
        let xm = (x + n - 1) % n;
        for y in 0..n {
            let yp = (y + 1) % n;
            let ym = (y + n - 1) % n;
            for z in 0..n {
                let zp = (z + 1) % n;
                let zm = (z + n - 1) % n;
                let i = idx(n, x, y, z);
                let here = field.data[i];
                let nb = [
                    idx(n, xp, y, z),
                    idx(n, xm, y, z),
                    idx(n, x, yp, z),
                    idx(n, x, ym, z),
                    idx(n, x, y, zp),
                    idx(n, x, y, zm),
                ];
                let mut g = [0.0; 3];
                for &o in &nb {
                    let there = field.data[o];
                    for c in 0..3 {
                        g[c] += (2.0 * s0) * (here[c] - there[c]);
                    }
                }
                for c in 0..3 {
                    acc += (g[c] / 3.0) * (g[c] / 3.0);
                }
            }
        }
    }
    (acc / count as f64).sqrt()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(64);
    let mu: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(20.0);
    let dt_n: f64 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(0.02);
    let rounds: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(40);
    let sweeps_per_round: usize = args.get(5).and_then(|s| s.parse().ok()).unwrap_or(5);
    let n_steps_per_round: usize = args.get(6).and_then(|s| s.parse().ok()).unwrap_or(2);
    let gs: Vec<f64> = args
        .get(7)
        .map(|s| s.split(',').map(|v| v.parse().expect("g")).collect())
        .unwrap_or_else(|| vec![0.001, 0.0025, 0.005]);
    let mut specs: Vec<(String, String, String)> = Vec::new();
    for spec in args.iter().skip(8) {
        let parts: Vec<&str> = spec.split('|').collect();
        assert_eq!(parts.len(), 3, "spec must be label|dir|chunk: {spec}");
        specs.push((parts[0].to_string(), parts[1].to_string(), parts[2].to_string()));
    }
    assert!(!specs.is_empty(), "at least one background spec");
    let count = n * n * n;

    println!("# DH-4 two-way (back-reaction) test: coupled texture-family relaxation, literal combined action.");
    println!("# E_c = g sum_x grad2(x) * (l0^2+l1^2+l2^2); dE_c/dn = (g/3) sum_nb (n_x-n_y)(S_x+S_y); dE_c/dl_k = 2 g T l_k.");
    println!("# n: mu={mu}, k=1, kappa=1, normalised GD dt_n={dt_n}; lambda: DT={DT_L}, kappa_l={KAPPA_L}, mu2={MU2_L}, u={U_L}.");
    println!("# protocol: {rounds} rounds x ({sweeps_per_round} lambda sweeps + {n_steps_per_round} n steps); frozen = {SWEEPS_FROZEN} lambda sweeps on fixed n.");
    println!("# columns: kind,label,g,mode,r,a,c,phase,delta_r,grad2,z3w,wall,E_n_site,force_ratio,couple_rms");
    for (label, dir, chunk_s) in &specs {
        let chunk: usize = chunk_s.parse().expect("chunk");
        let field0 = load_checkpoint(&format!("{dir}/field_{chunk}.bin"), n);
        let mut z3w = vec![0.0; count];
        let mut wall = vec![0.0; count];
        let mut grad2 = vec![0.0; count];
        texture_measures(&field0, &mut z3w, &mut wall, &mut grad2);
        let e0 = energy_terms(&field0, mu, 1.0, 1.0).total / count as f64;
        let g0 = force_field(&field0, mu, 1.0, 1.0);
        let g0_rms = (g0.iter().map(|v| v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sum::<f64>()
            / count as f64)
            .sqrt();
        let c_rms = coupling_force_rms(&field0);
        println!(
            "bg,{label},0,none,0,0,0,0,0,{:.6},{:.4},{:.4},{e0:.6},{:.4},{c_rms:.6}",
            mean(&grad2),
            mean(&z3w),
            mean(&wall),
            g0_rms / c_rms
        );

        // ---- coupled control (g = 0): texture drift baseline ----
        let (r_ctrl, grad2_ctrl, z3w_ctrl, wall_ctrl, e_ctrl) = {
            let mut field_c = field0.clone();
            let (mut lam_c, target_c) = lambda_fields(n);
            let mut z = vec![0.0; count];
            let mut w = vec![0.0; count];
            let mut g2 = vec![0.0; count];
            let mut tfield = grad2.clone();
            for _ in 0..rounds {
                relax_lambda(&mut lam_c, &target_c, n, &tfield, 0.0, sweeps_per_round);
                for _ in 0..n_steps_per_round {
                    texture_step(&mut field_c, &lam_c, 0.0, dt_n, mu);
                }
                texture_measures(&field_c, &mut z, &mut w, &mut g2);
                tfield.copy_from_slice(&g2);
            }
            relax_lambda(&mut lam_c, &target_c, n, &tfield, 0.0, SWEEPS_FROZEN);
            let (r_c, _a_c, _c_c, _p_c) = read_shape(&lam_c, n);
            let ec = energy_terms(&field_c, mu, 1.0, 1.0).total / count as f64;
            (r_c, mean(&g2), mean(&z), mean(&w), ec)
        };
        println!(
            "run,{label},0.0000,ctrl,{r_ctrl:.9},0,0,0,{:+.9},{grad2_ctrl:.6},{z3w_ctrl:.4},{wall_ctrl:.4},{e_ctrl:.6},0,0",
            r_ctrl - R_VAC
        );

        for &g in &gs {
            let ratio = g * c_rms / g0_rms;
            // ---- frozen one-way ----
            let (mut lam, target) = lambda_fields(n);
            let t_frozen = grad2.clone();
            relax_lambda(&mut lam, &target, n, &t_frozen, g, SWEEPS_FROZEN);
            let (r_f, a_f, c_f, p_f) = read_shape(&lam, n);
            println!(
                "run,{label},{g:.4},frozen,{r_f:.9},{a_f:.6},{c_f:.6},{p_f:.6},{:+.9},{:.6},{:.4},{:.4},{e0:.6},{ratio:.4},0",
                r_f - R_VAC,
                mean(&grad2),
                mean(&z3w),
                mean(&wall)
            );

            // ---- coupled with g ----
            let mut field_g = field0.clone();
            let (mut lam_g, target_g) = lambda_fields(n);
            let mut z = vec![0.0; count];
            let mut w = vec![0.0; count];
            let mut g2 = vec![0.0; count];
            let mut tfield = grad2.clone();
            let mut last_gnorm = 0.0;
            for _ in 0..rounds {
                relax_lambda(&mut lam_g, &target_g, n, &tfield, g, sweeps_per_round);
                for _ in 0..n_steps_per_round {
                    last_gnorm = texture_step(&mut field_g, &lam_g, g, dt_n, mu);
                }
                texture_measures(&mut field_g, &mut z, &mut w, &mut g2);
                tfield.copy_from_slice(&g2);
            }
            relax_lambda(&mut lam_g, &target_g, n, &tfield, g, SWEEPS_FROZEN);
            let (r_g, a_g, c_g, p_g) = read_shape(&lam_g, n);
            let eg = energy_terms(&field_g, mu, 1.0, 1.0).total / count as f64;
            println!(
                "run,{label},{g:.4},coupled,{r_g:.9},{a_g:.6},{c_g:.6},{p_g:.6},{:+.9},{:.6},{:.4},{:.4},{eg:.6},{ratio:.4},{last_gnorm:.6}",
                r_g - R_VAC - (r_ctrl - R_VAC),
                mean(&g2),
                mean(&z),
                mean(&w)
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn koide_shape_reads_back_and_coupling_gradient_zero_for_uniform_field() {
        let n = 8;
        let (lam, _) = lambda_fields(n);
        let (r, a, c, phase) = read_shape(&lam, n);
        assert!((r - R_VAC).abs() < 1e-12, "r {r}");
        assert!((a - A_VAC).abs() < 1e-12, "a {a}");
        assert!((c - R_VAC * A_VAC).abs() < 1e-12, "c {c}");
        assert!(phase.abs() < 1e-12);
        // uniform field: dE_c/dn = 0
        let mut field = Field3 {
            n,
            dx: LENGTH / n as f64,
            data: vec![[0.0, 0.0, 1.0]; n * n * n],
        };
        let g = texture_step(&mut field, &lam, 0.001, 0.01, 20.0);
        assert_eq!(g, 0.0);
    }
}
