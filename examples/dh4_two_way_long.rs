//! DH-4 long two-way (back-reaction) test: coupled texture-family relaxation
//! to longer times, with frozen responses evaluated on the final textures
//! (route 1, follow-up to ADR-371).
//!
//! Literal combined action (same units as dh4_coupling_budget.rs):
//!     E = E_n(n) + E_lam(lam) + E_c,     E_c = g sum_x grad2(n) S(lam),
//!     S = l0^2 + l1^2 + l2^2, S0 = 3.868990 at the Koide point.
//! Gradients: dE_c/dlam_k = 2 g T(x) lam_k; dE_c/dn = (g/3) sum_nb (n_x-n_y)(S_x+S_y).
//!
//! Protocol: blocks of (lambda sweeps at the current grad2 field, then
//! normalised-GD texture steps dt_n); a g=0 control with the same texture
//! steps; frozen one-way responses (200 lambda sweeps) on the initial
//! snapshot, the final control texture, and the final coupled texture.
//!
//! Usage:
//!   dh4_two_way_long <N> <mu> <dt_n> <blocks> <sweeps_per_block> <n_steps_per_block> <gs_csv> <label|dir|chunk>...
//! Prints CSV rows; stdout is results/dh4_two_way_long.csv.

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
    dt_l: f64,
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
                        next[i] = l - dt_l * grad;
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

struct RunResult {
    r: f64,
    mean_g2: f64,
    mean_z: f64,
    mean_w: f64,
    energy: f64,
    gnorm: f64,
    grad2: Vec<f64>,
}

fn run_coupled(
    field0: &Field3,
    grad2_0: &[f64],
    n: usize,
    mu: f64,
    dt_n: f64,
    blocks: usize,
    sweeps: usize,
    nsteps: usize,
    g: f64,
    label: &str,
    mode: &str,
    report_every: usize,
    dt_l: f64,
) -> RunResult {
    let count = n * n * n;
    let mut field = field0.clone();
    let (mut lam, target) = lambda_fields(n);
    let mut z = vec![0.0; count];
    let mut w = vec![0.0; count];
    let mut g2 = grad2_0.to_vec();
    let mut last_gnorm = 0.0;
    for b in 0..blocks {
        relax_lambda(&mut lam, &target, n, &g2, g, sweeps, dt_l);
        for _ in 0..nsteps {
            last_gnorm = texture_step(&mut field, &lam, g, dt_n, mu);
        }
        texture_measures(&field, &mut z, &mut w, &mut g2);
        if report_every > 0 && (b + 1) % report_every == 0 {
            let e = energy_terms(&field, mu, 1.0, 1.0).total / count as f64;
            println!(
                "traj,{label},{mode},{},{:.6},{:.4},{:.4},{e:.6},{last_gnorm:.4}",
                (b + 1) * nsteps,
                mean(&g2),
                mean(&z),
                mean(&w)
            );
        }
    }
    relax_lambda(&mut lam, &target, n, &g2, g, SWEEPS_FROZEN, dt_l);
    let (r, _a, _c, _phase) = read_shape(&lam, n);
    let e = energy_terms(&field, mu, 1.0, 1.0).total / count as f64;
    RunResult {
        r,
        mean_g2: mean(&g2),
        mean_z: mean(&z),
        mean_w: mean(&w),
        energy: e,
        gnorm: last_gnorm,
        grad2: g2,
    }
}

fn frozen_on(tfield: &[f64], n: usize, g: f64, dt_l: f64) -> f64 {
    let (mut lam, target) = lambda_fields(n);
    relax_lambda(&mut lam, &target, n, tfield, g, SWEEPS_FROZEN, dt_l);
    read_shape(&lam, n).0
}

/// Boundary probe: relax on a fixed texture for T = 10 at step dt_l, recording
/// the shape at every 100-sweep block end. Returns (last shape, max block-end
/// deviation from `ref_r`, finite).
fn boundary_probe(n: usize, g2_init: &[f64], g: f64, dt_l: f64, ref_r: f64) -> (f64, f64, bool) {
    let total = ((10.0 / dt_l).round() as usize).max(20);
    let (mut lam, target) = lambda_fields(n);
    let mut done = 0usize;
    let mut max_dev = 0.0_f64;
    let mut last_r = f64::NAN;
    while done < total {
        let take = (total - done).min(100);
        relax_lambda(&mut lam, &target, n, g2_init, g, take, dt_l);
        done += take;
        let r = read_shape(&lam, n).0;
        last_r = r;
        if r.is_finite() {
            max_dev = max_dev.max((r - ref_r).abs());
        } else {
            max_dev = f64::INFINITY;
        }
    }
    (last_r, max_dev, last_r.is_finite())
}

fn main() {
    let raw: Vec<String> = std::env::args().collect();
    let mut dt_l = DT_L;
    let mut relax_audit = false;
    let mut relax_boundary = false;
    let mut args: Vec<String> = Vec::new();
    for a in raw {
        if let Some(v) = a.strip_prefix("--dt-l=") {
            dt_l = v.parse().expect("dt-l");
        } else if a == "--relax-audit" {
            relax_audit = true;
        } else if a == "--relax-boundary" {
            relax_boundary = true;
        } else {
            args.push(a);
        }
    }
    let n: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(64);
    let mu: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(20.0);
    let dt_n: f64 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(0.05);
    let blocks: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(400);
    let sweeps: usize = args.get(5).and_then(|s| s.parse().ok()).unwrap_or(2);
    let nsteps: usize = args.get(6).and_then(|s| s.parse().ok()).unwrap_or(5);
    let gs: Vec<f64> = args
        .get(7)
        .map(|s| s.split(',').map(|v| v.parse().expect("g")).collect())
        .unwrap_or_else(|| vec![0.05]);
    let mut specs: Vec<(String, String, String)> = Vec::new();
    for spec in args.iter().skip(8) {
        let parts: Vec<&str> = spec.split('|').collect();
        assert_eq!(parts.len(), 3, "spec must be label|dir|chunk: {spec}");
        specs.push((parts[0].to_string(), parts[1].to_string(), parts[2].to_string()));
    }
    assert!(!specs.is_empty(), "at least one background spec");
    let count = n * n * n;
    let report_every = (blocks / 8).max(1);

    println!("# DH-4 long two-way (back-reaction) test: coupled texture-family relaxation, literal combined action (op2 coupling).");
    println!("# E_c = g sum_x grad2(n) * (l0^2+l1^2+l2^2), S0 = 3.868990; dE_c/dn = (g/3) sum_nb (n_x-n_y)(S_x+S_y); dE_c/dl_k = 2 g T l_k.");
    println!("# n: mu={mu}, k=1, kappa=1, normalised GD dt_n={dt_n}; lambda: DT={dt_l}, kappa_l={KAPPA_L}, mu2={MU2_L}, u={U_L}.");
    println!("# protocol: {blocks} blocks x ({sweeps} lambda sweeps + {nsteps} n steps) = {total} n steps; frozen = {SWEEPS_FROZEN} lambda sweeps; report every {report_every} blocks.",
        total = blocks * nsteps);
    println!("# rows: bg,label,grad2,z3w,wall,E_n,couple_rms,g0_rms");
    println!("#   traj,label,mode,step,grad2,z3w,wall,E_n,|grad|  (mode = ctrl or coupled_g<g>)");
    println!("#   run,label,g,mode,r,delta_r,grad2,z3w,wall,E_n,force_ratio,gnorm  (modes: ctrl, frozen_initial, frozen_final_ctrl, frozen_final_coupled, coupled)");
    println!("#   ratio,label,g,mode,ratio_coupled_over_frozen  (modes: initial, final_ctrl, final_coupled)");

    for (label, dir, chunk_s) in &specs {
        let chunk: usize = chunk_s.parse().expect("chunk");
        let field0 = load_checkpoint(&format!("{dir}/field_{chunk}.bin"), n);
        let mut z = vec![0.0; count];
        let mut w = vec![0.0; count];
        let mut g2 = vec![0.0; count];
        texture_measures(&field0, &mut z, &mut w, &mut g2);
        let g2_init = g2.clone();
        let mean_g2_0 = mean(&g2);
        let mean_z_0 = mean(&z);
        let mean_w_0 = mean(&w);
        let e0 = energy_terms(&field0, mu, 1.0, 1.0).total / count as f64;
        let g0 = force_field(&field0, mu, 1.0, 1.0);
        let g0_rms = (g0.iter().map(|v| v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sum::<f64>()
            / count as f64)
            .sqrt();
        let c_rms = coupling_force_rms(&field0);
        println!("bg,{label},{mean_g2_0:.6},{mean_z_0:.4},{mean_w_0:.4},{e0:.6},{c_rms:.6},{g0_rms:.6}");

        if relax_audit {
            let combos: [(f64, usize); 15] = [
                (0.05, 200),
                (0.05, 1000),
                (0.01, 200),
                (0.01, 1000),
                (0.01, 3000),
                (0.04, 250),
                (0.02, 500),
                (0.005, 2000),
                (0.0025, 4000),
                (0.05, 201),
                (0.05, 202),
                (0.045, 222),
                (0.045, 223),
                (0.042, 238),
                (0.042, 239),
            ];
            for &g in &gs {
                for (dtx, sw) in combos {
                    let (mut lam, target) = lambda_fields(n);
                    relax_lambda(&mut lam, &target, n, &g2_init, g, sw, dtx);
                    let (r, _a, _c, _ph) = read_shape(&lam, n);
                    println!(
                        "relax_audit,{label},{g:.4},{dtx:.3},{sw},{:.9},{:+.9},{:.4}",
                        r,
                        r - R_VAC,
                        dtx * sw as f64
                    );
                }
            }
            continue;
        }

        if relax_boundary {
            let mut thrs: Vec<(f64, f64, f64)> = Vec::new();
            for &g in &gs {
                let (mut lam_ref, target_ref) = lambda_fields(n);
                relax_lambda(&mut lam_ref, &target_ref, n, &g2_init, g, 5000, 0.002);
                let (ref_r, _a, _c, _ph) = read_shape(&lam_ref, n);
                println!(
                    "relax_boundary_ref,{label},{g:.4},{ref_r:.9},{:+.9}",
                    ref_r - R_VAC
                );
                let mut lo = 0.002_f64;
                let mut hi = 0.08_f64;
                for it in 0..13 {
                    let mid = 0.5 * (lo + hi);
                    let (last_r, max_dev, fin) = boundary_probe(n, &g2_init, g, mid, ref_r);
                    let stable = fin && (last_r - ref_r).abs() < 1e-6 && max_dev < 1e-4;
                    println!(
                        "relax_boundary,{label},{g:.4},{it},{mid:.6},{stable},{last_r:.9},{max_dev:.3e}"
                    );
                    if stable {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                println!(
                    "relax_boundary_threshold,{label},{g:.4},{lo:.6},{hi:.6},{ref_r:.9}"
                );
                thrs.push((g, lo, hi));
            }
            if thrs.len() >= 2 {
                let npts = thrs.len() as f64;
                let xs: Vec<f64> = thrs.iter().map(|v| v.0).collect();
                let ys: Vec<f64> = thrs.iter().map(|v| 1.0 / v.1).collect();
                let mx = xs.iter().sum::<f64>() / npts;
                let my = ys.iter().sum::<f64>() / npts;
                let sxx: f64 = xs.iter().map(|v| (v - mx) * (v - mx)).sum();
                let sxy: f64 = xs.iter().zip(&ys).map(|(x, y)| (x - mx) * (y - my)).sum();
                let syy: f64 = ys.iter().map(|v| (v - my) * (v - my)).sum();
                let slope = sxy / sxx;
                let intercept = my - slope * mx;
                let sse: f64 = xs
                    .iter()
                    .zip(&ys)
                    .map(|(x, y)| {
                        let pred = intercept + slope * x;
                        (y - pred) * (y - pred)
                    })
                    .sum();
                let r2 = 1.0 - sse / syy;
                println!(
                    "relax_boundary_fit,a,{:.6},b,{:.6},r2,{:.6}",
                    2.0 * intercept,
                    2.0 * slope,
                    r2
                );
            }
            continue;
        }

        // control (g = 0): texture evolution baseline
        let ctrl = run_coupled(
            &field0, &g2_init, n, mu, dt_n, blocks, sweeps, nsteps, 0.0, label, "ctrl", report_every,
            dt_l,
        );
        println!(
            "run,{label},0.0000,ctrl,{:.9},{:+.9},{:.6},{:.4},{:.4},{:.6},0,{:.3}",
            ctrl.r,
            ctrl.r - R_VAC,
            ctrl.mean_g2,
            ctrl.mean_z,
            ctrl.mean_w,
            ctrl.energy,
            ctrl.gnorm
        );

        for &g in &gs {
            let force_ratio = g * c_rms / g0_rms;
            // one-way (frozen) responses on the snapshot, the final control texture and the final coupled texture
            let r_fi = frozen_on(&g2_init, n, g, dt_l);
            println!(
                "run,{label},{g:.4},frozen_initial,{r_fi:.9},{:+.9},{mean_g2_0:.6},{mean_z_0:.4},{mean_w_0:.4},{e0:.6},{force_ratio:.4},0",
                r_fi - R_VAC
            );
            let r_fc = frozen_on(&ctrl.grad2, n, g, dt_l);
            println!(
                "run,{label},{g:.4},frozen_final_ctrl,{r_fc:.9},{:+.9},{:.6},{:.4},{:.4},{:.6},{force_ratio:.4},0",
                r_fc - R_VAC,
                ctrl.mean_g2,
                ctrl.mean_z,
                ctrl.mean_w,
                ctrl.energy
            );
            let mode_c = format!("coupled_g{g:.4}");
            let coupled = run_coupled(
                &field0, &g2_init, n, mu, dt_n, blocks, sweeps, nsteps, g, label, &mode_c,
                report_every, dt_l,
            );
            let r_fcc = frozen_on(&coupled.grad2, n, g, dt_l);
            println!(
                "run,{label},{g:.4},frozen_final_coupled,{r_fcc:.9},{:+.9},{:.6},{:.4},{:.4},{:.6},{force_ratio:.4},0",
                r_fcc - R_VAC,
                coupled.mean_g2,
                coupled.mean_z,
                coupled.mean_w,
                coupled.energy
            );
            println!(
                "run,{label},{g:.4},coupled,{:.9},{:+.9},{:.6},{:.4},{:.4},{:.6},{force_ratio:.4},{:.3}",
                coupled.r,
                coupled.r - R_VAC,
                coupled.mean_g2,
                coupled.mean_z,
                coupled.mean_w,
                coupled.energy,
                coupled.gnorm
            );
            let dr = coupled.r - R_VAC;
            let r_init = r_fi - R_VAC;
            let r_ctrl = r_fc - R_VAC;
            let r_cc = r_fcc - R_VAC;
            println!("ratio,{label},{g:.4},initial,{:.6}", dr / r_init);
            println!("ratio,{label},{g:.4},final_ctrl,{:.6}", dr / r_ctrl);
            println!("ratio,{label},{g:.4},final_coupled,{:.6}", dr / r_cc);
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
