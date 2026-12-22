//! DH-5: does the SM-doublet law organize the Koide phases?
//!
//! DH-3 (ADR-335/337/368) compresses the four sector shapes r_s (e, nu, u, d)
//! with the multiplicative law r_s = r0 (1 + alpha Y_s)(1 + kappa tau_s),
//! alpha = 1/(2 sqrt 2) = 0.353553, kappa = 0.071267, r0 = 0.803018, where Y
//! is the conventional SM hypercharge (doublets -1/2 and +1/6) and tau = +1
//! for e, u and -1 for nu, d. This example applies the same organization to
//! the four Koide phases delta_s and to the complex couplings
//! c_s = r_s exp(i delta_s):
//!
//!   (A) 2x2 table A = [[delta_e, delta_nu], [delta_u, delta_d]]; the
//!       multiplicative law delta = delta0 (1+aY)(1+b tau) is exactly rank 1.
//!       Fit by 2x2 SVD (Frobenius least squares), compare with additive
//!       (OLS) and exponential (OLS on logs), and compute weighted chi2 with
//!       sigma = PDG-set lepton/down/up phase errors and an assumed sigma_nu.
//!   (B) exact 3-point fit on the charged sectors: b3 = (delta_u-delta_d) /
//!       (delta_u+delta_d), delta_nu^pred = delta_e (1-b3)/(1+b3).
//!   (C) neutrino phase scan: NH delta_nu(m1) for m1 in [0, m2], the IH value
//!       and the ADR-370 set-B value; whether any NH m1 >= 0 reaches the
//!       three-sector prediction.
//!   (C2) common-scale robustness: repeat the fits and the neutrino scan with
//!       the lepton phase from MS-bar masses at M_Z (0.48307, 101.766,
//!       1728.56 MeV) instead of the pole-mass phase.
//!   (D) one complex bilinear law c = c0 (1+AY)(1+B tau) or c0+AY+B tau
//!       against the four complex couplings (Gauss-Newton, 6 real params).
//!   (E) ratios of the phase-law constants to the shape-law constants.
//!   (G) joint shape+phase doublet prediction of the neutrino oscillation
//!       ratio R = dm31/dm21 with rho_nu* = sqrt(2) r_nu* (ADR-370 shape law)
//!       and delta_nu from the phase law; exact d=3 rational substitution
//!       delta_nu = 13/30 and the delta that reproduces the observed R.
//!
//! Inputs: results/h1_charge_fit.csv (r_required per sector),
//! results/doublet_exact_solution.csv (A_free3 r0, alpha, kappa; normal-A and
//! normal-B neutrino masses), results/d3_* conventions for the masses.
//! Neutrino phases use the heaviest-first koide_params convention of
//! examples/d3_mass_prediction.rs: delta = |arg((2/3) sum sqrt(m_k) w^{-k})|.
//!
//! Usage: flavor_phase_doublet [h1_charge_fit.csv] [doublet_exact_solution.csv]
//! Prints CSV; results/flavor_phase_doublet.csv is this output.

use fluid_universe::mass_convention::{down_masses_mz, up_masses_mz};
use std::f64::consts::{PI, SQRT_2};

const NAMES: [&str; 4] = ["leptons", "neutrinos", "up", "down"];
const YVAL: [f64; 4] = [-0.5, -0.5, 1.0 / 6.0, 1.0 / 6.0];
const TAU: [f64; 4] = [1.0, -1.0, 1.0, -1.0];

// Oscillation parameters (eV^2) as in ADR-370: set A and set B, NH; set A d32 for IH.
const D21_A: f64 = 7.42e-5;
const D31_A: f64 = 2.517e-3;
const D21_B: f64 = 7.41e-5;
const D31_B: f64 = 2.507e-3;

fn koide_delta(mut m: [f64; 3]) -> f64 {
    m.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let x: Vec<f64> = m.iter().map(|v| v.sqrt()).collect();
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in x.iter().enumerate() {
        let th = -2.0 * PI * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let re = 2.0 * re / 3.0;
    let im = 2.0 * im / 3.0;
    let mut d = im.atan2(re);
    while d > PI / 3.0 {
        d -= 2.0 * PI / 3.0;
    }
    while d <= -PI / 3.0 {
        d += 2.0 * PI / 3.0;
    }
    d.abs()
}

fn read_r_required(path: &str) -> [f64; 4] {
    let text = std::fs::read_to_string(path).expect("read h1_charge_fit.csv");
    let mut out = [f64::NAN; 4];
    for line in text.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 4 {
            continue;
        }
        let idx = match f[0] {
            "leptons" => 0,
            "neutrinos" => 1,
            "up" => 2,
            "down" => 3,
            _ => continue,
        };
        out[idx] = f[3].parse().expect("r_required");
    }
    assert!(out.iter().all(|v| v.is_finite()), "missing sector");
    out
}

/// Returns (r0, alpha, kappa) from the A_free3 row and the neutrino masses
/// from the normal_A_masses and normal_B rows of doublet_exact_solution.csv.
fn read_doublet_exact(path: &str) -> (f64, f64, f64, [f64; 3], [f64; 3]) {
    let text = std::fs::read_to_string(path).expect("read doublet_exact_solution.csv");
    let mut r0 = f64::NAN;
    let mut alpha = f64::NAN;
    let mut kappa = f64::NAN;
    let mut mass_a = [f64::NAN; 3];
    let mut mass_b = [f64::NAN; 3];
    for line in text.lines() {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 4 {
            continue;
        }
        if f[0] == "fit" && f[1] == "A_free3" {
            r0 = f[2].parse().expect("r0");
            alpha = f[3].parse().expect("alpha");
            kappa = f[4].parse().expect("kappa");
        }
        if f[0] == "nu" && f[1] == "normal_A_masses" {
            for i in 0..3 {
                let key = ["m1_eV", "m2_eV", "m3_eV"][i];
                let pos = f.iter().position(|&s| s == key).expect("A mass key");
                mass_a[i] = f[pos + 1].parse().expect("A mass");
            }
        }
        if f[0] == "nu" && f[1] == "normal_B" {
            let m1pos = f.iter().position(|&s| s == "m1_star_eV").expect("B m1 key");
            let m2pos = f.iter().position(|&s| s == "masses_m2_eV").expect("B m2 key");
            let m3pos = f.iter().position(|&s| s == "masses_m3_eV").expect("B m3 key");
            mass_b = [
                f[m1pos + 1].parse().expect("B m1"),
                f[m2pos + 1].parse().expect("B m2"),
                f[m3pos + 1].parse().expect("B m3"),
            ];
        }
    }
    assert!(r0.is_finite() && alpha.is_finite() && kappa.is_finite());
    assert!(mass_a.iter().all(|v| v.is_finite()));
    assert!(mass_b.iter().all(|v| v.is_finite()));
    (r0, alpha, kappa, mass_a, mass_b)
}

fn solve_linear(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        for row in (col + 1)..n {
            if a[row][col].abs() > a[piv][col].abs() {
                piv = row;
            }
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let d = a[col][col];
        if d.abs() < 1e-30 {
            return None;
        }
        for row in (col + 1)..n {
            let f = a[row][col] / d;
            for c in col..n {
                a[row][c] -= f * a[col][c];
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for c in (i + 1)..n {
            s -= a[i][c] * x[c];
        }
        x[i] = s / a[i][i];
    }
    Some(x)
}

fn gauss_newton(start: &[f64], f: &dyn Fn(&[f64]) -> Vec<f64>) -> Vec<f64> {
    let n = start.len();
    let mut par = start.to_vec();
    for _ in 0..300 {
        let r = f(&par);
        let m = r.len();
        let h = 1e-7;
        let mut jac = vec![vec![0.0; n]; m];
        for j in 0..n {
            let mut pp = par.clone();
            pp[j] += h;
            let rp = f(&pp);
            for i in 0..m {
                jac[i][j] = (rp[i] - r[i]) / h;
            }
        }
        let mut jtj = vec![vec![0.0; n]; n];
        let mut jtr = vec![0.0; n];
        for j in 0..n {
            for k in 0..n {
                jtj[j][k] = (0..m).map(|i| jac[i][j] * jac[i][k]).sum();
            }
            jtr[j] = (0..m).map(|i| jac[i][j] * r[i]).sum();
        }
        for j in 0..n {
            jtj[j][j] += 1e-12 * jtj[j][j].abs().max(1.0);
        }
        let Some(dp) = solve_linear(jtj, jtr.iter().map(|v| -v).collect()) else {
            break;
        };
        for j in 0..n {
            par[j] += dp[j];
        }
        if dp.iter().all(|d| d.abs() < 1e-14) {
            break;
        }
    }
    par
}

/// Least-squares solve of min ||X theta - y|| via normal equations.
fn lstsq(x: &[Vec<f64>], y: &[f64]) -> Vec<f64> {
    let n = x[0].len();
    let m = x.len();
    let mut xtx = vec![vec![0.0; n]; n];
    let mut xty = vec![0.0; n];
    for j in 0..n {
        for k in 0..n {
            xtx[j][k] = (0..m).map(|i| x[i][j] * x[i][k]).sum();
        }
        xty[j] = (0..m).map(|i| x[i][j] * y[i]).sum();
    }
    solve_linear(xtx, xty).expect("normal equations")
}

fn mul_model(p: &[f64], s: usize) -> f64 {
    p[0] * (1.0 + p[1] * YVAL[s]) * (1.0 + p[2] * TAU[s])
}

fn add_model(p: &[f64], s: usize) -> f64 {
    p[0] + p[1] * YVAL[s] + p[2] * TAU[s]
}

fn exp_model(p: &[f64], s: usize) -> f64 {
    p[0] * (p[1] * YVAL[s]).exp() * (p[2] * TAU[s]).exp()
}

fn rms_max(res: &[f64]) -> (f64, f64) {
    let rms = (res.iter().map(|v| v * v).sum::<f64>() / res.len() as f64).sqrt();
    let max = res.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    (rms, max)
}

fn fit_mul(deltas: &[f64; 4]) -> ([f64; 3], f64, f64) {
    let table = [[deltas[0], deltas[1]], [deltas[2], deltas[3]]];
    let (_s1, _s2, a1) = rank1_2x2(table);
    let rq = a1[0][1] / a1[0][0];
    let b = (1.0 - rq) / (1.0 + rq);
    let p_l = a1[0][0] / (1.0 + b);
    let p_q = a1[1][0] / (1.0 + b);
    let rho = p_q / p_l;
    let a = (rho - 1.0) / (YVAL[2] - rho * YVAL[0]);
    let delta0 = p_l / (1.0 + a * YVAL[0]);
    let p = [delta0, a, b];
    let res: Vec<f64> = (0..4).map(|s| mul_model(&p, s) - deltas[s]).collect();
    let (rms, max) = rms_max(&res);
    (p, rms, max)
}

fn fit_add(deltas: &[f64; 4]) -> ([f64; 3], f64, f64) {
    let x: Vec<Vec<f64>> = (0..4).map(|s| vec![1.0, YVAL[s], TAU[s]]).collect();
    let v = lstsq(&x, &deltas[..]);
    let p = [v[0], v[1], v[2]];
    let res: Vec<f64> = (0..4).map(|s| add_model(&p, s) - deltas[s]).collect();
    let (rms, max) = rms_max(&res);
    (p, rms, max)
}

fn fit_exp_nls(deltas: &[f64; 4]) -> ([f64; 3], f64, f64) {
    let x: Vec<Vec<f64>> = (0..4).map(|s| vec![1.0, YVAL[s], TAU[s]]).collect();
    let logs: Vec<f64> = deltas.iter().map(|v| v.ln()).collect();
    let e_p = lstsq(&x, &logs);
    let start = [e_p[0].exp(), e_p[1], e_p[2]];
    let f = |p: &[f64]| -> Vec<f64> { (0..4).map(|s| exp_model(p, s) - deltas[s]).collect() };
    let pv = gauss_newton(&start, &f);
    let p = [pv[0], pv[1], pv[2]];
    let res: Vec<f64> = (0..4).map(|s| exp_model(&p, s) - deltas[s]).collect();
    let (rms, max) = rms_max(&res);
    (p, rms, max)
}

/// 2x2 SVD truncation: returns the closest rank-1 matrix in Frobenius norm.
fn rank1_2x2(a: [[f64; 2]; 2]) -> (f64, f64, [[f64; 2]; 2]) {
    // Eigen-decomposition of A^T A (symmetric 2x2).
    let m00 = a[0][0] * a[0][0] + a[1][0] * a[1][0];
    let m01 = a[0][0] * a[0][1] + a[1][0] * a[1][1];
    let m11 = a[0][1] * a[0][1] + a[1][1] * a[1][1];
    let tr = m00 + m11;
    let disc = ((m00 - m11) * (m00 - m11) + 4.0 * m01 * m01).sqrt();
    let l1 = 0.5 * (tr + disc);
    let l2 = 0.5 * (tr - disc);
    let s1 = l1.max(0.0).sqrt();
    let s2 = l2.max(0.0).sqrt();
    // Right singular vector v1 for l1.
    let v1 = if m01.abs() > 1e-300 {
        let v = [m01, l1 - m00];
        let n = (v[0] * v[0] + v[1] * v[1]).sqrt();
        [v[0] / n, v[1] / n]
    } else if m00 >= m11 {
        [1.0, 0.0]
    } else {
        [0.0, 1.0]
    };
    // Left singular vector u1 = A v1 / s1.
    let u1 = [
        (a[0][0] * v1[0] + a[0][1] * v1[1]) / s1,
        (a[1][0] * v1[0] + a[1][1] * v1[1]) / s1,
    ];
    let a1 = [
        [s1 * u1[0] * v1[0], s1 * u1[0] * v1[1]],
        [s1 * u1[1] * v1[0], s1 * u1[1] * v1[1]],
    ];
    (s1, s2, a1)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let h1_path = args.get(1).cloned().unwrap_or_else(|| "results/h1_charge_fit.csv".to_string());
    let de_path = args
        .get(2)
        .cloned()
        .unwrap_or_else(|| "results/doublet_exact_solution.csv".to_string());
    let r_required = read_r_required(&h1_path);
    let (r0, alpha, kappa, mass_a, mass_b) = read_doublet_exact(&de_path);

    let leptons = [0.00051099895_f64, 0.1056583755, 1.776932]; // pole masses, GeV
    let deltas = [
        koide_delta(leptons),
        koide_delta(mass_a),
        koide_delta(up_masses_mz()),
        koide_delta(down_masses_mz()),
    ];

    println!("# DH-5 phase-doublet audit (route 2 follow-up to ADR-335/337/368/370)");
    println!("# phases: heaviest-first koide_params from leptons (pole), down/up (M_Z), neutrinos NH set-A masses; delta >= 0.");
    println!("# Y = conventional hypercharge (doublets -1/2, +1/6); tau = +1 for leptons/up, -1 for neutrinos/down.");
    for s in 0..4 {
        println!(
            "sector_row,name,{},Y,{:.6},tau,{:.6},r,{:.6},delta,{:.9}",
            NAMES[s], YVAL[s], TAU[s], r_required[s], deltas[s]
        );
    }

    let dev = |res: &[f64]| -> (f64, f64) { rms_max(res) };
    let residuals = |p: &[f64], model: &dyn Fn(&[f64], usize) -> f64| -> Vec<f64> {
        (0..4).map(|s| model(p, s) - deltas[s]).collect()
    };

    // (A) multiplicative fit: rank-1 truncation of the 2x2 table.
    let table = [
        [deltas[0], deltas[1]],
        [deltas[2], deltas[3]],
    ];
    let (s1, s2, a1) = rank1_2x2(table);
    let rq = a1[0][1] / a1[0][0];
    let b_rank = (1.0 - rq) / (1.0 + rq);
    let p_l = a1[0][0] / (1.0 + b_rank);
    let p_q = a1[1][0] / (1.0 + b_rank);
    let rho = p_q / p_l;
    let a_rank = (rho - 1.0) / (YVAL[2] - rho * YVAL[0]);
    let delta0_rank = p_l / (1.0 + a_rank * YVAL[0]);
    let mult_p = [delta0_rank, a_rank, b_rank];
    let mult_res = residuals(&mult_p, &mul_model);
    let (mult_rms, mult_max) = dev(&mult_res);

    // additive fit (OLS)
    let x_add: Vec<Vec<f64>> = (0..4).map(|s| vec![1.0, YVAL[s], TAU[s]]).collect();
    let add_p = lstsq(&x_add, &deltas);
    let add_res = residuals(&add_p, &add_model);
    let (add_rms, add_max) = dev(&add_res);

    // exponential fit: OLS on logs (linear initial guess), then nonlinear least
    // squares in linear space so all three forms are compared on the same objective.
    let logs: Vec<f64> = deltas.iter().map(|v| v.ln()).collect();
    let e_p = lstsq(&x_add, &logs);
    let exp_log_p = [e_p[0].exp(), e_p[1], e_p[2]];
    let exp_log_res = residuals(&exp_log_p, &exp_model);
    let (exp_log_rms, exp_log_max) = dev(&exp_log_res);
    let expnls_fun = |p: &[f64]| -> Vec<f64> { residuals(p, &exp_model) };
    let exp_p = gauss_newton(&exp_log_p, &expnls_fun);
    let exp_res = residuals(&exp_p, &exp_model);
    let (exp_rms, exp_max) = dev(&exp_res);

    println!(
        "table_2x2,a_ee,{:.9},a_en,{:.9},a_ue,{:.9},a_un,{:.9}",
        table[0][0], table[0][1], table[1][0], table[1][1]
    );
    println!("svd,s1,{s1:.9},s2,{s2:.9},rank1_rms,{:.9}", s2 / 2.0);
    println!("rank1_matrix,m00,{:.9},m01,{:.9},m10,{:.9},m11,{:.9}", a1[0][0], a1[0][1], a1[1][0], a1[1][1]);
    println!(
        "fit,multiplicative,delta0,{:.9},a,{:.9},b,{:.9},rms,{:.6e},max,{:.6e}",
        mult_p[0], mult_p[1], mult_p[2], mult_rms, mult_max
    );
    println!(
        "fit,additive,delta0,{:.9},a,{:.9},b,{:.9},rms,{:.6e},max,{:.6e}",
        add_p[0], add_p[1], add_p[2], add_rms, add_max
    );
    println!(
        "fit,exponential,delta0,{:.9},a,{:.9},b,{:.9},rms,{:.6e},max,{:.6e}",
        exp_p[0], exp_p[1], exp_p[2], exp_rms, exp_max
    );
    println!(
        "fit,exponential_logols,delta0,{:.9},a,{:.9},b,{:.9},rms,{:.6e},max,{:.6e}",
        exp_log_p[0], exp_log_p[1], exp_log_p[2], exp_log_rms, exp_log_max
    );
    println!("fit_ratio,multiplicative_over_additive,{:.6e}", mult_rms / add_rms);
    println!(
        "fit_ratio,exponential_over_multiplicative,{:.6e}",
        exp_rms / mult_rms
    );
    for s in 0..4 {
        println!(
            "fit_resid,multiplicative,{},{:.6e}",
            NAMES[s], mult_res[s]
        );
        println!("fit_resid,additive,{},{:.6e}", NAMES[s], add_res[s]);
    }

    // Weighted chi2: sigma = PDG-set phase errors for e/d/u; sigma_nu = 1e-3 assumed.
    let sigma = [8.405e-6, 1.0e-3, 3.712e-4, 4.457e-3];
    let wfun = |p: &[f64]| -> Vec<f64> {
        (0..4).map(|s| (mul_model(p, s) - deltas[s]) / sigma[s]).collect()
    };
    let wm_p = gauss_newton(&mult_p, &wfun);
    let wm_r = wfun(&wm_p);
    let chi2_mult: f64 = wm_r.iter().map(|v| v * v).sum();
    println!(
        "chi2,multiplicative,weighted,{:.6},delta0,{:.9},a,{:.9},b,{:.9}",
        chi2_mult, wm_p[0], wm_p[1], wm_p[2]
    );
    // weighted additive linear LS
    let xw: Vec<Vec<f64>> = (0..4)
        .map(|s| vec![1.0 / sigma[s], YVAL[s] / sigma[s], TAU[s] / sigma[s]])
        .collect();
    let yw: Vec<f64> = (0..4).map(|s| deltas[s] / sigma[s]).collect();
    let wadd_p = lstsq(&xw, &yw);
    let chi2_add: f64 = (0..4)
        .map(|s| ((add_model(&wadd_p, s) - deltas[s]) / sigma[s]).powi(2))
        .sum();
    println!(
        "chi2,additive,weighted,{:.6},delta0,{:.9},a,{:.9},b,{:.9}",
        chi2_add, wadd_p[0], wadd_p[1], wadd_p[2]
    );

    // (B) 3-point prediction from the charged sectors with the same inverted sign.
    let b3 = (deltas[2] - deltas[3]) / (deltas[2] + deltas[3]);
    let dnu_pred = deltas[0] * (1.0 - b3) / (1.0 + b3);
    let dnu_rel = dnu_pred / deltas[1] - 1.0;
    println!(
        "pred3,b3,{:.9},delta_nu_pred,{:.9},delta_nu_obs,{:.9},rel_err,{:.9}",
        b3, dnu_pred, deltas[1], dnu_rel
    );

    // (C) neutrino phase scan.
    let m2a = D21_A.sqrt();
    let m3a = D31_A.sqrt();
    let mut nh_max = f64::NEG_INFINITY;
    let mut m1_at_max = 0.0;
    let mut solutions = 0usize;
    let nscan = 20001usize;
    for i in 0..nscan {
        let m1 = m2a * i as f64 / (nscan - 1) as f64;
        let ph = koide_delta([m1, m2a, m3a]);
        if ph > nh_max {
            nh_max = ph;
            m1_at_max = m1;
        }
        if ph >= dnu_pred {
            solutions += 1;
        }
    }
    let m1_star_a = mass_a[0];
    let excess = dnu_pred - nh_max;
    let dnh_a = koide_delta([m1_star_a, m2a, m3a]);
    let dnh_b = koide_delta([mass_b[0], D21_B.sqrt(), D31_B.sqrt()]);
    let d_ih = koide_delta([(D31_A + D21_A).sqrt(), D31_A.sqrt(), 0.0]);
    let d_m1_0 = koide_delta([0.0, m2a, m3a]);
    println!(
        "nu_scan,nh_max,{:.9},m1_at_max,{:.3e},excess_pred_over_max,{:.9},solutions_ge_pred,{solutions}",
        nh_max, m1_at_max, excess
    );
    println!(
        "nu_scan,m1star_A,{:.9},setA_m1star,{:.3e},nh_at_m1_0,{:.9},setB,{:.9},ih,{:.9}",
        dnh_a, m1_star_a, d_m1_0, dnh_b, d_ih
    );
    // Informational uncertainty propagation (not a pre-registered band): the
    // prediction delta_e delta_d / delta_u is dominated by the down-phase sigma.
    let rel_sig = ((sigma[0] / deltas[0]).powi(2)
        + (sigma[3] / deltas[3]).powi(2)
        + (sigma[2] / deltas[2]).powi(2))
    .sqrt();
    let abs_sig = dnu_pred * rel_sig;
    println!(
        "pred3_sigma,rel_sigma,{:.6},abs_sigma_rad,{:.6e},z_vs_obs,{:.4},z_over_nh_max,{:.4}",
        rel_sig,
        abs_sig,
        (dnu_pred - deltas[1]) / abs_sig,
        excess / abs_sig
    );

    // (C2) common-scale robustness: lepton phase from MS-bar masses at M_Z
    // (0.48307, 101.766, 1.72856 GeV; unification_status Layer 2b) while the
    // neutrino and quark phases stay as above; the neutrino scan is repeated.
    let mz_leptons = [0.00048307_f64, 0.101766, 1.72856];
    let delta_e_mz = koide_delta(mz_leptons);
    let deltas_mz = [delta_e_mz, deltas[1], deltas[2], deltas[3]];
    let (mul_mz_p, mul_mz_rms, mul_mz_max) = fit_mul(&deltas_mz);
    let (add_mz_p, add_mz_rms, add_mz_max) = fit_add(&deltas_mz);
    let (exp_mz_p, exp_mz_rms, exp_mz_max) = fit_exp_nls(&deltas_mz);
    let b3_mz = (deltas_mz[2] - deltas_mz[3]) / (deltas_mz[2] + deltas_mz[3]);
    let dnu_pred_mz = deltas_mz[0] * (1.0 - b3_mz) / (1.0 + b3_mz);
    let dnu_rel_mz = dnu_pred_mz / deltas_mz[1] - 1.0;
    let mut sol_mz = 0usize;
    for i in 0..nscan {
        let m1 = m2a * i as f64 / (nscan - 1) as f64;
        if koide_delta([m1, m2a, m3a]) >= dnu_pred_mz {
            sol_mz += 1;
        }
    }
    println!(
        "scale,mz_lepton_phase,{:.9},pole_lepton_phase,{:.9},shift_pct,{:.6}",
        delta_e_mz,
        deltas[0],
        100.0 * (delta_e_mz / deltas[0] - 1.0)
    );
    println!(
        "scale,mz,multiplicative,delta0,{:.9},a,{:.9},b,{:.9},rms,{:.6e},max,{:.6e},rms_ratio_vs_pole,{:.6e}",
        mul_mz_p[0], mul_mz_p[1], mul_mz_p[2], mul_mz_rms, mul_mz_max, mul_mz_rms / mult_rms
    );
    println!(
        "scale,mz,additive,delta0,{:.9},a,{:.9},b,{:.9},rms,{:.6e},max,{:.6e},ratio_to_mult,{:.3e}",
        add_mz_p[0], add_mz_p[1], add_mz_p[2], add_mz_rms, add_mz_max, add_mz_rms / mul_mz_rms
    );
    println!(
        "scale,mz,exponential,delta0,{:.9},a,{:.9},b,{:.9},rms,{:.6e},max,{:.6e}",
        exp_mz_p[0], exp_mz_p[1], exp_mz_p[2], exp_mz_rms, exp_mz_max
    );
    println!(
        "scale,mz,pred3,b3,{:.9},delta_nu_pred,{:.9},delta_nu_obs,{:.9},rel_err,{:.9}",
        b3_mz, dnu_pred_mz, deltas_mz[1], dnu_rel_mz
    );
    println!(
        "scale,mz,nu_scan,nh_max,{:.9},excess_pred_over_max,{:.9},solutions_ge_pred,{sol_mz}",
        nh_max,
        dnu_pred_mz - nh_max
    );

    // (D) complex coupling laws.
    let c: Vec<(f64, f64)> = (0..4)
        .map(|s| {
            let r = r_required[s];
            (r * deltas[s].cos(), r * deltas[s].sin())
        })
        .collect();
    for s in 0..4 {
        println!(
            "complex_coupling,{},{:.9},{:.9}",
            NAMES[s], c[s].0, c[s].1
        );
    }
    let cmul_fun = |p: &[f64]| -> Vec<f64> {
        let c0 = (p[0], p[1]);
        let aa = (p[2], p[3]);
        let bb = (p[4], p[5]);
        let mut out = Vec::with_capacity(8);
        for s in 0..4 {
            let y = YVAL[s];
            let t = TAU[s];
            let fa = (1.0 + aa.0 * y, aa.1 * y);
            let fb = (1.0 + bb.0 * t, bb.1 * t);
            let prod = (
                c0.0 * fa.0 - c0.1 * fa.1,
                c0.0 * fa.1 + c0.1 * fa.0,
            );
            let model = (
                prod.0 * fb.0 - prod.1 * fb.1,
                prod.0 * fb.1 + prod.1 * fb.0,
            );
            out.push(model.0 - c[s].0);
            out.push(model.1 - c[s].1);
        }
        out
    };
    let cmul_p = gauss_newton(&[0.7, 0.1, 0.35, 0.0, 0.07, 0.0], &cmul_fun);
    let cmul_r = cmul_fun(&cmul_p);
    let cmul_rms = (cmul_r.iter().map(|v| v * v).sum::<f64>() / 8.0).sqrt();
    let cadd_fun = |p: &[f64]| -> Vec<f64> {
        let c0 = (p[0], p[1]);
        let aa = (p[2], p[3]);
        let bb = (p[4], p[5]);
        let mut out = Vec::with_capacity(8);
        for s in 0..4 {
            let y = YVAL[s];
            let t = TAU[s];
            let model = (
                c0.0 + aa.0 * y + bb.0 * t,
                c0.1 + aa.1 * y + bb.1 * t,
            );
            out.push(model.0 - c[s].0);
            out.push(model.1 - c[s].1);
        }
        out
    };
    let cadd_p = gauss_newton(&[0.5, 0.1, 0.1, 0.0, 0.05, 0.05], &cadd_fun);
    let cadd_r = cadd_fun(&cadd_p);
    let cadd_rms = (cadd_r.iter().map(|v| v * v).sum::<f64>() / 8.0).sqrt();

    let per_sector = |p: &[f64], kind: usize| -> Vec<f64> {
        (0..4)
            .map(|s| {
                let (mr, mi) = if kind == 0 {
                    let c0 = (p[0], p[1]);
                    let aa = (p[2], p[3]);
                    let bb = (p[4], p[5]);
                    let y = YVAL[s];
                    let t = TAU[s];
                    let fa = (1.0 + aa.0 * y, aa.1 * y);
                    let fb = (1.0 + bb.0 * t, bb.1 * t);
                    let prod = (
                        c0.0 * fa.0 - c0.1 * fa.1,
                        c0.0 * fa.1 + c0.1 * fa.0,
                    );
                    (
                        prod.0 * fb.0 - prod.1 * fb.1,
                        prod.0 * fb.1 + prod.1 * fb.0,
                    )
                } else {
                    let c0 = (p[0], p[1]);
                    let aa = (p[2], p[3]);
                    let bb = (p[4], p[5]);
                    let y = YVAL[s];
                    let t = TAU[s];
                    (c0.0 + aa.0 * y + bb.0 * t, c0.1 + aa.1 * y + bb.1 * t)
                };
                let num = ((mr - c[s].0).powi(2) + (mi - c[s].1).powi(2)).sqrt();
                let den = (c[s].0 * c[s].0 + c[s].1 * c[s].1).sqrt();
                100.0 * num / den
            })
            .collect()
    };
    let mul_pct = per_sector(&cmul_p, 0);
    let add_pct = per_sector(&cadd_p, 1);
    let maxv = |v: &[f64]| v.iter().cloned().fold(0.0_f64, f64::max);
    println!(
        "complex,multiplicative,rms,{:.6e},max_rel_pct,{:.3},c0,{:.6},{:.6},A,{:.6},{:.6},B,{:.6},{:.6}",
        cmul_rms, maxv(&mul_pct), cmul_p[0], cmul_p[1], cmul_p[2], cmul_p[3], cmul_p[4], cmul_p[5]
    );
    println!(
        "complex,multiplicative_pct,leptons,{:.3},neutrinos,{:.3},up,{:.3},down,{:.3}",
        mul_pct[0], mul_pct[1], mul_pct[2], mul_pct[3]
    );
    println!(
        "complex,additive,rms,{:.6e},max_rel_pct,{:.3},c0,{:.6},{:.6},A,{:.6},{:.6},B,{:.6},{:.6}",
        cadd_rms, maxv(&add_pct), cadd_p[0], cadd_p[1], cadd_p[2], cadd_p[3], cadd_p[4], cadd_p[5]
    );
    println!(
        "complex,additive_pct,leptons,{:.3},neutrinos,{:.3},up,{:.3},down,{:.3}",
        add_pct[0], add_pct[1], add_pct[2], add_pct[3]
    );

    // (E) relation of the phase-law constants to the shape-law constants.
    let k1 = mult_p[2].abs() / kappa;
    let k2 = mult_p[1].abs() * alpha;
    let k3 = mult_p[2].abs() * 10.0_f64.sqrt();
    let target4 = (SQRT_2 - 1.0) / 3.0;
    let k4 = mult_p[0] / target4;
    println!("const,abs_b_over_kappa,{:.9}", k1);
    println!("const,abs_a_times_alpha,{:.9},rel_dev_from_1,{:.6}", k2, k2 - 1.0);
    println!("const,abs_b_times_sqrt10,{:.9},rel_dev_from_1,{:.6}", k3, k3 - 1.0);
    println!(
        "const,delta0_over_sqrt2m1_over_3,{:.9},rel_dev_from_1,{:.6},target,{:.9}",
        k4, k4 - 1.0, target4
    );
    println!(
        "const,shape_r0,{:.9},shape_alpha,{:.9},shape_kappa,{:.9}",
        r0, alpha, kappa
    );

    // (F) unit record for the ADR-370 neutrino mass prediction.
    let m1_ev = mass_a[0];
    println!(
        "unit,m1_star_eV,{:.8e},m1_star_ueV,{:.6},m1_star_neV,{:.3},note,0.649 ueV = 649 neV; the ADR-370 prose 0.65 neV is 1000x low, numeric eV columns are correct",
        m1_ev, m1_ev * 1e6, m1_ev * 1e9
    );

    // (G) joint shape+phase doublet prediction of the neutrino oscillation ratio.
    // Shape law: r_nu* = 0.6116737394 (Q_nu* = 0.582763), so rho_nu* = sqrt(2) r_nu*.
    // Phase law: delta_nu_pred = 0.428861956 (pole) or 0.426748316 (M_Z).
    // Reconstruct masses m_k = (1 + sqrt2 rho cos(delta + 2 pi k/3))^2, heaviest
    // first (m3, m2, m1), and R = (m3^2 - m1^2)/(m2^2 - m1^2).
    let r_nu_star = 0.6116737394_f64;
    let rho_nu_star2 = 2.0 * r_nu_star * r_nu_star;
    let osc_ratio = D31_A / D21_A;
    let r_of = |delta: f64, rho2: f64| -> f64 {
        let rho = rho2.sqrt();
        let mut m = [0.0_f64; 3];
        for k in 0..3 {
            let c = (delta + 2.0 * PI * k as f64 / 3.0).cos();
            let y = 1.0 + SQRT_2 * rho * c;
            m[k] = y * y;
        }
        m.sort_by(|a, b| b.partial_cmp(a).unwrap());
        (m[0] * m[0] - m[2] * m[2]) / (m[1] * m[1] - m[2] * m[2])
    };
    let delta_rule_nu = (2.0_f64 / 9.0) * 0.1 / (2.0_f64 / 39.0);
    let b3_rule = (2.0_f64 / 39.0 - 0.1) / (2.0_f64 / 39.0 + 0.1);
    println!(
        "joint,osc_ratio_obs,{:.9},r_nu_star,{:.9},rho_nu_star2,{:.9}",
        osc_ratio, r_nu_star, rho_nu_star2
    );
    for (tag, delta) in [
        ("pole_pred", dnu_pred),
        ("mz_pred", dnu_pred_mz),
        ("obs_delta", deltas[1]),
        ("m1_zero", d_m1_0),
        ("rule_13_30", delta_rule_nu),
    ] {
        let rr = r_of(delta, rho_nu_star2);
        println!(
            "joint,{tag},delta,{:.9},ratio,{:.6},rel,{:.9}",
            delta,
            rr,
            rr / osc_ratio - 1.0
        );
    }
    println!(
        "joint,rule_exact,delta_nu,{:.12},b3,{:.12},excess_over_nh_max,{:.9},rel_vs_obs,{:.9},rel_vs_max,{:.9}",
        delta_rule_nu,
        b3_rule,
        delta_rule_nu - nh_max,
        delta_rule_nu / deltas[1] - 1.0,
        delta_rule_nu / nh_max - 1.0
    );
    let mut lo = 0.40_f64;
    let mut hi = 0.46_f64;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if r_of(mid, rho_nu_star2) > osc_ratio {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let delta_needed = 0.5 * (lo + hi);
    println!(
        "joint,needed_delta,{:.9},diff_vs_obs,{:.3e}",
        delta_needed,
        delta_needed - deltas[1]
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn phases_and_doublet_fits_reproduce_the_registered_bands() {
        let e = koide_delta([0.00051099895, 0.1056583755, 1.776932]);
        assert!((e - 0.2222246).abs() < 1e-6, "e phase {e}");
        let d = koide_delta(down_masses_mz());
        assert!((d - 0.1000175).abs() < 1e-6, "down phase {d}");
        let u = koide_delta(up_masses_mz());
        assert!((u - 0.0518263).abs() < 1e-6, "up phase {u}");
        let nu = koide_delta([6.49218001e-7, 8.61394221e-3, 5.01697120e-2]);
        assert!((nu - 0.4226161).abs() < 1e-6, "nu phase {nu}");

        // 2x2 rank-1 multiplicative fit on the measured phases.
        let deltas = [e, nu, u, d];
        let table = [[deltas[0], deltas[1]], [deltas[2], deltas[3]]];
        let (s1, s2, a1) = rank1_2x2(table);
        assert!(s1 > 0.4 && s2 > 0.0 && s2 < 1e-3);
        let rq = a1[0][1] / a1[0][0];
        let b = (1.0 - rq) / (1.0 + rq);
        let p_l = a1[0][0] / (1.0 + b);
        let p_q = a1[1][0] / (1.0 + b);
        let rho = p_q / p_l;
        let a = (rho - 1.0) / (YVAL[2] - rho * YVAL[0]);
        let delta0 = p_l / (1.0 + a * YVAL[0]);
        assert!(b < 0.0 && (b + 0.311109).abs() < 1e-5, "b {b}");
        assert!((delta0 - 0.137640).abs() < 5e-5, "delta0 {delta0}");
        assert!((a + 2.684527).abs() < 1e-4, "a {a}");
        let res: Vec<f64> = (0..4)
            .map(|s| delta0 * (1.0 + a * YVAL[s]) * (1.0 + b * TAU[s]) - deltas[s])
            .collect();
        let (rms, max) = rms_max(&res);
        assert!(rms > 2.5e-4 && rms < 4.5e-4, "rms {rms}");
        assert!(max < 7.0e-4, "max {max}");
        assert!((rms - s2 / 2.0).abs() < 1e-12);

        // additive is far worse
        let x_add: Vec<Vec<f64>> = (0..4).map(|s| vec![1.0, YVAL[s], TAU[s]]).collect();
        let add_p = lstsq(&x_add, &deltas);
        let add_res: Vec<f64> = (0..4)
            .map(|s| add_p[0] + add_p[1] * YVAL[s] + add_p[2] * TAU[s] - deltas[s])
            .collect();
        let (add_rms, _) = rms_max(&add_res);
        assert!(add_rms > 0.03, "additive rms {add_rms}");
        assert!(rms / add_rms < 0.02);

        // 3-point prediction and the NH no-solution bound.
        let b3 = (u - d) / (u + d);
        let pred = e * (1.0 - b3) / (1.0 + b3);
        assert!(pred > 0.425 && pred < 0.432, "pred {pred}");
        assert!(pred / nu - 1.0 > 0.010 && pred / nu - 1.0 < 0.020);
        let m1_zero = koide_delta([0.0, (7.42e-5_f64).sqrt(), (2.517e-3_f64).sqrt()]);
        assert!((m1_zero - 0.4250332).abs() < 1e-6, "m1=0 {m1_zero}");
        assert!(pred > m1_zero);

        // Common-scale M_Z lepton phase robustness.
        let de_mz = koide_delta([0.00048307, 0.101766, 1.72856]);
        assert!((de_mz - 0.2211294).abs() < 1e-6, "MZ phase {de_mz}");
        let deltas_mz = [de_mz, nu, u, d];
        let (pmz, rms_mz, max_mz) = fit_mul(&deltas_mz);
        assert!((rms_mz - 2.18e-4).abs() < 4e-5, "MZ rms {rms_mz}");
        assert!(rms_mz < rms, "MZ rms {rms_mz} vs pole {rms}");
        assert!(max_mz < 4.5e-4, "MZ max {max_mz}");
        assert!((pmz[2] + 0.3132).abs() < 5e-4, "MZ b {}", pmz[2]);
        let b3m = (u - d) / (u + d);
        let pred_mz = de_mz * (1.0 - b3m) / (1.0 + b3m);
        assert!((pred_mz - 0.42675).abs() < 1e-4, "MZ pred {pred_mz}");
        assert!(pred_mz > m1_zero);
        let (_, add_mz_rms, _) = fit_add(&deltas_mz);
        assert!(add_mz_rms / rms_mz > 100.0);
    }

    #[test]
    fn joint_shape_phase_neutrino_ratio_reproduces_the_registered_bands() {
        let r_nu_star = 0.6116737394_f64;
        let rho2 = 2.0 * r_nu_star * r_nu_star;
        let osc: f64 = 2.517e-3 / 7.42e-5;
        let r_of = |delta: f64| -> f64 {
            let rho = rho2.sqrt();
            let mut m = [0.0_f64; 3];
            for k in 0..3 {
                let c = (delta + 2.0 * PI * k as f64 / 3.0).cos();
                let y = 1.0 + SQRT_2 * rho * c;
                m[k] = y * y;
            }
            m.sort_by(|a, b| b.partial_cmp(a).unwrap());
            (m[0] * m[0] - m[2] * m[2]) / (m[1] * m[1] - m[2] * m[2])
        };
        assert!((osc - 33.9218).abs() < 5e-3, "osc {osc}");
        let r_pole = r_of(0.428861956);
        assert!(r_pole > 32.4 && r_pole < 32.8, "pole ratio {r_pole}");
        assert!(r_pole / osc - 1.0 < -0.037 && r_pole / osc - 1.0 > -0.042);
        let r_mz = r_of(0.426748316);
        assert!(r_mz > 32.9 && r_mz < 33.2, "mz ratio {r_mz}");
        let r_obs = r_of(0.422616077);
        assert!((r_obs / osc - 1.0).abs() < 1.5e-3, "obs-delta control {r_obs}");
        let r_m1z = r_of(0.425033247);
        assert!(r_m1z > 33.3 && r_m1z < 33.5, "m1=0 ratio {r_m1z}");
        let rule = (2.0_f64 / 9.0) * 0.1 / (2.0_f64 / 39.0);
        assert!((rule - 13.0 / 30.0).abs() < 1e-12, "rule {rule}");
        let r_rule = r_of(rule);
        assert!(r_rule > 31.5 && r_rule < 31.8, "rule ratio {r_rule}");
        let b3_rule = (2.0_f64 / 39.0 - 0.1) / (2.0_f64 / 39.0 + 0.1);
        assert!((b3_rule + 19.0 / 59.0).abs() < 1e-12, "b3 rule {b3_rule}");
        // bisection: the delta that hits the observed ratio is the observed phase
        let mut lo = 0.40_f64;
        let mut hi = 0.46_f64;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if r_of(mid) > osc {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let needed = 0.5 * (lo + hi);
        assert!((needed - 0.422616077).abs() < 1e-6, "needed {needed}");
    }
}
