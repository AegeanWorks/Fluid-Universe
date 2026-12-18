//! Flavor-route audit (routes 2, 3 and the 4/5 status).
//!
//! (i) Exact (non-grid) Gauss-Newton fits of the DH-3 doublet law
//!     r = r0 (1 + alpha Y)(1 + kappa tau)   (product form),
//!     r = r0 exp(alpha Y + kappa tau)      (exponential form),
//!     r = r0 (1 + alpha Y + kappa tau)     (additive form)
//! on the four measured sector shapes (results/h1_charge_fit.csv), plus the
//! d=3 hypothesis alpha = 1/(2 sqrt 2), kappa = alpha/5 with r0 fitted, the
//! one-parameter profiles that fix one of (alpha, kappa), and the profile of
//! the residual RMS along alpha with kappa, r0 re-optimized.
//! (ii) Koide-cone identity: with x_k = sqrt(m_k), Q = S2/S1^2 and
//!     cos(theta) = S1 / sqrt(3 S2) = 1/sqrt(3 Q), so Q = 2/3 iff theta = 45 deg
//!     between x and the democratic direction (1,1,1).
//! (iii) The S3-symmetric quartic potential V = (2 S1^2 - 3 S2)^2 is
//!     non-negative and vanishes exactly on Q = 2/3 for every phase delta.
//!
//! Usage: flavor_route_audit [h1_charge_fit.csv] [multisector_shape_fit.csv]

use std::f64::consts::PI;
use std::f64::consts::SQRT_2;

struct Sector {
    name: &'static str,
    y: f64,
    tau: f64,
    r: f64,
    q: f64,
}

fn read_sectors(path: &str) -> Vec<Sector> {
    let text = std::fs::read_to_string(path).expect("read h1_charge_fit.csv");
    let mut out = Vec::new();
    for line in text.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 4 || f[0].starts_with("sector") {
            continue;
        }
        let name: &'static str = match f[0] {
            "leptons" => "leptons",
            "neutrinos" => "neutrinos",
            "up" => "up",
            "down" => "down",
            _ => continue,
        };
        let y_file: f64 = f[1].parse().expect("Y");
        let tau = if name == "leptons" || name == "up" { 1.0 } else { -1.0 };
        let r: f64 = f[3].parse().expect("r_required");
        let q = 1.0 / 3.0 + 2.0 * r * r / 3.0;
        out.push(Sector { name, y: y_file / 2.0, tau, r, q });
    }
    assert_eq!(out.len(), 4, "expected four sectors");
    out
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

fn gauss_newton<F: Fn(&[f64]) -> Vec<f64>>(start: &[f64], f: &F) -> (Vec<f64>, f64, f64) {
    let n = start.len();
    let mut par = start.to_vec();
    for _ in 0..200 {
        let r = f(&par);
        let m = r.len();
        let h = 1e-7;
        let mut jac = vec![vec![0.0; n]; m];
        for j in 0..n {
            let mut pp = par.clone();
            let mut pm = par.clone();
            pp[j] += h;
            pm[j] -= h;
            let rp = f(&pp);
            let rm = f(&pm);
            for i in 0..m {
                jac[i][j] = (rp[i] - rm[i]) / (2.0 * h);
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
        let Some(delta) = solve_linear(jtj, jtr.iter().map(|v| -v).collect()) else {
            break;
        };
        for j in 0..n {
            par[j] += delta[j];
        }
        if delta.iter().all(|d| d.abs() < 1e-14) {
            break;
        }
    }
    let r = f(&par);
    let rms = (r.iter().map(|v| v * v).sum::<f64>() / r.len() as f64).sqrt();
    let max = r.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    (par, rms, max)
}

fn main() {
    let h1 = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "results/h1_charge_fit.csv".to_string());
    let ms = std::env::args()
        .nth(2)
        .unwrap_or_else(|| "results/multisector_shape_fit.csv".to_string());
    let sectors = read_sectors(&h1);
    println!("# Flavor-route audit (DH-3 doublet law, Koide cone, quartic attractor)");
    println!("# Y is the conventional SM hypercharge (h1_charge_fit.csv halved); tau=+1 for e,u.");
    let alpha_h = 1.0 / (2.0 * SQRT_2);
    let kappa_h = alpha_h / 5.0;

    // (i) 3-parameter forms
    let run_form = |name: &str, pred: &dyn Fn([f64; 3], &Sector) -> f64| {
        let f = |p: &[f64]| -> Vec<f64> {
            let par = [p[0], p[1], p[2]];
            sectors.iter().map(|s| pred(par, s) - s.r).collect()
        };
        let (par, rms, max) = gauss_newton(&[0.8, 0.35, 0.07], &f);
        println!(
            "fit,{name},{:.9},{:.9},{:.9},{rms:.8},{max:.8}",
            par[0], par[1], par[2]
        );
        let par3 = [par[0], par[1], par[2]];
        for s in &sectors {
            println!("fit_resid,{name},{},{:+.6}", s.name, pred(par3, s) - s.r);
        }
    };
    run_form("product", &|p, s| {
        p[0] * (1.0 + p[1] * s.y) * (1.0 + p[2] * s.tau)
    });
    run_form("exp", &|p, s| p[0] * (p[1] * s.y + p[2] * s.tau).exp());
    run_form("additive", &|p, s| p[0] * (1.0 + p[1] * s.y + p[2] * s.tau));
    // hypothesis alpha=1/(2 sqrt 2), kappa=alpha/5, r0 fitted
    let f_hyp = |p: &[f64]| -> Vec<f64> {
        sectors
            .iter()
            .map(|s| p[0] * (1.0 + alpha_h * s.y) * (1.0 + kappa_h * s.tau) - s.r)
            .collect()
    };
    let (par_hyp, rms_hyp, max_hyp) = gauss_newton(&[0.8], &f_hyp);
    println!(
        "hyp,r0_fit,{:.9},{alpha_h:.9},{kappa_h:.9},{rms_hyp:.8},{max_hyp:.8}",
        par_hyp[0]
    );
    for s in &sectors {
        let pred = par_hyp[0] * (1.0 + alpha_h * s.y) * (1.0 + kappa_h * s.tau);
        let q_pred = 1.0 / 3.0 + 2.0 * pred * pred / 3.0;
        println!(
            "hyp_resid,{},{:+.6},{pred:.6},{:.6},{:+.6}",
            s.name,
            pred - s.r,
            s.q,
            q_pred - s.q
        );
    }
    // one-parameter constraints: kappa=alpha/5 (alpha, r0 free) and alpha=alpha_h (kappa, r0 free)
    let f_k5 = |p: &[f64]| -> Vec<f64> {
        sectors
            .iter()
            .map(|s| p[0] * (1.0 + p[1] * s.y) * (1.0 + (p[1] / 5.0) * s.tau) - s.r)
            .collect()
    };
    let (par_k5, rms_k5, max_k5) = gauss_newton(&[0.8, 0.35], &f_k5);
    println!(
        "profile_k_eq_a_over_5,r0,{:.9},alpha,{:.9},{rms_k5:.8},{max_k5:.8},alpha_minus_hyp,{:+.6}",
        par_k5[0],
        par_k5[1],
        par_k5[1] - alpha_h
    );
    let f_afix = |p: &[f64]| -> Vec<f64> {
        sectors
            .iter()
            .map(|s| p[0] * (1.0 + alpha_h * s.y) * (1.0 + p[1] * s.tau) - s.r)
            .collect()
    };
    let (par_afix, rms_afix, max_afix) = gauss_newton(&[0.8, 0.07], &f_afix);
    println!(
        "profile_a_fixed,r0,{:.9},kappa,{:.9},{rms_afix:.8},{max_afix:.8},kappa_minus_a_over_5,{:+.6}",
        par_afix[0],
        par_afix[1],
        par_afix[1] - kappa_h
    );
    // alpha profile: re-optimize (kappa, r0) at fixed alpha
    for step in 0..=20 {
        let alpha = 0.33 + 0.003 * step as f64;
        let f_prof = |p: &[f64]| -> Vec<f64> {
            sectors
                .iter()
                .map(|s| p[0] * (1.0 + alpha * s.y) * (1.0 + p[1] * s.tau) - s.r)
                .collect()
        };
        let (par, rms, _) = gauss_newton(&[0.8, 0.071], &f_prof);
        println!(
            "alpha_profile,{alpha:.4},{:.6},{:.6},{rms:.8}",
            par[1], par[0]
        );
    }

    // (ii) Koide cone: angle between x=sqrt(m) and (1,1,1)
    for s in &sectors {
        let cos2 = 1.0 / (3.0 * s.q);
        let theta = cos2.clamp(0.0, 1.0).sqrt().acos() * 180.0 / PI;
        println!(
            "cone,{},{:.9},{:.6},{theta:.4},{cos2:.9},{:.9}",
            s.name,
            s.q,
            s.r,
            (cos2 - 0.5).abs()
        );
    }
    let ms_text = std::fs::read_to_string(&ms).expect("read multisector_shape_fit.csv");
    let mut n_ms = 0usize;
    for line in ms_text.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() >= 4 && !f[0].starts_with("sector") {
            let q: f64 = f[1].parse().expect("Q_measured");
            let r: f64 = f[2].parse().expect("r_required");
            let cos2 = 1.0 / (3.0 * q);
            let theta = cos2.clamp(0.0, 1.0).sqrt().acos() * 180.0 / PI;
            println!("cone_ms,{},{}", f[0], f[3]);
            println!("cone_ms_row,{},{q:.9},{r:.6},{theta:.4}", f[0]);
            n_ms += 1;
        }
    }
    println!("cone_ms_count,{n_ms}");

    // (iii) quartic potential Vhat on x_k = 1+sqrt2 rho cos(delta + 2pi k/3)
    let vhat = |rho: f64, delta: f64| -> (f64, f64) {
        let mut s1 = 0.0;
        let mut s2 = 0.0;
        for k in 0..3 {
            let th = delta + 2.0 * PI * k as f64 / 3.0;
            let x = 1.0 + SQRT_2 * rho * th.cos();
            s1 += x;
            s2 += x * x;
        }
        let q = s2 / (s1 * s1);
        let v = (2.0 * s1 * s1 - 3.0 * s2).powi(2) / (4.0 * s2 * s2);
        (q, v)
    };
    for &delta in &[2.0 / 9.0, 0.1, 2.0 / 39.0, 0.75] {
        for &rho in &[0.5, 0.9, 0.99, 1.0, 1.01, 1.1, 1.5] {
            let (q, v) = vhat(rho, delta);
            println!("quartic,{rho:.3},{delta:.6},{q:.9},{v:.9}");
        }
    }
    let h = 1e-4;
    let d2rho = (vhat(1.0 + h, 2.0 / 9.0).1 - 2.0 * vhat(1.0, 2.0 / 9.0).1
        + vhat(1.0 - h, 2.0 / 9.0).1)
        / (h * h);
    let d2delta = (vhat(1.0, 2.0 / 9.0 + h).1 - 2.0 * vhat(1.0, 2.0 / 9.0).1
        + vhat(1.0, 2.0 / 9.0 - h).1)
        / (h * h);
    println!(
        "quartic_hess,rho,{d2rho:.6},delta,{d2delta:.6},v_at_min,{:.9}",
        vhat(1.0, 2.0 / 9.0).1
    );
}
