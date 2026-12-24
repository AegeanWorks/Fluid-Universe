//! Precision and discriminating-power audit of the Route-2 SM-doublet laws
//! (follow-up to ADR-335/368/370/392/393).
//!
//! Inputs: shapes r and phases delta for (leptons, neutrinos, up, down) from
//! results/h1_charge_fit.csv and the mass conventions; Y = (-1/2,-1/2,1/6,1/6)
//! and tau = (+1,-1,+1,-1). PDG-set shape/phase errors from
//! examples/d3_pdg_uncertainty_audit.rs (lepton, up, down) plus oscillation
//! errors propagated to the neutrino shape and phase with assumed
//! sigma(dm21)/dm21 = 0.21/7.42 and sigma(dm31)/dm31 = 0.028/2.517.
//!
//! The example reports:
//!   (A) the sigma table and finite-difference derivatives;
//!   (B) weighted least-squares fits of F = F0 (1+aY)(1+b tau) on all four
//!       sectors (chi2 with 1 dof and residuals in sigma);
//!   (C) the unweighted rank-1 (2x2 SVD) fits with the same residuals;
//!   (D) exact 3-point charged-only fits and the neutrino predictions for the
//!       pole-lepton and common-scale M_Z conventions;
//!   (E) z-scores of the neutrino predictions, the implied m1* and sum m_nu,
//!       and the ADR-393 oscillation-ratio predictions;
//!   (F) the 1-dof cross-ratio test with Monte Carlo and permutation nulls;
//!   (G) precision targets for 3-sigma discrimination;
//!   (H) informational closed-form deviations of the weighted constants;
//!   (I) alternative neutrino completions (d=3 rule slots).
//!
//! Usage: flavor_doublet_precision [h1_charge_fit.csv]
//! (stdout is results/flavor_doublet_precision.csv).

use std::f64::consts::{PI, SQRT_2};

const YVAL: [f64; 4] = [-0.5, -0.5, 1.0 / 6.0, 1.0 / 6.0];
const TAU: [f64; 4] = [1.0, -1.0, 1.0, -1.0];
const NAMES: [&str; 4] = ["leptons", "neutrinos", "up", "down"];

const DM21: f64 = 7.42e-5;
const DM31: f64 = 2.517e-3;
const SIG_DM21_REL: f64 = 0.21 / 7.42;
const SIG_DM31_REL: f64 = 0.028 / 2.517;

const SIG_RHO2_E: f64 = 2.046e-5;
const SIG_RHO2_U: f64 = 2.079e-3;
const SIG_RHO2_D: f64 = 1.481e-2;
const SIG_DEL_E: f64 = 8.405e-6;
const SIG_DEL_U: f64 = 3.712e-4;
const SIG_DEL_D: f64 = 4.457e-3;

fn koide_r_delta(mut m: [f64; 3]) -> (f64, f64) {
    m.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let x: Vec<f64> = m.iter().map(|v| v.sqrt()).collect();
    let mean = (x[0] + x[1] + x[2]) / 3.0;
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in x.iter().enumerate() {
        let th = -2.0 * PI * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let re = 2.0 * re / 3.0;
    let im = 2.0 * im / 3.0;
    let rho = re.hypot(im) / (SQRT_2 * mean);
    let mut d = im.atan2(re);
    while d > PI / 3.0 {
        d -= 2.0 * PI / 3.0;
    }
    while d <= -PI / 3.0 {
        d += 2.0 * PI / 3.0;
    }
    (rho / SQRT_2, d.abs())
}

fn q_from_r(r: f64) -> f64 {
    1.0 / 3.0 + 2.0 * r * r / 3.0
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

fn model(p: &[f64], s: usize) -> f64 {
    p[0] * (1.0 + p[1] * YVAL[s]) * (1.0 + p[2] * TAU[s])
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

/// Weighted Gauss-Newton descent on the multiplicative doublet law.
fn fit_weighted(x: &[f64; 4], sig: &[f64; 4], rows: &[usize], start: [f64; 3]) -> [f64; 3] {
    let mut p = start;
    for _ in 0..400 {
        let mut res = Vec::new();
        for &s in rows {
            res.push((model(&p, s) - x[s]) / sig[s]);
        }
        let m = res.len();
        let mut jac = vec![vec![0.0; 3]; m];
        let h = 1e-7;
        for j in 0..3 {
            let mut pp = p;
            pp[j] += h;
            for (i, &s) in rows.iter().enumerate() {
                jac[i][j] = ((model(&pp, s) - x[s]) / sig[s] - res[i]) / h;
            }
        }
        let mut jtj = vec![vec![0.0; 3]; 3];
        let mut jtr = vec![0.0; 3];
        for j in 0..3 {
            for k in 0..3 {
                jtj[j][k] = (0..m).map(|i| jac[i][j] * jac[i][k]).sum();
            }
            jtr[j] = (0..m).map(|i| jac[i][j] * res[i]).sum();
        }
        let scale: f64 = (0..3).map(|j| jtj[j][j].abs()).fold(0.0_f64, f64::max).max(1.0);
        for j in 0..3 {
            jtj[j][j] += 1e-12 * scale;
        }
        let Some(dp) = solve_linear(jtj, jtr.iter().map(|v| -v).collect()) else {
            break;
        };
        for j in 0..3 {
            p[j] += dp[j];
        }
        if dp.iter().all(|d| d.abs() < 1e-14) {
            break;
        }
    }
    p
}

/// Covariance (J^T J)^-1 of the weighted 3-parameter fit at the solution,
/// where J is the Jacobian of the weighted residuals (model - x)/sig.
fn param_cov(x: &[f64; 4], sig: &[f64; 4], rows: &[usize], p: &[f64; 3]) -> [[f64; 3]; 3] {
    let mut jtj = [[0.0_f64; 3]; 3];
    for &s in rows {
        let mut jac = [0.0_f64; 3];
        for j in 0..3 {
            let mut pp = *p;
            let h = 1e-7 * (1.0 + pp[j].abs());
            pp[j] += h;
            jac[j] = (model(&pp, s) - model(p, s)) / (sig[s] * h);
        }
        for a in 0..3 {
            for b in 0..3 {
                jtj[a][b] += jac[a] * jac[b];
            }
        }
    }
    let mut inv = [[0.0_f64; 3]; 3];
    for j in 0..3 {
        let mut e = vec![0.0_f64; 3];
        e[j] = 1.0;
        let col = solve_linear(jtj.iter().map(|r| r.to_vec()).collect(), e).expect("cov");
        for i in 0..3 {
            inv[i][j] = col[i];
        }
    }
    inv
}

fn chi2_and_z(x: &[f64; 4], sig: &[f64; 4], p: &[f64; 3]) -> (f64, [f64; 4]) {
    let mut chi2 = 0.0;
    let mut z = [0.0; 4];
    for s in 0..4 {
        z[s] = (model(p, s) - x[s]) / sig[s];
        chi2 += z[s] * z[s];
    }
    (chi2, z)
}

fn rank1_2x2(a: [[f64; 2]; 2]) -> (f64, f64, [[f64; 2]; 2]) {
    let m00 = a[0][0] * a[0][0] + a[1][0] * a[1][0];
    let m01 = a[0][0] * a[0][1] + a[1][0] * a[1][1];
    let m11 = a[0][1] * a[0][1] + a[1][1] * a[1][1];
    let tr = m00 + m11;
    let disc = ((m00 - m11) * (m00 - m11) + 4.0 * m01 * m01).sqrt();
    let l1 = 0.5 * (tr + disc);
    let l2 = 0.5 * (tr - disc);
    let s1 = l1.max(0.0).sqrt();
    let s2 = l2.max(0.0).sqrt();
    let v1 = if m01.abs() > 1e-300 {
        let v = [m01, l1 - m00];
        let n = (v[0] * v[0] + v[1] * v[1]).sqrt();
        [v[0] / n, v[1] / n]
    } else if m00 >= m11 {
        [1.0, 0.0]
    } else {
        [0.0, 1.0]
    };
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

fn unweighted_rank1(x: &[f64; 4]) -> [f64; 3] {
    let table = [[x[0], x[1]], [x[2], x[3]]];
    let (_s1, _s2, a1) = rank1_2x2(table);
    let rq = a1[0][1] / a1[0][0];
    let b = (1.0 - rq) / (1.0 + rq);
    let p_l = a1[0][0] / (1.0 + b);
    let p_q = a1[1][0] / (1.0 + b);
    let rho = p_q / p_l;
    let a = (rho - 1.0) / (YVAL[2] - rho * YVAL[0]);
    let f0 = p_l / (1.0 + a * YVAL[0]);
    [f0, a, b]
}

fn erfc_approx(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.3275911 * z);
    let poly = t
        * (0.254829592
            + t * (-0.284496736
                + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429))));
    let tail = poly * (-z * z).exp();
    if x >= 0.0 {
        tail
    } else {
        2.0 - tail
    }
}

fn chi2_p_1dof(chi2: f64) -> f64 {
    erfc_approx((chi2 / 2.0).sqrt())
}

fn chi2_p_2dof(chi2: f64) -> f64 {
    (-0.5 * chi2).exp()
}

fn chi2_p_3dof(chi2: f64) -> f64 {
    erfc_approx((chi2 / 2.0).sqrt())
        + (2.0 * chi2 / PI).sqrt() * (-0.5 * chi2).exp()
}

/// Weighted linear fit with alpha fixed: model = q A_s + s B_s with
/// A = 1 + alpha Y and B = A tau; returns (f0, kappa) = (q, s/q).
fn fit_fixed_alpha(x: &[f64; 4], sig: &[f64; 4], alpha: f64) -> (f64, f64) {
    let (mut saa, mut sab, mut sbb, mut ta, mut tb) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for s in 0..4 {
        let a = 1.0 + alpha * YVAL[s];
        let b = a * TAU[s];
        let w = 1.0 / (sig[s] * sig[s]);
        saa += w * a * a;
        sab += w * a * b;
        sbb += w * b * b;
        ta += w * a * x[s];
        tb += w * b * x[s];
    }
    let det = saa * sbb - sab * sab;
    let q = (ta * sbb - tb * sab) / det;
    let s = (saa * tb - sab * ta) / det;
    (q, s / q)
}

struct Rng {
    state: u64,
}

impl Rng {
    fn next(&mut self) -> f64 {
        self.state ^= self.state << 13;
        self.state ^= self.state >> 7;
        self.state ^= self.state << 17;
        ((self.state >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn normal(&mut self) -> f64 {
        let u1 = self.next().max(1e-300);
        let u2 = self.next();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

fn nu_obs_m1(m1: f64) -> (f64, f64) {
    let ms = [
        m1,
        (m1 * m1 + DM21).sqrt(),
        (m1 * m1 + DM31).sqrt(),
    ];
    koide_r_delta(ms)
}

fn cross_ratio(x: &[f64; 4]) -> f64 {
    x[0] * x[3] / (x[1] * x[2]) - 1.0
}

fn permutations() -> Vec<[usize; 4]> {
    let mut out = Vec::new();
    for a in 0..4 {
        for b in 0..4 {
            if b == a {
                continue;
            }
            for c in 0..4 {
                if c == a || c == b {
                    continue;
                }
                for d in 0..4 {
                    if d == a || d == b || d == c {
                        continue;
                    }
                    out.push([a, b, c, d]);
                }
            }
        }
    }
    out
}

fn r_from_r_phase(r_nu: f64, delta: f64) -> f64 {
    // ADR-393 arithmetic: masses m_k = (1 + sqrt2 rho cos(delta + 2 pi k/3))^2,
    // heaviest first, R = (m0^2 - m2^2)/(m1^2 - m2^2).
    let rho = SQRT_2 * r_nu;
    let mut m = [0.0_f64; 3];
    for k in 0..3 {
        let y = 1.0 + SQRT_2 * rho * (delta + 2.0 * PI * k as f64 / 3.0).cos();
        m[k] = y * y;
    }
    m.sort_by(|a, b| b.partial_cmp(a).unwrap());
    (m[0] * m[0] - m[2] * m[2]) / (m[1] * m[1] - m[2] * m[2])
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let h1_path = args
        .get(1)
        .cloned()
        .unwrap_or_else(|| "results/h1_charge_fit.csv".to_string());
    let r = read_r_required(&h1_path);

    let lepton_pole = [0.00051099895_f64, 0.1056583755, 1.776932];
    let (re_pole, de_pole) = koide_r_delta(lepton_pole);
    let (re_mz, de_mz) = koide_r_delta([0.00048307, 0.101766, 1.72856]);
    let lev_r = [re_pole, r[1], r[2], r[3]];
    let d = [de_pole, 0.422616077, 0.051826346, 0.100017486];
    let d_mz = [de_mz, d[1], d[2], d[3]];
    let r_mz = [re_mz, r[1], r[2], r[3]];

    println!("# Route-2 doublet-law precision and discriminating-power audit");
    println!("# inputs: r_required from results/h1_charge_fit.csv; phases from the heaviest-first koide convention (pole lepton, M_Z quarks, NH set-A neutrino masses at m1*=6.492e-7 eV).");
    println!("# Y = conventional hypercharge; tau = (+1,-1,+1,-1) for (leptons, neutrinos, up, down).");
    for s in 0..4 {
        println!(
            "input,name,{},Y,{:.6},tau,{:.6},r_pole_conv,{:.9},delta,{:.9},r_csv,{:.9}",
            NAMES[s], YVAL[s], TAU[s], lev_r[s], d[s], r[s]
        );
    }
    println!("scale,mz_lepton,r,{:.9},delta,{:.9}", re_mz, de_mz);

    // (A) sigma table
    let sig_rho2 = [SIG_RHO2_E, f64::NAN, SIG_RHO2_U, SIG_RHO2_D];
    let mut sig_r = [0.0_f64; 4];
    for s in [0usize, 2, 3] {
        sig_r[s] = sig_rho2[s] / (4.0 * lev_r[s]);
    }
    let (r_nu0, d_nu0) = nu_obs_m1(0.0);
    let h = 1e-3_f64;
    let (r_hi, d_hi) = nu_obs_m1_dm31_scale(1.0 + h);
    let (r_lo, d_lo) = nu_obs_m1_dm31_scale(1.0 - h);
    let dlnr_dln_r = ((r_hi / r_lo).ln()) / (2.0 * h);
    let dlnd_dln_r = ((d_hi / d_lo).ln()) / (2.0 * h);
    let sig_r_rel = (SIG_DM21_REL * SIG_DM21_REL + SIG_DM31_REL * SIG_DM31_REL).sqrt();
    sig_r[1] = r_nu0 * dlnr_dln_r.abs() * sig_r_rel;
    let mut sig_d = [SIG_DEL_E, 0.0, SIG_DEL_U, SIG_DEL_D];
    sig_d[1] = d_nu0 * dlnd_dln_r.abs() * sig_r_rel;
    println!(
        "sigma,sigma_R_over_R,{:.6},dlnr_dln_r,{:.6},dlnd_dln_r,{:.6},nu_r0,{:.9},nu_d0,{:.9}",
        sig_r_rel, dlnr_dln_r, dlnd_dln_r, r_nu0, d_nu0
    );
    for s in 0..4 {
        println!(
            "sigma,{},{:.6e},{:.6e}",
            NAMES[s], sig_r[s], sig_d[s]
        );
    }

    // (B) weighted four-point fits
    let p_shape_w = fit_weighted(&lev_r, &sig_r, &[0, 1, 2, 3], [0.80, 0.35, 0.07]);
    let p_phase_w = fit_weighted(&d, &sig_d, &[0, 1, 2, 3], [0.137, -2.7, -0.31]);
    let (chi2_sw, z_sw) = chi2_and_z(&lev_r, &sig_r, &p_shape_w);
    let (chi2_pw, z_pw) = chi2_and_z(&d, &sig_d, &p_phase_w);
    println!(
        "weighted,shape,f0,{:.8},a,{:.8},b,{:.8},chi2,{:.6e},p,{:.6},z_leptons,{:.5},z_neutrinos,{:.5},z_up,{:.5},z_down,{:.5}",
        p_shape_w[0], p_shape_w[1], p_shape_w[2], chi2_sw, chi2_p_1dof(chi2_sw), z_sw[0], z_sw[1], z_sw[2], z_sw[3]
    );
    println!(
        "weighted,phase,f0,{:.8},a,{:.8},b,{:.8},chi2,{:.6e},p,{:.6},z_leptons,{:.5},z_neutrinos,{:.5},z_up,{:.5},z_down,{:.5}",
        p_phase_w[0], p_phase_w[1], p_phase_w[2], chi2_pw, chi2_p_1dof(chi2_pw), z_pw[0], z_pw[1], z_pw[2], z_pw[3]
    );
    let cov_sw = param_cov(&lev_r, &sig_r, &[0, 1, 2, 3], &p_shape_w);
    let cov_pw = param_cov(&d, &sig_d, &[0, 1, 2, 3], &p_phase_w);
    println!(
        "param_sigma,weighted,shape,f0,{:.8},a,{:.8},b,{:.8}",
        cov_sw[0][0].sqrt(),
        cov_sw[1][1].sqrt(),
        cov_sw[2][2].sqrt()
    );
    println!(
        "param_sigma,weighted,phase,f0,{:.8},a,{:.8},b,{:.8}",
        cov_pw[0][0].sqrt(),
        cov_pw[1][1].sqrt(),
        cov_pw[2][2].sqrt()
    );

    // (C) unweighted rank-1 fits
    let p_shape_u = unweighted_rank1(&lev_r);
    let p_phase_u = unweighted_rank1(&d);
    let (_, z_su) = chi2_and_z(&lev_r, &sig_r, &p_shape_u);
    let (_, z_pu) = chi2_and_z(&d, &sig_d, &p_phase_u);
    println!(
        "unweighted,shape,f0,{:.8},a,{:.8},b,{:.8},z_leptons,{:.5},z_neutrinos,{:.5},z_up,{:.5},z_down,{:.5}",
        p_shape_u[0], p_shape_u[1], p_shape_u[2], z_su[0], z_su[1], z_su[2], z_su[3]
    );
    println!(
        "unweighted,phase,f0,{:.9},a,{:.9},b,{:.9},z_leptons,{:.5},z_neutrinos,{:.5},z_up,{:.5},z_down,{:.5}",
        p_phase_u[0], p_phase_u[1], p_phase_u[2], z_pu[0], z_pu[1], z_pu[2], z_pu[3]
    );

    // (B2) uncertainty-set sensitivity (assumed / pdg / hz widths from
    // examples/d3_pdg_uncertainty_audit.rs); neutrino sigmas held fixed.
    let sets: [(&str, [f64; 3], [f64; 3]); 3] = [
        ("assumed", [2.046e-5, 2.205e-3, 6.187e-3], [8.405e-6, 3.901e-4, 1.775e-3]),
        ("pdg", [2.046e-5, 2.079e-3, 1.481e-2], [8.405e-6, 3.712e-4, 4.457e-3]),
        ("hz", [5.0e-5, 4.150e-3, 2.0025e-2], [8.405e-6, 8.000e-4, 6.000e-3]),
    ];
    for (sname, rho2, ddel) in sets {
        let alpha = 1.0 / (2.0 * SQRT_2);
        let sr = [
            rho2[0] / (4.0 * lev_r[0]),
            sig_r[1],
            rho2[1] / (4.0 * lev_r[2]),
            rho2[2] / (4.0 * lev_r[3]),
        ];
        let sd = [ddel[0], sig_d[1], ddel[1], ddel[2]];
        let ps = fit_weighted(&lev_r, &sr, &[0, 1, 2, 3], [0.80, 0.35, 0.07]);
        let (cs, zs) = chi2_and_z(&lev_r, &sr, &ps);
        let (f0a, ka) = fit_fixed_alpha(&lev_r, &sr, 1.0 / (2.0 * SQRT_2));
        let mut chi_a = 0.0;
        for s in 0..4 {
            let pred = f0a * (1.0 + YVAL[s] / (2.0 * SQRT_2)) * (1.0 + ka * TAU[s]);
            chi_a += ((pred - lev_r[s]) / sr[s]).powi(2);
        }
        let f0_one = fit_weighted_fixed(&lev_r, &sr, 1.0 / (2.0 * SQRT_2), 1.0 / (10.0 * SQRT_2));
        let (chi_one, _) = chi2_and_z_fixed(
            &lev_r,
            &sr,
            f0_one,
            1.0 / (2.0 * SQRT_2),
            1.0 / (10.0 * SQRT_2),
        );
        let pp = fit_weighted(&d, &sd, &[0, 1, 2, 3], [0.137, -2.7, -0.31]);
        let (cp, zp) = chi2_and_z(&d, &sd, &pp);
        println!(
            "set,{sname},shape,f0,{:.8},a,{:.8},b,{:.8},chi2,{:.5},p,{:.5},max_abs_z,{:.4},alpha_fixed,{:.9},alpha_fixed_chi2,{:.5},alpha_fixed_p,{:.5},z_alpha_profile,{:.4},one_scale_chi2,{:.5},one_scale_p,{:.5}",
            ps[0], ps[1], ps[2], cs, chi2_p_1dof(cs),
            zs.iter().map(|v| v.abs()).fold(0.0_f64, f64::max),
            alpha, chi_a, chi2_p_2dof(chi_a), (chi_a - cs).max(0.0).sqrt(), chi_one, chi2_p_3dof(chi_one)
        );
        println!(
            "set,{sname},phase,f0,{:.8},a,{:.8},b,{:.8},chi2,{:.5},p,{:.5},max_abs_z,{:.4}",
            pp[0], pp[1], pp[2], cp, chi2_p_1dof(cp),
            zp.iter().map(|v| v.abs()).fold(0.0_f64, f64::max)
        );
    }

    // (D) exact 3-point charged-only fits and neutrino predictions
    let q_shape = fit_weighted(&lev_r, &sig_r, &[0, 2, 3], [0.80, 0.35, 0.07]);
    let q_phase = fit_weighted(&d, &sig_d, &[0, 2, 3], [0.137, -2.7, -0.31]);
    let r_nu_pred = model(&q_shape, 1);
    let d_nu_pred = model(&q_phase, 1);
    let q_shape_mz = fit_weighted(&r_mz, &sig_r, &[0, 2, 3], [0.80, 0.35, 0.07]);
    let q_phase_mz = fit_weighted(&d_mz, &sig_d, &[0, 2, 3], [0.137, -2.7, -0.31]);
    let r_nu_pred_mz = model(&q_shape_mz, 1);
    let d_nu_pred_mz = model(&q_phase_mz, 1);
    println!(
        "fit3,pole,shape,f0,{:.8},a,{:.8},b,{:.8},pred_nu,{:.9},obs_nu,{:.9},rel,{:.9}",
        q_shape[0], q_shape[1], q_shape[2], r_nu_pred, lev_r[1], r_nu_pred / lev_r[1] - 1.0
    );
    println!(
        "fit3,pole,phase,f0,{:.8},a,{:.8},b,{:.8},pred_nu,{:.9},obs_nu,{:.9},rel,{:.9}",
        q_phase[0], q_phase[1], q_phase[2], d_nu_pred, d[1], d_nu_pred / d[1] - 1.0
    );
    println!(
        "fit3,mz,shape,f0,{:.8},a,{:.8},b,{:.8},pred_nu,{:.9},obs_nu,{:.9},rel,{:.9}",
        q_shape_mz[0], q_shape_mz[1], q_shape_mz[2], r_nu_pred_mz, r_mz[1], r_nu_pred_mz / r_mz[1] - 1.0
    );
    println!(
        "fit3,mz,phase,f0,{:.8},a,{:.8},b,{:.8},pred_nu,{:.9},obs_nu,{:.9},rel,{:.9}",
        q_phase_mz[0], q_phase_mz[1], q_phase_mz[2], d_nu_pred_mz, d_mz[1], d_nu_pred_mz / d_mz[1] - 1.0
    );

    // (E) z-scores, neutrino scale, R predictions
    let z_phase_obs = (d_nu_pred - d[1]) / sig_d[1];
    let ceiling = d_nu0;
    let excess = d_nu_pred - ceiling;
    let rel_pred = ((SIG_DEL_E / d[0]).powi(2)
        + (SIG_DEL_D / d[3]).powi(2)
        + (SIG_DEL_U / d[2]).powi(2))
    .sqrt();
    let sig_pred = d_nu_pred * rel_pred;
    let sig_ceil = sig_d[1];
    let z_ceil_combined = excess / (sig_pred * sig_pred + sig_ceil * sig_ceil).sqrt();
    let z_ceil_osc = excess / sig_ceil;
    let z_shape_obs = (r_nu_pred - r_nu0) / sig_r[1];
    println!(
        "z,pole_phase_vs_setA,{:.5},ceiling,{:.9},excess,{:.9},sig_pred,{:.6e},sig_ceil_osc,{:.6e},z_combined,{:.5},z_osc_only,{:.5}",
        z_phase_obs, ceiling, excess, sig_pred, sig_ceil, z_ceil_combined, z_ceil_osc
    );
    println!(
        "z,pole_shape_vs_m1zero,{:.5},sig_r_nu,{:.6e}",
        z_shape_obs, sig_r[1]
    );
    // implied m1* and sum m_nu from r_nu_pred
    let (mut lo, mut hi) = (0.0_f64, 1e-3_f64);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if nu_obs_m1(mid).0 > r_nu_pred {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let m1_star = 0.5 * (lo + hi);
    let m2 = (m1_star * m1_star + DM21).sqrt();
    let m3 = (m1_star * m1_star + DM31).sqrt();
    let sum_m = m1_star + m2 + m3;
    let hh = 1e-3_f64;
    let dr_dlnm = (nu_obs_m1(m1_star * (1.0 + hh)).0 - nu_obs_m1(m1_star * (1.0 - hh)).0)
        / (2.0 * hh);
    let sig_m1 = m1_star * sig_r[1] / dr_dlnm.abs();
    println!(
        "scale,m1_star_eV,{:.8e},sigma_m1_eV,{:.6e},rel,{:.5},sum_mnu_meV,{:.5},m2_eV,{:.8e},m3_eV,{:.8e}",
        m1_star, sig_m1, sig_m1 / m1_star, sum_m * 1000.0, m2, m3
    );
    let r_obs = DM31 / DM21;
    let r_pred_pole = r_from_r_phase(r_nu_pred, d_nu_pred);
    let r_pred_mzphase = r_from_r_phase(r_nu_pred, d_nu_pred_mz);
    let r_pred_mzboth = r_from_r_phase(r_nu_pred_mz, d_nu_pred_mz);
    let z_r_pole = (r_pred_pole - r_obs) / (r_obs * sig_r_rel);
    let z_r_mzphase = (r_pred_mzphase - r_obs) / (r_obs * sig_r_rel);
    let z_r_mzboth = (r_pred_mzboth - r_obs) / (r_obs * sig_r_rel);
    println!(
        "R,obs,{:.6},pole,{:.6},z_pole,{:.5},mz_phase,{:.6},z_mz_phase,{:.5},mz_both,{:.6},z_mz_both,{:.5}",
        r_obs, r_pred_pole, z_r_pole, r_pred_mzphase, z_r_mzphase, r_pred_mzboth, z_r_mzboth
    );

    // (F) cross-ratio test, Monte Carlo and permutation nulls
    let perms = permutations();
    for (tag, x, sig) in [("shape", &lev_r, &sig_r), ("phase", &d, &sig_d)] {
        let cross = cross_ratio(x);
        let rel = ((sig[0] / x[0]).powi(2)
            + (sig[1] / x[1]).powi(2)
            + (sig[2] / x[2]).powi(2)
            + (sig[3] / x[3]).powi(2))
        .sqrt();
        let z = cross / rel;
        let obs_abs = cross.abs();
        let mut rng = Rng {
            state: 0x9E37_79B9_7F4A_7C15,
        };
        let ndraw = 20000usize;
        let mut cr = Vec::with_capacity(ndraw);
        let mut le = 0usize;
        for _ in 0..ndraw {
            let mut draw = [0.0_f64; 4];
            for s in 0..4 {
                draw[s] = x[s] + sig[s] * rng.normal();
            }
            let v = cross_ratio(&draw).abs();
            cr.push(v);
            if v <= obs_abs {
                le += 1;
            }
        }
        cr.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let q68 = cr[(ndraw as f64 * 0.68) as usize];
        let mut perm_le = 0usize;
        let mut best_other = f64::INFINITY;
        let mut perm_errs = Vec::new();
        for perm in &perms {
            let xp = [x[perm[0]], x[perm[1]], x[perm[2]], x[perm[3]]];
            let pr = xp[0] * xp[3] / xp[2];
            let err = (pr / xp[1] - 1.0).abs();
            perm_errs.push(err);
            if err <= obs_abs + 1e-12 {
                perm_le += 1;
            }
            if (err - obs_abs).abs() > 1e-6 && err < best_other {
                best_other = err;
            }
        }
        perm_errs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        println!(
            "cross,{tag},mismatch,{:.9},sigma_rel,{:.9},z,{:.5},mc_p,{:.5},mc_le,{le},mc_68,{:.6},perm_le,{perm_le},perm_best_other,{:.9}",
            cross, rel, z, le as f64 / ndraw as f64, q68, best_other
        );
    }

    // (G) discriminating power
    for (tag, x, sig) in [("shape", &lev_r, &sig_r), ("phase", &d, &sig_d)] {
        let rel = ((sig[0] / x[0]).powi(2)
            + (sig[1] / x[1]).powi(2)
            + (sig[2] / x[2]).powi(2)
            + (sig[3] / x[3]).powi(2))
        .sqrt();
        let obs_abs = cross_ratio(x).abs();
        let target = obs_abs / 3.0;
        println!(
            "power,{tag},cross_target_3sigma,{:.9},factor,{:.5}",
            target,
            rel / target
        );
    }
    println!(
        "power,phase_ceiling,target_combined_sigma,{:.6e},current_pred_sigma,{:.6e},pred_factor,{:.5},current_osc_sigma,{:.6e},osc_factor,{:.5}",
        excess / 3.0,
        sig_pred,
        sig_pred / (excess / 3.0),
        sig_ceil,
        sig_ceil / (excess / 3.0)
    );
    println!(
        "power,R,pole_abs_rel,{:.6},z,{:.5},mz_phase_abs_rel,{:.6},z,{:.5},mz_both_abs_rel,{:.6},z,{:.5}",
        (r_pred_pole / r_obs - 1.0).abs(),
        z_r_pole,
        (r_pred_mzphase / r_obs - 1.0).abs(),
        z_r_mzphase,
        (r_pred_mzboth / r_obs - 1.0).abs(),
        z_r_mzboth
    );

    // (H) informational closed-form deviations of the weighted constants
    let alpha = 1.0 / (2.0 * SQRT_2);
    let cand: [(&str, f64, f64); 5] = [
        ("alpha_vs_1_over_2sqrt2", p_shape_w[1], alpha),
        ("kappa_vs_alpha_over_5", p_shape_w[2], alpha / 5.0),
        ("abs_a_vs_6_over_sqrt5", p_phase_w[1].abs(), 6.0 / 5.0_f64.sqrt()),
        ("abs_b_vs_0p88_alpha", p_phase_w[2].abs(), 0.88 * alpha),
        ("delta0_vs_sqrt2m1_over_3", p_phase_w[0], (SQRT_2 - 1.0) / 3.0),
    ];
    for (name, val, target) in cand {
        println!(
            "closed,{name},value,{:.9},candidate,{:.9},rel_dev,{:.6}",
            val,
            target,
            val / target - 1.0
        );
    }
    let alpha_u = 1.0 / (2.0 * SQRT_2);
    let kappa_u = alpha_u / 5.0;
    // one-scale shape model: only r0 free (fit to all four shapes, weighted)
    let f0_one = fit_weighted_fixed(&lev_r, &sig_r, alpha_u, kappa_u);
    let (chi2_one, z_one) = chi2_and_z_fixed(&lev_r, &sig_r, f0_one, alpha_u, kappa_u);
    println!(
        "closed,one_scale_shape,f0,{:.8},alpha,{:.9},kappa,{:.9},chi2,{:.4},z_leptons,{:.3},z_neutrinos,{:.3},z_up,{:.3},z_down,{:.3}",
        f0_one, alpha_u, kappa_u, chi2_one, z_one[0], z_one[1], z_one[2], z_one[3]
    );

    // (I) alternative neutrino completions
    let r_slot = (5.0_f64 / 12.0).sqrt();
    let q_slot = 11.0 / 18.0;
    let q_nu0 = q_from_r(lev_r[1]);
    let q_pred = q_from_r(r_nu_pred);
    println!(
        "alt,shape_rule_slot,r,{:.6},rel_vs_obs,{:.6},Q,{:.6},Q_rel_vs_obs,{:.6},doublet_Q,{:.6},doublet_Q_rel_m1zero,{:.6}",
        r_slot,
        r_slot / lev_r[1] - 1.0,
        q_slot,
        q_slot / q_nu0 - 1.0,
        q_pred,
        q_pred / q_nu0 - 1.0
    );
    println!(
        "alt,phase_rule_n0,delta,{:.9},rel_vs_obs,{:.6},doublet_pole_rel,{:.6},doublet_mz_rel,{:.6}",
        1.0 / 3.0,
        (1.0 / 3.0) / d[1] - 1.0,
        d_nu_pred / d[1] - 1.0,
        d_nu_pred_mz / d[1] - 1.0
    );
}

fn nu_obs_m1_dm31_scale(scale: f64) -> (f64, f64) {
    let ms = [0.0, DM21.sqrt(), (DM31 * scale).sqrt()];
    koide_r_delta(ms)
}

fn fit_weighted_fixed(x: &[f64; 4], sig: &[f64; 4], a: f64, b: f64) -> f64 {
    let mut num = 0.0;
    let mut den = 0.0;
    for s in 0..4 {
        let f = (1.0 + a * YVAL[s]) * (1.0 + b * TAU[s]);
        num += x[s] * f / (sig[s] * sig[s]);
        den += f * f / (sig[s] * sig[s]);
    }
    num / den
}

fn chi2_and_z_fixed(x: &[f64; 4], sig: &[f64; 4], f0: f64, a: f64, b: f64) -> (f64, [f64; 4]) {
    let mut chi2 = 0.0;
    let mut z = [0.0; 4];
    for s in 0..4 {
        let pred = f0 * (1.0 + a * YVAL[s]) * (1.0 + b * TAU[s]);
        z[s] = (pred - x[s]) / sig[s];
        chi2 += z[s] * z[s];
    }
    (chi2, z)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn audit_bands_are_reproduced() {
        let r = [0.707104_f64, 0.615259, 0.911786, 0.788732];
        let (re, de) = koide_r_delta([0.00051099895, 0.1056583755, 1.776932]);
        assert!((re - 0.707104564).abs() < 1e-6, "r_e {re}");
        assert!((de - 0.222224623).abs() < 1e-7, "delta_e {de}");
        let (re_mz, de_mz) = koide_r_delta([0.00048307, 0.101766, 1.72856]);
        assert!((re_mz - 0.708333249).abs() < 1e-6, "r_e MZ {re_mz}");
        assert!((de_mz - 0.221129392).abs() < 1e-7, "delta_e MZ {de_mz}");

        let lev_r = [re, r[1], r[2], r[3]];
        let d = [de, 0.422616077, 0.051826346, 0.100017486];
        let mut sig_r = [0.0; 4];
        sig_r[0] = SIG_RHO2_E / (4.0 * lev_r[0]);
        sig_r[2] = SIG_RHO2_U / (4.0 * lev_r[2]);
        sig_r[3] = SIG_RHO2_D / (4.0 * lev_r[3]);
        let (r_nu0, d_nu0) = nu_obs_m1(0.0);
        let (r_hi, d_hi) = nu_obs_m1_dm31_scale(1.0 + 1e-3);
        let (r_lo, d_lo) = nu_obs_m1_dm31_scale(1.0 - 1e-3);
        let dlnr = (r_hi / r_lo).ln() / 2e-3;
        let dlnd = (d_hi / d_lo).ln() / 2e-3;
        assert!((dlnr - 0.0849457).abs() < 0.003, "dlnr {dlnr}");
        assert!((dlnd + 0.2787095).abs() < 0.003, "dlnd {dlnd}");
        let sig_rel = (SIG_DM21_REL.powi(2) + SIG_DM31_REL.powi(2)).sqrt();
        sig_r[1] = r_nu0 * dlnr.abs() * sig_rel;
        let sig_d = [SIG_DEL_E, d_nu0 * dlnd.abs() * sig_rel, SIG_DEL_U, SIG_DEL_D];
        assert!(sig_r[1] > 1.5e-3 && sig_r[1] < 1.7e-3, "sig_r_nu {}", sig_r[1]);
        assert!(sig_d[1] > 3.4e-3 && sig_d[1] < 3.8e-3, "sig_d_nu {}", sig_d[1]);

        let ps = fit_weighted(&lev_r, &sig_r, &[0, 1, 2, 3], [0.80, 0.35, 0.07]);
        let pp = fit_weighted(&d, &sig_d, &[0, 1, 2, 3], [0.137, -2.7, -0.31]);
        let (chi_s, zs) = chi2_and_z(&lev_r, &sig_r, &ps);
        let (chi_p, zp) = chi2_and_z(&d, &sig_d, &pp);
        assert!((chi_p - 0.1007).abs() < 0.05, "chi_p {chi_p}");
        assert!((pp[1] + 2.70618).abs() < 0.01, "a_p {}", pp[1]);
        assert!((pp[2] + 0.31098).abs() < 0.002, "b_p {}", pp[2]);
        assert!(zp.iter().all(|v| v.abs() < 0.5));
        assert!((chi_s - 0.807).abs() < 0.3, "chi_s {chi_s}");
        assert!(ps[0] > 0.795 && ps[0] < 0.815);
        assert!(zs.iter().all(|v| v.abs() < 1.0));
        let cs = param_cov(&lev_r, &sig_r, &[0, 1, 2, 3], &ps);
        let cp = param_cov(&d, &sig_d, &[0, 1, 2, 3], &pp);
        assert!((cs[1][1].sqrt() - 0.00081270).abs() < 3e-6, "sig_a_s {:?}", cs[1][1].sqrt());
        assert!((cs[2][2].sqrt() - 0.00118024).abs() < 3e-6, "sig_b_s {:?}", cs[2][2].sqrt());
        assert!((cp[1][1].sqrt() - 0.01370841).abs() < 3e-5, "sig_a_p {:?}", cp[1][1].sqrt());
        assert!((cp[2][2].sqrt() - 0.00378278).abs() < 3e-5, "sig_b_p {:?}", cp[2][2].sqrt());

        let pu = unweighted_rank1(&d);
        assert!((pu[1] + 2.684527).abs() < 1e-4, "unweighted a {}", pu[1]);
        let (_, zpu) = chi2_and_z(&d, &sig_d, &pu);
        assert!(zpu[0] < -14.0, "lepton z {}", zpu[0]);

        let qs = fit_weighted(&lev_r, &sig_r, &[0, 2, 3], [0.80, 0.35, 0.07]);
        let qp = fit_weighted(&d, &sig_d, &[0, 2, 3], [0.137, -2.7, -0.31]);
        let rnp = model(&qs, 1);
        let dnp = model(&qp, 1);
        assert!((rnp - 0.611673739).abs() < 1e-5, "r_nu pred {rnp}");
        assert!((dnp - 0.428861956).abs() < 1e-6, "d_nu pred {dnp}");
        assert!((cross_ratio(&lev_r) + 0.005827238).abs() < 1e-6);
        assert!((cross_ratio(&d) - 0.014779085).abs() < 1e-8);

        let rp = r_from_r_phase(rnp, dnp);
        assert!((rp - 32.574957).abs() < 2e-4, "R pole {rp}");
        let (rp_mz, dp_mz) = {
            let m1 = [0.00048307_f64, 0.101766, 1.72856];
            let (re_mz2, _) = koide_r_delta(m1);
            let qmz = fit_weighted(&[re_mz2, r[1], r[2], r[3]], &sig_r, &[0, 2, 3], [0.80, 0.35, 0.07]);
            let qpmz = fit_weighted(&[de_mz, d[1], d[2], d[3]], &sig_d, &[0, 2, 3], [0.137, -2.7, -0.31]);
            (model(&qmz, 1), model(&qpmz, 1))
        };
        let r_mz_phase = r_from_r_phase(rnp, dp_mz);
        assert!((r_mz_phase - 33.023919).abs() < 2e-4, "R MZ phase {r_mz_phase}");
        let r_mz_both = r_from_r_phase(rp_mz, dp_mz);
        assert!((r_mz_both - 33.176019).abs() < 2e-4, "R MZ both {r_mz_both}");
        assert!((r_nu0 - 0.615294487).abs() < 1e-6);
        assert!((d_nu0 - 0.425033247).abs() < 1e-6);
    }
}
