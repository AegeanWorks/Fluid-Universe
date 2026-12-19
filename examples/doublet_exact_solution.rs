//! Exact solve and neutrino-shape prediction of the DH-3 doublet law (route 2).
//!
//! The doublet law r = r0 (1 + alpha Y)(1 + kappa tau) has three free shape
//! parameters and four sector shapes (e, nu, u, d); ADR-368 audited it at the
//! fixed neutrino input r_nu = 0.615259 (rms 0.00107034). This example:
//!
//!  * solves the three charged-fermion shapes exactly for (r0, alpha, kappa)
//!    and reports the model's prediction r_nu* (model B);
//!  * fits the nested hypotheses to all four shapes by Gauss-Newton:
//!      A: (r0, alpha, kappa) free with r_nu = 0.615259 observed
//!      C: alpha = 1/(2 sqrt 2) fixed, (r0, kappa) free
//!      D: alpha = 1/(2 sqrt 2), kappa = alpha/5 fixed, r0 free
//!      E: kappa = alpha/5, (r0, alpha) free
//!    and computes the F-test of E against A (one degree of freedom);
//!  * converts r_nu* to Q_nu* = 1/3 + 2 r_nu*^2 / 3 and, for normal ordering
//!    with two recorded Delta m^2 sets, solves Q_nu(m1) = Q_nu* for the
//!    lightest neutrino mass m1, the sum m_nu, and the m1 at which the fit
//!    rms reaches 0.002;
//!  * checks inverted ordering (m3 = 0).
//!
//! Usage: doublet_exact_solution [results/h1_charge_fit.csv]

use std::f64::consts::SQRT_2;

#[derive(Clone, Copy)]
struct Sector {
    name: &'static str,
    y: f64,
    tau: f64,
    r: f64,
}

const DM21_A: f64 = 7.42e-5;
const DM31_A: f64 = 2.517e-3;
const DM21_B: f64 = 7.41e-5;
const DM31_B: f64 = 2.507e-3;

fn read_sectors(path: &str) -> Vec<Sector> {
    let text = std::fs::read_to_string(path).expect("read h1_charge_fit.csv");
    let mut sectors: Vec<Sector> = Vec::new();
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
        // The CSV's doubled-hypercharge column is rounded to three decimals
        // ("0.333"); use the exact conventional SM value and check the file.
        let y_file: f64 = f[1].parse().expect("Y");
        let y = match name {
            "leptons" | "neutrinos" => -0.5,
            _ => 1.0 / 6.0,
        };
        assert!((2.0 * y - y_file).abs() < 5e-4, "CSV hypercharge mismatch");
        let r: f64 = f[3].parse().expect("r_required");
        let tau = if name == "leptons" || name == "up" { 1.0 } else { -1.0 };
        sectors.push(Sector { name, y, tau, r });
    }
    assert_eq!(sectors.len(), 4, "expected four sectors");
    sectors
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

fn gauss_newton<F: Fn(&[f64]) -> Vec<f64>>(start: &[f64], f: &F) -> (Vec<f64>, f64, f64, Vec<f64>) {
    let n = start.len();
    let mut par = start.to_vec();
    for _ in 0..300 {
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
    (par, rms, max, r)
}

fn q_from_r(r: f64) -> f64 {
    1.0 / 3.0 + 2.0 * r * r / 3.0
}
fn r_from_q(q: f64) -> f64 {
    (1.5 * (q - 1.0 / 3.0)).sqrt()
}

/// Q_nu for normal ordering given the lightest mass m1 (eV).
fn q_normal(m1: f64, dm21: f64, dm31: f64) -> (f64, [f64; 3]) {
    let m2 = (m1 * m1 + dm21).sqrt();
    let m3 = (m1 * m1 + dm31).sqrt();
    let m = [m1, m2, m3];
    let sum: f64 = m.iter().sum();
    let roots: f64 = m.iter().map(|v| v.sqrt()).sum();
    (sum / (roots * roots), m)
}

fn bisect(mut lo: f64, mut hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let flo = f(lo);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid == lo || mid == hi {
            break;
        }
        let fm = f(mid);
        if (fm > 0.0) == (flo > 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn main() {
    let path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "results/h1_charge_fit.csv".to_string());
    let sectors = read_sectors(&path);
    let get = |name: &str| *sectors.iter().find(|s| s.name == name).expect("sector");
    let (l, nu, u, d) = (get("leptons"), get("neutrinos"), get("up"), get("down"));
    let a0 = 1.0 / (2.0 * SQRT_2);
    let k0 = a0 / 5.0;
    let pred = |r0: f64, alpha: f64, kappa: f64, s: &Sector| r0 * (1.0 + alpha * s.y) * (1.0 + kappa * s.tau);
    let all_resid = |r0: f64, alpha: f64, kappa: f64, r_nu: f64| -> Vec<f64> {
        let mut rv = Vec::new();
        for s in &sectors {
            let target = if s.name == "neutrinos" { r_nu } else { s.r };
            rv.push(pred(r0, alpha, kappa, s) - target);
        }
        rv
    };

    // ---- model A: free (r0, alpha, kappa), r_nu observed ----
    let r_nu_obs = nu.r;
    let (pa, rms_a, max_a, _) = gauss_newton(&[0.803, 0.3535, 0.0713], &|p| {
        all_resid(p[0], p[1], p[2], r_nu_obs)
    });
    // ---- model B: charged fermions solved exactly ----
    let ratio = l.r / u.r;
    let alpha_b = (1.0 - ratio) / (0.5 + ratio / 6.0);
    let kappa_b = (1.0 - d.r / u.r) / (1.0 + d.r / u.r);
    let r0_b = u.r / ((1.0 + alpha_b / 6.0) * (1.0 + kappa_b));
    let r_nu_star = r0_b * (1.0 - alpha_b / 2.0) * (1.0 - kappa_b);
    let exact_resid = [
        pred(r0_b, alpha_b, kappa_b, &l) - l.r,
        pred(r0_b, alpha_b, kappa_b, &nu) - r_nu_obs,
        pred(r0_b, alpha_b, kappa_b, &u) - u.r,
        pred(r0_b, alpha_b, kappa_b, &d) - d.r,
    ];
    // ---- model C: alpha fixed, (r0, kappa) free, all four shapes ----
    let (pc, rms_c, max_c, _) = gauss_newton(&[0.803, 0.071], &|p| {
        all_resid(p[0], a0, p[1], r_nu_obs)
    });
    // ---- model D: alpha and kappa = alpha/5 fixed, r0 free ----
    let (pd, rms_d, max_d, _) = gauss_newton(&[0.803], &|p| {
        all_resid(p[0], a0, k0, r_nu_obs)
    });
    // ---- model E: kappa = alpha/5, (r0, alpha) free ----
    let (pe, rms_e, max_e, _) = gauss_newton(&[0.803, 0.354], &|p| {
        all_resid(p[0], p[1], p[1] / 5.0, r_nu_obs)
    });
    let sse_a: f64 = all_resid(pa[0], pa[1], pa[2], r_nu_obs).iter().map(|v| v * v).sum();
    let sse_e: f64 = all_resid(pe[0], pe[1], pe[1] / 5.0, r_nu_obs).iter().map(|v| v * v).sum();
    let f_stat = ((sse_e - sse_a) / 1.0) / (sse_a / (4.0 - 3.0));
    // F(1,1) survival probability: 1 - (2/pi) atan(sqrt(F)).
    let p_value = 1.0 - (2.0 / std::f64::consts::PI) * f_stat.sqrt().atan();

    // ---- neutrino conversion of r_nu* ----
    let q_star = q_from_r(r_nu_star);
    let m1_star = |dm21: f64, dm31: f64| -> f64 {
        bisect(0.0, 1e-4, |m1| q_normal(m1, dm21, dm31).0 - q_star)
    };
    let (m1_a, masses_a) = {
        let m1 = m1_star(DM21_A, DM31_A);
        (m1, q_normal(m1, DM21_A, DM31_A).1)
    };
    let (m1_b, masses_b) = {
        let m1 = m1_star(DM21_B, DM31_B);
        (m1, q_normal(m1, DM21_B, DM31_B).1)
    };
    let q0_a = q_normal(0.0, DM21_A, DM31_A).0;
    let q0_b = q_normal(0.0, DM21_B, DM31_B).0;
    let sum_a: f64 = masses_a.iter().sum();
    let sum_b: f64 = masses_b.iter().sum();
    // rms of model A when the neutrino input is r_nu(m1) at fixed Delta m^2 set A
    let rms_at_m1 = |m1: f64| -> f64 {
        let rn = r_from_q(q_normal(m1, DM21_A, DM31_A).0);
        let (_, rms, _, _) = gauss_newton(&pa, &|p| all_resid(p[0], p[1], p[2], rn));
        rms
    };
    let m1_bound = bisect(1e-9, 1e-4, |m1| rms_at_m1(m1) - 0.002);
    let q_bound = q_normal(m1_bound, DM21_A, DM31_A).0;
    let r_bound = r_from_q(q_bound);

    // ---- inverted ordering (m3 = 0) ----
    let m1i = DM31_A.sqrt();
    let m2i = (DM31_A - DM21_A).sqrt();
    let mi = [m1i, m2i, 0.0];
    let qi = mi.iter().sum::<f64>() / mi.iter().map(|v| v.sqrt()).sum::<f64>().powi(2);
    let ri = r_from_q(qi);
    let (pi, rms_i, _, _) = gauss_newton(&pa, &|p| all_resid(p[0], p[1], p[2], ri));

    println!("# DH-3 doublet law: exact solve, nested fits and neutrino-shape prediction (route 2)");
    println!("# Data: {path}; r = [e {:.6}, nu {:.6}, u {:.6}, d {:.6}] (Y conventional, tau +1 e/u, -1 nu/d).", l.r, nu.r, u.r, d.r);
    println!("# A: (r0,alpha,kappa) free, r_nu observed; B: charged fermions solved exactly (r_nu predicted);");
    println!("# C: alpha=1/(2 sqrt 2) fixed, (r0,kappa) free; D: alpha and kappa=alpha/5 fixed, r0 free;");
    println!("# E: kappa=alpha/5, (r0,alpha) free; all fits against all four shapes with r_nu = 0.615259.");
    println!("# columns: kind,name,x1,x2,x3,x4,x5,x6");

    for (name, r0, alpha, kappa, rms, max) in [
        ("A_free3", pa[0], pa[1], pa[2], rms_a, max_a),
        ("B_charged_exact", r0_b, alpha_b, kappa_b, 0.0, 0.0),
        ("C_alpha_fixed", pc[0], a0, pc[1], rms_c, max_c),
        ("D_one_scale", pd[0], a0, k0, rms_d, max_d),
        ("E_kappa_eq_alpha_over_5", pe[0], pe[1], pe[1] / 5.0, rms_e, max_e),
    ] {
        println!("fit,{name},{r0:.10},{alpha:.10},{kappa:.10},{rms:.10},{max:.10},alpha_rel_dev_pct={:+.5}", 100.0 * (alpha / a0 - 1.0));
    }
    println!(
        "derived,B_charged_exact,alpha_vs_hyp_pct,{:+.5},kappa_over_alpha,{:.8},kappa_over_alpha_vs_1_over_5_pct,{:+.5},rnu_pred,{:.10},resid_vs_obs,{:+.8}",
        100.0 * (alpha_b / a0 - 1.0),
        kappa_b / alpha_b,
        100.0 * ((kappa_b / alpha_b) / 0.2 - 1.0),
        r_nu_star,
        r_nu_star - r_nu_obs
    );
    println!("exact_check,B,residual_max,{:.3e},residual_values,{:.3e},{:.3e},{:.3e},{:.3e}", exact_resid.iter().map(|v| v.abs()).fold(0.0_f64, f64::max), exact_resid[0], exact_resid[1], exact_resid[2], exact_resid[3]);
    println!("derived,A_free3,kappa_over_alpha,{:.8},vs_1_over_5_pct,{:+.5},rnu_pred,{:.10}", pa[2] / pa[1], 100.0 * ((pa[2] / pa[1]) / 0.2 - 1.0), pred(pa[0], pa[1], pa[2], &nu));
    println!("derived,C_alpha_fixed,kappa_over_alpha,{:.8},vs_1_over_5_pct,{:+.5},rnu_pred,{:.10}", pc[1] / a0, 100.0 * ((pc[1] / a0) / 0.2 - 1.0), pred(pc[0], a0, pc[1], &nu));
    println!(
        "ftest,A_vs_E,F,{f_stat:.8},p_value,{p_value:.8},sse_A,{sse_a:.8e},sse_E,{sse_e:.8e},sse_ratio,{:.6}",
        sse_e / sse_a
    );
    println!("nu,Q_star,{q_star:.10},r_nu_star,{r_nu_star:.10},q_of_r,{:.10}", q_from_r(r_nu_star));
    println!(
        "nu,normal_A,Q0,{q0_a:.10},m1_star_eV,{m1_a:.8e},sum_eV,{sum_a:.8},m1_bound_rms002_eV,{m1_bound:.8e},q_at_bound,{q_bound:.8},r_at_bound,{r_bound:.8}"
    );
    println!(
        "nu,normal_B,Q0,{q0_b:.10},m1_star_eV,{m1_b:.8e},sum_eV,{sum_b:.8},masses_m2_eV,{:.8e},masses_m3_eV,{:.8e}",
        masses_b[1], masses_b[2]
    );
    println!(
        "nu,normal_A_masses,m1_eV,{:.8e},m2_eV,{:.8e},m3_eV,{:.8e},sum_meV,{:.6}",
        masses_a[0], masses_a[1], masses_a[2], sum_a * 1e3
    );
    println!(
        "nu,inverted,Q,{qi:.10},r,{ri:.10},rms_fit,{rms_i:.8},r0,{:.8},alpha,{:.8},kappa,{:.8},kappa_over_alpha,{:.8},rms_ratio_to_A,{:.4}",
        pi[0], pi[1], pi[2], pi[2] / pi[1], rms_i / rms_a
    );
    println!("nu,rms_vs_m1,m1_0,{:.8e},rms_0,{:.8},m1_1e-6eV,{:.8e},rms_1e-6eV,{:.8},m1_1e-5eV,{:.8e},rms_1e-5eV,{:.8}", 0.0, rms_at_m1(0.0), 1e-6, rms_at_m1(1e-6), 1e-5, rms_at_m1(1e-5));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_solve_reproduces_four_shapes() {
        let sectors = read_sectors("results/h1_charge_fit.csv");
        let get = |name: &str| *sectors.iter().find(|s| s.name == name).unwrap();
        let (l, u, d, nu) = (get("leptons"), get("up"), get("down"), get("neutrinos"));
        let ratio = l.r / u.r;
        let alpha = (1.0 - ratio) / (0.5 + ratio / 6.0);
        let kappa = (1.0 - d.r / u.r) / (1.0 + d.r / u.r);
        let r0 = u.r / ((1.0 + alpha / 6.0) * (1.0 + kappa));
        for s in [&l, &u, &d] {
            let pred = r0 * (1.0 + alpha * s.y) * (1.0 + kappa * s.tau);
            assert!((pred - s.r).abs() < 1e-12);
        }
        let rnu = r0 * (1.0 - alpha / 2.0) * (1.0 - kappa);
        assert!((rnu - 0.6116737394).abs() < 1e-8);
        assert!((nu.r - 0.615259).abs() < 1e-9);
        // normal-ordering Q is monotone decreasing in m1 over [0, 0.1 eV]
        let q0 = q_normal(0.0, DM21_A, DM31_A).0;
        let q1 = q_normal(0.01, DM21_A, DM31_A).0;
        assert!(q0 > q1);
        // round-trip r <-> Q
        assert!((q_from_r(r_from_q(0.582763176)) - 0.582763176).abs() < 1e-12);
        assert!((DM31_A - DM21_A) > 0.0);
    }
}
