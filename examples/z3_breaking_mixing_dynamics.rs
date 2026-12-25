//! Dynamical Z3-breaking spurion test for CKM mixing (route 2 follow-up, ADR-399).
//!
//! A Hermitian 3x3 spurion Phi with the Z3-invariant potential
//!   V(Phi) = -(1/2) Tr Phi^2 + (1/4) (Tr Phi^2)^2 + (c/3) Tr Phi^3 + g |Tr(Phi P)|^2
//! where P is the cyclic shift P_{i,i+1}=1 (mod 3). Phi is relaxed by gradient
//! descent (step 0.02 on the 9 Hermitian coordinates, off-diagonal gradient
//! entries doubled, stop at max|grad| < 1e-10 or 20000 iterations) from 8
//! deterministic starts per (c,g) grid point. Distinct vacua are deduplicated
//! by sorted eigenvalues at 1e-5. Quark mass matrices are
//!   M_s = F diag(m_s) F^dag + y_s Phi (s = u,d)
//! and the two Yukawas are fitted per vacuum to |V_us|, |V_cb|, |V_ub|, |J|
//! by multi-start Levenberg-Marquardt on (log y_u, log y_d).
//!
//! The 616 starts in `examples/z3_mixing_starts.txt` are the recorded
//! deterministic stream of the pre-registered prototype
//! (numpy default_rng(7).normal(size=9)*0.8, c outer, g inner, 8 per cell).
//! Using the recorded stream makes the Rust run reproduce the prototype
//! vacua exactly instead of drawing a different sample of the c=0 flat
//! manifold.
//!
//! Usage: z3_breaking_mixing_dynamics (stdout is results/z3_breaking_mixing_dynamics.csv)

type C = (f64, f64);
type Mat = [[C; 3]; 3];

const VUS: f64 = 0.2243;
const VCB: f64 = 0.0422;
const VUB: f64 = 0.00394;
const J_OBS: f64 = 3.08e-5;
const M_U: [f64; 3] = [0.00123, 0.620, 168.26];
const M_D: [f64; 3] = [0.00267, 0.05316, 2.839];

const C_GRID: [f64; 11] = [-1.5, -1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.5];
const G_GRID: [f64; 7] = [-1.5, -0.75, -0.25, 0.0, 0.25, 0.75, 1.5];
const START_GRID: [f64; 5] = [0.01, 0.1, 1.0, 10.0, 100.0];
const D_START_GRID: [f64; 5] = [0.003, 0.03, 0.3, 3.0, 30.0];

fn add(a: C, b: C) -> C {
    (a.0 + b.0, a.1 + b.1)
}
fn sub(a: C, b: C) -> C {
    (a.0 - b.0, a.1 - b.1)
}
fn mul(a: C, b: C) -> C {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn conj(a: C) -> C {
    (a.0, -a.1)
}
fn scale_c(a: C, s: f64) -> C {
    (a.0 * s, a.1 * s)
}
fn zero() -> Mat {
    [[(0.0, 0.0); 3]; 3]
}
fn identity() -> Mat {
    let mut m = zero();
    for i in 0..3 {
        m[i][i] = (1.0, 0.0);
    }
    m
}
fn mat_mul(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            let mut s = (0.0, 0.0);
            for k in 0..3 {
                s = add(s, mul(a[i][k], b[k][j]));
            }
            out[i][j] = s;
        }
    }
    out
}
fn dag(a: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = conj(a[j][i]);
        }
    }
    out
}
fn transpose(a: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = a[j][i];
        }
    }
    out
}
fn mat_add(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = add(a[i][j], b[i][j]);
        }
    }
    out
}
fn mat_scale(a: &Mat, s: f64) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = scale_c(a[i][j], s);
        }
    }
    out
}
fn trace(a: &Mat) -> C {
    add(add(a[0][0], a[1][1]), a[2][2])
}
fn norm2(a: &Mat) -> f64 {
    let mut s = 0.0;
    for row in a {
        for v in row {
            s += v.0 * v.0 + v.1 * v.1;
        }
    }
    s
}

/// Cyclic shift P_{i,i+1} = 1 (mod 3).
fn shift_p() -> Mat {
    let mut p = zero();
    for i in 0..3 {
        p[i][(i + 1) % 3] = (1.0, 0.0);
    }
    p
}

fn unpack(p: &[f64; 9]) -> Mat {
    let mut m = zero();
    m[0][0] = (p[0], 0.0);
    m[1][1] = (p[1], 0.0);
    m[2][2] = (p[2], 0.0);
    m[0][1] = (p[3], p[4]);
    m[1][0] = (p[3], -p[4]);
    m[0][2] = (p[5], p[6]);
    m[2][0] = (p[5], -p[6]);
    m[1][2] = (p[7], p[8]);
    m[2][1] = (p[7], -p[8]);
    m
}

fn pack(m: &Mat) -> [f64; 9] {
    [
        m[0][0].0, m[1][1].0, m[2][2].0, m[0][1].0, m[0][1].1, m[0][2].0, m[0][2].1,
        m[1][2].0, m[1][2].1,
    ]
}

fn potential(m: &Mat, c: f64, g: f64) -> f64 {
    let m2 = mat_mul(m, m);
    let tr2 = trace(&m2).0;
    let tr3 = trace(&mat_mul(&m2, m)).0;
    let tp = trace(&mat_mul(m, &shift_p()));
    let tp2 = tp.0 * tp.0 + tp.1 * tp.1;
    0.5 * (-1.0) * tr2 + 0.25 * tr2 * tr2 + (c / 3.0) * tr3 + g * tp2
}

/// Gradient in the 9 Hermitian coordinates: G = -M + c M^2 + Tr(M^2) M
/// + g (conj(Tr(M P)) P + Tr(M P) P^T), Hermitised, packed, off-diagonal
/// entries doubled (the prototype convention).
fn gradient(p: &[f64; 9], c: f64, g: f64) -> [f64; 9] {
    let m = unpack(p);
    let m2 = mat_mul(&m, &m);
    let tr2 = trace(&m2).0;
    let mut gmat = mat_add(
        &mat_add(&mat_scale(&m, -1.0), &mat_scale(&m2, c)),
        &mat_scale(&m, tr2),
    );
    let pmat = shift_p();
    let pt = transpose(&pmat);
    let tp = trace(&mat_mul(&m, &pmat));
    let ctp = conj(tp);
    let mut term = zero();
    for i in 0..3 {
        for j in 0..3 {
            term[i][j] = add(mul(ctp, pmat[i][j]), mul(tp, pt[i][j]));
        }
    }
    gmat = mat_add(&gmat, &mat_scale(&term, g));
    let herm = mat_scale(&mat_add(&gmat, &dag(&gmat)), 0.5);
    let mut gp = pack(&herm);
    gp[3] *= 2.0;
    gp[4] *= 2.0;
    gp[5] *= 2.0;
    gp[6] *= 2.0;
    gp[7] *= 2.0;
    gp[8] *= 2.0;
    gp
}

fn relax(p0: &[f64; 9], c: f64, g: f64) -> [f64; 9] {
    let mut p = *p0;
    for _ in 0..20000 {
        let gr = gradient(&p, c, g);
        let max_g = gr.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
        if max_g < 1e-10 {
            break;
        }
        for i in 0..9 {
            p[i] -= 0.02 * gr[i];
        }
    }
    p
}

/// Hermitian 3x3 Jacobi diagonalisation; returns eigenvalues ascending and a
/// unitary V with m = V diag(ev) V^dag (eigenvectors as columns of V).
fn hermitian_eig(m: &Mat) -> ([f64; 3], Mat) {
    let mut a = *m;
    let mut v = identity();
    for _sweep in 0..60 {
        let mut max_off = 0.0_f64;
        for &(p, q) in &[(0usize, 1usize), (0, 2), (1, 2)] {
            let z = a[p][q];
            let r = (z.0 * z.0 + z.1 * z.1).sqrt();
            if r < 1e-15 {
                continue;
            }
            max_off = max_off.max(r);
            let theta = z.1.atan2(z.0);
            let tau = (a[q][q].0 - a[p][p].0) / (2.0 * r);
            let t = if tau >= 0.0 {
                1.0 / (tau + (1.0 + tau * tau).sqrt())
            } else {
                -1.0 / (-tau + (1.0 + tau * tau).sqrt())
            };
            let c = 1.0 / (1.0 + t * t).sqrt();
            let s = t * c;
            let half = 0.5 * theta;
            let ehp = (half.cos(), half.sin());
            let ehm = (half.cos(), -half.sin());
            let mut w = identity();
            w[p][p] = scale_c(ehp, c);
            w[p][q] = scale_c(ehp, s);
            w[q][p] = scale_c(ehm, -s);
            w[q][q] = scale_c(ehm, c);
            a = mat_mul(&mat_mul(&dag(&w), &a), &w);
            v = mat_mul(&v, &w);
        }
        if max_off < 1e-14 {
            break;
        }
    }
    let mut ev = [a[0][0].0, a[1][1].0, a[2][2].0];
    let mut cols: [usize; 3] = [0, 1, 2];
    // Sort eigenvalues ascending, permuting eigenvector columns in step.
    for i in 0..3 {
        for j in (i + 1)..3 {
            if ev[cols[j]] < ev[cols[i]] {
                cols.swap(i, j);
            }
        }
    }
    let sorted = [ev[cols[0]], ev[cols[1]], ev[cols[2]]];
    ev = sorted;
    let mut vs = zero();
    for i in 0..3 {
        for r in 0..3 {
            vs[r][i] = v[r][cols[i]];
        }
    }
    (ev, vs)
}

fn dft() -> Mat {
    let mut f = zero();
    let s = (3.0_f64).sqrt();
    for j in 0..3 {
        for k in 0..3 {
            let th = 2.0 * std::f64::consts::PI * (j * k) as f64 / 3.0;
            f[j][k] = (th.cos() / s, th.sin() / s);
        }
    }
    f
}

fn circulant(masses: &[f64; 3]) -> Mat {
    let f = dft();
    let mut d = zero();
    for i in 0..3 {
        d[i][i] = (masses[i], 0.0);
    }
    mat_mul(&mat_mul(&f, &d), &dag(&f))
}

fn ckm_metrics(mu: &Mat, md: &Mat) -> [f64; 4] {
    let (_wu, uu) = hermitian_eig(mu);
    let (_wd, ud) = hermitian_eig(md);
    let vm = mat_mul(&dag(&uu), &ud);
    let a = (vm[0][1].0 * vm[0][1].0 + vm[0][1].1 * vm[0][1].1).sqrt();
    let b = (vm[1][2].0 * vm[1][2].0 + vm[1][2].1 * vm[1][2].1).sqrt();
    let c2 = (vm[0][2].0 * vm[0][2].0 + vm[0][2].1 * vm[0][2].1).sqrt();
    let jp = mul(
        mul(vm[0][1], vm[1][2]),
        mul(conj(vm[0][2]), conj(vm[1][1])),
    )
    .1
    .abs();
    [a, b, c2, jp]
}

fn residuals(q: &[f64; 2], m: &Mat, cu: &Mat, cd: &Mat) -> [f64; 4] {
    let yu = q[0].exp();
    let yd = q[1].exp();
    let mu = mat_add(cu, &mat_scale(m, yu));
    let md = mat_add(cd, &mat_scale(m, yd));
    let [a, b, c2, j] = ckm_metrics(&mu, &md);
    [
        a / VUS - 1.0,
        b / VCB - 1.0,
        c2 / VUB - 1.0,
        0.5 * (j / J_OBS - 1.0),
    ]
}

#[derive(Clone, Copy, Debug)]
struct Fit {
    score: f64,
    yu: f64,
    yd: f64,
    res: [f64; 4],
}

fn cost_of(r: &[f64; 4]) -> f64 {
    r.iter().map(|v| v * v).sum()
}

/// Levenberg-Marquardt on (log y_u, log y_d) with a numerical Jacobian.
fn lm(q0: [f64; 2], m: &Mat, cu: &Mat, cd: &Mat) -> Fit {
    let mut q = q0;
    let mut r = residuals(&q, m, cu, cd);
    let mut cost = cost_of(&r);
    let mut lambda = 1e-3;
    for _ in 0..200 {
        let h = 1e-6;
        let rp0 = residuals(&[q[0] + h, q[1]], m, cu, cd);
        let rm0 = residuals(&[q[0] - h, q[1]], m, cu, cd);
        let rp1 = residuals(&[q[0], q[1] + h], m, cu, cd);
        let rm1 = residuals(&[q[0], q[1] - h], m, cu, cd);
        let mut jtj = [[0.0_f64; 2]; 2];
        let mut jtr = [0.0_f64; 2];
        for i in 0..4 {
            let j0 = (rp0[i] - rm0[i]) / (2.0 * h);
            let j1 = (rp1[i] - rm1[i]) / (2.0 * h);
            jtj[0][0] += j0 * j0;
            jtj[0][1] += j0 * j1;
            jtj[1][1] += j1 * j1;
            jtr[0] += j0 * r[i];
            jtr[1] += j1 * r[i];
        }
        jtj[1][0] = jtj[0][1];
        let mut accepted = false;
        let mut step_norm = 0.0;
        for _inner in 0..40 {
            let a00 = jtj[0][0] + lambda;
            let a11 = jtj[1][1] + lambda;
            let a01 = jtj[0][1];
            let det = a00 * a11 - a01 * a01;
            if det.abs() < 1e-30 {
                lambda *= 10.0;
                continue;
            }
            let d0 = -(a11 * jtr[0] - a01 * jtr[1]) / det;
            let d1 = -(-a01 * jtr[0] + a00 * jtr[1]) / det;
            let qn = [q[0] + d0, q[1] + d1];
            if !qn[0].is_finite() || !qn[1].is_finite() || qn[0].abs() > 60.0 || qn[1].abs() > 60.0
            {
                lambda *= 10.0;
                if lambda > 1e14 {
                    break;
                }
                continue;
            }
            let rn = residuals(&qn, m, cu, cd);
            let cn = cost_of(&rn);
            if cn.is_finite() && cn < cost {
                let improvement = cost - cn;
                q = qn;
                r = rn;
                cost = cn;
                lambda = (lambda * 0.3).max(1e-14);
                step_norm = (d0 * d0 + d1 * d1).sqrt();
                accepted = true;
                if improvement < 1e-16 * (1.0 + cost) && step_norm < 1e-10 {
                    return Fit {
                        score: cost,
                        yu: q[0].exp(),
                        yd: q[1].exp(),
                        res: r,
                    };
                }
                break;
            }
            lambda *= 10.0;
            if lambda > 1e14 {
                break;
            }
        }
        if !accepted || step_norm < 1e-14 {
            break;
        }
    }
    Fit {
        score: cost,
        yu: q[0].exp(),
        yd: q[1].exp(),
        res: r,
    }
}

fn best_fit(m: &Mat, cu: &Mat, cd: &Mat) -> Fit {
    let mut best: Option<Fit> = None;
    for &u0 in &START_GRID {
        for &d0 in &D_START_GRID {
            let f = lm([u0.ln(), d0.ln()], m, cu, cd);
            if best.as_ref().map_or(true, |b| f.score < b.score) {
                best = Some(f);
            }
        }
    }
    best.expect("fit")
}

#[derive(Clone, Debug)]
struct Vacuum {
    c: f64,
    g: f64,
    eig: [f64; 3],
    fit: Fit,
    comm: f64,
    all_neg: bool,
}

fn commutator_ratio(m: &Mat) -> f64 {
    let p = shift_p();
    let comm = sub_mat(&mat_mul(m, &p), &mat_mul(&p, m));
    (norm2(&comm) / norm2(m)).sqrt()
}

fn sub_mat(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = sub(a[i][j], b[i][j]);
        }
    }
    out
}

fn fmt5(v: f64) -> String {
    let r = (v * 1e5).round() / 1e5;
    let r = if r == 0.0 { 0.0 } else { r };
    format!("{r:.5}")
}

fn parse_starts() -> Vec<[f64; 9]> {
    let raw = include_str!("z3_mixing_starts.txt");
    let mut starts = Vec::new();
    for line in raw.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let vals: Vec<f64> = line
            .split_whitespace()
            .map(|s| s.parse::<f64>().expect("start entry"))
            .collect();
        assert_eq!(vals.len(), 9, "start row width");
        let mut row = [0.0_f64; 9];
        row.copy_from_slice(&vals);
        starts.push(row);
    }
    starts
}

fn run_scan() -> Vec<Vacuum> {
    let starts = parse_starts();
    assert_eq!(
        starts.len(),
        C_GRID.len() * G_GRID.len() * 8,
        "start count must be 616"
    );
    let cu = circulant(&M_U);
    let cd = circulant(&M_D);
    let mut vacua = Vec::new();
    let mut idx = 0usize;
    for &c in &C_GRID {
        for &g in &G_GRID {
            let mut seen: Vec<([String; 3], [f64; 9])> = Vec::new();
            for _s in 0..8 {
                let p0 = starts[idx];
                idx += 1;
                let p = relax(&p0, c, g);
                let m = unpack(&p);
                let (ev, _) = hermitian_eig(&m);
                let key = [fmt5(ev[0]), fmt5(ev[1]), fmt5(ev[2])];
                if !seen.iter().any(|(k, _)| *k == key) {
                    seen.push((key, p));
                }
            }
            for (_key, p) in seen {
                let m = unpack(&p);
                let (ev, _) = hermitian_eig(&m);
                let fit = best_fit(&m, &cu, &cd);
                let comm = commutator_ratio(&m);
                let all_neg = ev.iter().all(|&x| x < 0.0);
                vacua.push(Vacuum {
                    c,
                    g,
                    eig: ev,
                    fit,
                    comm,
                    all_neg,
                });
            }
        }
    }
    vacua
}

fn sorted_vacua() -> Vec<Vacuum> {
    let mut vacua = run_scan();
    vacua.sort_by(|a, b| a.fit.score.partial_cmp(&b.fit.score).unwrap_or(std::cmp::Ordering::Equal));
    vacua
}

fn cell_counts(vacua: &[Vacuum]) -> (usize, usize) {
    let mut lt05: Vec<(i64, i64)> = Vec::new();
    let mut lt015: Vec<(i64, i64)> = Vec::new();
    for v in vacua {
        let key = ((v.c * 100.0).round() as i64, (v.g * 100.0).round() as i64);
        if v.fit.score < 0.05 && !lt05.contains(&key) {
            lt05.push(key);
        }
        if v.fit.score < 0.15 && !lt015.contains(&key) {
            lt015.push(key);
        }
    }
    (lt05.len(), lt015.len())
}

fn main() {
    let vacua = sorted_vacua();
    let best = &vacua[0];
    let (lt05, lt015) = cell_counts(&vacua);
    let median = vacua[vacua.len() / 2].fit.score;
    println!("# Dynamical Z3-breaking spurion test for CKM mixing (ADR-399).");
    println!("{}", "# V(Phi) = -1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 + (c/3) Tr Phi^3 + g |Tr(Phi P)|^2, P_{i,i+1}=1 (mod 3).");
    println!("{}", "# grid c in [-1.5,-1,-0.75,-0.5,-0.25,0,0.25,0.5,0.75,1,1.5], g in [-1.5,-0.75,-0.25,0,0.25,0.75,1.5]; 8 starts per cell from examples/z3_mixing_starts.txt; dedup sorted eigenvalues at 1e-5.");
    println!("{}", "# M_s = F diag(m_s) F^dag + y_s Phi, F = exp(2 pi i j k / 3)/sqrt(3), m_u=[0.00123,0.620,168.26], m_d=[0.00267,0.05316,2.839] GeV.");
    println!("{}", "# observables |V_us|=0.2243, |V_cb|=0.0422, |V_ub|=0.00394, |J|=3.08e-5; score = sum of squared relative residuals (J weight 0.5); LM on (log y_u, log y_d) from 5x5 starts.");
    println!(
        "# summary: vacua={} best_score={:.7} best_c={:.2} best_g={:.2} best_eig=({:.6},{:.6},{:.6}) best_yu={:.6} best_yd={:.6} second_score={:.7} second_c={:.2} second_g={:.2} third_score={:.7} median={:.7} cells_lt_0_05={} cells_lt_0_15={} best_comm_ratio={:.6} best_all_neg={}",
        vacua.len(),
        best.fit.score,
        best.c,
        best.g,
        best.eig[0],
        best.eig[1],
        best.eig[2],
        best.fit.yu,
        best.fit.yd,
        vacua[1].fit.score,
        vacua[1].c,
        vacua[1].g,
        vacua[2].fit.score,
        median,
        lt05,
        lt015,
        best.comm,
        best.all_neg
    );
    println!("rank,c,g,eig1,eig2,eig3,score,yu,yd,res_us,res_cb,res_ub,res_J,comm_ratio,all_neg");
    for (i, v) in vacua.iter().enumerate() {
        println!(
            "{},{:.2},{:.2},{:.6},{:.6},{:.6},{:.7},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{}",
            i + 1,
            v.c,
            v.g,
            v.eig[0],
            v.eig[1],
            v.eig[2],
            v.fit.score,
            v.fit.yu,
            v.fit.yd,
            v.fit.res[0],
            v.fit.res[1],
            v.fit.res[2],
            v.fit.res[3],
            v.comm,
            if v.all_neg { 1 } else { 0 }
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn potential_is_z3_invariant_and_gradient_matches_finite_differences() {
        let p = [0.3, -0.2, 0.5, 0.1, 0.4, -0.3, 0.2, 0.7, -0.1];
        let m = unpack(&p);
        let pmat = shift_p();
        let shifted = mat_mul(&mat_mul(&pmat, &m), &dag(&pmat));
        for &(c, g) in &[(0.5, 0.25), (-1.0, 1.5), (1.5, -0.75)] {
            let v1 = potential(&m, c, g);
            let v2 = potential(&shifted, c, g);
            assert!((v1 - v2).abs() < 1e-10, "V Z3 shift c={c} g={g}: {v1} vs {v2}");
        }
        let h = 1e-6;
        for idx in 0..9 {
            let mut pp = p;
            pp[idx] += h;
            let mut pm = p;
            pm[idx] -= h;
            let fd = (potential(&unpack(&pp), 0.7, 0.6) - potential(&unpack(&pm), 0.7, 0.6))
                / (2.0 * h);
            let gr = gradient(&p, 0.7, 0.6);
            assert!(
                (fd - gr[idx]).abs() < 1e-5,
                "gradient component {idx}: fd {fd} analytic {}",
                gr[idx]
            );
        }
    }

    #[test]
    fn hermitian_eig_diagonalises_and_orders() {
        let m = unpack(&[0.4, -0.3, 0.2, 0.5, 0.6, -0.2, 0.1, 0.3, -0.7]);
        let (ev, v) = hermitian_eig(&m);
        assert!(ev[0] <= ev[1] && ev[1] <= ev[2]);
        let mut d = zero();
        for i in 0..3 {
            d[i][i] = (ev[i], 0.0);
        }
        let recon = mat_mul(&mat_mul(&v, &d), &dag(&v));
        let mut err = 0.0_f64;
        for i in 0..3 {
            for j in 0..3 {
                let diff = sub(recon[i][j], m[i][j]);
                err = err.max((diff.0 * diff.0 + diff.1 * diff.1).sqrt());
            }
        }
        assert!(err < 1e-10, "reconstruction error {err}");
    }

    #[test]
    fn prototype_bands_are_reproduced() {
        let vacua = sorted_vacua();
        assert!((100..=170).contains(&vacua.len()), "vacua {}", vacua.len());
        let best = &vacua[0];
        assert!((0.0005..=0.010).contains(&best.fit.score), "best score {}", best.fit.score);
        assert_eq!((best.c, best.g), (0.0, 1.5), "best cell");
        let target = [-0.814, -0.575, -0.078];
        for i in 0..3 {
            assert!(
                (best.eig[i] - target[i]).abs() < 1e-3,
                "eig {i}: {} vs {}",
                best.eig[i],
                target[i]
            );
        }
        assert!((1.6..=1.9).contains(&best.fit.yu), "yu {}", best.fit.yu);
        assert!((0.33..=0.39).contains(&best.fit.yd), "yd {}", best.fit.yd);
        let max_res = best.fit.res.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
        assert!(max_res < 0.06, "max residual {max_res}");
        assert!((0.3..=1.5).contains(&best.comm), "commutator ratio {}", best.comm);
        assert!(best.all_neg, "best eigenvalues not all negative");
        assert!(
            (0.015..=0.04).contains(&vacua[1].fit.score),
            "second score {}",
            vacua[1].fit.score
        );
        assert_eq!((vacua[1].c, vacua[1].g), (0.0, 1.5), "second cell");
        let median = vacua[vacua.len() / 2].fit.score;
        assert!((0.9..=1.2).contains(&median), "median {median}");
        let (lt05, lt015) = cell_counts(&vacua);
        assert_eq!(lt05, 1, "cells with score < 0.05");
        assert_eq!(lt015, 2, "cells with score < 0.15");
    }
}
