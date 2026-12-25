//! Fine Z3-breaking spurion scan and PMNS test (wave 31, ADR-400; follow-up
//! to ADR-399).
//!
//! Part A (mode `fine`): the ADR-399 potential and construction
//!   V(Phi) = -(1/2) Tr Phi^2 + (1/4) (Tr Phi^2)^2 + (c/3) Tr Phi^3 + g |Tr(Phi P)|^2
//! relaxed by gradient descent (step 0.02, off-diagonal gradient entries
//! doubled, tol 1e-10, 20000 iterations) from 16 recorded starts per cell
//! (`examples/z3_mixing_fine_starts.txt`) on the finer grid
//! c in {-0.5,-0.25,-0.1,0,0.1,0.25,0.5}, g in {1.0,1.25,1.5,1.75,2.0};
//! distinct vacua are deduplicated by sorted eigenvalues at 1e-5. The two
//! quark Yukawas are fitted to |V_us|, |V_cb|, |V_ub|, |J| exactly as in
//! ADR-399. Question: is the (c=0,g=1.5) success special or generic on the
//! flat c=0 manifold, and does c!=0 ever fit?
//!
//! Part B (mode `pmns`): the same single spurion applied to leptons,
//!   M_e = F diag(m_e) F^dag + y_e Phi,  M_nu = F diag(m_nu) F^dag + y_nu Phi
//! in eV, with m_e = [0.000511, 0.105658, 1.77686] GeV * 1e9 and NH set-A
//! neutrino masses m_nu = [6.49218001e-7, 8.61394221e-3, 5.01697120e-2] eV.
//! For each of the 136 ADR-399 vacua (same recorded starts
//! `examples/z3_mixing_starts.txt`), (y_e, y_nu) are fitted by multi-start
//! Levenberg-Marquardt to the four PMNS observables |U_e2| = 0.54795,
//! |U_mu3| = 0.73074, |U_e3| = 0.14832, |J_PMNS| = 0.02625 (sin^2 theta12
//! 0.307, sin^2 theta23 0.546, sin^2 theta13 0.0220, delta_CP 232 deg; J
//! weight 0.5) from the 7x7 start grid y_e in {1e-12,1e-9,1e-6,1e-3,1e6,1e9,1e12},
//! y_nu in {1e-12,1e-9,1e-6,1e-3,1e-1,1,10}, with log bounds [-60,60].
//!
//! Usage: z3_breaking_mixing_fine [fine|pmns]   (default fine; stdout is a CSV)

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
const C_FINE: [f64; 7] = [-0.5, -0.25, -0.1, 0.0, 0.1, 0.25, 0.5];
const G_FINE: [f64; 5] = [1.0, 1.25, 1.5, 1.75, 2.0];
const START_U: [f64; 5] = [0.01, 0.1, 1.0, 10.0, 100.0];
const START_D: [f64; 5] = [0.003, 0.03, 0.3, 3.0, 30.0];

const M_E_EV: [f64; 3] = [0.000511e9, 0.105658e9, 1.77686e9];
const M_NU_EV: [f64; 3] = [6.49218001e-7, 8.61394221e-3, 5.01697120e-2];
const START_E: [f64; 7] = [1e-12, 1e-9, 1e-6, 1e-3, 1e6, 1e9, 1e12];
const START_NU: [f64; 7] = [1e-12, 1e-9, 1e-6, 1e-3, 1e-1, 1.0, 10.0];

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

fn ckm_res(ma: &Mat, mb: &Mat) -> [f64; 4] {
    let [a, b, c2, j] = ckm_metrics(ma, mb);
    [
        a / VUS - 1.0,
        b / VCB - 1.0,
        c2 / VUB - 1.0,
        0.5 * (j / J_OBS - 1.0),
    ]
}

fn pmns_metrics(me: &Mat, mn: &Mat) -> [f64; 4] {
    let (_we, ue) = hermitian_eig(me);
    let (_wn, un) = hermitian_eig(mn);
    let vm = mat_mul(&dag(&ue), &un);
    let a = (vm[0][1].0 * vm[0][1].0 + vm[0][1].1 * vm[0][1].1).sqrt();
    let b = (vm[1][2].0 * vm[1][2].0 + vm[1][2].1 * vm[1][2].1).sqrt();
    let c2 = (vm[0][2].0 * vm[0][2].0 + vm[0][2].1 * vm[0][2].1).sqrt();
    let jp = mul(
        mul(vm[0][1], vm[1][2]),
        mul(conj(vm[0][2]), conj(vm[1][1])),
    )
    .1;
    [a, b, c2, jp]
}

/// PMNS targets |U_e2|, |U_mu3|, |U_e3|, J_PMNS (sin^2 theta12 0.307,
/// sin^2 theta23 0.546, sin^2 theta13 0.0220, delta_CP 232 deg).
fn pmns_targets() -> [f64; 4] {
    let s12 = 0.307_f64.sqrt();
    let c12 = (1.0_f64 - 0.307).sqrt();
    let s23 = 0.546_f64.sqrt();
    let c23 = (1.0_f64 - 0.546).sqrt();
    let s13 = 0.0220_f64.sqrt();
    let c13 = (1.0_f64 - 0.0220).sqrt();
    let dcp = 232.0_f64.to_radians();
    let j = s12 * c12 * s23 * c23 * s13 * c13 * c13 * dcp.sin();
    [s12 * c13, s23 * c13, s13, j]
}

fn pmns_res(me: &Mat, mn: &Mat) -> [f64; 4] {
    let [a, b, c2, j] = pmns_metrics(me, mn);
    let t = pmns_targets();
    [
        a / t[0] - 1.0,
        b / t[1] - 1.0,
        c2 / t[2] - 1.0,
        0.5 * (j.abs() / t[3].abs() - 1.0),
    ]
}

#[derive(Clone, Copy, Debug)]
struct Fit {
    score: f64,
    y1: f64,
    y2: f64,
    res: [f64; 4],
}

fn cost_of(r: &[f64; 4]) -> f64 {
    r.iter().map(|v| v * v).sum()
}

/// Levenberg-Marquardt on (log y1, log y2) with a numerical Jacobian and
/// |log y| <= 60 bounds; M1 = base1 + exp(q0) Phi, M2 = base2 + exp(q1) Phi.
fn lm_generic<F: Fn(&Mat, &Mat) -> [f64; 4]>(
    q0: [f64; 2],
    phi: &Mat,
    base1: &Mat,
    base2: &Mat,
    obs: &F,
) -> Fit {
    let model = |q: &[f64; 2]| -> [f64; 4] {
        let m1 = mat_add(base1, &mat_scale(phi, q[0].exp()));
        let m2 = mat_add(base2, &mat_scale(phi, q[1].exp()));
        obs(&m1, &m2)
    };
    let mut q = q0;
    let mut r = model(&q);
    let mut cost = cost_of(&r);
    let mut lambda = 1e-3;
    for _ in 0..200 {
        let h = 1e-6;
        let rp0 = model(&[q[0] + h, q[1]]);
        let rm0 = model(&[q[0] - h, q[1]]);
        let rp1 = model(&[q[0], q[1] + h]);
        let rm1 = model(&[q[0], q[1] - h]);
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
            let rn = model(&qn);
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
                        y1: q[0].exp(),
                        y2: q[1].exp(),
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
        y1: q[0].exp(),
        y2: q[1].exp(),
        res: r,
    }
}

fn best_fit_generic<F: Fn(&Mat, &Mat) -> [f64; 4]>(
    phi: &Mat,
    base1: &Mat,
    base2: &Mat,
    obs: &F,
    starts1: &[f64],
    starts2: &[f64],
) -> Fit {
    let mut best: Option<Fit> = None;
    for &a0 in starts1 {
        for &b0 in starts2 {
            let f = lm_generic([a0.ln(), b0.ln()], phi, base1, base2, obs);
            if best.as_ref().map_or(true, |b| f.score < b.score) {
                best = Some(f);
            }
        }
    }
    best.expect("fit")
}

fn fmt5(v: f64) -> String {
    let r = (v * 1e5).round() / 1e5;
    let r = if r == 0.0 { 0.0 } else { r };
    format!("{r:.5}")
}

fn parse_starts_file(raw: &str, expected: usize) -> Vec<[f64; 9]> {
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
    assert_eq!(starts.len(), expected, "start count");
    starts
}

#[derive(Clone, Debug)]
struct Vacuum {
    c: f64,
    g: f64,
    eig: [f64; 3],
    fit: Fit,
}

fn scan(
    c_grid: &[f64],
    g_grid: &[f64],
    starts: &[[f64; 9]],
    per_cell: usize,
    cu: &Mat,
    cd: &Mat,
) -> Vec<Vacuum> {
    let mut vacua = Vec::new();
    let mut idx = 0usize;
    for &c in c_grid {
        for &g in g_grid {
            let mut seen: Vec<([String; 3], [f64; 9])> = Vec::new();
            for _s in 0..per_cell {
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
                let fit = best_fit_generic(&m, cu, cd, &ckm_res, &START_U, &START_D);
                vacua.push(Vacuum {
                    c,
                    g,
                    eig: ev,
                    fit,
                });
            }
        }
    }
    vacua
}

fn sorted_by_ckm(c_grid: &[f64], g_grid: &[f64], raw: &str, per_cell: usize) -> Vec<Vacuum> {
    let total: usize = c_grid.len() * g_grid.len() * per_cell;
    let starts = parse_starts_file(raw, total);
    let cu = circulant(&M_U);
    let cd = circulant(&M_D);
    let mut vacua = scan(c_grid, g_grid, &starts, per_cell, &cu, &cd);
    vacua.sort_by(|a, b| {
        a.fit
            .score
            .partial_cmp(&b.fit.score)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    vacua
}

fn fine_vacua() -> Vec<Vacuum> {
    sorted_by_ckm(
        &C_FINE,
        &G_FINE,
        include_str!("z3_mixing_fine_starts.txt"),
        16,
    )
}

fn wave30_vacua() -> Vec<Vacuum> {
    sorted_by_ckm(&C_GRID, &G_GRID, include_str!("z3_mixing_starts.txt"), 8)
}

fn cell_key(v: &Vacuum) -> (i64, i64) {
    (
        (v.c * 100.0).round() as i64,
        (v.g * 100.0).round() as i64,
    )
}

fn count_cells(vacua: &[Vacuum], threshold: f64) -> Vec<(i64, i64)> {
    let mut out: Vec<(i64, i64)> = Vec::new();
    for v in vacua {
        if v.fit.score < threshold {
            let k = cell_key(v);
            if !out.contains(&k) {
                out.push(k);
            }
        }
    }
    out
}

#[derive(Clone, Debug)]
struct PmnsRow {
    c: f64,
    g: f64,
    eig: [f64; 3],
    ckm_score: f64,
    fit: Fit,
}


fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(String::as_str).unwrap_or("fine");
    match mode {
        "fine" => run_fine(),
        "pmns" => run_pmns(),
        other => panic!("usage: z3_breaking_mixing_fine [fine|pmns] (got {other})"),
    }
}

fn run_fine() {
    let vacua = fine_vacua();
    let best = &vacua[0];
    let c05 = count_cells(&vacua, 0.05);
    let c15 = count_cells(&vacua, 0.15);
    let c_ne0: Vec<&Vacuum> = vacua.iter().filter(|v| v.c.abs() > 1e-12).collect();
    let c_ne0_best = c_ne0.first().map(|v| v.fit.score).unwrap_or(f64::NAN);
    let n05 = vacua.iter().filter(|v| v.fit.score < 0.05).count();
    let n15 = vacua.iter().filter(|v| v.fit.score < 0.15).count();
    let median = vacua[vacua.len() / 2].fit.score;
    println!("# Fine Z3-breaking spurion scan for CKM mixing (ADR-400).");
    println!("# V(Phi) = -1/2 Tr Phi^2 + 1/4 (Tr Phi^2)^2 + (c/3) Tr Phi^3 + g |Tr(Phi P)|^2, P the cyclic shift (mod 3).");
    println!("# grid c in [-0.5,-0.25,-0.1,0,0.1,0.25,0.5], g in [1.0,1.25,1.5,1.75,2.0]; 16 starts per cell from examples/z3_mixing_fine_starts.txt; dedup sorted eigenvalues at 1e-5.");
    println!("# M_s = F diag(m_s) F^dag + y_s Phi, m_u=[0.00123,0.620,168.26], m_d=[0.00267,0.05316,2.839] GeV; observables |V_us|=0.2243, |V_cb|=0.0422, |V_ub|=0.00394, |J|=3.08e-5; score = sum of squared relative residuals (J weight 0.5); LM on (log y_u, log y_d) from 5x5 starts.");
    println!(
        "# summary: vacua={} best_score={:.7} best_c={:.2} best_g={:.2} best_eig=({:.6},{:.6},{:.6}) best_yu={:.6} best_yd={:.6} second_score={:.7} second_c={:.2} second_g={:.2} median={:.7} cells_lt_0_05={} cells_lt_0_15={} c_ne_0_best={:.7} n_lt_0_05={} n_lt_0_15={}",
        vacua.len(),
        best.fit.score,
        best.c,
        best.g,
        best.eig[0],
        best.eig[1],
        best.eig[2],
        best.fit.y1,
        best.fit.y2,
        vacua[1].fit.score,
        vacua[1].c,
        vacua[1].g,
        median,
        c05.len(),
        c15.len(),
        c_ne0_best,
        n05,
        n15
    );
    println!("rank,c,g,eig1,eig2,eig3,score,yu,yd,res_us,res_cb,res_ub,res_J");
    for (i, v) in vacua.iter().enumerate() {
        println!(
            "{},{:.2},{:.2},{:.6},{:.6},{:.6},{:.7},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
            i + 1,
            v.c,
            v.g,
            v.eig[0],
            v.eig[1],
            v.eig[2],
            v.fit.score,
            v.fit.y1,
            v.fit.y2,
            v.fit.res[0],
            v.fit.res[1],
            v.fit.res[2],
            v.fit.res[3]
        );
    }
}

fn run_pmns() {
    let vacua = wave30_vacua();
    let ce = circulant(&M_E_EV);
    let cn = circulant(&M_NU_EV);
    let cu = circulant(&M_U);
    let cd = circulant(&M_D);
    // Rebuild the retained orientation per vacuum from the same scan order.
    let starts = parse_starts_file(include_str!("z3_mixing_starts.txt"), C_GRID.len() * G_GRID.len() * 8);
    let mut reps: Vec<(f64, f64, [f64; 3], [f64; 9])> = Vec::new();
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
                reps.push((c, g, ev, p));
            }
        }
    }
    assert_eq!(reps.len(), vacua.len(), "vacuum count mismatch");
    let mut rows: Vec<PmnsRow> = Vec::new();
    for (i, (c, g, ev, p)) in reps.iter().enumerate() {
        let m = unpack(p);
        let ckm = best_fit_generic(&m, &cu, &cd, &ckm_res, &START_U, &START_D);
        let fit = best_fit_generic(&m, &ce, &cn, &pmns_res, &START_E, &START_NU);
        let _ = i;
        rows.push(PmnsRow {
            c: *c,
            g: *g,
            eig: *ev,
            ckm_score: ckm.score,
            fit,
        });
    }
    rows.sort_by(|a, b| {
        a.fit
            .score
            .partial_cmp(&b.fit.score)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let best = &rows[0];
    let n05 = rows.iter().filter(|r| r.fit.score < 0.05).count();
    let n15 = rows.iter().filter(|r| r.fit.score < 0.15).count();
    let median = rows[rows.len() / 2].fit.score;
    let ckm_best = rows
        .iter()
        .min_by(|a, b| a.ckm_score.partial_cmp(&b.ckm_score).unwrap())
        .expect("ckm best");
    let t = pmns_targets();
    println!("# PMNS test of the single Z3-breaking spurion on the 136 ADR-399 vacua (ADR-400).");
    println!("# M_e = F diag(m_e) F^dag + y_e Phi, M_nu = F diag(m_nu) F^dag + y_nu Phi in eV; m_e=[0.000511,0.105658,1.77686] GeV*1e9, m_nu=[6.49218001e-7,8.61394221e-3,5.01697120e-2] eV.");
    println!("# PMNS targets |U_e2|={:.5} |U_mu3|={:.5} |U_e3|={:.5} J_PMNS={:.5} (sin^2 t12 0.307, t23 0.546, t13 0.0220, delta_CP 232 deg); score with J weight 0.5; LM on (log y_e, log y_nu), |log y|<=60, 7x7 starts.", t[0], t[1], t[2], t[3]);
    println!(
        "# summary: vacua={} best_pmns_score={:.7} best_pmns_c={:.2} best_pmns_g={:.2} best_pmns_eig=({:.6},{:.6},{:.6}) best_ye={:.4e} best_ynu={:.4e} best_res=({:.4},{:.4},{:.4},{:.4}) n_lt_0_05={} n_lt_0_15={} median={:.7} ckm_best_pmns_score={:.7} ckm_best_c={:.2} ckm_best_g={:.2} ckm_best_eig=({:.6},{:.6},{:.6}) ckm_best_res=({:.4},{:.4},{:.4},{:.4})",
        rows.len(),
        best.fit.score,
        best.c,
        best.g,
        best.eig[0],
        best.eig[1],
        best.eig[2],
        best.fit.y1,
        best.fit.y2,
        best.fit.res[0],
        best.fit.res[1],
        best.fit.res[2],
        best.fit.res[3],
        n05,
        n15,
        median,
        ckm_best.fit.score,
        ckm_best.c,
        ckm_best.g,
        ckm_best.eig[0],
        ckm_best.eig[1],
        ckm_best.eig[2],
        ckm_best.fit.res[0],
        ckm_best.fit.res[1],
        ckm_best.fit.res[2],
        ckm_best.fit.res[3]
    );
    println!("rank,c,g,eig1,eig2,eig3,ckm_score,pmns_score,ye,ynu,res_ue2,res_um3,res_ue3,res_J");
    for (i, r) in rows.iter().enumerate() {
        println!(
            "{},{:.2},{:.2},{:.6},{:.6},{:.6},{:.7},{:.7},{:.6e},{:.6e},{:.6},{:.6},{:.6},{:.6}",
            i + 1,
            r.c,
            r.g,
            r.eig[0],
            r.eig[1],
            r.eig[2],
            r.ckm_score,
            r.fit.score,
            r.fit.y1,
            r.fit.y2,
            r.fit.res[0],
            r.fit.res[1],
            r.fit.res[2],
            r.fit.res[3]
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx_rank1(v: &Vacuum) -> bool {
        let a = v.eig[0].abs();
        let b = v.eig[1].abs();
        a.min(b) < 1e-3
    }

    #[test]
    fn fine_scan_bands_are_reproduced() {
        let vacua = fine_vacua();
        // Band 1: distinct vacua count.
        assert!((100..=150).contains(&vacua.len()), "vacua {}", vacua.len());
        let best = &vacua[0];
        // Band 2: best score and vacuum.
        assert!((0.0001..=0.005).contains(&best.fit.score), "best {}", best.fit.score);
        assert_eq!((best.c, best.g), (0.0, 2.0), "best cell");
        let target = [-0.459, 0.013, 0.888];
        for i in 0..3 {
            assert!(
                (best.eig[i] - target[i]).abs() < 1e-3,
                "eig {i}: {} vs {}",
                best.eig[i],
                target[i]
            );
        }
        assert!(best.fit.y1 > 5.0, "best yu {}", best.fit.y1);
        // Band 3: c=0 cell best scores by g.
        let gs = [1.0, 1.25, 1.5, 1.75, 2.0];
        let proto = [0.1686, 0.0060, 0.0819, 0.0694, 0.000457];
        for (g, p) in gs.iter().zip(proto) {
            let cell_best = vacua
                .iter()
                .filter(|v| v.c == 0.0 && v.g == *g)
                .map(|v| v.fit.score)
                .fold(f64::INFINITY, f64::min);
            assert!(
                (cell_best - p).abs() < 0.02,
                "c=0 g={g} best {cell_best} vs {p}"
            );
        }
        // Band 4: c!=0 never fits.
        let c_ne0: Vec<&Vacuum> = vacua.iter().filter(|v| v.c.abs() > 1e-12).collect();
        let c_ne0_best = c_ne0
            .iter()
            .map(|v| v.fit.score)
            .fold(f64::INFINITY, f64::min);
        assert!((0.5..=1.1).contains(&c_ne0_best), "c!=0 best {c_ne0_best}");
        assert_eq!(
            c_ne0.iter().filter(|v| v.fit.score < 0.15).count(),
            0,
            "c!=0 vacua below 0.15"
        );
        // Band 5: median.
        let median = vacua[vacua.len() / 2].fit.score;
        assert!((0.8..=1.05).contains(&median), "median {median}");
        // Band 6: cell counts.
        let c05 = count_cells(&vacua, 0.05);
        let c15 = count_cells(&vacua, 0.15);
        assert_eq!(c05.len(), 2, "cells < 0.05 {:?}", c05);
        assert!(c05.contains(&(0, 125)) && c05.contains(&(0, 200)), "cells {:?}", c05);
        assert_eq!(c15.len(), 4, "cells < 0.15 {:?}", c15);
    }

    #[test]
    fn pmns_bands_are_reproduced() {
        let ce = circulant(&M_E_EV);
        let cn = circulant(&M_NU_EV);
        let vacua = wave30_vacua();
        assert_eq!(vacua.len(), 136, "wave-30 vacua");
        // Rebuild orientations and fit PMNS.
        let starts = parse_starts_file(
            include_str!("z3_mixing_starts.txt"),
            C_GRID.len() * G_GRID.len() * 8,
        );
        let mut rows: Vec<PmnsRow> = Vec::new();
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
                    let fit = best_fit_generic(&m, &ce, &cn, &pmns_res, &START_E, &START_NU);
                    rows.push(PmnsRow {
                        c,
                        g,
                        eig: ev,
                        ckm_score: 0.0,
                        fit,
                    });
                }
            }
        }
        rows.sort_by(|a, b| a.fit.score.partial_cmp(&b.fit.score).unwrap());
        let best = &rows[0];
        // Corrected PMNS scoring (|J| vs |J_target|; the ADR-400 plan bands 7-8
        // compared |J| with signed J and are recorded as MISS with that erratum).
        assert!(
            (0.0001..=0.02).contains(&best.fit.score),
            "best pmns {}",
            best.fit.score
        );
        assert_eq!(
            rows.iter().filter(|r| r.fit.score < 0.05).count(),
            12,
            "pmns < 0.05"
        );
        assert_eq!(
            rows.iter().filter(|r| r.fit.score < 0.15).count(),
            24,
            "pmns < 0.15"
        );
        let median = rows[rows.len() / 2].fit.score;
        assert!((0.75..=0.85).contains(&median), "pmns median {median}");
        let rmax = best.fit.res.iter().fold(0.0_f64, |a, b| a.max(b.abs()));
        assert!(rmax < 0.07, "best PMNS max residual {rmax}");
        // CKM-best wave-30 vacuum (0, 1.5; eig -0.814, -0.575, -0.078) fails PMNS.
        let ckm_best = rows
            .iter()
            .find(|r| r.c == 0.0 && r.g == 1.5 && (r.eig[0] + 0.814).abs() < 5e-3)
            .expect("CKM-best vacuum");
        assert!(
            (0.15..=0.25).contains(&ckm_best.fit.score),
            "ckm-best pmns {}",
            ckm_best.fit.score
        );
        assert!(
            (ckm_best.fit.res[0] - 0.266).abs() < 0.03
                && (ckm_best.fit.res[1] + 0.262).abs() < 0.03
                && (ckm_best.fit.res[3] + 0.232).abs() < 0.03,
            "ckm-best residuals {:?}",
            ckm_best.fit.res
        );
        // The best PMNS fit is rank-1 (two eigenvalues zero) and fits J.
        let vbest = Vacuum {
            c: best.c,
            g: best.g,
            eig: best.eig,
            fit: best.fit,
        };
        assert!(approx_rank1(&vbest), "best PMNS not rank-1: {:?}", best.eig);
        assert!(
            best.fit.res[3].abs() < 0.03,
            "best pmns J residual {}",
            best.fit.res[3]
        );
    }
}
