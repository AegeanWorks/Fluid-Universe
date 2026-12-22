//! Quartic-potential invariant audit of the strict spurion multiplet
//! (route 4, follow-up to ADR-378).
//!
//! The strict trace-zero Hermitian family-spurion space is the 8-dimensional
//! S3 representation A1 + A2 + 3E (strict basis without diag_A1). This example:
//!
//! (a) builds the S3 representation on the 8-dimensional trace-zero space and
//!     on the full 9-dimensional Hermitian space for the stated permutation
//!     action, checks the characters, and counts the S3-invariant polynomials
//!     of degrees 1-4 (via characters of Sym^d) together with the CP-even /
//!     CP-odd split of the quartic invariants;
//! (b) measures the CP-odd fraction of the exact up and down spurions in the
//!     strict basis (A2 and the two E imaginary copies);
//! (c) extracts the three E-copy orientation angles (diag, realoff, imag) in
//!     the strict basis and tests the "single S3-breaking parameter" hypothesis
//!     (a common E orientation angle for all three copies);
//! (d) records the strict-irrep scale ratios of the exact spurions as the
//!     reference for the two-tensor projection audit in spurion_two_tensor.
//!
//! Usage: spurion_potential (stdout is results/spurion_potential.csv)

use fluid_universe::mass_convention::{down_masses_mz, up_masses_mz};

type C = (f64, f64);
type Mat = [[C; 3]; 3];

const S12: f64 = 0.2243;
const S13: f64 = 0.00394;
const S23: f64 = 0.0422;
const DELTA: f64 = 1.144;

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
fn zero() -> Mat {
    [[(0.0, 0.0); 3]; 3]
}
fn diag(d: [f64; 3]) -> Mat {
    let mut m = zero();
    for i in 0..3 {
        m[i][i] = (d[i], 0.0);
    }
    m
}
fn mm(a: &Mat, b: &Mat) -> Mat {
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
fn sub_m(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = sub(a[i][j], b[i][j]);
        }
    }
    out
}
fn scale_m(a: &Mat, s: f64) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = (a[i][j].0 * s, a[i][j].1 * s);
        }
    }
    out
}
fn inner(a: &Mat, b: &Mat) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            s += mul(conj(a[i][j]), b[i][j]).0;
        }
    }
    s
}
fn ckm(s12: f64, s13: f64, s23: f64, delta: f64) -> Mat {
    let c12 = (1.0 - s12 * s12).sqrt();
    let c13 = (1.0 - s13 * s13).sqrt();
    let c23 = (1.0 - s23 * s23).sqrt();
    let e = (delta.cos(), delta.sin());
    let em = (delta.cos(), -delta.sin());
    let mut v = zero();
    v[0][0] = (c12 * c13, 0.0);
    v[0][1] = (s12 * c13, 0.0);
    v[0][2] = (s13 * em.0, s13 * em.1);
    v[1][0] = (-s12 * c23 - c12 * s23 * s13 * e.0, -c12 * s23 * s13 * e.1);
    v[1][1] = (c12 * c23 - s12 * s23 * s13 * e.0, -s12 * s23 * s13 * e.1);
    v[1][2] = (s23 * c13, 0.0);
    v[2][0] = (s12 * s23 - c12 * c23 * s13 * e.0, -c12 * c23 * s13 * e.1);
    v[2][1] = (-c12 * s23 - s12 * c23 * s13 * e.0, -s12 * c23 * s13 * e.1);
    v[2][2] = (c23 * c13, 0.0);
    v
}
fn spurion_up(v: &Mat, d: [f64; 3]) -> Mat {
    let dd = diag(d);
    sub_m(&mm(&mm(&dag(v), &dd), v), &dd)
}
fn spurion_down(v: &Mat, d: [f64; 3]) -> Mat {
    let dd = diag(d);
    sub_m(&mm(&mm(v, &dd), &dag(v)), &dd)
}
fn sym_pairs(x: f64, y: f64, z: f64) -> Mat {
    let mut m = zero();
    m[0][1] = (x, 0.0);
    m[1][0] = (x, 0.0);
    m[0][2] = (y, 0.0);
    m[2][0] = (y, 0.0);
    m[1][2] = (z, 0.0);
    m[2][1] = (z, 0.0);
    m
}
fn im_pairs(x: f64, y: f64, z: f64) -> Mat {
    let mut m = zero();
    m[0][1] = (0.0, x);
    m[1][0] = (0.0, -x);
    m[0][2] = (0.0, y);
    m[2][0] = (0.0, -y);
    m[1][2] = (0.0, z);
    m[2][1] = (0.0, -z);
    m
}
fn strict_basis() -> [Mat; 9] {
    let mut b = [zero(); 9];
    b[0] = scale_m(&diag([1.0, 1.0, 1.0]), 1.0 / 3.0_f64.sqrt());
    b[1] = scale_m(&sym_pairs(1.0, 1.0, 1.0), 1.0 / 6.0_f64.sqrt());
    b[2] = scale_m(&im_pairs(1.0, -1.0, 1.0), 1.0 / 6.0_f64.sqrt());
    b[3] = scale_m(&diag([1.0, 1.0, -2.0]), 1.0 / 6.0_f64.sqrt());
    b[4] = scale_m(&diag([1.0, -1.0, 0.0]), 1.0 / 2.0_f64.sqrt());
    b[5] = scale_m(&sym_pairs(1.0, 1.0, -2.0), 1.0 / (2.0 * 3.0_f64.sqrt()));
    b[6] = scale_m(&sym_pairs(1.0, -1.0, 0.0), 0.5);
    b[7] = scale_m(&im_pairs(1.0, 1.0, 0.0), 0.5);
    b[8] = scale_m(&im_pairs(1.0, -1.0, -2.0), 1.0 / 12.0_f64.sqrt());
    b
}
fn coeffs(h: &Mat, b: &[Mat; 9]) -> [f64; 9] {
    std::array::from_fn(|k| inner(&b[k], h))
}
fn perm_matrix(m: &Mat, p: [usize; 3]) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[p[i]][p[j]] = m[i][j];
        }
    }
    out
}
fn all_perms() -> [[usize; 3]; 6] {
    [
        [0, 1, 2],
        [1, 0, 2],
        [0, 2, 1],
        [2, 1, 0],
        [1, 2, 0],
        [2, 0, 1],
    ]
}
fn rep_matrix(b: &[Mat; 9], p: [usize; 3], idxs: &[usize]) -> Vec<Vec<f64>> {
    let n = idxs.len();
    let mut r = vec![vec![0.0; n]; n];
    for (l, &li) in idxs.iter().enumerate() {
        let t = perm_matrix(&b[li], p);
        for (k, &ki) in idxs.iter().enumerate() {
            r[k][l] = inner(&b[ki], &t);
        }
    }
    r
}
fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut out = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for k in 0..n {
                s += a[i][k] * b[k][j];
            }
            out[i][j] = s;
        }
    }
    out
}
fn mat_trace(a: &[Vec<f64>]) -> f64 {
    (0..a.len()).map(|i| a[i][i]).sum()
}
fn trace_power(a: &[Vec<f64>], k: usize) -> f64 {
    if k == 0 {
        return a.len() as f64;
    }
    let mut p = a.to_vec();
    for _ in 1..k {
        p = mat_mul(&p, a);
    }
    mat_trace(&p)
}
/// Complete homogeneous symmetric polynomial h_d of the eigenvalues of A.
fn h_d(a: &[Vec<f64>], d: usize) -> f64 {
    let ps: Vec<f64> = (1..=d).map(|k| trace_power(a, k)).collect();
    let mut h = vec![0.0; d + 1];
    h[0] = 1.0;
    for k in 1..=d {
        let mut s = 0.0;
        for j in 1..=k {
            s += ps[j - 1] * h[k - j];
        }
        h[k] = s / k as f64;
    }
    h[d]
}
fn invariant_dim(reps: &[Vec<Vec<f64>>], d: usize) -> f64 {
    reps.iter().map(|r| h_d(r, d)).sum::<f64>() / reps.len() as f64
}
fn left_diag(diag: &[f64], a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = diag.len();
    let mut out = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            out[i][j] = diag[i] * a[i][j];
        }
    }
    out
}
fn cp_trace_invariants(reps: &[Vec<Vec<f64>>], cp: &[f64], d: usize) -> f64 {
    reps.iter()
        .map(|r| h_d(&left_diag(cp, r), d))
        .sum::<f64>()
        / reps.len() as f64
}
fn angle_deg(y: f64, x: f64) -> f64 {
    y.atan2(x).to_degrees()
}
fn mod180(a: f64) -> f64 {
    let mut m = a % 180.0;
    if m < -90.0 {
        m += 180.0;
    }
    if m >= 90.0 {
        m -= 180.0;
    }
    m
}
fn monomials(deg: usize) -> Vec<[u8; 8]> {
    fn rec(deg: usize, start: usize, cur: &mut [u8; 8], out: &mut Vec<[u8; 8]>) {
        if deg == 0 {
            out.push(*cur);
            return;
        }
        for i in start..8 {
            cur[i] += 1;
            rec(deg - 1, i, cur, out);
            cur[i] -= 1;
        }
    }
    let mut out = Vec::new();
    let mut cur = [0u8; 8];
    rec(deg, 0, &mut cur, &mut out);
    out
}
fn mon_grad(y: &[f64; 8], e: &[u8; 8]) -> [f64; 8] {
    let mut g = [0.0; 8];
    for l in 0..8 {
        if e[l] == 0 {
            continue;
        }
        let mut p = e[l] as f64;
        for k in 0..8 {
            let pk = e[k] - if k == l { 1 } else { 0 };
            p *= y[k].powi(pk as i32);
        }
        g[l] = p;
    }
    g
}
fn sym_grad_column(reps: &[Vec<Vec<f64>>], u: &[f64; 8], e: &[u8; 8]) -> [f64; 8] {
    let mut col = [0.0; 8];
    for r in reps {
        let mut y = [0.0; 8];
        for i in 0..8 {
            let mut s = 0.0;
            for j in 0..8 {
                s += r[i][j] * u[j];
            }
            y[i] = s;
        }
        let g = mon_grad(&y, e);
        for l in 0..8 {
            let mut s = 0.0;
            for i in 0..8 {
                s += r[i][l] * g[i];
            }
            col[l] += s;
        }
    }
    let inv = 1.0 / reps.len() as f64;
    for l in 0..8 {
        col[l] *= inv;
    }
    col
}
fn mon_hess(y: &[f64; 8], e: &[u8; 8]) -> [[f64; 8]; 8] {
    let mut h = [[0.0_f64; 8]; 8];
    for i in 0..8 {
        if e[i] == 0 {
            continue;
        }
        for j in 0..8 {
            if e[j] == 0 {
                continue;
            }
            if i == j {
                if e[i] < 2 {
                    continue;
                }
                let mut p = (e[i] * (e[i] - 1)) as f64;
                for k in 0..8 {
                    let pk = e[k] as i32 - if k == i { 2 } else { 0 };
                    if pk > 0 {
                        p *= y[k].powi(pk);
                    }
                }
                h[i][j] = p;
            } else {
                let mut p = (e[i] * e[j]) as f64;
                for k in 0..8 {
                    let pk = e[k] as i32 - if k == i || k == j { 1 } else { 0 };
                    if pk > 0 {
                        p *= y[k].powi(pk);
                    }
                }
                h[i][j] = p;
            }
        }
    }
    h
}
fn sym_hess_column(reps: &[Vec<Vec<f64>>], x: &[f64; 8], e: &[u8; 8]) -> [[f64; 8]; 8] {
    let mut hs = [[0.0_f64; 8]; 8];
    for r in reps {
        let mut y = [0.0; 8];
        for i in 0..8 {
            let mut s = 0.0;
            for j in 0..8 {
                s += r[i][j] * x[j];
            }
            y[i] = s;
        }
        let h = mon_hess(&y, e);
        let mut hr = [[0.0_f64; 8]; 8];
        for k in 0..8 {
            for j in 0..8 {
                let mut s = 0.0;
                for l in 0..8 {
                    s += h[k][l] * r[l][j];
                }
                hr[k][j] = s;
            }
        }
        for i in 0..8 {
            for j in 0..8 {
                let mut s = 0.0;
                for k in 0..8 {
                    s += r[k][i] * hr[k][j];
                }
                hs[i][j] += s;
            }
        }
    }
    let inv = 1.0 / reps.len() as f64;
    for i in 0..8 {
        for j in 0..8 {
            hs[i][j] *= inv;
        }
    }
    hs
}
fn pack_jet(g: &[f64; 8], h: &[[f64; 8]; 8]) -> Vec<f64> {
    let mut v = Vec::with_capacity(44);
    v.extend_from_slice(g);
    for i in 0..8 {
        for j in i..8 {
            v.push(h[i][j]);
        }
    }
    v
}
fn pack_pos(i: usize, j: usize) -> usize {
    8 * i - i.saturating_sub(1) * i / 2 + (j - i)
}
fn dot_vec(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}
fn norm_vec(a: &[f64]) -> f64 {
    dot_vec(a, a).sqrt()
}
fn gs_rank_resid(cols: &[Vec<f64>], target: &[f64], tol_rel: f64) -> (usize, f64) {
    let d = target.len();
    let tn = norm_vec(target);
    let maxnorm = cols.iter().map(|c| norm_vec(c)).fold(0.0_f64, f64::max);
    if maxnorm == 0.0 {
        return (0, if tn > 0.0 { 1.0 } else { 0.0 });
    }
    let tol = tol_rel * maxnorm;
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for col in cols {
        if col.len() != d {
            continue;
        }
        let mut v = col.clone();
        for _ in 0..2 {
            for q in &basis {
                let pr = dot_vec(&v, q);
                for k in 0..d {
                    v[k] -= pr * q[k];
                }
            }
        }
        let nv = norm_vec(&v);
        if nv > tol {
            let inv = 1.0 / nv;
            for k in 0..d {
                v[k] *= inv;
            }
            basis.push(v);
        }
    }
    let rank = basis.len();
    let mut res = 0.0;
    if tn > 0.0 {
        let mut proj = vec![0.0; d];
        for q in &basis {
            let pr = dot_vec(target, q);
            for k in 0..d {
                proj[k] += pr * q[k];
            }
        }
        let rr: f64 = (0..d).map(|k| (target[k] - proj[k]).powi(2)).sum();
        res = rr.sqrt() / tn;
    }
    (rank, res)
}
fn omp_sparse(
    cols: &[Vec<f64>],
    target: &[f64],
    max_steps: usize,
    tol_rel: f64,
) -> (Vec<usize>, Vec<f64>, f64) {
    let d = target.len();
    let tn = norm_vec(target);
    let norms: Vec<f64> = cols.iter().map(|c| norm_vec(c)).collect();
    let normed: Vec<Vec<f64>> = cols
        .iter()
        .zip(norms.iter())
        .map(|(c, &n)| {
            if n > 1e-12 {
                c.iter().map(|x| x / n).collect()
            } else {
                vec![0.0; d]
            }
        })
        .collect();
    let mut selected: Vec<usize> = Vec::new();
    let mut residuals: Vec<f64> = Vec::new();
    let mut used = vec![false; cols.len()];
    let mut qbasis: Vec<Vec<f64>> = Vec::new();
    let mut r = target.to_vec();
    let mut final_rel = if tn > 0.0 { 1.0 } else { 0.0 };
    for _step in 0..max_steps {
        let mut best: Option<(usize, f64)> = None;
        for (j, q) in normed.iter().enumerate() {
            if used[j] {
                continue;
            }
            let c = dot_vec(q, &r).abs();
            if best.map_or(true, |(_, bc)| c > bc) {
                best = Some((j, c));
            }
        }
        let Some((j, corr)) = best else { break };
        if corr < 1e-18 {
            break;
        }
        used[j] = true;
        let mut v = cols[j].clone();
        for _ in 0..2 {
            for q in &qbasis {
                let pr = dot_vec(&v, q);
                for k in 0..d {
                    v[k] -= pr * q[k];
                }
            }
        }
        let nv = norm_vec(&v);
        if nv <= 1e-12 {
            used[j] = false;
            break;
        }
        let inv = 1.0 / nv;
        for k in 0..d {
            v[k] *= inv;
        }
        qbasis.push(v);
        selected.push(j);
        let mut proj = vec![0.0; d];
        for q in &qbasis {
            let pr = dot_vec(target, q);
            for k in 0..d {
                proj[k] += pr * q[k];
            }
        }
        let mut rr = 0.0;
        for k in 0..d {
            let diff = target[k] - proj[k];
            r[k] = diff;
            rr += diff * diff;
        }
        final_rel = if tn > 0.0 { rr.sqrt() / tn } else { 0.0 };
        residuals.push(final_rel);
        if final_rel < tol_rel {
            break;
        }
    }
    (selected, residuals, final_rel)
}
fn mon_eval(y: &[f64; 8], e: &[u8; 8]) -> f64 {
    let mut p = 1.0;
    for k in 0..8 {
        let ek = e[k] as i32;
        if ek > 0 {
            p *= y[k].powi(ek);
        }
    }
    p
}
fn eval_sym_mon(reps: &[Vec<Vec<f64>>], x: &[f64; 8], e: &[u8; 8]) -> f64 {
    let mut s = 0.0;
    for r in reps {
        let mut y = [0.0; 8];
        for i in 0..8 {
            let mut v = 0.0;
            for j in 0..8 {
                v += r[i][j] * x[j];
            }
            y[i] = v;
        }
        s += mon_eval(&y, e);
    }
    s / reps.len() as f64
}
fn solve_sparse_qr(cols: &[Vec<f64>], target: &[f64]) -> (Vec<f64>, f64) {
    let n = cols.len();
    let d = target.len();
    let mut q: Vec<Vec<f64>> = Vec::with_capacity(n);
    let mut r = vec![vec![0.0_f64; n]; n];
    for j in 0..n {
        let mut v = cols[j].clone();
        for _ in 0..2 {
            for i in 0..j {
                let pr = dot_vec(&v, &q[i]);
                r[i][j] += pr;
                for k in 0..d {
                    v[k] -= pr * q[i][k];
                }
            }
        }
        let nv = norm_vec(&v);
        r[j][j] = nv;
        if nv > 1e-14 {
            let inv = 1.0 / nv;
            q.push(v.iter().map(|x| x * inv).collect());
        } else {
            q.push(vec![0.0; d]);
        }
    }
    let b: Vec<f64> = (0..n).map(|i| dot_vec(&q[i], target)).collect();
    let mut c = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= r[i][j] * c[j];
        }
        c[i] = if r[i][i].abs() > 1e-14 { s / r[i][i] } else { 0.0 };
    }
    let mut fit = vec![0.0; d];
    for j in 0..n {
        for k in 0..d {
            fit[k] += cols[j][k] * c[j];
        }
    }
    let diff: f64 = (0..d).map(|k| (fit[k] - target[k]).powi(2)).sum::<f64>().sqrt();
    let tn = norm_vec(target);
    (c, if tn > 0.0 { diff / tn } else { diff })
}
fn solve_dense(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        for r in (col + 1)..n {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let d = a[col][col];
        if d.abs() < 1e-18 {
            continue;
        }
        for j in col..n {
            a[col][j] /= d;
        }
        b[col] /= d;
        for r in 0..n {
            if r == col {
                continue;
            }
            let f = a[r][col];
            if f != 0.0 {
                for j in col..n {
                    a[r][j] -= f * a[col][j];
                }
                b[r] -= f * b[col];
            }
        }
    }
    b
}
fn nullspace_rref(mut rows: Vec<Vec<f64>>, ncols: usize) -> Vec<Vec<f64>> {
    let m = rows.len();
    let mut maxa = 0.0_f64;
    for row in &rows {
        for v in row {
            maxa = maxa.max(v.abs());
        }
    }
    let tol = 1e-8 * maxa.max(1e-12);
    let mut piv_cols: Vec<usize> = Vec::new();
    let mut r = 0usize;
    for c in 0..ncols {
        if r >= m {
            break;
        }
        let mut piv = r;
        for i in (r + 1)..m {
            if rows[i][c].abs() > rows[piv][c].abs() {
                piv = i;
            }
        }
        if rows[piv][c].abs() <= tol {
            continue;
        }
        rows.swap(r, piv);
        let d = rows[r][c];
        for j in c..ncols {
            rows[r][j] /= d;
        }
        for i in 0..m {
            if i != r {
                let f = rows[i][c];
                if f.abs() > 0.0 {
                    for j in c..ncols {
                        rows[i][j] -= f * rows[r][j];
                    }
                }
            }
        }
        piv_cols.push(c);
        r += 1;
    }
    let mut free: Vec<usize> = Vec::new();
    for c in 0..ncols {
        if !piv_cols.contains(&c) {
            free.push(c);
        }
    }
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for fc in free {
        let mut v = vec![0.0_f64; ncols];
        v[fc] = 1.0;
        for (ri, &pc) in piv_cols.iter().enumerate() {
            v[pc] = -rows[ri][fc];
        }
        basis.push(v);
    }
    basis
}
fn sym_eigvals(a: &[[f64; 8]; 8]) -> [f64; 8] {
    let mut m = *a;
    for _ in 0..60 {
        let mut off = 0.0;
        for p in 0..8 {
            for q in (p + 1)..8 {
                off += m[p][q] * m[p][q];
            }
        }
        if off < 1e-26 {
            break;
        }
        for p in 0..8 {
            for q in (p + 1)..8 {
                let apq = m[p][q];
                if apq.abs() < 1e-18 {
                    continue;
                }
                let theta = (m[q][q] - m[p][p]) / (2.0 * apq);
                let t = if theta == 0.0 {
                    1.0
                } else {
                    theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                let app = m[p][p];
                let aqq = m[q][q];
                for k in 0..8 {
                    if k != p && k != q {
                        let mkp = m[k][p];
                        let mkq = m[k][q];
                        m[k][p] = c * mkp - s * mkq;
                        m[p][k] = m[k][p];
                        m[k][q] = s * mkp + c * mkq;
                        m[q][k] = m[k][q];
                    }
                }
                m[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
                m[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
                m[p][q] = 0.0;
                m[q][p] = 0.0;
            }
        }
    }
    let mut ev = [0.0; 8];
    for i in 0..8 {
        ev[i] = m[i][i];
    }
    ev
}
fn sym_min_eigvec(a: &[[f64; 8]; 8]) -> (f64, [f64; 8]) {
    let mut m = *a;
    let mut v = [[0.0_f64; 8]; 8];
    for i in 0..8 {
        v[i][i] = 1.0;
    }
    for _ in 0..60 {
        let mut off = 0.0;
        for p in 0..8 {
            for q in (p + 1)..8 {
                off += m[p][q] * m[p][q];
            }
        }
        if off < 1e-26 {
            break;
        }
        for p in 0..8 {
            for q in (p + 1)..8 {
                let apq = m[p][q];
                if apq.abs() < 1e-18 {
                    continue;
                }
                let theta = (m[q][q] - m[p][p]) / (2.0 * apq);
                let t = if theta == 0.0 {
                    1.0
                } else {
                    theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                let app = m[p][p];
                let aqq = m[q][q];
                for k in 0..8 {
                    if k != p && k != q {
                        let mkp = m[k][p];
                        let mkq = m[k][q];
                        m[k][p] = c * mkp - s * mkq;
                        m[p][k] = m[k][p];
                        m[k][q] = s * mkp + c * mkq;
                        m[q][k] = m[k][q];
                    }
                }
                m[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
                m[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
                m[p][q] = 0.0;
                m[q][p] = 0.0;
                for k in 0..8 {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let mut imin = 0usize;
    for i in 1..8 {
        if m[i][i] < m[imin][imin] {
            imin = i;
        }
    }
    let mut vec = [0.0_f64; 8];
    for k in 0..8 {
        vec[k] = v[k][imin];
    }
    (m[imin][imin], vec)
}
fn cholesky_logdet(a: &[[f64; 8]; 8]) -> Option<f64> {
    let mut l = [[0.0_f64; 8]; 8];
    for i in 0..8 {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if s <= 0.0 {
                    return None;
                }
                l[i][j] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    let mut ld = 0.0;
    for i in 0..8 {
        ld += 2.0 * l[i][i].ln();
    }
    Some(ld)
}
fn matmul8(a: &[[f64; 8]; 8], b: &[[f64; 8]; 8]) -> [[f64; 8]; 8] {
    let mut c = [[0.0_f64; 8]; 8];
    for i in 0..8 {
        for j in 0..8 {
            let mut s = 0.0;
            for k in 0..8 {
                s += a[i][k] * b[k][j];
            }
            c[i][j] = s;
        }
    }
    c
}
fn invert8(a: &[[f64; 8]; 8]) -> [[f64; 8]; 8] {
    let mut inv = [[0.0_f64; 8]; 8];
    for c in 0..8 {
        let mut rhs = vec![0.0_f64; 8];
        rhs[c] = 1.0;
        let m: Vec<Vec<f64>> = (0..8).map(|i| a[i].to_vec()).collect();
        let x = solve_dense(m, rhs);
        for r in 0..8 {
            inv[r][c] = x[r];
        }
    }
    inv
}
fn jacobi_eigvals(a0: &[Vec<f64>]) -> Vec<f64> {
    let n = a0.len();
    let mut a = a0.to_vec();
    for _sweep in 0..80 {
        let mut off = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                off += a[i][j] * a[i][j];
            }
        }
        if off.sqrt() < 1e-30 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p][q];
                if apq.abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    (0..n).map(|i| a[i][i]).collect()
}
fn gram_rank(gram: &[[f64; 8]; 8], tol_rel: f64) -> (usize, f64, f64) {
    let mut a = gram.to_vec();
    let max0 = (0..8).flat_map(|i| (0..8).map(move |j| gram[i][j].abs())).fold(0.0_f64, f64::max);
    if max0 == 0.0 {
        return (0, 0.0, 0.0);
    }
    let tol = tol_rel * max0.max(1e-12);
    let mut rank = 0usize;
    let mut min_piv = f64::INFINITY;
    let mut max_piv = 0.0_f64;
    for col in 0..8 {
        let mut piv = col;
        for r in (col + 1)..8 {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        if a[piv][col].abs() < tol {
            continue;
        }
        a.swap(col, piv);
        let d = a[col][col];
        min_piv = min_piv.min(d.abs());
        max_piv = max_piv.max(d.abs());
        rank += 1;
        for r in (col + 1)..8 {
            let f = a[r][col] / d;
            for c in col..8 {
                a[r][c] -= f * a[col][c];
            }
        }
    }
    (rank, if rank > 0 { min_piv } else { 0.0 }, max_piv)
}
fn rank_row(
    reps: &[Vec<Vec<f64>>],
    u: &[f64; 8],
    mons: &[[u8; 8]],
    keep: &dyn Fn(&[u8; 8]) -> bool,
) -> (usize, f64, f64) {
    let mut gram = [[0.0; 8]; 8];
    for e in mons {
        if !keep(e) {
            continue;
        }
        let col = sym_grad_column(reps, u, e);
        for i in 0..8 {
            for j in 0..8 {
                gram[i][j] += col[i] * col[j];
            }
        }
    }
    gram_rank(&gram, 1e-10)
}
fn gram_rank16(gram: &[[f64; 16]; 16], tol_rel: f64) -> (usize, f64, f64) {
    let mut a = gram.to_vec();
    let max0 = (0..16)
        .flat_map(|i| (0..16).map(move |j| gram[i][j].abs()))
        .fold(0.0_f64, f64::max);
    if max0 == 0.0 {
        return (0, 0.0, 0.0);
    }
    let tol = tol_rel * max0.max(1e-12);
    let mut rank = 0usize;
    let mut min_piv = f64::INFINITY;
    let mut max_piv = 0.0_f64;
    for col in 0..16 {
        let mut piv = col;
        for r in (col + 1)..16 {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        if a[piv][col].abs() < tol {
            continue;
        }
        a.swap(col, piv);
        let d = a[col][col];
        min_piv = min_piv.min(d.abs());
        max_piv = max_piv.max(d.abs());
        rank += 1;
        for r in (col + 1)..16 {
            let f = a[r][col] / d;
            for c in col..16 {
                a[r][c] -= f * a[col][c];
            }
        }
    }
    (rank, if rank > 0 { min_piv } else { 0.0 }, max_piv)
}
fn rank_row_joint(
    reps: &[Vec<Vec<f64>>],
    u: &[f64; 8],
    d: &[f64; 8],
    mons: &[[u8; 8]],
    keep: &dyn Fn(&[u8; 8]) -> bool,
) -> (usize, f64, f64) {
    let mut gram = [[0.0; 16]; 16];
    for e in mons {
        if !keep(e) {
            continue;
        }
        let cu = sym_grad_column(reps, u, e);
        let cd = sym_grad_column(reps, d, e);
        let mut col = [0.0; 16];
        for i in 0..8 {
            col[i] = cu[i];
            col[8 + i] = cd[i];
        }
        for i in 0..16 {
            for j in 0..16 {
                gram[i][j] += col[i] * col[j];
            }
        }
    }
    gram_rank16(&gram, 1e-10)
}
fn inv_split(reps: &[Vec<Vec<f64>>], cp: &[f64], d: usize) -> (f64, f64, f64) {
    let tot = invariant_dim(reps, d);
    let tr = cp_trace_invariants(reps, cp, d);
    (tot, (tot + tr) / 2.0, (tot - tr) / 2.0)
}

fn main() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let v = ckm(S12, S13, S23, DELTA);
    let hu = spurion_up(&v, up);
    let hd = spurion_down(&v, down);
    let sb = strict_basis();
    let cu = coeffs(&hu, &sb);
    let cd = coeffs(&hd, &sb);

    let mut gram = 0.0_f64;
    for i in 0..9 {
        for j in 0..9 {
            let want = if i == j { 1.0 } else { 0.0 };
            gram = gram.max((inner(&sb[i], &sb[j]) - want).abs());
        }
    }

    println!("# Quartic-potential invariant audit of the strict spurion multiplet (route 4, follow-up to ADR-378).");
    println!("# Strict basis S (9): 0 diag_A1, 1 realoff_A1, 2 A2_imag, 3 diag_E1, 4 diag_E2, 5 realoff_E1, 6 realoff_E2, 7 E_imag1, 8 E_imag2.");
    println!("# Trace-zero 8-space drops index 0 (diag_A1); CP signs (8): + - + + + + - - (A2 and E imaginary copies are CP-odd).");
    println!("# H_u = V^dag D_u V - D_u; H_d = V D_d V^dag - D_d; PDG CKM s12=0.2243 s13=0.00394 s23=0.0422 delta=1.144 rad; M_Z masses.");
    println!("# cols: kind,name,fields...");
    println!("check,gram,strict,{gram:.3e}");

    let perms = all_perms();
    let idx8: Vec<usize> = (1..9).collect();
    let idx9: Vec<usize> = (0..9).collect();
    let reps8: Vec<Vec<Vec<f64>>> = perms.iter().map(|&p| rep_matrix(&sb, p, &idx8)).collect();
    let reps9: Vec<Vec<Vec<f64>>> = perms.iter().map(|&p| rep_matrix(&sb, p, &idx9)).collect();
    let char8_t = mat_trace(&reps8[1]);
    let char8_c = mat_trace(&reps8[4]);
    let char9_t = mat_trace(&reps9[1]);
    let char9_c = mat_trace(&reps9[4]);
    println!(
        "check,char,tracezero8_transposition,{char8_t:.9},tracezero8_3cycle,{char8_c:.9},full9_transposition,{char9_t:.9},full9_3cycle,{char9_c:.9}"
    );

    let cp8 = [1.0, -1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0];
    let cp9 = [1.0, 1.0, -1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0];
    let mut cp_commute = 0.0_f64;
    for i in 0..8 {
        for j in 0..8 {
            cp_commute = cp_commute
                .max((cp8[i] * reps8[1][i][j] - reps8[1][i][j] * cp8[j]).abs());
            cp_commute = cp_commute
                .max((cp8[i] * reps8[4][i][j] - reps8[4][i][j] * cp8[j]).abs());
        }
    }
    for i in 0..9 {
        for j in 0..9 {
            cp_commute = cp_commute
                .max((cp9[i] * reps9[1][i][j] - reps9[1][i][j] * cp9[j]).abs());
            cp_commute = cp_commute
                .max((cp9[i] * reps9[4][i][j] - reps9[4][i][j] * cp9[j]).abs());
        }
    }
    println!("check,cp_commute,{cp_commute:.3e}");

    let d1_8 = invariant_dim(&reps8, 1);
    let d2_8 = invariant_dim(&reps8, 2);
    let d3_8 = invariant_dim(&reps8, 3);
    let d4_8 = invariant_dim(&reps8, 4);
    let d1_9 = invariant_dim(&reps9, 1);
    let d2_9 = invariant_dim(&reps9, 2);
    let d3_9 = invariant_dim(&reps9, 3);
    let d4_9 = invariant_dim(&reps9, 4);
    println!(
        "invariant,tracezero8,d1,{d1_8:.6},d2,{d2_8:.6},d3,{d3_8:.6},d4,{d4_8:.6}"
    );
    println!(
        "invariant,full9,d1,{d1_9:.6},d2,{d2_9:.6},d3,{d3_9:.6},d4,{d4_9:.6}"
    );
    let tr_cp_q = cp_trace_invariants(&reps8, &cp8, 4);
    println!(
        "invariant,cp_tracezero8_quartic,total,{d4_8:.6},trace_cp,{tr_cp_q:.6},even,{:.6},odd,{:.6}",
        (d4_8 + tr_cp_q) / 2.0,
        (d4_8 - tr_cp_q) / 2.0
    );

    // CP-odd fractions of the exact spurions
    for (name, c) in [("up", cu), ("down", cd)] {
        let tot: f64 = (1..9).map(|k| c[k] * c[k]).sum();
        let odd = c[2] * c[2] + c[7] * c[7] + c[8] * c[8];
        let even = tot - odd;
        println!(
            "cpfraction,{name},cp_odd,{odd:.9},total,{tot:.9},frac,{:.9},cp_even_frac,{:.9}",
            odd / tot,
            even / tot
        );
    }

    // E-copy orientation angles in the strict basis
    for (name, c) in [("up", cu), ("down", cd)] {
        let a_diag = angle_deg(c[4], c[3]);
        let a_real = angle_deg(c[6], c[5]);
        let a_imag = angle_deg(c[8], c[7]);
        let rd = mod180(a_diag - a_real);
        let rr = 0.0;
        let ri = mod180(a_imag - a_real);
        let spread = rd.max(rr).max(ri) - rd.min(rr).min(ri);
        println!(
            "angle,{name},diag,{a_diag:.6},realoff,{a_real:.6},imag,{a_imag:.6},rel_diag,{rd:.6},rel_realoff,{rr:.6},rel_imag,{ri:.6},spread_mod180,{spread:.6}"
        );
    }
    // per-copy down-up offsets (mod 180)
    let off = |i1: usize, i2: usize| -> f64 {
        mod180(angle_deg(cd[i2], cd[i1]) - angle_deg(cu[i2], cu[i1]))
    };
    let off_d = off(3, 4);
    let off_r = off(5, 6);
    let off_i = off(7, 8);
    println!(
        "angle,down_minus_up_mod180,diag,{off_d:.6},realoff,{off_r:.6},imag,{off_i:.6},spread,{:.6}",
        off_d.max(off_r).max(off_i) - off_d.min(off_r).min(off_i)
    );

    // Exact strict scale ratios (reference)
    let scale = |idx: &[usize]| -> (f64, f64, f64) {
        let vu: Vec<f64> = idx.iter().map(|&k| cu[k]).collect();
        let vd: Vec<f64> = idx.iter().map(|&k| cd[k]).collect();
        let nu: f64 = vu.iter().map(|x| x * x).sum::<f64>().sqrt();
        let nd: f64 = vd.iter().map(|x| x * x).sum::<f64>().sqrt();
        let c = vu.iter().zip(vd.iter()).map(|(a, b)| a * b).sum::<f64>() / (nu * nu);
        (c, nu, nd)
    };
    let (ca1, nu1, nd1) = scale(&[1]);
    let (ca2, nu2, nd2) = scale(&[2]);
    let (ce, nne, nde) = scale(&[3, 4, 5, 6, 7, 8]);
    println!(
        "scale,strict,A1,c,{ca1:.9},norm_up,{nu1:.9},norm_down,{nd1:.9},A2,c,{ca2:.9},norm_up,{nu2:.9},norm_down,{nd2:.9},E,c,{ce:.9},norm_up,{nne:.9},norm_down,{nde:.9}"
    );
    println!(
        "ratio,strict,A1_over_E,{:.9},A2_over_E,{:.9},A1_over_A2,{:.9}",
        ca1 / ce,
        ca2 / ce,
        ca1 / ca2
    );

    // Stationarity-rank test: gradient map from S3-invariant polynomial coefficients
    // (degrees 2-4) to the 8 gradient components at the exact spurion directions.
    let m2 = monomials(2);
    let m3 = monomials(3);
    let m4 = monomials(4);
    let mut m234 = Vec::new();
    m234.extend(&m2);
    m234.extend(&m3);
    m234.extend(&m4);
    let mut m24 = Vec::new();
    m24.extend(&m2);
    m24.extend(&m4);
    let cp_sign_mon = |e: &[u8; 8]| -> f64 {
        let neg = e[1] as u32 + e[6] as u32 + e[7] as u32;
        if neg % 2 == 0 {
            1.0
        } else {
            -1.0
        }
    };
    for (name, c) in [("up", cu), ("down", cd)] {
        let mut u = [0.0; 8];
        let nu = (1..9).map(|k| c[k] * c[k]).sum::<f64>().sqrt();
        for k in 0..8 {
            u[k] = c[k + 1] / nu;
        }
        let (r_all, pmin, pmax) = rank_row(&reps8, &u, &m234, &|_| true);
        let (r_even, _, _) = rank_row(&reps8, &u, &m234, &|e| cp_sign_mon(e) > 0.0);
        let (r_odd, _, _) = rank_row(&reps8, &u, &m234, &|e| cp_sign_mon(e) < 0.0);
        let (r_24even, _, _) = rank_row(&reps8, &u, &m24, &|e| cp_sign_mon(e) > 0.0);
        println!(
            "rank,{name},all_d234,{r_all},piv_min,{pmin:.6e},piv_max,{pmax:.6e},cp_even,{r_even},cp_odd,{r_odd},d24_cp_even,{r_24even}"
        );
    }

    // Standardized E-copy orientations (align realoff/imag copies to the diag copy's S3 basis)
    let s3 = 3.0_f64.sqrt() / 2.0;
    let q_real = [[-0.5, -s3], [-s3, 0.5]];
    let q_imag = [[-0.5, s3], [-s3, -0.5]];
    let apply2 = |q: [[f64; 2]; 2], v: [f64; 2]| -> [f64; 2] {
        [q[0][0] * v[0] + q[0][1] * v[1], q[1][0] * v[0] + q[1][1] * v[1]]
    };
    for (name, c) in [("up", cu), ("down", cd)] {
        let v0 = [c[3], c[4]];
        let v1 = apply2(q_real, [c[5], c[6]]);
        let v2 = apply2(q_imag, [c[7], c[8]]);
        let a0 = angle_deg(v0[1], v0[0]);
        let a1 = angle_deg(v1[1], v1[0]);
        let a2 = angle_deg(v2[1], v2[0]);
        let m0 = mod180(a0);
        let m1 = mod180(a1);
        let m2v = mod180(a2);
        let spread = m0.max(m1).max(m2v) - m0.min(m1).min(m2v);
        let vs = [v0, v1, v2];
        let mut g00 = 0.0_f64;
        let mut g01 = 0.0_f64;
        let mut g11 = 0.0_f64;
        let mut tr2 = 0.0_f64;
        for v in vs {
            g00 += v[0] * v[0];
            g01 += v[0] * v[1];
            g11 += v[1] * v[1];
            tr2 += v[0] * v[0] + v[1] * v[1];
        }
        let tr = g00 + g11;
        let det = g00 * g11 - g01 * g01;
        let disc = (tr * tr - 4.0 * det).max(0.0).sqrt();
        let lmax = 0.5 * (tr + disc);
        let resid = 1.0 - lmax / tr2;
        println!(
            "std_angle,{name},diag,{a0:.6},realoff,{a1:.6},imag,{a2:.6},mod_diag,{m0:.6},mod_realoff,{m1:.6},mod_imag,{m2v:.6},spread_mod180,{spread:.6},fit_lmax,{lmax:.9},fit_trace,{tr2:.9},fit_resid,{resid:.9}"
        );
    }

    // By-degree and joint up+down stationarity ranks (unit normalized directions)
    let m1 = monomials(1);
    let mut m23 = Vec::new();
    m23.extend(&m2);
    m23.extend(&m3);
    let mut m34 = Vec::new();
    m34.extend(&m3);
    m34.extend(&m4);
    let (t1, e1, o1) = inv_split(&reps8, &cp8, 1);
    let (t2, e2, o2) = inv_split(&reps8, &cp8, 2);
    let (t3, e3, o3) = inv_split(&reps8, &cp8, 3);
    let (t4, e4, o4) = inv_split(&reps8, &cp8, 4);
    println!(
        "rankdeg,inv,tracezero8,d1_all,{t1:.6},d1_even,{e1:.6},d1_odd,{o1:.6},d2_all,{t2:.6},d2_even,{e2:.6},d2_odd,{o2:.6},d3_all,{t3:.6},d3_even,{e3:.6},d3_odd,{o3:.6},d4_all,{t4:.6},d4_even,{e4:.6},d4_odd,{o4:.6}"
    );
    let inv_of = |degs: &[usize]| -> (f64, f64, f64) {
        let table = [(t1, e1, o1), (t2, e2, o2), (t3, e3, o3), (t4, e4, o4)];
        let mut tot = 0.0;
        let mut even = 0.0;
        let mut odd = 0.0;
        for &d in degs {
            tot += table[d - 1].0;
            even += table[d - 1].1;
            odd += table[d - 1].2;
        }
        (tot, even, odd)
    };
    let mut u_up = [0.0; 8];
    let mut u_dn = [0.0; 8];
    let nu_u = (1..9).map(|k| cu[k] * cu[k]).sum::<f64>().sqrt();
    let nu_d = (1..9).map(|k| cd[k] * cd[k]).sum::<f64>().sqrt();
    for k in 0..8 {
        u_up[k] = cu[k + 1] / nu_u;
        u_dn[k] = cd[k + 1] / nu_d;
    }
    for (name, u) in [("up", &u_up), ("down", &u_dn)] {
        let mut row = format!("rankdeg,{name}");
        for (dname, mons) in [("d1", &m1), ("d2", &m2), ("d3", &m3), ("d4", &m4)] {
            let (ra, _, _) = rank_row(&reps8, u, mons, &|_| true);
            let (re, _, _) = rank_row(&reps8, u, mons, &|e| cp_sign_mon(e) > 0.0);
            let (ro, _, _) = rank_row(&reps8, u, mons, &|e| cp_sign_mon(e) < 0.0);
            row.push_str(&format!(",{dname}_all,{ra},{dname}_even,{re},{dname}_odd,{ro}"));
        }
        println!("{row}");
    }
    let subsets: [(&str, &[[u8; 8]], &[usize]); 7] = [
        ("d2", m2.as_slice(), &[2]),
        ("d3", m3.as_slice(), &[3]),
        ("d4", m4.as_slice(), &[4]),
        ("d23", m23.as_slice(), &[2, 3]),
        ("d24", m24.as_slice(), &[2, 4]),
        ("d34", m34.as_slice(), &[3, 4]),
        ("d234", m234.as_slice(), &[2, 3, 4]),
    ];
    for (sub, mons, degs) in subsets {
        let (tot, ev, od) = inv_of(degs);
        let (ra, _, _) = rank_row_joint(&reps8, &u_up, &u_dn, mons, &|_| true);
        let (re, _, _) = rank_row_joint(&reps8, &u_up, &u_dn, mons, &|e| cp_sign_mon(e) > 0.0);
        let (ro, _, _) = rank_row_joint(&reps8, &u_up, &u_dn, mons, &|e| cp_sign_mon(e) < 0.0);
        println!(
            "joint_unit,{sub},all_rank,{ra},all_inv,{tot:.6},all_nullity,{:.6},even_rank,{re},even_inv,{ev:.6},even_nullity,{:.6},odd_rank,{ro},odd_inv,{od:.6},odd_nullity,{:.6}",
            tot - ra as f64,
            ev - re as f64,
            od - ro as f64
        );
    }

    let mut t1 = vec![0.0; 44];
    for i in 0..8 {
        t1[8 + pack_pos(i, i)] = 1.0;
    }
    let mut t88 = vec![0.0; 88];
    t88[..44].copy_from_slice(&t1);
    t88[44..].copy_from_slice(&t1);
    let mut jets: Vec<(usize, Vec<f64>, Vec<f64>)> = Vec::new();
    let mut jet_exp: Vec<[u8; 8]> = Vec::new();
    for (deg, mons_d) in [(2usize, &m2), (3, &m3), (4, &m4)] {
        for e in mons_d {
            let gu = sym_grad_column(&reps8, &u_up, e);
            let hu = sym_hess_column(&reps8, &u_up, e);
            let gd = sym_grad_column(&reps8, &u_dn, e);
            let hd = sym_hess_column(&reps8, &u_dn, e);
            jets.push((deg, pack_jet(&gu, &hu), pack_jet(&gd, &hd)));
            jet_exp.push(*e);
        }
    }
    let cols_up: Vec<Vec<f64>> = jets.iter().map(|(_, u, _)| u.clone()).collect();
    let cols_dn: Vec<Vec<f64>> = jets.iter().map(|(_, _, d)| d.clone()).collect();
    let (ru, resu) = gs_rank_resid(&cols_up, &t1, 1e-9);
    let (rd, resd) = gs_rank_resid(&cols_dn, &t1, 1e-9);
    println!(
        "jet_single,up_rank,{ru},up_identity_resid,{resu:.6e},down_rank,{rd},down_identity_resid,{resd:.6e}"
    );
    let joint_all: Vec<Vec<f64>> = jets
        .iter()
        .map(|(_, u, d)| {
            let mut v = Vec::with_capacity(88);
            v.extend_from_slice(u);
            v.extend_from_slice(d);
            v
        })
        .collect();
    let (rj, resj) = gs_rank_resid(&joint_all, &t88, 1e-9);
    println!("jet_joint,all_d234,rank,{rj},identity_resid,{resj:.6e}");
    let jet_subsets: [(&str, &[usize]); 7] = [
        ("d2", &[2]),
        ("d3", &[3]),
        ("d4", &[4]),
        ("d23", &[2, 3]),
        ("d24", &[2, 4]),
        ("d34", &[3, 4]),
        ("d234", &[2, 3, 4]),
    ];
    for (sub, degs) in jet_subsets {
        let cols_sub: Vec<Vec<f64>> = jets
            .iter()
            .filter(|(deg, _, _)| degs.contains(deg))
            .map(|(_, u, d)| {
                let mut v = Vec::with_capacity(88);
                v.extend_from_slice(u);
                v.extend_from_slice(d);
                v
            })
            .collect();
        let (r, res) = gs_rank_resid(&cols_sub, &t88, 1e-9);
        println!("jet_deg,{sub},rank,{r},identity_resid,{res:.6e}");
    }
    let jet_degs: Vec<usize> = jets.iter().map(|(deg, _, _)| *deg).collect();
    let (sel, rels, final_rel) = omp_sparse(&joint_all, &t88, 85, 1e-12);
    for (step, (j, rel)) in sel.iter().zip(rels.iter()).enumerate() {
        println!(
            "jet_omp,step,{},rel_resid,{:.6e},deg,{}",
            step + 1,
            rel,
            jet_degs[*j]
        );
    }
    let mut dc = [0usize; 5];
    for j in &sel {
        dc[jet_degs[*j]] += 1;
    }
    let thresholds: [(&str, f64); 6] = [
        ("0p1", 1e-1),
        ("0p01", 1e-2),
        ("1e-3", 1e-3),
        ("1e-4", 1e-4),
        ("1e-6", 1e-6),
        ("1e-10", 1e-10),
    ];
    let mut th_parts = String::new();
    for (name, th) in thresholds {
        let first = rels
            .iter()
            .position(|x| *x < th)
            .map(|p| (p + 1).to_string())
            .unwrap_or_else(|| "none".to_string());
        th_parts.push_str(&format!(",{name},{first}"));
    }
    println!(
        "jet_omp_summary,support,{},final_rel_resid,{:.6e},d2,{},d3,{},d4,{}{}",
        sel.len(),
        final_rel,
        dc[2],
        dc[3],
        dc[4],
        th_parts
    );
    let sel_cols: Vec<Vec<f64>> = sel.iter().map(|&j| joint_all[j].clone()).collect();
    let (cf, coef_resid) = solve_sparse_qr(&sel_cols, &t88);
    let cnorm = norm_vec(&cf);
    let mut cmax = f64::NEG_INFINITY;
    let mut cmin = f64::INFINITY;
    for v in &cf {
        cmax = cmax.max(*v);
        cmin = cmin.min(*v);
    }
    println!(
        "jet_omp_coef,rel_resid,{coef_resid:.6e},coef_norm,{cnorm:.6e},coef_max,{cmax:.6e},coef_min,{cmin:.6e}"
    );
    let sel_exp: Vec<[u8; 8]> = sel.iter().map(|&j| jet_exp[j]).collect();
    let sel_deg: Vec<usize> = sel.iter().map(|&j| jet_degs[j]).collect();
    for (name, x) in [("up", &u_up), ("down", &u_dn)] {
        let mut f2 = 0.0;
        let mut f3 = 0.0;
        let mut f4 = 0.0;
        for j in 0..sel.len() {
            let v = cf[j] * eval_sym_mon(&reps8, x, &sel_exp[j]);
            match sel_deg[j] {
                2 => f2 += v,
                3 => f3 += v,
                4 => f4 += v,
                _ => {}
            }
        }
        println!(
            "jet_pot,{name},F2,{f2:.9},F3,{f3:.9},F4,{f4:.9},total,{:.9}",
            f2 + f3 + f4
        );
    }
    let q_terms: Vec<(f64, [u8; 8])> = (0..sel.len())
        .filter(|&j| sel_deg[j] == 4)
        .map(|j| (cf[j], sel_exp[j]))
        .collect();
    let eval_f4 = |x: &[f64; 8]| -> f64 {
        let mut s = 0.0;
        for (cj, e) in &q_terms {
            s += cj * eval_sym_mon(&reps8, x, e);
        }
        s
    };
    let grad_f4 = |x: &[f64; 8]| -> [f64; 8] {
        let mut g = [0.0; 8];
        for (cj, e) in &q_terms {
            let ge = sym_grad_column(&reps8, x, e);
            for k in 0..8 {
                g[k] += cj * ge[k];
            }
        }
        g
    };
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut next_u = || -> f64 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        ((state >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let nsamp = 20000usize;
    let mut f4_min = f64::INFINITY;
    let mut f4_max = f64::NEG_INFINITY;
    let mut f4_sum = 0.0;
    let mut best_x = [0.0; 8];
    for _ in 0..nsamp {
        let mut x = [0.0; 8];
        for k in 0..4 {
            let u1 = next_u().max(1e-300);
            let u2 = next_u();
            let rad = (-2.0 * u1.ln()).sqrt();
            let ang = 2.0 * std::f64::consts::PI * u2;
            x[2 * k] = rad * ang.cos();
            x[2 * k + 1] = rad * ang.sin();
        }
        let nx = norm_vec(&x);
        if nx > 0.0 {
            for k in 0..8 {
                x[k] /= nx;
            }
        }
        let f = eval_f4(&x);
        f4_sum += f;
        if f < f4_min {
            f4_min = f;
            best_x = x;
        }
        if f > f4_max {
            f4_max = f;
        }
    }
    let mut bestv = best_x;
    let mut bestf = f4_min;
    for _ in 0..400 {
        let mut g = grad_f4(&bestv);
        let gx = dot_vec(&g, &bestv);
        for k in 0..8 {
            g[k] -= gx * bestv[k];
        }
        let mut lr = 0.002;
        for _ in 0..20 {
            let mut cand = [0.0; 8];
            for k in 0..8 {
                cand[k] = bestv[k] - lr * g[k];
            }
            let nc = norm_vec(&cand);
            if nc > 0.0 {
                for k in 0..8 {
                    cand[k] /= nc;
                }
            }
            let fc = eval_f4(&cand);
            if fc < bestf {
                bestv = cand;
                bestf = fc;
                break;
            }
            lr *= 0.5;
        }
    }
    let f4_mean = f4_sum / (nsamp as f64);
    let verdict = if bestf < 0.0 && f4_min < 0.0 {
        "indefinite_unbounded"
    } else if bestf > 0.0 && f4_min > 0.0 {
        "sampled_positive"
    } else {
        "mixed_or_zero"
    };
    println!(
        "jet_f4,random_min,{f4_min:.6e},random_max,{f4_max:.6e},random_mean,{f4_mean:.6e},refined_min,{bestf:.6e},samples,{nsamp},verdict,{verdict}"
    );
    let mu = 300000.0_f64;
    let m23: Vec<[u8; 8]> = m2.iter().chain(m3.iter()).copied().collect();
    let mut gcols: Vec<Vec<f64>> = Vec::with_capacity(m23.len());
    for e in &m23 {
        let gu = sym_grad_column(&reps8, &u_up, e);
        let gd = sym_grad_column(&reps8, &u_dn, e);
        let mut v = Vec::with_capacity(16);
        v.extend_from_slice(&gu);
        v.extend_from_slice(&gd);
        gcols.push(v);
    }
    let mut rhs = vec![0.0_f64; 16];
    for (cj, e) in &q_terms {
        let gu = sym_grad_column(&reps8, &u_up, e);
        let gd = sym_grad_column(&reps8, &u_dn, e);
        for k in 0..8 {
            rhs[k] -= cj * gu[k];
            rhs[8 + k] -= cj * gd[k];
        }
    }
    for k in 0..8 {
        rhs[k] -= 4.0 * mu * u_up[k];
        rhs[8 + k] -= 4.0 * mu * u_dn[k];
    }
    let mut ggt = vec![vec![0.0_f64; 16]; 16];
    for col in &gcols {
        for i in 0..16 {
            for j in 0..16 {
                ggt[i][j] += col[i] * col[j];
            }
        }
    }
    let lam = solve_dense(ggt, rhs.clone());
    let mut alpha23 = vec![0.0_f64; gcols.len()];
    for (ci, col) in gcols.iter().enumerate() {
        let mut s = 0.0;
        for i in 0..16 {
            s += lam[i] * col[i];
        }
        alpha23[ci] = s;
    }
    let mut fit = vec![0.0_f64; 16];
    for (ci, col) in gcols.iter().enumerate() {
        for i in 0..16 {
            fit[i] += alpha23[ci] * col[i];
        }
    }
    let gres: f64 = (0..16).map(|i| (fit[i] - rhs[i]).powi(2)).sum::<f64>().sqrt();
    let anorm = norm_vec(&alpha23);
    let f4_new_rand_min = f4_min + mu;
    let f4_new_ref_min = bestf + mu;
    let mut h_vals: Vec<(f64, f64)> = Vec::new();
    for (name, x) in [("up", &u_up), ("down", &u_dn)] {
        let mut h = [[0.0_f64; 8]; 8];
        for (cj, e) in &q_terms {
            let he = sym_hess_column(&reps8, x, e);
            for i in 0..8 {
                for j in 0..8 {
                    h[i][j] += cj * he[i][j];
                }
            }
        }
        let r2 = dot_vec(x, x);
        for i in 0..8 {
            for j in 0..8 {
                h[i][j] += mu * (8.0 * x[i] * x[j] + if i == j { 4.0 * r2 } else { 0.0 });
            }
        }
        for (ci, e) in m23.iter().enumerate() {
            let he = sym_hess_column(&reps8, x, e);
            for i in 0..8 {
                for j in 0..8 {
                    h[i][j] += alpha23[ci] * he[i][j];
                }
            }
        }
        let ev = sym_eigvals(&h);
        let mut mn = ev[0];
        let mut mx = ev[0];
        for v in ev {
            mn = mn.min(v);
            mx = mx.max(v);
        }
        println!("jet_tail_hess,{name},min_eig,{mn:.6e},max_eig,{mx:.6e}");
        h_vals.push((mn, mx));
    }
    let psd = h_vals.iter().all(|(mn, _)| *mn > 0.0);
    println!(
        "jet_tail,mu,{mu:.1},grad_resid,{gres:.6e},alpha_norm,{anorm:.6e},F4_new_random_min,{f4_new_rand_min:.6e},F4_new_refined_min,{f4_new_ref_min:.6e},hess_up_min,{:.6e},hess_up_max,{:.6e},hess_down_min,{:.6e},hess_down_max,{:.6e},psd,{psd}",
        h_vals[0].0, h_vals[0].1, h_vals[1].0, h_vals[1].1
    );
    for (name, x) in [("up", &u_up), ("down", &u_dn)] {
        let mut f4n = 0.0;
        for (cj, e) in &q_terms {
            f4n += cj * eval_sym_mon(&reps8, x, e);
        }
        f4n += mu * dot_vec(x, x).powi(2);
        let mut f2 = 0.0;
        let mut f3 = 0.0;
        for (ci, e) in m23.iter().enumerate() {
            let v = alpha23[ci] * eval_sym_mon(&reps8, x, e);
            if e.iter().map(|&q| q as usize).sum::<usize>() == 2 {
                f2 += v;
            } else {
                f3 += v;
            }
        }
        let total = f2 + f3 + f4n;
        println!(
            "jet_tail_pot,{name},F2,{f2:.6e},F3,{f3:.6e},F4,{f4n:.6e},total,{total:.6e}"
        );
    }
    let n23 = m23.len();
    let npt = 100usize;
    let mut vals23 = vec![vec![0.0_f64; n23]; npt];
    for ip in 0..npt {
        loop {
            let mut x = [0.0_f64; 8];
            let mut s2 = 0.0;
            for k in 0..8 {
                let v = 2.0 * next_u() - 1.0;
                x[k] = v;
                s2 += v * v;
            }
            if s2 > 1e-6 {
                let inv = 1.0 / s2.sqrt();
                let rad = 0.4 + 1.2 * next_u();
                for k in 0..8 {
                    x[k] = x[k] * inv * rad;
                }
                for j in 0..n23 {
                    vals23[ip][j] = eval_sym_mon(&reps8, &x, &m23[j]);
                }
                break;
            }
        }
    }
    let mut colnorm = vec![0.0_f64; n23];
    for j in 0..n23 {
        let mut s = 0.0;
        for ip in 0..npt {
            s += vals23[ip][j] * vals23[ip][j];
        }
        colnorm[j] = s.sqrt();
    }
    let mut order: Vec<usize> = (0..n23).collect();
    order.sort_by(|&a, &b| colnorm[b].partial_cmp(&colnorm[a]).unwrap());
    let mut bvecs: Vec<Vec<f64>> = Vec::new();
    let mut bidx23: Vec<usize> = Vec::new();
    for &j in &order {
        if colnorm[j] <= 1e-10 {
            continue;
        }
        let mut v: Vec<f64> = vals23.iter().map(|row| row[j] / colnorm[j]).collect();
        for _ in 0..2 {
            for q in &bvecs {
                let pr = dot_vec(&v, q);
                for k in 0..npt {
                    v[k] -= pr * q[k];
                }
            }
        }
        let nv = norm_vec(&v);
        if nv > 1e-8 {
            let inv = 1.0 / nv;
            for k in 0..npt {
                v[k] *= inv;
            }
            bvecs.push(v);
            bidx23.push(j);
        }
        if bidx23.len() == 29 {
            break;
        }
    }
    let nb = bidx23.len();
    let bexp: Vec<[u8; 8]> = bidx23.iter().map(|&j| m23[j]).collect();
    let mut gcols23: Vec<Vec<f64>> = Vec::with_capacity(nb);
    for e in &bexp {
        let gu = sym_grad_column(&reps8, &u_up, e);
        let gd = sym_grad_column(&reps8, &u_dn, e);
        let mut v = Vec::with_capacity(16);
        v.extend_from_slice(&gu);
        v.extend_from_slice(&gd);
        gcols23.push(v);
    }
    let mut grows = vec![vec![0.0_f64; nb]; 16];
    for j in 0..nb {
        for i in 0..16 {
            grows[i][j] = gcols23[j][i];
        }
    }
    let null_basis_raw = nullspace_rref(grows, nb);
    let mut null_basis: Vec<Vec<f64>> = Vec::new();
    for v in null_basis_raw {
        let mut u = v;
        for _ in 0..2 {
            for q in &null_basis {
                let pr = dot_vec(&u, q);
                for j in 0..nb {
                    u[j] -= pr * q[j];
                }
            }
        }
        let nu = norm_vec(&u);
        if nu > 1e-12 {
            let inv = 1.0 / nu;
            for j in 0..nb {
                u[j] *= inv;
            }
            null_basis.push(u);
        }
    }
    let ndim = null_basis.len();
    let mut ggt23 = vec![vec![0.0_f64; 16]; 16];
    for col in &gcols23 {
        for i in 0..16 {
            for j in 0..16 {
                ggt23[i][j] += col[i] * col[j];
            }
        }
    }
    let lam23 = solve_dense(ggt23, rhs.clone());
    let mut alpha0_23 = vec![0.0_f64; nb];
    for (ci, col) in gcols23.iter().enumerate() {
        let mut s = 0.0;
        for i in 0..16 {
            s += lam23[i] * col[i];
        }
        alpha0_23[ci] = s;
    }
    let mut hbu: Vec<[[f64; 8]; 8]> = Vec::with_capacity(nb);
    let mut hbd: Vec<[[f64; 8]; 8]> = Vec::with_capacity(nb);
    for e in &bexp {
        hbu.push(sym_hess_column(&reps8, &u_up, e));
        hbd.push(sym_hess_column(&reps8, &u_dn, e));
    }
    let mut hq_u = [[0.0_f64; 8]; 8];
    let mut hq_d = [[0.0_f64; 8]; 8];
    for (cj, e) in &q_terms {
        let hu = sym_hess_column(&reps8, &u_up, e);
        let hd = sym_hess_column(&reps8, &u_dn, e);
        for i in 0..8 {
            for j in 0..8 {
                hq_u[i][j] += cj * hu[i][j];
                hq_d[i][j] += cj * hd[i][j];
            }
        }
    }
    let r2u = dot_vec(&u_up, &u_up);
    let r2d = dot_vec(&u_dn, &u_dn);
    for i in 0..8 {
        for j in 0..8 {
            hq_u[i][j] += mu * (8.0 * u_up[i] * u_up[j] + if i == j { 4.0 * r2u } else { 0.0 });
            hq_d[i][j] += mu * (8.0 * u_dn[i] * u_dn[j] + if i == j { 4.0 * r2d } else { 0.0 });
        }
    }
    let mut h0u = hq_u;
    let mut h0d = hq_d;
    for j in 0..nb {
        let c = alpha0_23[j];
        for i in 0..8 {
            for jj in 0..8 {
                h0u[i][jj] += c * hbu[j][i][jj];
                h0d[i][jj] += c * hbd[j][i][jj];
            }
        }
    }
    let mut hm_u = vec![[[0.0_f64; 8]; 8]; ndim];
    let mut hm_d = vec![[[0.0_f64; 8]; 8]; ndim];
    for k in 0..ndim {
        for j in 0..nb {
            let c = null_basis[k][j];
            if c != 0.0 {
                for i in 0..8 {
                    for jj in 0..8 {
                        hm_u[k][i][jj] += c * hbu[j][i][jj];
                        hm_d[k][i][jj] += c * hbd[j][i][jj];
                    }
                }
            }
        }
    }
    let eval_obj = |b: &[f64]| -> (f64, f64, f64, f64) {
        let mut hu = h0u;
        let mut hd = h0d;
        for k in 0..ndim {
            let bk = b[k];
            for i in 0..8 {
                for j in 0..8 {
                    hu[i][j] += bk * hm_u[k][i][j];
                    hd[i][j] += bk * hm_d[k][i][j];
                }
            }
        }
        let eu = sym_eigvals(&hu);
        let ed = sym_eigvals(&hd);
        let mut umin = eu[0];
        let mut umax = eu[0];
        for v in eu {
            umin = umin.min(v);
            umax = umax.max(v);
        }
        let mut dmin = ed[0];
        let mut dmax = ed[0];
        for v in ed {
            dmin = dmin.min(v);
            dmax = dmax.max(v);
        }
        (umin, umax, dmin, dmax)
    };
    let mut best_val = f64::NEG_INFINITY;
    let mut best_beta = vec![0.0_f64; ndim];
    let mut rng2: u64 = 0x1234_5678_9ABC_DEF1;
    let mut next_r = || -> f64 {
        rng2 ^= rng2 << 13;
        rng2 ^= rng2 >> 7;
        rng2 ^= rng2 << 17;
        ((rng2 >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let trial_cfg: [(f64, bool); 3] = [(2.0e6, false), (5.0e5, false), (2.0e6, true)];
    for &(ca, rand_start) in &trial_cfg {
        let mut beta = vec![0.0_f64; ndim];
        if rand_start {
            for k in 0..ndim {
                beta[k] = (2.0 * next_r() - 1.0) * 1.7e6;
            }
        }
        for k in 0..12000 {
            let mut hu = h0u;
            let mut hd = h0d;
            for j in 0..ndim {
                let bj = beta[j];
                for i in 0..8 {
                    for jj in 0..8 {
                        hu[i][jj] += bj * hm_u[j][i][jj];
                        hd[i][jj] += bj * hm_d[j][i][jj];
                    }
                }
            }
            let (eu, vu) = sym_min_eigvec(&hu);
            let (ed, vd) = sym_min_eigvec(&hd);
            let (val, vec, is_up) = if eu <= ed {
                (eu, vu, true)
            } else {
                (ed, vd, false)
            };
            if val > best_val {
                best_val = val;
                best_beta = beta.clone();
            }
            let mut g = vec![0.0_f64; ndim];
            for j in 0..ndim {
                let mat = if is_up { &hm_u[j] } else { &hm_d[j] };
                let mut s = 0.0;
                for a in 0..8 {
                    let mut row = 0.0;
                    for b in 0..8 {
                        row += mat[a][b] * vec[b];
                    }
                    s += vec[a] * row;
                }
                g[j] = s;
            }
            let gn = norm_vec(&g);
            if gn > 0.0 {
                let step = ca / ((k as f64 + 1.0).sqrt());
                for j in 0..ndim {
                    beta[j] += step * g[j] / gn;
                }
            }
        }
    }
    let beta = best_beta;
    let o = eval_obj(&beta);
    let mut alpha = alpha0_23.clone();
    for k in 0..ndim {
        let bk = beta[k];
        for j in 0..nb {
            alpha[j] += bk * null_basis[k][j];
        }
    }
    let anorm = norm_vec(&alpha);
    let bnorm = norm_vec(&beta);
    let mut fit23 = vec![0.0_f64; 16];
    for (j, col) in gcols23.iter().enumerate() {
        for i in 0..16 {
            fit23[i] += alpha[j] * col[i];
        }
    }
    let gres23: f64 = (0..16).map(|i| (fit23[i] - rhs[i]).powi(2)).sum::<f64>().sqrt();
    let minall = o.0.min(o.2);
    let psd = o.0 > 0.0 && o.2 > 0.0;
    println!(
        "jet_nullopt,basis,{nb},grad_rank,{},null_dim,{ndim},grad_resid,{gres23:.6e},alpha_norm,{anorm:.6e},beta_norm,{bnorm:.6e},opt_min_eig,{minall:.6e},up_min,{:.6e},up_max,{:.6e},down_min,{:.6e},down_max,{:.6e},psd,{psd}",
        nb - ndim,
        o.0, o.1, o.2, o.3
    );
    for (name, x) in [("up", &u_up), ("down", &u_dn)] {
        let mut f2 = 0.0;
        let mut f3 = 0.0;
        for (j, e) in bexp.iter().enumerate() {
            let v = alpha[j] * eval_sym_mon(&reps8, x, e);
            if e.iter().map(|&q| q as usize).sum::<usize>() == 2 {
                f2 += v;
            } else {
                f3 += v;
            }
        }
        let mut f4n = 0.0;
        for (cj, e) in &q_terms {
            f4n += cj * eval_sym_mon(&reps8, x, e);
        }
        f4n += mu * dot_vec(x, x).powi(2);
        let total = f2 + f3 + f4n;
        println!(
            "jet_nullpot,{name},F2,{f2:.6e},F3,{f3:.6e},F4,{f4n:.6e},total,{total:.6e}"
        );
    }
    let mut hu_final = h0u;
    let mut hd_final = h0d;
    for k in 0..ndim {
        let bk = beta[k];
        for i in 0..8 {
            for j in 0..8 {
                hu_final[i][j] += bk * hm_u[k][i][j];
                hd_final[i][j] += bk * hm_d[k][i][j];
            }
        }
    }
    let mut scale_mins: Vec<(f64, f64, f64)> = Vec::new();
    for s in [0.99_f64, 1.0, 1.01] {
        let mut hs_u = [[0.0_f64; 8]; 8];
        let mut hs_d = [[0.0_f64; 8]; 8];
        for i in 0..8 {
            for j in 0..8 {
                hs_u[i][j] = hq_u[i][j] + s * (hu_final[i][j] - hq_u[i][j]);
                hs_d[i][j] = hq_d[i][j] + s * (hd_final[i][j] - hq_d[i][j]);
            }
        }
        let eu = sym_eigvals(&hs_u);
        let ed = sym_eigvals(&hs_d);
        let mut up_min = eu[0];
        let mut up_max = eu[0];
        for v in eu {
            up_min = up_min.min(v);
            up_max = up_max.max(v);
        }
        let mut dn_min = ed[0];
        let mut dn_max = ed[0];
        for v in ed {
            dn_min = dn_min.min(v);
            dn_max = dn_max.max(v);
        }
        scale_mins.push((s, up_min, dn_min));
        println!(
            "jet_scale,scale,{s:.2},up_min,{up_min:.6e},up_max,{up_max:.6e},down_min,{dn_min:.6e},down_max,{dn_max:.6e}"
        );
    }
    let a_s = 0.5 * (scale_mins[1].1 + scale_mins[1].2);
    let b_s = 0.5 * (scale_mins[2].1 + scale_mins[2].2);
    let scale_threshold = 1.0 + a_s / (a_s - b_s) * (scale_mins[2].0 - scale_mins[1].0);
    println!(
        "jet_scale_threshold,threshold,{scale_threshold:.6},margin_hi,{:.6e}",
        scale_threshold - 1.0
    );
    let mut mu_mins: Vec<(f64, f64, f64)> = Vec::new();
    for mu2 in [275000.0_f64, 300000.0, 325000.0] {
        let mut hm_u2 = hu_final;
        let mut hm_d2 = hd_final;
        let r2u = dot_vec(&u_up, &u_up);
        let r2d = dot_vec(&u_dn, &u_dn);
        for i in 0..8 {
            for j in 0..8 {
                hm_u2[i][j] += (mu2 - mu) * (8.0 * u_up[i] * u_up[j] + if i == j { 4.0 * r2u } else { 0.0 });
                hm_d2[i][j] += (mu2 - mu) * (8.0 * u_dn[i] * u_dn[j] + if i == j { 4.0 * r2d } else { 0.0 });
            }
        }
        let eu = sym_eigvals(&hm_u2);
        let ed = sym_eigvals(&hm_d2);
        let mut up_min = eu[0];
        let mut up_max = eu[0];
        for v in eu {
            up_min = up_min.min(v);
            up_max = up_max.max(v);
        }
        let mut dn_min = ed[0];
        let mut dn_max = ed[0];
        for v in ed {
            dn_min = dn_min.min(v);
            dn_max = dn_max.max(v);
        }
        mu_mins.push((mu2, up_min, dn_min));
        println!(
            "jet_mu,mu,{mu2:.0},up_min,{up_min:.6e},up_max,{up_max:.6e},down_min,{dn_min:.6e},down_max,{dn_max:.6e}"
        );
    }
    let a_m = 0.5 * (mu_mins[1].1 + mu_mins[1].2);
    let b_m = 0.5 * (mu_mins[2].1 + mu_mins[2].2);
    let slope_m = (b_m - a_m) / (mu_mins[2].0 - mu_mins[1].0);
    let mu_threshold = 300000.0 - a_m / slope_m;
    println!(
        "jet_mu_threshold,threshold,{mu_threshold:.3},margin,{:.6e}",
        300000.0 - mu_threshold
    );
    let pot_eval = |x: &[f64; 8]| -> f64 {
        let mut f2 = 0.0;
        let mut f3 = 0.0;
        for (j, e) in bexp.iter().enumerate() {
            let v = alpha[j] * eval_sym_mon(&reps8, x, e);
            if e.iter().map(|&q| q as usize).sum::<usize>() == 2 {
                f2 += v;
            } else {
                f3 += v;
            }
        }
        let mut f4 = 0.0;
        for (cj, e) in &q_terms {
            f4 += cj * eval_sym_mon(&reps8, x, e);
        }
        f4 += mu * dot_vec(x, x).powi(2);
        f2 + f3 + f4
    };
    let vup = pot_eval(&u_up);
    let vdn = pot_eval(&u_dn);
    let target = vup.min(vdn);
    let nland = 5000usize;
    let mut rand_min = 0.0_f64;
    let mut best_r = 0.0_f64;
    let mut below = 0usize;
    for _ in 0..nland {
        let mut x = [0.0_f64; 8];
        for k in 0..4 {
            let u1 = next_u().max(1e-300);
            let u2 = next_u();
            let rad = (-2.0 * u1.ln()).sqrt();
            let ang = 2.0 * std::f64::consts::PI * u2;
            x[2 * k] = rad * ang.cos();
            x[2 * k + 1] = rad * ang.sin();
        }
        let nx = norm_vec(&x);
        if nx > 0.0 {
            for k in 0..8 {
                x[k] /= nx;
            }
        }
        let mut aa = 0.0;
        let mut bb = 0.0;
        for (j, e) in bexp.iter().enumerate() {
            let v = alpha[j] * eval_sym_mon(&reps8, &x, e);
            if e.iter().map(|&q| q as usize).sum::<usize>() == 2 {
                aa += v;
            } else {
                bb += v;
            }
        }
        let mut cc = 0.0;
        for (cj, e) in &q_terms {
            cc += cj * eval_sym_mon(&reps8, &x, e);
        }
        cc += mu * dot_vec(&x, &x).powi(2);
        let mut best_val = 0.0_f64;
        let mut r_best = 0.0_f64;
        let disc = 9.0 * bb * bb - 32.0 * aa * cc;
        if disc >= 0.0 && cc != 0.0 {
            let sq = disc.sqrt();
            for r in [(-3.0 * bb + sq) / (8.0 * cc), (-3.0 * bb - sq) / (8.0 * cc)] {
                if r > 0.0 {
                    let val = aa * r * r + bb * r * r * r + cc * r * r * r * r;
                    if val < best_val {
                        best_val = val;
                        r_best = r;
                    }
                }
            }
        }
        if best_val < target - 1e-6 {
            below += 1;
        }
        if best_val < rand_min {
            rand_min = best_val;
            best_r = r_best;
        }
    }
    println!(
        "jet_landscape,target_min,{target:.6e},up_depth,{vup:.6e},down_depth,{vdn:.6e},random_min,{rand_min:.6e},gap,{:.6e},below_target,{below},best_r,{best_r:.6},samples,{nland}",
        rand_min - target
    );
    let mut muscan_results: Vec<(f64, f64)> = Vec::new();
    for mu_test in [250000.0_f64, 275000.0, 300000.0, 325000.0, 350000.0] {
        let mut h0u_t = h0u;
        let mut h0d_t = h0d;
        let r2u_t = dot_vec(&u_up, &u_up);
        let r2d_t = dot_vec(&u_dn, &u_dn);
        for i in 0..8 {
            for j in 0..8 {
                h0u_t[i][j] += (mu_test - mu)
                    * (8.0 * u_up[i] * u_up[j] + if i == j { 4.0 * r2u_t } else { 0.0 });
                h0d_t[i][j] += (mu_test - mu)
                    * (8.0 * u_dn[i] * u_dn[j] + if i == j { 4.0 * r2d_t } else { 0.0 });
            }
        }
        let mut best_mu_val = f64::NEG_INFINITY;
        let mut best_mu_beta = vec![0.0_f64; ndim];
        for &ca in &[2.0e6_f64, 5.0e5] {
            let mut b = vec![0.0_f64; ndim];
            for k in 0..12000 {
                let mut hu = h0u_t;
                let mut hd = h0d_t;
                for j in 0..ndim {
                    let bj = b[j];
                    for i in 0..8 {
                        for jj in 0..8 {
                            hu[i][jj] += bj * hm_u[j][i][jj];
                            hd[i][jj] += bj * hm_d[j][i][jj];
                        }
                    }
                }
                let (eu, vu) = sym_min_eigvec(&hu);
                let (ed, vd) = sym_min_eigvec(&hd);
                let (val, vec, is_up) = if eu <= ed {
                    (eu, vu, true)
                } else {
                    (ed, vd, false)
                };
                if val > best_mu_val {
                    best_mu_val = val;
                    best_mu_beta = b.clone();
                }
                let mut g = vec![0.0_f64; ndim];
                for j in 0..ndim {
                    let mat = if is_up { &hm_u[j] } else { &hm_d[j] };
                    let mut s = 0.0;
                    for a in 0..8 {
                        let mut row = 0.0;
                        for bb in 0..8 {
                            row += mat[a][bb] * vec[bb];
                        }
                        s += vec[a] * row;
                    }
                    g[j] = s;
                }
                let gn = norm_vec(&g);
                if gn > 0.0 {
                    let step = ca / ((k as f64 + 1.0).sqrt());
                    for j in 0..ndim {
                        b[j] += step * g[j] / gn;
                    }
                }
            }
        }
        let mut hu = h0u_t;
        let mut hd = h0d_t;
        for j in 0..ndim {
            let bj = best_mu_beta[j];
            for i in 0..8 {
                for jj in 0..8 {
                    hu[i][jj] += bj * hm_u[j][i][jj];
                    hd[i][jj] += bj * hm_d[j][i][jj];
                }
            }
        }
        let eu = sym_eigvals(&hu);
        let ed = sym_eigvals(&hd);
        let mut up_min = eu[0];
        let mut up_max = eu[0];
        for v in eu {
            up_min = up_min.min(v);
            up_max = up_max.max(v);
        }
        let mut dn_min = ed[0];
        let mut dn_max = ed[0];
        for v in ed {
            dn_min = dn_min.min(v);
            dn_max = dn_max.max(v);
        }
        let psd_mu = up_min > 0.0 && dn_min > 0.0;
        let bnorm_mu = norm_vec(&best_mu_beta);
        println!(
            "jet_muscan,mu,{mu_test:.0},best_min,{best_mu_val:.6e},up_min,{up_min:.6e},up_max,{up_max:.6e},down_min,{dn_min:.6e},down_max,{dn_max:.6e},psd,{psd_mu},beta_norm,{bnorm_mu:.6e}"
        );
        muscan_results.push((mu_test, best_mu_val));
    }
    let n_mu = muscan_results.len();
    let slope_mu = (muscan_results[n_mu - 1].1 - muscan_results[0].1)
        / (muscan_results[n_mu - 1].0 - muscan_results[0].0);
    let threshold_mu = muscan_results[0].0 - muscan_results[0].1 / slope_mu;
    println!(
        "jet_muscan_fit,slope,{slope_mu:.6},threshold,{threshold_mu:.3},mu_bound,{:.3},fixed_threshold_ref,299930.737,fixed_threshold_diff,{:.3}",
        -bestf,
        threshold_mu - 299930.737
    );
    let build_h = |b: &[f64]| -> ([[f64; 8]; 8], [[f64; 8]; 8]) {
        let mut hu = h0u;
        let mut hd = h0d;
        for k in 0..ndim {
            let bk = b[k];
            for i in 0..8 {
                for j in 0..8 {
                    hu[i][j] += bk * hm_u[k][i][j];
                    hd[i][j] += bk * hm_d[k][i][j];
                }
            }
        }
        (hu, hd)
    };
    let mut beta_ld = beta.clone();
    let mut j_ld = 0.0_f64;
    let mut gn_ld = f64::INFINITY;
    let mut ld_iters = 0usize;
    for it in 0..60 {
        let (hu, hd) = build_h(&beta_ld);
        let (Some(lu), Some(ld)) = (cholesky_logdet(&hu), cholesky_logdet(&hd)) else {
            break;
        };
        j_ld = lu + ld;
        let iu = invert8(&hu);
        let id = invert8(&hd);
        let mut g = vec![0.0_f64; ndim];
        let mut bu: Vec<[[f64; 8]; 8]> = Vec::with_capacity(ndim);
        let mut bd: Vec<[[f64; 8]; 8]> = Vec::with_capacity(ndim);
        for k in 0..ndim {
            let mau = matmul8(&iu, &hm_u[k]);
            let mad = matmul8(&id, &hm_d[k]);
            let mut tr = 0.0;
            for a in 0..8 {
                tr += mau[a][a] + mad[a][a];
            }
            g[k] = tr;
            bu.push(mau);
            bd.push(mad);
        }
        gn_ld = norm_vec(&g);
        if gn_ld < 1e-9 {
            ld_iters = it;
            break;
        }
        let mut hn = vec![vec![0.0_f64; ndim]; ndim];
        for a in 0..ndim {
            for b in 0..ndim {
                let mut tr = 0.0;
                for i in 0..8 {
                    for j in 0..8 {
                        tr += bu[a][i][j] * bu[b][j][i] + bd[a][i][j] * bd[b][j][i];
                    }
                }
                hn[a][b] = tr;
            }
        }
        let delta = solve_dense(hn, g);
        let mut step = 1.0_f64;
        let mut ok = false;
        for _ in 0..40 {
            let cand: Vec<f64> = (0..ndim).map(|k| beta_ld[k] + step * delta[k]).collect();
            let (huc, hdc) = build_h(&cand);
            if let (Some(luc), Some(ldc)) = (cholesky_logdet(&huc), cholesky_logdet(&hdc)) {
                if luc + ldc > j_ld {
                    beta_ld = cand;
                    ok = true;
                    break;
                }
            }
            step *= 0.5;
        }
        if !ok {
            break;
        }
        ld_iters = it + 1;
    }
    let (hu_ld, hd_ld) = build_h(&beta_ld);
    let eu = sym_eigvals(&hu_ld);
    let ed = sym_eigvals(&hd_ld);
    let mut up_min = eu[0];
    let mut up_max = eu[0];
    for v in eu {
        up_min = up_min.min(v);
        up_max = up_max.max(v);
    }
    let mut dn_min = ed[0];
    let mut dn_max = ed[0];
    for v in ed {
        dn_min = dn_min.min(v);
        dn_max = dn_max.max(v);
    }
    let psd_ld = up_min > 0.0 && dn_min > 0.0;
    let mut alpha_ld = alpha0_23.clone();
    for k in 0..ndim {
        let bk = beta_ld[k];
        for j in 0..nb {
            alpha_ld[j] += bk * null_basis[k][j];
        }
    }
    let anorm_ld = norm_vec(&alpha_ld);
    let bnorm_ld = norm_vec(&beta_ld);
    let mut fit_ld = vec![0.0_f64; 16];
    for (j, col) in gcols23.iter().enumerate() {
        for i in 0..16 {
            fit_ld[i] += alpha_ld[j] * col[i];
        }
    }
    let gres_ld: f64 = (0..16).map(|i| (fit_ld[i] - rhs[i]).powi(2)).sum::<f64>().sqrt();
    println!(
        "jet_logdet,iters,{ld_iters},J,{j_ld:.6},grad_norm,{gn_ld:.6e},alpha_norm,{anorm_ld:.6e},beta_norm,{bnorm_ld:.6e},up_min,{up_min:.6e},up_max,{up_max:.6e},down_min,{dn_min:.6e},down_max,{dn_max:.6e},psd,{psd_ld},grad_resid,{gres_ld:.6e}"
    );
    let mut ld_scale_mins: Vec<(f64, f64, f64)> = Vec::new();
    for s in [0.99_f64, 1.0, 1.01] {
        let mut hs_u = [[0.0_f64; 8]; 8];
        let mut hs_d = [[0.0_f64; 8]; 8];
        for i in 0..8 {
            for j in 0..8 {
                hs_u[i][j] = hq_u[i][j] + s * (hu_ld[i][j] - hq_u[i][j]);
                hs_d[i][j] = hq_d[i][j] + s * (hd_ld[i][j] - hq_d[i][j]);
            }
        }
        let eu_s = sym_eigvals(&hs_u);
        let ed_s = sym_eigvals(&hs_d);
        let mut umin = eu_s[0];
        let mut umax = eu_s[0];
        for v in eu_s {
            umin = umin.min(v);
            umax = umax.max(v);
        }
        let mut dmin = ed_s[0];
        let mut dmax = ed_s[0];
        for v in ed_s {
            dmin = dmin.min(v);
            dmax = dmax.max(v);
        }
        ld_scale_mins.push((s, umin, dmin));
        println!(
            "jet_logdet_scale,scale,{s:.2},up_min,{umin:.6e},up_max,{umax:.6e},down_min,{dmin:.6e},down_max,{dmax:.6e}"
        );
    }
    let up_lim = 1.0
        + 0.01 * ld_scale_mins[1].1 / (ld_scale_mins[1].1 - ld_scale_mins[2].1);
    let dn_lim = 1.0
        + 0.01 * ld_scale_mins[1].2 / (ld_scale_mins[1].2 - ld_scale_mins[2].2);
    let scale_lim_ld = up_lim.min(dn_lim);
    println!(
        "jet_logdet_threshold,scale_limit,{scale_lim_ld:.6},margin,{:.6e}",
        scale_lim_ld - 1.0
    );
    let rad_u = {
        let mut r = [[0.0_f64; 8]; 8];
        let r2 = dot_vec(&u_up, &u_up);
        for i in 0..8 {
            for j in 0..8 {
                r[i][j] = 8.0 * u_up[i] * u_up[j] + if i == j { 4.0 * r2 } else { 0.0 };
            }
        }
        r
    };
    let rad_d = {
        let mut r = [[0.0_f64; 8]; 8];
        let r2 = dot_vec(&u_dn, &u_dn);
        for i in 0..8 {
            for j in 0..8 {
                r[i][j] = 8.0 * u_dn[i] * u_dn[j] + if i == j { 4.0 * r2 } else { 0.0 };
            }
        }
        r
    };
    let mut ld_mu_mins: Vec<(f64, f64, f64)> = Vec::new();
    for mu2 in [290000.0_f64, 300000.0, 310000.0] {
        let mut hm_u2 = hu_ld;
        let mut hm_d2 = hd_ld;
        for i in 0..8 {
            for j in 0..8 {
                hm_u2[i][j] += (mu2 - mu) * rad_u[i][j];
                hm_d2[i][j] += (mu2 - mu) * rad_d[i][j];
            }
        }
        let eu_m = sym_eigvals(&hm_u2);
        let ed_m = sym_eigvals(&hm_d2);
        let mut umin = eu_m[0];
        let mut umax = eu_m[0];
        for v in eu_m {
            umin = umin.min(v);
            umax = umax.max(v);
        }
        let mut dmin = ed_m[0];
        let mut dmax = ed_m[0];
        for v in ed_m {
            dmin = dmin.min(v);
            dmax = dmax.max(v);
        }
        ld_mu_mins.push((mu2, umin, dmin));
        println!(
            "jet_logdet_mu,mu,{mu2:.0},up_min,{umin:.6e},up_max,{umax:.6e},down_min,{dmin:.6e},down_max,{dmax:.6e}"
        );
    }
    let up_root = ld_mu_mins[0].0
        + (ld_mu_mins[1].0 - ld_mu_mins[0].0) * (-ld_mu_mins[0].1)
            / (ld_mu_mins[1].1 - ld_mu_mins[0].1);
    let dn_root = ld_mu_mins[0].0
        + (ld_mu_mins[1].0 - ld_mu_mins[0].0) * (-ld_mu_mins[0].2)
            / (ld_mu_mins[1].2 - ld_mu_mins[0].2);
    let mu_lim_ld = up_root.max(dn_root);
    println!(
        "jet_logdet_mu_threshold,mu_limit,{mu_lim_ld:.3},margin,{:.3}",
        300000.0 - mu_lim_ld
    );
    let iu_ld8 = invert8(&hu_ld);
    let id_ld8 = invert8(&hd_ld);
    let mut bu_ldh: Vec<[[f64; 8]; 8]> = Vec::with_capacity(ndim);
    let mut bd_ldh: Vec<[[f64; 8]; 8]> = Vec::with_capacity(ndim);
    for k in 0..ndim {
        bu_ldh.push(matmul8(&iu_ld8, &hm_u[k]));
        bd_ldh.push(matmul8(&id_ld8, &hm_d[k]));
    }
    let mut hn_ldm = vec![vec![0.0_f64; ndim]; ndim];
    for a in 0..ndim {
        for b in 0..ndim {
            let mut tr = 0.0;
            for i in 0..8 {
                for j in 0..8 {
                    tr += bu_ldh[a][i][j] * bu_ldh[b][j][i] + bd_ldh[a][i][j] * bd_ldh[b][j][i];
                }
            }
            hn_ldm[a][b] = tr;
        }
    }
    let hn_eigs = jacobi_eigvals(&hn_ldm);
    let mut hn_min = hn_eigs[0];
    let mut hn_max = hn_eigs[0];
    for v in &hn_eigs {
        hn_min = hn_min.min(*v);
        hn_max = hn_max.max(*v);
    }
    println!(
        "jet_logdet_hess,min_eig,{hn_min:.6e},max_eig,{hn_max:.6e},cond,{:.6e},dim,{ndim},psd,{}",
        hn_max / hn_min.abs(),
        hn_min > 0.0
    );
    let build_h_ref = &build_h;
    let newton_run = |start: &[f64]| -> (Vec<f64>, f64, f64, usize, bool) {
        let mut b = start.to_vec();
        let mut jv = f64::NAN;
        let mut gn = f64::INFINITY;
        let mut iters_used = 0usize;
        let mut status = false;
        for it in 0..60 {
            let (hu, hd) = build_h_ref(&b);
            let (Some(lu), Some(ld)) = (cholesky_logdet(&hu), cholesky_logdet(&hd)) else {
                break;
            };
            jv = lu + ld;
            let iu = invert8(&hu);
            let id = invert8(&hd);
            let mut g = vec![0.0_f64; ndim];
            let mut buv: Vec<[[f64; 8]; 8]> = Vec::with_capacity(ndim);
            let mut bdv: Vec<[[f64; 8]; 8]> = Vec::with_capacity(ndim);
            for k in 0..ndim {
                let mau = matmul8(&iu, &hm_u[k]);
                let mad = matmul8(&id, &hm_d[k]);
                let mut tr = 0.0;
                for a in 0..8 {
                    tr += mau[a][a] + mad[a][a];
                }
                g[k] = tr;
                buv.push(mau);
                bdv.push(mad);
            }
            gn = norm_vec(&g);
            if gn < 1e-9 {
                iters_used = it;
                status = true;
                break;
            }
            let mut hn = vec![vec![0.0_f64; ndim]; ndim];
            for a in 0..ndim {
                for b2 in 0..ndim {
                    let mut tr = 0.0;
                    for i in 0..8 {
                        for j in 0..8 {
                            tr += buv[a][i][j] * buv[b2][j][i] + bdv[a][i][j] * bdv[b2][j][i];
                        }
                    }
                    hn[a][b2] = tr;
                }
            }
            let delta = solve_dense(hn, g);
            let mut step = 1.0_f64;
            let mut ok = false;
            for _ in 0..40 {
                let cand: Vec<f64> = (0..ndim).map(|k| b[k] + step * delta[k]).collect();
                let (huc, hdc) = build_h_ref(&cand);
                if let (Some(luc), Some(ldc)) = (cholesky_logdet(&huc), cholesky_logdet(&hdc)) {
                    if luc + ldc > jv {
                        b = cand;
                        ok = true;
                        break;
                    }
                }
                step *= 0.5;
            }
            if !ok {
                break;
            }
            iters_used = it + 1;
        }
        (b, jv, gn, iters_used, status)
    };
    let mut state_m: u64 = 0x243F_6A88_85A3_08D3;
    let mut next_um = || -> f64 {
        state_m ^= state_m << 13;
        state_m ^= state_m >> 7;
        state_m ^= state_m << 17;
        ((state_m >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let mut ms_conv = 0usize;
    let mut ms_max_dj = 0.0_f64;
    let mut ms_max_bdiff = 0.0_f64;
    let mut ms_up_lo = f64::INFINITY;
    let mut ms_up_hi = f64::NEG_INFINITY;
    let mut ms_dn_lo = f64::INFINITY;
    let mut ms_dn_hi = f64::NEG_INFINITY;
    let ntrial = 20usize;
    for trial in 0..ntrial {
        let mut dvec = vec![0.0_f64; ndim];
        let mut k = 0usize;
        while k < ndim {
            let u1 = next_um().max(1e-300);
            let u2 = next_um();
            let rad = (-2.0 * u1.ln()).sqrt();
            let ang = 2.0 * std::f64::consts::PI * u2;
            dvec[k] = rad * ang.cos();
            if k + 1 < ndim {
                dvec[k + 1] = rad * ang.sin();
            }
            k += 2;
        }
        let dnrm = norm_vec(&dvec);
        let scale = if trial < 10 { 0.05 } else { 0.2 };
        let amp = scale * bnorm_ld * (0.2 + 0.8 * next_um());
        let mut start: Vec<f64> = (0..ndim).map(|k| beta_ld[k] + amp * dvec[k] / dnrm).collect();
        let mut tries = 0usize;
        let mut pd_start = false;
        loop {
            let (hsu, hsd) = build_h_ref(&start);
            if cholesky_logdet(&hsu).is_some() && cholesky_logdet(&hsd).is_some() {
                pd_start = true;
                break;
            }
            if tries >= 30 {
                break;
            }
            for k in 0..ndim {
                start[k] = beta_ld[k] + 0.5 * (start[k] - beta_ld[k]);
            }
            tries += 1;
        }
        if !pd_start {
            continue;
        }
        let (bt, jt, gnt, _itt, st) = newton_run(&start);
        if st && (jt - j_ld).abs() < 1e-3 && gnt < 1e-6 {
            ms_conv += 1;
        }
        if jt.is_finite() {
            ms_max_dj = ms_max_dj.max((jt - j_ld).abs());
        }
        let mut bdmax = 0.0_f64;
        for k in 0..ndim {
            bdmax = bdmax.max((bt[k] - beta_ld[k]).abs());
        }
        ms_max_bdiff = ms_max_bdiff.max(bdmax / bnorm_ld);
        let (htu, htd) = build_h_ref(&bt);
        let eut = sym_eigvals(&htu);
        let edt = sym_eigvals(&htd);
        let mut um = eut[0];
        let mut dm = edt[0];
        for v in eut {
            um = um.min(v);
        }
        for v in edt {
            dm = dm.min(v);
        }
        ms_up_lo = ms_up_lo.min(um);
        ms_up_hi = ms_up_hi.max(um);
        ms_dn_lo = ms_dn_lo.min(dm);
        ms_dn_hi = ms_dn_hi.max(dm);
    }
    println!(
        "jet_logdet_multistart,trials,{ntrial},converged,{ms_conv},max_abs_dJ,{ms_max_dj:.6e},up_min_lo,{ms_up_lo:.6e},up_min_hi,{ms_up_hi:.6e},down_min_lo,{ms_dn_lo:.6e},down_min_hi,{ms_dn_hi:.6e},max_bdiff_rel,{ms_max_bdiff:.6e}"
    );
    let eval_ld = |x: &[f64; 8]| -> (f64, f64, f64) {
        let mut f2 = 0.0;
        let mut f3 = 0.0;
        for (j, e) in bexp.iter().enumerate() {
            let v = alpha_ld[j] * eval_sym_mon(&reps8, x, e);
            if e.iter().map(|&q| q as usize).sum::<usize>() == 2 {
                f2 += v;
            } else {
                f3 += v;
            }
        }
        let mut f4 = 0.0;
        for (cj, e) in &q_terms {
            f4 += cj * eval_sym_mon(&reps8, x, e);
        }
        f4 += mu * dot_vec(x, x).powi(2);
        (f2, f3, f4)
    };
    let (ua2, ua3, ua4) = eval_ld(&u_up);
    let (ud2, ud3, ud4) = eval_ld(&u_dn);
    let vup_ld = ua2 + ua3 + ua4;
    let vdn_ld = ud2 + ud3 + ud4;
    let target_ld = vup_ld.min(vdn_ld);
    let mut state_l: u64 = 0xA24B_AED4_963E_E407;
    let mut next_ul = || -> f64 {
        state_l ^= state_l << 13;
        state_l ^= state_l >> 7;
        state_l ^= state_l << 17;
        ((state_l >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let nland2 = 5000usize;
    let mut rand_min_ld = 0.0_f64;
    let mut best_r_ld = 0.0_f64;
    let mut below_ld = 0usize;
    for _ in 0..nland2 {
        let mut x = [0.0_f64; 8];
        for k in 0..4 {
            let u1 = next_ul().max(1e-300);
            let u2 = next_ul();
            let rad = (-2.0 * u1.ln()).sqrt();
            let ang = 2.0 * std::f64::consts::PI * u2;
            x[2 * k] = rad * ang.cos();
            x[2 * k + 1] = rad * ang.sin();
        }
        let nx = norm_vec(&x);
        if nx > 0.0 {
            for k in 0..8 {
                x[k] /= nx;
            }
        }
        let (aa, bb, cc) = eval_ld(&x);
        let mut best_val = 0.0_f64;
        let mut r_best = 0.0_f64;
        let disc = 9.0 * bb * bb - 32.0 * aa * cc;
        if disc >= 0.0 && cc != 0.0 {
            let sq = disc.sqrt();
            for r in [(-3.0 * bb + sq) / (8.0 * cc), (-3.0 * bb - sq) / (8.0 * cc)] {
                if r > 0.0 {
                    let val = aa * r * r + bb * r * r * r + cc * r * r * r * r;
                    if val < best_val {
                        best_val = val;
                        r_best = r;
                    }
                }
            }
        }
        if best_val < target_ld - 1e-6 {
            below_ld += 1;
        }
        if best_val < rand_min_ld {
            rand_min_ld = best_val;
            best_r_ld = r_best;
        }
    }
    println!(
        "jet_logdet_landscape,target_min,{target_ld:.6e},up_depth,{vup_ld:.6e},down_depth,{vdn_ld:.6e},random_min,{rand_min_ld:.6e},gap,{:.6e},below_target,{below_ld},best_r,{best_r_ld:.6},samples,{nland2}",
        rand_min_ld - target_ld
    );
    let pareto_alpha = |bt: &[f64]| -> Vec<f64> {
        let mut av = alpha0_23.clone();
        for k in 0..ndim {
            let bk = bt[k];
            for j in 0..nb {
                av[j] += bk * null_basis[k][j];
            }
        }
        av
    };
    let landscape_of = |alpha_v: &[f64]| -> (f64, f64, f64, usize, f64, [f64; 8]) {
        let eval_v = |x: &[f64; 8]| -> (f64, f64, f64) {
            let mut f2 = 0.0;
            let mut f3 = 0.0;
            for (j, e) in bexp.iter().enumerate() {
                let v = alpha_v[j] * eval_sym_mon(&reps8, x, e);
                if e.iter().map(|&q| q as usize).sum::<usize>() == 2 {
                    f2 += v;
                } else {
                    f3 += v;
                }
            }
            let mut f4 = 0.0;
            for (cj, e) in &q_terms {
                f4 += cj * eval_sym_mon(&reps8, x, e);
            }
            f4 += mu * dot_vec(x, x).powi(2);
            (f2, f3, f4)
        };
        let (a2, a3, a4) = eval_v(&u_up);
        let (d2, d3, d4) = eval_v(&u_dn);
        let vup_v = a2 + a3 + a4;
        let vdn_v = d2 + d3 + d4;
        let target_v = vup_v.min(vdn_v);
        let mut st: u64 = 0xA24B_AED4_963E_E407;
        let mut nu = || -> f64 {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            ((st >> 11) as f64) / ((1u64 << 53) as f64)
        };
        let mut rmin = 0.0_f64;
        let mut br = 0.0_f64;
        let mut bel = 0usize;
        let mut best_x = [0.0_f64; 8];
        for _ in 0..5000 {
            let mut x = [0.0_f64; 8];
            for k in 0..4 {
                let u1 = nu().max(1e-300);
                let u2 = nu();
                let rad = (-2.0 * u1.ln()).sqrt();
                let ang = 2.0 * std::f64::consts::PI * u2;
                x[2 * k] = rad * ang.cos();
                x[2 * k + 1] = rad * ang.sin();
            }
            let nx = norm_vec(&x);
            if nx > 0.0 {
                for k in 0..8 {
                    x[k] /= nx;
                }
            }
            let (aa, bb, cc) = eval_v(&x);
            let mut bv = 0.0_f64;
            let mut rb = 0.0_f64;
            let disc = 9.0 * bb * bb - 32.0 * aa * cc;
            if disc >= 0.0 && cc != 0.0 {
                let sq = disc.sqrt();
                for r in [(-3.0 * bb + sq) / (8.0 * cc), (-3.0 * bb - sq) / (8.0 * cc)] {
                    if r > 0.0 {
                        let val = aa * r * r + bb * r * r * r + cc * r * r * r * r;
                        if val < bv {
                            bv = val;
                            rb = r;
                        }
                    }
                }
            }
            if bv < target_v - 1e-6 {
                bel += 1;
            }
            if bv < rmin {
                rmin = bv;
                br = rb;
                best_x = x;
            }
        }
        (target_v, rmin, rmin - target_v, bel, br, best_x)
    };
    let pareto_ts: [f64; 13] = [0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
    for &t in &pareto_ts {
        let bt: Vec<f64> = (0..ndim).map(|k| (1.0 - t) * beta[k] + t * beta_ld[k]).collect();
        let bnorm_t = norm_vec(&bt);
        let (hu_t, hd_t) = build_h(&bt);
        let eu_t = sym_eigvals(&hu_t);
        let ed_t = sym_eigvals(&hd_t);
        let mut umin_t = eu_t[0];
        let mut umax_t = eu_t[0];
        for v in eu_t {
            umin_t = umin_t.min(v);
            umax_t = umax_t.max(v);
        }
        let mut dmin_t = ed_t[0];
        let mut dmax_t = ed_t[0];
        for v in ed_t {
            dmin_t = dmin_t.min(v);
            dmax_t = dmax_t.max(v);
        }
        let mut s_mins_t: Vec<(f64, f64, f64)> = Vec::new();
        for s in [0.99_f64, 1.0, 1.01] {
            let mut hs_u = [[0.0_f64; 8]; 8];
            let mut hs_d = [[0.0_f64; 8]; 8];
            for i in 0..8 {
                for j in 0..8 {
                    hs_u[i][j] = hq_u[i][j] + s * (hu_t[i][j] - hq_u[i][j]);
                    hs_d[i][j] = hq_d[i][j] + s * (hd_t[i][j] - hq_d[i][j]);
                }
            }
            let eus = sym_eigvals(&hs_u);
            let eds = sym_eigvals(&hs_d);
            let mut um = eus[0];
            let mut dm = eds[0];
            for v in eus {
                um = um.min(v);
            }
            for v in eds {
                dm = dm.min(v);
            }
            s_mins_t.push((s, um, dm));
        }
        let up_l = 1.0 + 0.01 * s_mins_t[1].1 / (s_mins_t[1].1 - s_mins_t[2].1);
        let dn_l = 1.0 + 0.01 * s_mins_t[1].2 / (s_mins_t[1].2 - s_mins_t[2].2);
        let lim_t = up_l.min(dn_l);
        let alpha_tv = pareto_alpha(&bt);
        let (tgt_t, rmin_t, gap_t, below_t, bestr_t, _bx_t) = landscape_of(&alpha_tv);
        println!(
            "jet_pareto,t,{t:.2},norm,{bnorm_t:.6e},up_min,{umin_t:.6e},up_max,{umax_t:.6e},down_min,{dmin_t:.6e},down_max,{dmax_t:.6e},scale_limit,{lim_t:.6},target_min,{tgt_t:.6e},random_min,{rmin_t:.6e},gap,{gap_t:.6e},below_target,{below_t},best_r,{bestr_t:.6}"
        );
    }
    let mut t_star = -1.0_f64;
    for step in 0..=10 {
        let tf = 0.40 + 0.01 * step as f64;
        let bt: Vec<f64> = (0..ndim).map(|k| (1.0 - tf) * beta[k] + tf * beta_ld[k]).collect();
        let alpha_tv = pareto_alpha(&bt);
        let (tgt_f, rmin_f, gap_f, below_f, bestr_f, _bx_f) = landscape_of(&alpha_tv);
        println!(
            "jet_pareto_fine,t,{tf:.2},target_min,{tgt_f:.6e},random_min,{rmin_f:.6e},gap,{gap_f:.6e},below_target,{below_f},best_r,{bestr_f:.6}"
        );
        if below_f > 0 && t_star < 0.0 {
            t_star = tf;
        }
    }
    println!("jet_pareto_threshold,t_star,{t_star:.2}");
    let mut t_star_post = -1.0_f64;
    for step in 0..=12 {
        let tf = 0.28 + 0.01 * step as f64;
        let bt: Vec<f64> = (0..ndim).map(|k| (1.0 - tf) * beta[k] + tf * beta_ld[k]).collect();
        let alpha_tv = pareto_alpha(&bt);
        let (hu_q, hd_q) = build_h(&bt);
        let eu_q = sym_eigvals(&hu_q);
        let ed_q = sym_eigvals(&hd_q);
        let mut um_q = eu_q[0];
        let mut dm_q = ed_q[0];
        for v in eu_q {
            um_q = um_q.min(v);
        }
        for v in ed_q {
            dm_q = dm_q.min(v);
        }
        let (tgt_q, rmin_q, gap_q, below_q, bestr_q, _bx_q) = landscape_of(&alpha_tv);
        println!(
            "jet_pareto_posthoc,t,{tf:.2},up_min,{um_q:.6e},down_min,{dm_q:.6e},target_min,{tgt_q:.6e},random_min,{rmin_q:.6e},gap,{gap_q:.6e},below_target,{below_q},best_r,{bestr_q:.6}"
        );
        if below_q > 0 && t_star_post < 0.0 {
            t_star_post = tf;
        }
    }
    println!("jet_pareto_posthoc_threshold,t_star_posthoc,{t_star_post:.2}");
    let beta_at = |tf: f64| -> Vec<f64> {
        (0..ndim).map(|k| (1.0 - tf) * beta[k] + tf * beta_ld[k]).collect()
    };
    let eval_ab = |alpha_v: &[f64], x: &[f64; 8]| -> (f64, f64, f64) {
        let mut f2 = 0.0;
        let mut f3 = 0.0;
        for (j, e) in bexp.iter().enumerate() {
            let v = alpha_v[j] * eval_sym_mon(&reps8, x, e);
            if e.iter().map(|&q| q as usize).sum::<usize>() == 2 {
                f2 += v;
            } else {
                f3 += v;
            }
        }
        let mut f4 = 0.0;
        for (cj, e) in &q_terms {
            f4 += cj * eval_sym_mon(&reps8, x, e);
        }
        f4 += mu * dot_vec(x, x).powi(2);
        (f2, f3, f4)
    };
    let bif_ts: [f64; 12] = [
        0.320, 0.322, 0.324, 0.326, 0.327, 0.328, 0.329, 0.330, 0.332, 0.334, 0.336, 0.340,
    ];
    let mut t_first = -1.0_f64;
    let mut first_dir = [0.0_f64; 8];
    let mut first_r = 0.0_f64;
    for &tf in &bif_ts {
        let bt = beta_at(tf);
        let alpha_tv = pareto_alpha(&bt);
        let (tgt_b, rmin_b, gap_b, below_b, bestr_b, bx_b) = landscape_of(&alpha_tv);
        if below_b > 0 && t_first < 0.0 {
            t_first = tf;
            first_dir = bx_b;
            first_r = bestr_b;
        }
        println!(
            "jet_pareto_bif,t,{tf:.3},target_min,{tgt_b:.6e},random_min,{rmin_b:.6e},gap,{gap_b:.6e},below_target,{below_b},best_r,{bestr_b:.6}"
        );
        if below_b > 0 {
            let mut dirs = String::new();
            for k in 0..8 {
                dirs.push_str(&format!("{:.6},", bx_b[k]));
            }
            println!("jet_pareto_bif_dir,t,{tf:.3},x,{dirs}");
        }
    }
    println!("jet_pareto_bif_first,t_first,{t_first:.3},r_star,{first_r:.6}");
    for &tf in &[t_first, 0.40] {
        if tf < 0.0 {
            continue;
        }
        let bt = beta_at(tf);
        let alpha_tv = pareto_alpha(&bt);
        let (tgt_r, rmin_r, gap_r, below_r, bestr_r, bx_r) = landscape_of(&alpha_tv);
        let (aa, bb, cc) = eval_ab(&alpha_tv, &bx_r);
        let disc = 9.0 * bb * bb - 32.0 * aa * cc;
        let (r1, r2, v1, v2) = if disc >= 0.0 && cc != 0.0 {
            let sq = disc.sqrt();
            let ra = (-3.0 * bb + sq) / (8.0 * cc);
            let rb = (-3.0 * bb - sq) / (8.0 * cc);
            let va = aa * ra * ra + bb * ra * ra * ra + cc * ra * ra * ra * ra;
            let vb = aa * rb * rb + bb * rb * rb * rb + cc * rb * rb * rb * rb;
            (ra, rb, va, vb)
        } else {
            (0.0, 0.0, 0.0, 0.0)
        };
        println!(
            "jet_pareto_bif_radial,t,{tf:.3},target_min,{tgt_r:.6e},random_min,{rmin_r:.6e},gap,{gap_r:.6e},below,{below_r},best_r,{bestr_r:.6},A,{aa:.6e},B,{bb:.6e},C,{cc:.6e},disc,{disc:.6e},r1,{r1:.6},r2,{r2:.6},v1,{v1:.6e},v2,{v2:.6e}"
        );
    }
    let b32 = beta_at(0.32);
    let n32 = norm_vec(&b32);
    let mut st_s: u64 = 0x5DEE_CE66_D1CE_4DCF;
    let mut next_s = || -> f64 {
        st_s ^= st_s << 13;
        st_s ^= st_s >> 7;
        st_s ^= st_s << 17;
        ((st_s >> 11) as f64) / ((1u64 << 53) as f64)
    };
    for trial in 0..3 {
        let mut b = b32.clone();
        if trial > 0 {
            let mut d = vec![0.0_f64; ndim];
            for k in 0..ndim {
                d[k] = 2.0 * next_s() - 1.0;
            }
            let dn = norm_vec(&d);
            let amp = if trial == 1 { 0.2 } else { 0.4 } * n32;
            for k in 0..ndim {
                b[k] += amp * d[k] / dn;
            }
            let nb = norm_vec(&b);
            for k in 0..ndim {
                b[k] *= n32 / nb;
            }
        }
        let mut best_val_nc = f64::NEG_INFINITY;
        let mut best_b_nc = b.clone();
        for k in 0..6000 {
            let (hu, hd) = build_h(&b);
            let (eu, vu) = sym_min_eigvec(&hu);
            let (ed, vd) = sym_min_eigvec(&hd);
            let (val, vec, is_up) = if eu <= ed {
                (eu, vu, true)
            } else {
                (ed, vd, false)
            };
            if val > best_val_nc {
                best_val_nc = val;
                best_b_nc = b.clone();
            }
            let mut g = vec![0.0_f64; ndim];
            for j in 0..ndim {
                let mat = if is_up { &hm_u[j] } else { &hm_d[j] };
                let mut s = 0.0;
                for a in 0..8 {
                    let mut row = 0.0;
                    for b2 in 0..8 {
                        row += mat[a][b2] * vec[b2];
                    }
                    s += vec[a] * row;
                }
                g[j] = s;
            }
            let gn = norm_vec(&g);
            if gn > 0.0 {
                let step = 4.0e5 / ((k as f64 + 1.0).sqrt());
                for j in 0..ndim {
                    b[j] += step * g[j] / gn;
                }
                let nb = norm_vec(&b);
                if nb > n32 {
                    for j in 0..ndim {
                        b[j] *= n32 / nb;
                    }
                }
            }
        }
        let (hu_b, hd_b) = build_h(&best_b_nc);
        let eu_b = sym_eigvals(&hu_b);
        let ed_b = sym_eigvals(&hd_b);
        let mut umin_b = eu_b[0];
        let mut umax_b = eu_b[0];
        for v in eu_b {
            umin_b = umin_b.min(v);
            umax_b = umax_b.max(v);
        }
        let mut dmin_b = ed_b[0];
        let mut dmax_b = ed_b[0];
        for v in ed_b {
            dmin_b = dmin_b.min(v);
            dmax_b = dmax_b.max(v);
        }
        let mut s_mins_nc: Vec<(f64, f64, f64)> = Vec::new();
        for s in [1.0_f64, 1.01] {
            let mut hsu = [[0.0_f64; 8]; 8];
            let mut hsd = [[0.0_f64; 8]; 8];
            for i in 0..8 {
                for j in 0..8 {
                    hsu[i][j] = hq_u[i][j] + s * (hu_b[i][j] - hq_u[i][j]);
                    hsd[i][j] = hq_d[i][j] + s * (hd_b[i][j] - hq_d[i][j]);
                }
            }
            let eus = sym_eigvals(&hsu);
            let eds = sym_eigvals(&hsd);
            let mut um = eus[0];
            let mut dm = eds[0];
            for v in eus {
                um = um.min(v);
            }
            for v in eds {
                dm = dm.min(v);
            }
            s_mins_nc.push((s, um, dm));
        }
        let upl = 1.0 + 0.01 * s_mins_nc[0].1 / (s_mins_nc[0].1 - s_mins_nc[1].1);
        let dnl = 1.0 + 0.01 * s_mins_nc[0].2 / (s_mins_nc[0].2 - s_mins_nc[1].2);
        let lim_b = upl.min(dnl);
        let alpha_nc = pareto_alpha(&best_b_nc);
        let (tgt_n, rmin_n, gap_n, below_n, bestr_n, _bx_n) = landscape_of(&alpha_nc);
        println!(
            "jet_pareto_normcap,trial,{trial},norm,{:.6e},cap,{n32:.6e},min,{best_val_nc:.6e},up_min,{umin_b:.6e},up_max,{umax_b:.6e},down_min,{dmin_b:.6e},down_max,{dmax_b:.6e},scale_limit,{lim_b:.6},target_min,{tgt_n:.6e},random_min,{rmin_n:.6e},gap,{gap_n:.6e},below_target,{below_n},best_r,{bestr_n:.6}",
            norm_vec(&best_b_nc)
        );
    }
    // Norm-cap follow-up (ADR-395): 10 restarts at N32, scale scan of the
    // clean branch, high-cap restarts and the first breaking cap/direction.
    let nc_ascent = |start: &[f64], cap: f64| -> (Vec<f64>, f64) {
        let mut b = start.to_vec();
        let nb0 = norm_vec(&b);
        if nb0 > cap {
            for j in 0..ndim {
                b[j] *= cap / nb0;
            }
        }
        let mut best_v = f64::NEG_INFINITY;
        let mut best_b = b.clone();
        for k in 0..6000 {
            let (hu, hd) = build_h(&b);
            let (eu, vu) = sym_min_eigvec(&hu);
            let (ed, vd) = sym_min_eigvec(&hd);
            let (val, vec, is_up) = if eu <= ed {
                (eu, vu, true)
            } else {
                (ed, vd, false)
            };
            if val > best_v {
                best_v = val;
                best_b = b.clone();
            }
            let mut g = vec![0.0_f64; ndim];
            for j in 0..ndim {
                let mat = if is_up { &hm_u[j] } else { &hm_d[j] };
                let mut s = 0.0;
                for a in 0..8 {
                    let mut row = 0.0;
                    for b2 in 0..8 {
                        row += mat[a][b2] * vec[b2];
                    }
                    s += vec[a] * row;
                }
                g[j] = s;
            }
            let gn = norm_vec(&g);
            if gn > 0.0 {
                let step = 4.0e5 / ((k as f64 + 1.0).sqrt());
                for j in 0..ndim {
                    b[j] += step * g[j] / gn;
                }
                let nb2 = norm_vec(&b);
                if nb2 > cap {
                    for j in 0..ndim {
                        b[j] *= cap / nb2;
                    }
                }
            }
        }
        (best_b, best_v)
    };
    let nc_print = |kind: &str, trial: isize, capx: f64, btv: &[f64], val: f64| -> ([f64; 8], usize) {
        let (hu_b, hd_b) = build_h(btv);
        let eu_b = sym_eigvals(&hu_b);
        let ed_b = sym_eigvals(&hd_b);
        let mut umin_b = eu_b[0];
        let mut umax_b = eu_b[0];
        for v in eu_b {
            umin_b = umin_b.min(v);
            umax_b = umax_b.max(v);
        }
        let mut dmin_b = ed_b[0];
        let mut dmax_b = ed_b[0];
        for v in ed_b {
            dmin_b = dmin_b.min(v);
            dmax_b = dmax_b.max(v);
        }
        let mut s_mins_nc: Vec<(f64, f64, f64)> = Vec::new();
        for s in [1.0_f64, 1.01] {
            let mut hsu = [[0.0_f64; 8]; 8];
            let mut hsd = [[0.0_f64; 8]; 8];
            for i in 0..8 {
                for j in 0..8 {
                    hsu[i][j] = hq_u[i][j] + s * (hu_b[i][j] - hq_u[i][j]);
                    hsd[i][j] = hq_d[i][j] + s * (hd_b[i][j] - hq_d[i][j]);
                }
            }
            let eus = sym_eigvals(&hsu);
            let eds = sym_eigvals(&hsd);
            let mut um = eus[0];
            let mut dm = eds[0];
            for v in eus {
                um = um.min(v);
            }
            for v in eds {
                dm = dm.min(v);
            }
            s_mins_nc.push((s, um, dm));
        }
        let upl = 1.0 + 0.01 * s_mins_nc[0].1 / (s_mins_nc[0].1 - s_mins_nc[1].1);
        let dnl = 1.0 + 0.01 * s_mins_nc[0].2 / (s_mins_nc[0].2 - s_mins_nc[1].2);
        let lim_b = upl.min(dnl);
        let alpha_nc = pareto_alpha(btv);
        let (tgt_n, rmin_n, gap_n, below_n, bestr_n, bx_n) = landscape_of(&alpha_nc);
        println!(
            "{kind},trial,{trial},capx,{capx:.3},norm,{:.6e},min,{val:.6e},up_min,{umin_b:.6e},up_max,{umax_b:.6e},down_min,{dmin_b:.6e},down_max,{dmax_b:.6e},scale_limit,{lim_b:.6},target_min,{tgt_n:.6e},random_min,{rmin_n:.6e},gap,{gap_n:.6e},below_target,{below_n},best_r,{bestr_n:.6}",
            norm_vec(btv)
        );
        (bx_n, below_n)
    };
    let mut st_r: u64 = 0x5DEE_CE66_D1CE_4DCF;
    let mut next_r = || -> f64 {
        st_r ^= st_r << 13;
        st_r ^= st_r >> 7;
        st_r ^= st_r << 17;
        ((st_r >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let amps_r: [f64; 9] = [0.2, 0.4, 0.1, 0.15, 0.3, 0.5, 0.6, 0.8, 1.0];
    for trial in 0..10 {
        let mut b = b32.clone();
        if trial > 0 {
            let mut d = vec![0.0_f64; ndim];
            for k in 0..ndim {
                d[k] = 2.0 * next_r() - 1.0;
            }
            let dn = norm_vec(&d);
            let amp = amps_r[trial - 1] * n32;
            for k in 0..ndim {
                b[k] += amp * d[k] / dn;
            }
            let nb = norm_vec(&b);
            for k in 0..ndim {
                b[k] *= n32 / nb;
            }
        }
        let (bb, val) = nc_ascent(&b, n32);
        let _ = nc_print("jet_normcap_restart", trial as isize, 1.0, &bb, val);
    }
    let capx_list: [f64; 21] = [
        0.80, 0.90, 0.95, 0.98, 1.02, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30, 1.35, 1.40, 1.45, 1.50,
        1.55, 1.60, 1.62, 1.64, 1.65, 1.70,
    ];
    let mut first_break_cap = -1.0_f64;
    let mut first_break_x = [0.0_f64; 8];
    let mut first_break_n = 0usize;
    for &inside in &capx_list {
        let cap = inside * n32;
        let mut stv = b32.clone();
        for k in 0..ndim {
            stv[k] *= cap / n32;
        }
        let (bb, val) = nc_ascent(&stv, cap);
        let (bx_n, below_n) = nc_print("jet_normcap_scale", -1, inside, &bb, val);
        if below_n > 0 && first_break_cap < 0.0 {
            first_break_cap = inside;
            first_break_x = bx_n;
            first_break_n = below_n;
        }
    }
    let cap_hi = 1.5 * n32;
    let mut st_h: u64 = 0x243F_6A88_85A3_08D3;
    let mut next_h = || -> f64 {
        st_h ^= st_h << 13;
        st_h ^= st_h >> 7;
        st_h ^= st_h << 17;
        ((st_h >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let amps_h: [f64; 3] = [0.1, 0.2, 0.3];
    for trial in 0..4 {
        let mut b = b32.clone();
        for k in 0..ndim {
            b[k] *= cap_hi / n32;
        }
        if trial > 0 {
            let mut d = vec![0.0_f64; ndim];
            for k in 0..ndim {
                d[k] = 2.0 * next_h() - 1.0;
            }
            let dn = norm_vec(&d);
            let amp = amps_h[trial - 1] * n32;
            for k in 0..ndim {
                b[k] += amp * d[k] / dn;
            }
            let nb = norm_vec(&b);
            for k in 0..ndim {
                b[k] *= cap_hi / nb;
            }
        }
        let (bb, val) = nc_ascent(&b, cap_hi);
        let _ = nc_print("jet_normcap_hi", trial as isize, 1.5, &bb, val);
    }
    let mut bxline = String::new();
    for k in 0..8 {
        bxline.push_str(&format!("{:.6},", first_break_x[k]));
    }
    println!(
        "jet_normcap_break,capx,{first_break_cap:.3},norm,{:.6e},below_target,{first_break_n},x,{bxline}",
        first_break_cap * n32
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn invariant_audit_and_angles() {
        let sb = strict_basis();
        let idx8: Vec<usize> = (1..9).collect();
        let idx9: Vec<usize> = (0..9).collect();
        let perms = all_perms();
        let reps8: Vec<Vec<Vec<f64>>> = perms.iter().map(|&p| rep_matrix(&sb, p, &idx8)).collect();
        let reps9: Vec<Vec<Vec<f64>>> = perms.iter().map(|&p| rep_matrix(&sb, p, &idx9)).collect();
        assert!((mat_trace(&reps8[1]) - 0.0).abs() < 1e-12);
        assert!((mat_trace(&reps8[4]) + 1.0).abs() < 1e-12);
        assert!((invariant_dim(&reps8, 1) - 1.0).abs() < 1e-9);
        assert!((invariant_dim(&reps8, 2) - 8.0).abs() < 1e-9);
        assert!((invariant_dim(&reps8, 3) - 21.0).abs() < 1e-9);
        assert!((invariant_dim(&reps8, 4) - 59.0).abs() < 1e-9);
        assert!((invariant_dim(&reps9, 1) - 2.0).abs() < 1e-9);
        assert!((invariant_dim(&reps9, 2) - 10.0).abs() < 1e-9);
        assert!((invariant_dim(&reps9, 3) - 31.0).abs() < 1e-9);
        assert!((invariant_dim(&reps9, 4) - 90.0).abs() < 1e-9);
        let cp8 = [1.0, -1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0];
        let tr = cp_trace_invariants(&reps8, &cp8, 4);
        assert!((((invariant_dim(&reps8, 4) + tr) / 2.0) - 36.0).abs() < 1e-9);
        assert!((((invariant_dim(&reps8, 4) - tr) / 2.0) - 23.0).abs() < 1e-9);
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let cu = coeffs(&spurion_up(&v, up), &sb);
        let cd = coeffs(&spurion_down(&v, down), &sb);
        let tot_u: f64 = (1..9).map(|k| cu[k] * cu[k]).sum();
        let odd_u = cu[2] * cu[2] + cu[7] * cu[7] + cu[8] * cu[8];
        assert!((odd_u / tot_u - 0.007196879).abs() < 1e-6);
        let tot_d: f64 = (1..9).map(|k| cd[k] * cd[k]).sum();
        let odd_d = cd[2] * cd[2] + cd[7] * cd[7] + cd[8] * cd[8];
        assert!((odd_d / tot_d - 0.007335432).abs() < 1e-6);
        // E-copy orientation spread in up
        let a_diag = angle_deg(cu[4], cu[3]);
        let a_real = angle_deg(cu[6], cu[5]);
        let a_imag = angle_deg(cu[8], cu[7]);
        let rd = mod180(a_diag - a_real);
        let ri = mod180(a_imag - a_real);
        let spread = rd.max(0.0).max(ri) - rd.min(0.0).min(ri);
        assert!((spread - 32.355393).abs() < 1e-4, "spread {spread}");

        // stationarity-rank test: every invariant subspace surjects onto the 8 gradient components
        let u = cu[1..9].iter().map(|x| x / (1..9).map(|k| cu[k] * cu[k]).sum::<f64>().sqrt()).collect::<Vec<_>>();
        let mut u8 = [0.0; 8];
        for k in 0..8 {
            u8[k] = u[k];
        }
        let m2 = monomials(2);
        let m3 = monomials(3);
        let m4 = monomials(4);
        let mut m234 = Vec::new();
        m234.extend(&m2);
        m234.extend(&m3);
        m234.extend(&m4);
        let mut m24 = Vec::new();
        m24.extend(&m2);
        m24.extend(&m4);
        let cp_sign_mon = |e: &[u8; 8]| -> f64 {
            let neg = e[1] as u32 + e[6] as u32 + e[7] as u32;
            if neg % 2 == 0 { 1.0 } else { -1.0 }
        };
        assert_eq!(rank_row(&reps8, &u8, &m234, &|_| true).0, 8);
        assert_eq!(rank_row(&reps8, &u8, &m234, &|e| cp_sign_mon(e) > 0.0).0, 8);
        assert_eq!(rank_row(&reps8, &u8, &m234, &|e| cp_sign_mon(e) < 0.0).0, 8);
        assert_eq!(rank_row(&reps8, &u8, &m24, &|e| cp_sign_mon(e) > 0.0).0, 8);

        // standardized E-copy angles and common-direction residual
        let s3 = 3.0_f64.sqrt() / 2.0;
        let q_real = [[-0.5, -s3], [-s3, 0.5]];
        let q_imag = [[-0.5, s3], [-s3, -0.5]];
        let apply2 = |q: [[f64; 2]; 2], v: [f64; 2]| -> [f64; 2] {
            [q[0][0] * v[0] + q[0][1] * v[1], q[1][0] * v[0] + q[1][1] * v[1]]
        };
        let v0 = [cu[3], cu[4]];
        let v1 = apply2(q_real, [cu[5], cu[6]]);
        let v2 = apply2(q_imag, [cu[7], cu[8]]);
        let m0 = mod180(angle_deg(v0[1], v0[0]));
        let m1 = mod180(angle_deg(v1[1], v1[0]));
        let m2v = mod180(angle_deg(v2[1], v2[0]));
        let spread_std = m0.max(m1).max(m2v) - m0.min(m1).min(m2v);
        assert!((spread_std - 92.164455).abs() < 1e-4, "std spread {spread_std}");

        // by-degree and joint up+down stationarity ranks
        let mut ud8 = [0.0; 8];
        let nu_d = (1..9).map(|k| cd[k] * cd[k]).sum::<f64>().sqrt();
        for k in 0..8 {
            ud8[k] = cd[k + 1] / nu_d;
        }
        assert_eq!(rank_row(&reps8, &u8, &m2, &|_| true).0, 7);
        assert_eq!(rank_row(&reps8, &u8, &m3, &|e| cp_sign_mon(e) < 0.0).0, 7);
        assert_eq!(rank_row_joint(&reps8, &u8, &ud8, &m2, &|_| true).0, 8);
        assert_eq!(rank_row_joint(&reps8, &u8, &ud8, &m3, &|_| true).0, 16);
        assert_eq!(rank_row_joint(&reps8, &u8, &ud8, &m4, &|_| true).0, 16);
        assert_eq!(rank_row_joint(&reps8, &u8, &ud8, &m4, &|e| cp_sign_mon(e) < 0.0).0, 16);
        assert_eq!(rank_row_joint(&reps8, &u8, &ud8, &m234, &|_| true).0, 16);

        let mut t1 = vec![0.0; 44];
        for i in 0..8 {
            t1[8 + pack_pos(i, i)] = 1.0;
        }
        let mut t88 = vec![0.0; 88];
        t88[..44].copy_from_slice(&t1);
        t88[44..].copy_from_slice(&t1);
        let cols2: Vec<Vec<f64>> = m2
            .iter()
            .map(|e| {
                let gu = sym_grad_column(&reps8, &u8, e);
                let hu = sym_hess_column(&reps8, &u8, e);
                let gd = sym_grad_column(&reps8, &ud8, e);
                let hd = sym_hess_column(&reps8, &ud8, e);
                let mut v = pack_jet(&gu, &hu);
                v.extend_from_slice(&pack_jet(&gd, &hd));
                v
            })
            .collect();
        let (r2, res2) = gs_rank_resid(&cols2, &t88, 1e-9);
        assert_eq!(r2, 8);
        assert!((res2 - 0.306495541).abs() < 1e-4, "jet d2 resid {res2}");
        let (sel_omp, rel_omp, _) = omp_sparse(&cols2, &t88, 12, 1e-12);
        assert_eq!(sel_omp.len(), 8);
        assert!((rel_omp.last().copied().unwrap_or(1.0) - 0.306495541).abs() < 1e-4);
        let sel_cols2: Vec<Vec<f64>> = sel_omp.iter().map(|&j| cols2[j].clone()).collect();
        let (cf2, coef_res2) = solve_sparse_qr(&sel_cols2, &t88);
        assert!((coef_res2 - 0.306495541).abs() < 1e-4);
        assert!(cf2.iter().all(|v| v.is_finite()));
        let mut dmat = [[0.0; 8]; 8];
        for i in 0..8 {
            dmat[i][i] = (i as f64) + 1.0;
        }
        let evd = sym_eigvals(&dmat);
        let mut mn = evd[0];
        let mut mx = evd[0];
        for v in evd {
            mn = mn.min(v);
            mx = mx.max(v);
        }
        assert!((mn - 1.0).abs() < 1e-9);
        assert!((mx - 8.0).abs() < 1e-9);
        let ns = nullspace_rref(vec![vec![1.0, 1.0, 0.0], vec![0.0, 1.0, 1.0]], 3);
        assert_eq!(ns.len(), 1);
        assert!((ns[0][0] - 1.0).abs() < 1e-9);
        assert!((ns[0][1] + 1.0).abs() < 1e-9);
        assert!((ns[0][2] - 1.0).abs() < 1e-9);
    }
}
