//! Two-tensor family-spurion test and S3 irrep audit (route 4, follow-up to ADR-377).
//!
//! (A) Audits the legacy "3A1 + 3E" basis of ADR-374-377 under the stated S3
//!     action (permutations of the three modes, out[p(i)][p(j)] = m[i][j]).
//!     The 9-real-dimensional Hermitian space has characters 9 (identity),
//!     +1 (transposition), 0 (3-cycle), so it decomposes as 2A1 + A2 + 3E.
//!     The legacy imaginary singlet (all-equal imaginary off-diagonals) is not
//!     an S3 singlet: it mixes with the legacy E imaginary copies. The strict
//!     irrep basis is constructed and the exact spurions are re-expressed in it.
//!
//! (B) Tests the two-tensor spurion model
//!         H_s = sum_m a_s^m {D_s, S_m}
//!     with shared tensors S_m (one singlet-block tensor and one E tensor, or
//!     three tensors strict A1/A2/E) and per-sector couplings a_s^m. Fits are
//!     solved by multistart alternating least squares. Reports residuals, the
//!     fitted coupling double ratio, the H-space effective scale ratio and the
//!     double ratio of the contraction traces tr({D_s, S_m}).
//!
//! Usage: spurion_two_tensor (stdout is results/spurion_two_tensor.csv)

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
fn add_m(a: &Mat, b: &Mat) -> Mat {
    let mut out = zero();
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = add(a[i][j], b[i][j]);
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

fn legacy_basis() -> [Mat; 9] {
    let mut b = [zero(); 9];
    b[0] = scale_m(&diag([1.0, 1.0, 1.0]), 1.0 / 3.0_f64.sqrt());
    b[1] = scale_m(&sym_pairs(1.0, 1.0, 1.0), 1.0 / 6.0_f64.sqrt());
    b[2] = scale_m(&im_pairs(1.0, 1.0, 1.0), 1.0 / 6.0_f64.sqrt());
    b[3] = scale_m(&diag([1.0, 1.0, -2.0]), 1.0 / 6.0_f64.sqrt());
    b[4] = scale_m(&diag([1.0, -1.0, 0.0]), 1.0 / 2.0_f64.sqrt());
    b[5] = scale_m(&sym_pairs(1.0, 1.0, -2.0), 1.0 / (2.0 * 3.0_f64.sqrt()));
    b[6] = scale_m(&sym_pairs(1.0, -1.0, 0.0), 0.5);
    b[7] = scale_m(&im_pairs(1.0, 1.0, -2.0), 1.0 / (2.0 * 3.0_f64.sqrt()));
    b[8] = scale_m(&im_pairs(1.0, -1.0, 0.0), 0.5);
    b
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

const LEGACY_NAMES: [&str; 9] = [
    "diag_A1", "realoff_A1", "imag_A1", "diag_E1", "diag_E2", "realoff_E1", "realoff_E2", "imag_E1", "imag_E2",
];
const STRICT_NAMES: [&str; 9] = [
    "diag_A1", "realoff_A1", "A2_imag", "diag_E1", "diag_E2", "realoff_E1", "realoff_E2", "E_imag1", "E_imag2",
];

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

/// 9x9 matrix of the permutation operator in the chosen basis: R[k][l] is the
/// coefficient of basis[k] in perm(basis[l]).
fn rep_matrix(b: &[Mat; 9], p: [usize; 3]) -> [[f64; 9]; 9] {
    let mut r = [[0.0; 9]; 9];
    for l in 0..9 {
        let t = perm_matrix(&b[l], p);
        for k in 0..9 {
            r[k][l] = inner(&b[k], &t);
        }
    }
    r
}

fn trace_rep(r: &[[f64; 9]; 9]) -> f64 {
    (0..9).map(|k| r[k][k]).sum()
}

fn fit_scale(vu: &[f64], vd: &[f64]) -> (f64, f64, f64, f64, f64) {
    let dot: f64 = vu.iter().zip(vd.iter()).map(|(a, b)| a * b).sum();
    let nu = vu.iter().map(|a| a * a).sum::<f64>().sqrt();
    let nd = vd.iter().map(|a| a * a).sum::<f64>().sqrt();
    if nu < 1e-30 || nd < 1e-30 {
        return (0.0, 0.0, 1.0, nu, nd);
    }
    let c = dot / (nu * nu);
    let res2: f64 = vd
        .iter()
        .zip(vu.iter())
        .map(|(d, u)| (d - c * u).powi(2))
        .sum::<f64>()
        / (nd * nd);
    (c, dot / (nu * nd), res2, nu, nd)
}

fn anticomm(d: [f64; 3], s: &Mat) -> Mat {
    let dd = diag(d);
    add_m(&mm(&dd, s), &mm(s, &dd))
}

/// 9x9 linear map on coefficient vectors: {D_s, sum_k t_k b_k} has coefficients M t.
fn linop_coeffs(d: [f64; 3], b: &[Mat; 9]) -> [[f64; 9]; 9] {
    let mut m = [[0.0; 9]; 9];
    for l in 0..9 {
        let h = anticomm(d, &b[l]);
        for k in 0..9 {
            m[k][l] = inner(&b[k], &h);
        }
    }
    m
}

fn block_image(a: &[[f64; 9]; 9], block: &[usize], xb: &[f64]) -> [f64; 9] {
    let mut out = [0.0; 9];
    for (j, &k) in block.iter().enumerate() {
        for i in 0..9 {
            out[i] += a[i][k] * xb[j];
        }
    }
    out
}

fn dot9(a: &[f64; 9], b: &[f64; 9]) -> f64 {
    (0..9).map(|i| a[i] * b[i]).sum()
}
fn norm_slice(a: &[f64]) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn solve_linear(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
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
        if d.abs() < 1e-30 {
            continue;
        }
        for r in (col + 1)..n {
            let f = a[r][col] / d;
            for c in col..n {
                a[r][c] -= f * a[col][c];
            }
            b[r] -= f * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for c in (i + 1)..n {
            s -= a[i][c] * x[c];
        }
        x[i] = if a[i][i].abs() > 1e-30 { s / a[i][i] } else { 0.0 };
    }
    x
}

fn fit_couplings(cols: &[[f64; 9]], target: &[f64; 9]) -> Vec<f64> {
    let k = cols.len();
    let mut g = vec![vec![0.0; k]; k];
    let mut h = vec![0.0; k];
    for i in 0..k {
        for j in 0..k {
            g[i][j] = dot9(&cols[i], &cols[j]);
        }
        h[i] = dot9(&cols[i], target);
    }
    solve_linear(g, h)
}

fn least_squares(rows: &[Vec<f64>], rhs: &[f64], n: usize) -> Vec<f64> {
    let mut g = vec![vec![0.0; n]; n];
    let mut h = vec![0.0; n];
    for (row, &y) in rows.iter().zip(rhs.iter()) {
        for i in 0..n {
            for j in 0..n {
                g[i][j] += row[i] * row[j];
            }
            h[i] += row[i] * y;
        }
    }
    solve_linear(g, h)
}

fn next_rand(state: &mut u64) -> f64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    let v = ((*state >> 11) as f64) / ((1u64 << 53) as f64);
    2.0 * v - 1.0
}

#[derive(Clone)]
struct FitResult {
    x: Vec<f64>,
    couple_up: Vec<f64>,
    couple_down: Vec<f64>,
    res2_up: f64,
    res2_down: f64,
    normrel_up: f64,
    normrel_down: f64,
    obj: f64,
    eff_scale: Vec<f64>,
    eff_cos: Vec<f64>,
    eff_norm_up: Vec<f64>,
    eff_norm_down: Vec<f64>,
    double_ratio: f64,
}

fn fit_shared_tensors(
    a_up: &[[f64; 9]; 9],
    a_dn: &[[f64; 9]; 9],
    vu: &[f64; 9],
    vd: &[f64; 9],
    blocks: &[Vec<usize>],
    normalized: bool,
    restarts: usize,
    max_iter: usize,
) -> FitResult {
    let nuf = norm_slice(vu);
    let ndf = norm_slice(vd);
    let wu = if normalized { 1.0 / nuf } else { 1.0 };
    let wd = if normalized { 1.0 / ndf } else { 1.0 };
    let mut offsets = vec![0usize; blocks.len() + 1];
    for i in 0..blocks.len() {
        offsets[i + 1] = offsets[i] + blocks[i].len();
    }
    let n = offsets[blocks.len()];
    let mut best: Option<FitResult> = None;
    let mut state: u64 = 0x9e3779b97f4a7c15;
    for st in 0..restarts {
        let mut x: Vec<f64> = if st == 0 {
            (0..n).map(|i| 0.05 + 0.01 * i as f64).collect()
        } else {
            (0..n).map(|_| next_rand(&mut state)).collect()
        };
        for _ in 0..max_iter {
            let mut cols_u: Vec<[f64; 9]> = Vec::new();
            let mut cols_d: Vec<[f64; 9]> = Vec::new();
            for bi in 0..blocks.len() {
                let xb = &x[offsets[bi]..offsets[bi + 1]];
                cols_u.push(block_image(a_up, &blocks[bi], xb));
                cols_d.push(block_image(a_dn, &blocks[bi], xb));
            }
            let cupl = fit_couplings(&cols_u, vu);
            let cupd = fit_couplings(&cols_d, vd);
            let mut rows: Vec<Vec<f64>> = vec![vec![0.0; n]; 18];
            let mut rhs = vec![0.0; 18];
            for r in 0..9 {
                rhs[r] = wu * vu[r];
                rhs[9 + r] = wd * vd[r];
            }
            for bi in 0..blocks.len() {
                for (j, &k) in blocks[bi].iter().enumerate() {
                    let gi = offsets[bi] + j;
                    for r in 0..9 {
                        rows[r][gi] = wu * cupl[bi] * a_up[r][k];
                        rows[9 + r][gi] = wd * cupd[bi] * a_dn[r][k];
                    }
                }
            }
            let x_new = least_squares(&rows, &rhs, n);
            let diff = x_new
                .iter()
                .zip(x.iter())
                .map(|(a, b)| (a - b).powi(2))
                .sum::<f64>()
                .sqrt();
            let step = 1e-12 * (1.0 + norm_slice(&x_new));
            x = x_new;
            if diff < step {
                break;
            }
        }
        // evaluate the converged point
        let mut cols_u: Vec<[f64; 9]> = Vec::new();
        let mut cols_d: Vec<[f64; 9]> = Vec::new();
        for bi in 0..blocks.len() {
            let xb = &x[offsets[bi]..offsets[bi + 1]];
            cols_u.push(block_image(a_up, &blocks[bi], xb));
            cols_d.push(block_image(a_dn, &blocks[bi], xb));
        }
        let cupl = fit_couplings(&cols_u, vu);
        let cupd = fit_couplings(&cols_d, vd);
        let mut ru = [0.0; 9];
        let mut rd = [0.0; 9];
        for i in 0..9 {
            ru[i] = vu[i];
            rd[i] = vd[i];
            for bi in 0..blocks.len() {
                ru[i] -= cupl[bi] * cols_u[bi][i];
                rd[i] -= cupd[bi] * cols_d[bi][i];
            }
        }
        let res2_up = dot9(&ru, &ru) / (nuf * nuf);
        let res2_down = dot9(&rd, &rd) / (ndf * ndf);
        let obj = (wu * wu) * dot9(&ru, &ru) + (wd * wd) * dot9(&rd, &rd);
        let better = match &best {
            None => true,
            Some(b) => obj < b.obj - 1e-15,
        };
        if better {
            let mut eff_scale = Vec::new();
            let mut eff_cos = Vec::new();
            let mut eff_norm_up = Vec::new();
            let mut eff_norm_down = Vec::new();
            for bi in 0..blocks.len() {
                let hu: [f64; 9] = std::array::from_fn(|i| cupl[bi] * cols_u[bi][i]);
                let hd: [f64; 9] = std::array::from_fn(|i| cupd[bi] * cols_d[bi][i]);
                let n1 = norm_slice(&hu);
                let n2 = norm_slice(&hd);
                eff_scale.push(if n1 > 1e-30 { dot9(&hu, &hd) / (n1 * n1) } else { 0.0 });
                eff_cos.push(if n1 * n2 > 0.0 { dot9(&hu, &hd) / (n1 * n2) } else { 0.0 });
                eff_norm_up.push(n1);
                eff_norm_down.push(n2);
            }
            let double_ratio = if blocks.len() == 2 {
                (cupd[0] / cupl[0]) / (cupd[1] / cupl[1])
            } else {
                f64::NAN
            };
            best = Some(FitResult {
                x: x.clone(),
                couple_up: cupl,
                couple_down: cupd,
                res2_up,
                res2_down,
                normrel_up: res2_up.sqrt(),
                normrel_down: res2_down.sqrt(),
                obj,
                eff_scale,
                eff_cos,
                eff_norm_up,
                eff_norm_down,
                double_ratio,
            });
        }
    }
    best.unwrap()
}

fn print_fit(label: &str, weighting: &str, f: &FitResult) {
    let join = |v: &[f64]| -> String {
        v.iter()
            .map(|x| format!("{x:.9}"))
            .collect::<Vec<_>>()
            .join("/")
    };
    let dr = if f.double_ratio.is_nan() {
        "nan".to_string()
    } else {
        format!("{:.9}", f.double_ratio)
    };
    let eff_ratio = if f.eff_scale.len() == 2 && f.eff_scale[1] != 0.0 {
        format!("{:.9}", f.eff_scale[0] / f.eff_scale[1])
    } else {
        "nan".to_string()
    };
    println!(
        "fit,{label},{weighting},obj,{:.9},res2_up,{:.9},res2_down,{:.9},normrel_up,{:.9},normrel_down,{:.9},double_ratio,{dr},eff_scale_ratio,{eff_ratio},couplings_up,{},couplings_down,{},eff_scale,{},eff_cos,{},eff_norm_up,{},eff_norm_down,{}",
        f.obj,
        f.res2_up,
        f.res2_down,
        f.normrel_up,
        f.normrel_down,
        join(&f.couple_up),
        join(&f.couple_down),
        join(&f.eff_scale),
        join(&f.eff_cos),
        join(&f.eff_norm_up),
        join(&f.eff_norm_down),
    );
}

fn reconstruct_fit(
    f: &FitResult,
    a_up: &[[f64; 9]; 9],
    a_dn: &[[f64; 9]; 9],
    blocks: &[Vec<usize>],
) -> ([f64; 9], [f64; 9]) {
    let mut offsets = vec![0usize; blocks.len() + 1];
    for i in 0..blocks.len() {
        offsets[i + 1] = offsets[i] + blocks[i].len();
    }
    let mut hu = [0.0; 9];
    let mut hd = [0.0; 9];
    for bi in 0..blocks.len() {
        let xb = &f.x[offsets[bi]..offsets[bi + 1]];
        let pu = block_image(a_up, &blocks[bi], xb);
        let pd = block_image(a_dn, &blocks[bi], xb);
        for i in 0..9 {
            hu[i] += f.couple_up[bi] * pu[i];
            hd[i] += f.couple_down[bi] * pd[i];
        }
    }
    (hu, hd)
}

fn to_strict_coeffs(basis: &[Mat; 9], strict: &[Mat; 9], c: &[f64; 9]) -> [f64; 9] {
    let mut h = zero();
    for k in 0..9 {
        h = add_m(&h, &scale_m(&basis[k], c[k]));
    }
    std::array::from_fn(|k| inner(&strict[k], &h))
}

fn print_strict_projection(
    label: &str,
    weighting: &str,
    hu_s: &[f64; 9],
    hd_s: &[f64; 9],
    exact_su: &[f64; 9],
    exact_sd: &[f64; 9],
) {
    let get = |v: &[f64; 9], idx: &[usize]| -> Vec<f64> { idx.iter().map(|&k| v[k]).collect() };
    let blocks: [(&str, Vec<usize>); 3] = [
        ("A1", vec![1]),
        ("A2", vec![2]),
        ("E", vec![3, 4, 5, 6, 7, 8]),
    ];
    let mut cs = [0.0; 3];
    for (bi, (bname, idx)) in blocks.iter().enumerate() {
        let vu = get(hu_s, idx);
        let vd = get(hd_s, idx);
        let (c, cos, res2, nu, nd) = fit_scale(&vu, &vd);
        cs[bi] = c;
        let eu = get(exact_su, idx);
        let ed = get(exact_sd, idx);
        let (ce, cose, res2e, nue, nde) = fit_scale(&eu, &ed);
        println!(
            "proj_fit,{label},{weighting},{bname},c,{c:.9},cos,{cos:.9},res2,{res2:.9},norm_up,{nu:.9},norm_down,{nd:.9},exact_c,{ce:.9},exact_cos,{cose:.9},exact_res2,{res2e:.9},exact_norm_up,{nue:.9},exact_norm_down,{nde:.9}"
        );
    }
    println!(
        "proj_fit,{label},{weighting},ratios,A1_over_E,{:.9},A2_over_E,{:.9},A1_over_A2,{:.9},exact_A1_over_E,1.599303292,exact_A2_over_E,1.432899662,exact_A1_over_A2,1.116130693",
        cs[0] / cs[2],
        cs[1] / cs[2],
        cs[0] / cs[1]
    );
}

fn shared_from_up_projection(
    a_up: &[[f64; 9]; 9],
    a_dn: &[[f64; 9]; 9],
    vu: &[f64; 9],
    vd: &[f64; 9],
    blocks: &[Vec<usize>],
) -> (f64, f64, Vec<f64>) {
    let a_vec: Vec<Vec<f64>> = (0..9).map(|i| (0..9).map(|j| a_up[i][j]).collect()).collect();
    let b_vec: Vec<f64> = vu.to_vec();
    let s = solve_linear(a_vec, b_vec);
    let mut cols: Vec<[f64; 9]> = Vec::new();
    for blk in blocks {
        let sb: Vec<f64> = blk.iter().map(|&k| s[k]).collect();
        cols.push(block_image(a_dn, blk, &sb));
    }
    let coef = fit_couplings(&cols, vd);
    let mut res = [0.0; 9];
    for i in 0..9 {
        res[i] = vd[i];
        for (b, c) in coef.iter().enumerate() {
            res[i] -= c * cols[b][i];
        }
    }
    let nd2 = dot9(vd, vd);
    let frac = dot9(&res, &res) / nd2;
    (frac, frac.sqrt(), coef)
}

fn tensor_from_block(basis: &[Mat; 9], block: &[usize], xb: &[f64]) -> Mat {
    let mut m = zero();
    for (j, &k) in block.iter().enumerate() {
        m = add_m(&m, &scale_m(&basis[k], xb[j]));
    }
    m
}

fn trace_anticomm(d: [f64; 3], s: &Mat) -> f64 {
    let mut t = 0.0;
    for i in 0..3 {
        t += d[i] * s[i][i].0;
    }
    2.0 * t
}

fn main() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    let v = ckm(S12, S13, S23, DELTA);
    let hu = spurion_up(&v, up);
    let hd = spurion_down(&v, down);
    let lb = legacy_basis();
    let sb = strict_basis();
    let lu = coeffs(&hu, &lb);
    let ld = coeffs(&hd, &lb);
    let su = coeffs(&hu, &sb);
    let sd = coeffs(&hd, &sb);

    println!("# Two-tensor family-spurion test and S3 irrep audit (route 4, follow-up to ADR-377).");
    println!("# Legacy basis L: 0 diag_A1, 1 realoff_A1, 2 imag_A1, 3 diag_E1, 4 diag_E2, 5 realoff_E1, 6 realoff_E2, 7 imag_E1, 8 imag_E2.");
    println!("# Strict basis S: 0 diag_A1, 1 realoff_A1, 2 A2_imag, 3 diag_E1, 4 diag_E2, 5 realoff_E1, 6 realoff_E2, 7 E_imag1, 8 E_imag2.");
    println!("# H_u = V^dag D_u V - D_u; H_d = V D_d V^dag - D_d; PDG CKM s12=0.2243 s13=0.00394 s23=0.0422 delta=1.144 rad; M_Z masses.");
    println!("# cols: kind,name,fields...");

    // Gram checks
    let mut gram_l = 0.0_f64;
    let mut gram_s = 0.0_f64;
    for i in 0..9 {
        for j in 0..9 {
            let want = if i == j { 1.0 } else { 0.0 };
            gram_l = gram_l.max((inner(&lb[i], &lb[j]) - want).abs());
            gram_s = gram_s.max((inner(&sb[i], &sb[j]) - want).abs());
        }
    }
    println!("check,gram,legacy,{gram_l:.3e},strict,{gram_s:.3e}");

    // S3 characters and strict irrep block closure
    let rt = rep_matrix(&sb, [1, 0, 2]);
    let rc = rep_matrix(&sb, [1, 2, 0]);
    let char_t = trace_rep(&rt);
    let char_c = trace_rep(&rc);
    let block_of = |k: usize| -> usize {
        if k <= 1 {
            0
        } else if k == 2 {
            1
        } else {
            2
        }
    };
    let mut mix = 0.0_f64;
    for k in 0..9 {
        for l in 0..9 {
            if block_of(k) != block_of(l) {
                mix = mix.max(rt[k][l].abs()).max(rc[k][l].abs());
            }
        }
    }
    let e_t: f64 = (3..9).map(|k| rt[k][k]).sum();
    let e_c: f64 = (3..9).map(|k| rc[k][k]).sum();
    println!(
        "check,s3,char_identity,9,char_transposition,{char_t:.9},char_3cycle,{char_c:.9},strict_block_mix,{mix:.3e},A2_sign_transposition,{:.9},A2_sign_3cycle,{:.9},E_trace_transposition,{e_t:.9},E_trace_3cycle,{e_c:.9}",
        rt[2][2], rc[2][2]
    );
    // legacy imag_A1 mixing
    let rl = rep_matrix(&lb, [1, 0, 2]);
    let mix_sq_e: f64 = (3..9).map(|k| rl[k][2] * rl[k][2]).sum();
    let a2_in_legacy = coeffs(&sb[2], &lb);
    println!(
        "audit,legacy_imag_A1_perm_transposition,c2,{:.9},c7,{:.9},c8,{:.9},mix_sq_in_legacy_E,{mix_sq_e:.9}",
        rl[2][2], rl[7][2], rl[8][2]
    );
    println!(
        "audit,strict_A2_in_legacy,c2,{:.9},c7,{:.9},c8,{:.9}",
        a2_in_legacy[2], a2_in_legacy[7], a2_in_legacy[8]
    );

    // Exact spurion coefficients in both bases
    for k in 0..9 {
        println!("coef,legacy,up,{},{:.9}", LEGACY_NAMES[k], lu[k]);
        println!("coef,legacy,down,{},{:.9}", LEGACY_NAMES[k], ld[k]);
        println!("coef,strict,up,{},{:.9}", STRICT_NAMES[k], su[k]);
        println!("coef,strict,down,{},{:.9}", STRICT_NAMES[k], sd[k]);
    }

    // Block scale rows
    let sum_blocks = |c: &[f64; 9], blk: &[usize]| -> Vec<f64> { blk.iter().map(|&k| c[k]).collect() };
    let print_scale = |label: &str, blk: &[usize], c_name: &str, u: &[f64; 9], d: &[f64; 9]| {
        let vu = sum_blocks(u, blk);
        let vd = sum_blocks(d, blk);
        let (c, cos, res2, nu, nd) = fit_scale(&vu, &vd);
        println!(
            "scale,{label},{c_name},c,{c:.9},cos,{cos:.9},res2,{res2:.9},norm_up,{nu:.9},norm_down,{nd:.9}"
        );
        c
    };
    let c_la = print_scale("legacy", &[1, 2], "Ablock(1,2)", &lu, &ld);
    let c_le = print_scale("legacy", &[3, 4, 5, 6, 7, 8], "E(3..8)", &lu, &ld);
    print_scale("legacy", &[1], "realoff_A1(1)", &lu, &ld);
    print_scale("legacy", &[2], "imag_A1(2)", &lu, &ld);
    let c_sa1 = print_scale("strict", &[1], "A1(1)", &su, &sd);
    let c_sa2 = print_scale("strict", &[2], "A2(2)", &su, &sd);
    let c_se = print_scale("strict", &[3, 4, 5, 6, 7, 8], "E(3..8)", &su, &sd);
    print_scale("strict", &[0, 1], "A1_diag_realoff(0,1)", &su, &sd);
    println!(
        "ratio,legacy,Ablock_over_E,{:.9},inverse,{:.9}",
        c_la / c_le,
        1.0 / (c_la / c_le)
    );
    println!(
        "ratio,strict,A1_over_E,{:.9},A2_over_E,{:.9},A1_over_A2,{:.9}",
        c_sa1 / c_se,
        c_sa2 / c_se,
        c_sa1 / c_sa2
    );

    let au_l = linop_coeffs(up, &lb);
    let ad_l = linop_coeffs(down, &lb);
    let au_s = linop_coeffs(up, &sb);
    let ad_s = linop_coeffs(down, &sb);

    // Fit variants
    let legacy_traceful = vec![vec![0, 1, 2], vec![3, 4, 5, 6, 7, 8]];
    let legacy_tracezero = vec![vec![1, 2], vec![3, 4, 5, 6, 7, 8]];
    let strict_two = vec![vec![0, 1, 2], vec![3, 4, 5, 6, 7, 8]];
    let strict_three = vec![vec![0, 1], vec![2], vec![3, 4, 5, 6, 7, 8]];
    let strict_a2e = vec![vec![2], vec![3, 4, 5, 6, 7, 8]];

    let fit_prod = |a: &[[f64; 9]; 9], b: &[[f64; 9]; 9], u: &[f64; 9], d: &[f64; 9], bl: &[Vec<usize>], nw: bool| -> FitResult {
        fit_shared_tensors(a, b, u, d, bl, nw, 64, 400)
    };

    let f_lt_n = fit_prod(&au_l, &ad_l, &lu, &ld, &legacy_traceful, true);
    print_fit("legacy_traceful_A[0_1_2]+E[3..8]", "normalized", &f_lt_n);
    let f_lt_a = fit_prod(&au_l, &ad_l, &lu, &ld, &legacy_traceful, false);
    print_fit("legacy_traceful_A[0_1_2]+E[3..8]", "unnormalized", &f_lt_a);

    let f_lz_n = fit_prod(&au_l, &ad_l, &lu, &ld, &legacy_tracezero, true);
    print_fit("legacy_tracezero_A[1_2]+E[3..8]", "normalized", &f_lz_n);
    let f_lz_a = fit_prod(&au_l, &ad_l, &lu, &ld, &legacy_tracezero, false);
    print_fit("legacy_tracezero_A[1_2]+E[3..8]", "unnormalized", &f_lz_a);

    let f_s2_n = fit_prod(&au_s, &ad_s, &su, &sd, &strict_two, true);
    print_fit("strict_two_tensor_singlet[0_1_2]+E[3..8]", "normalized", &f_s2_n);
    let f_s2_a = fit_prod(&au_s, &ad_s, &su, &sd, &strict_two, false);
    print_fit("strict_two_tensor_singlet[0_1_2]+E[3..8]", "unnormalized", &f_s2_a);

    let f_s3_n = fit_prod(&au_s, &ad_s, &su, &sd, &strict_three, true);
    print_fit("strict_three_tensor_A1[0_1]+A2[2]+E[3..8]", "normalized", &f_s3_n);
    let f_s3_a = fit_prod(&au_s, &ad_s, &su, &sd, &strict_three, false);
    print_fit("strict_three_tensor_A1[0_1]+A2[2]+E[3..8]", "unnormalized", &f_s3_a);

    let f_a2_n = fit_prod(&au_s, &ad_s, &su, &sd, &strict_a2e, true);
    print_fit("strict_A2[2]+E[3..8]", "normalized", &f_a2_n);
    let f_a2_a = fit_prod(&au_s, &ad_s, &su, &sd, &strict_a2e, false);
    print_fit("strict_A2[2]+E[3..8]", "unnormalized", &f_a2_a);

    // Strict-irrep projections of the fitted models (reconstructed H in the strict basis)
    for (label, weighting, f, a_up, a_dn, blocks, is_legacy) in [
        ("legacy_traceful_A[0_1_2]+E[3..8]", "normalized", &f_lt_n, &au_l, &ad_l, &legacy_traceful, true),
        ("legacy_traceful_A[0_1_2]+E[3..8]", "unnormalized", &f_lt_a, &au_l, &ad_l, &legacy_traceful, true),
        ("legacy_tracezero_A[1_2]+E[3..8]", "normalized", &f_lz_n, &au_l, &ad_l, &legacy_tracezero, true),
        ("legacy_tracezero_A[1_2]+E[3..8]", "unnormalized", &f_lz_a, &au_l, &ad_l, &legacy_tracezero, true),
        ("strict_two_tensor_singlet[0_1_2]+E[3..8]", "normalized", &f_s2_n, &au_s, &ad_s, &strict_two, false),
        ("strict_two_tensor_singlet[0_1_2]+E[3..8]", "unnormalized", &f_s2_a, &au_s, &ad_s, &strict_two, false),
        ("strict_three_tensor_A1[0_1]+A2[2]+E[3..8]", "normalized", &f_s3_n, &au_s, &ad_s, &strict_three, false),
        ("strict_three_tensor_A1[0_1]+A2[2]+E[3..8]", "unnormalized", &f_s3_a, &au_s, &ad_s, &strict_three, false),
    ] {
        let (hu_b, hd_b) = reconstruct_fit(f, a_up, a_dn, blocks);
        let hu_s = if is_legacy { to_strict_coeffs(&lb, &sb, &hu_b) } else { hu_b };
        let hd_s = if is_legacy { to_strict_coeffs(&lb, &sb, &hd_b) } else { hd_b };
        print_strict_projection(label, weighting, &hu_s, &hd_s, &su, &sd);
    }

    // Shared-from-up projections
    let all9 = vec![(0..9).collect::<Vec<usize>>()];
    for (label, a, b, u, d, bl) in [
        ("legacy_single_S_all9", &au_l, &ad_l, &lu, &ld, &all9),
        ("legacy_traceful_A+E", &au_l, &ad_l, &lu, &ld, &legacy_traceful),
        ("legacy_tracezero_A+E", &au_l, &ad_l, &lu, &ld, &legacy_tracezero),
        ("strict_two_tensor_singlet+E", &au_s, &ad_s, &su, &sd, &strict_two),
        ("strict_three_tensor_A1+A2+E", &au_s, &ad_s, &su, &sd, &strict_three),
        ("strict_A2+E", &au_s, &ad_s, &su, &sd, &strict_a2e),
    ] {
        let (frac, normrel, coef) = shared_from_up_projection(a, b, u, d, bl);
        let cs: Vec<String> = coef.iter().map(|x| format!("{x:.9}")).collect();
        println!(
            "proj,shared_from_up,{label},res2,{frac:.9},normrel,{normrel:.9},coef,{}",
            cs.join("/")
        );
    }

    // Contraction traces of the fitted shared tensors (legacy traceful)
    for (tag, f) in [("normalized", &f_lt_n), ("unnormalized", &f_lt_a)] {
        let xa = &f.x[0..3];
        let xe = &f.x[3..9];
        let sa = tensor_from_block(&lb, &legacy_traceful[0], xa);
        let se = tensor_from_block(&lb, &legacy_traceful[1], xe);
        let tu_a = trace_anticomm(up, &sa);
        let tu_e = trace_anticomm(up, &se);
        let td_a = trace_anticomm(down, &sa);
        let td_e = trace_anticomm(down, &se);
        let ratio_up = tu_a / tu_e;
        let ratio_down = td_a / td_e;
        let du_a = td_a / tu_a;
        let du_e = td_e / tu_e;
        println!(
            "trace,legacy_traceful_{tag},tr_up_A,{tu_a:.9e},tr_up_E,{tu_e:.9e},tr_down_A,{td_a:.9e},tr_down_E,{td_e:.9e},ratio_up,{ratio_up:.9},ratio_down,{ratio_down:.9},downup_A,{du_a:.9},downup_E,{du_e:.9},double,{:.9}",
            du_a / du_e
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn irrep_audit_and_two_tensor_fit() {
        let up = up_masses_mz();
        let down = down_masses_mz();
        let v = ckm(S12, S13, S23, DELTA);
        let hu = spurion_up(&v, up);
        let hd = spurion_down(&v, down);
        let lb = legacy_basis();
        let sb = strict_basis();
        for i in 0..9 {
            for j in 0..9 {
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((inner(&lb[i], &lb[j]) - want).abs() < 1e-12);
                assert!((inner(&sb[i], &sb[j]) - want).abs() < 1e-12);
            }
        }
        // characters under the stated permutation action
        let rt = rep_matrix(&sb, [1, 0, 2]);
        let rc = rep_matrix(&sb, [1, 2, 0]);
        assert!((trace_rep(&rt) - 1.0).abs() < 1e-12, "char transposition");
        assert!(trace_rep(&rc).abs() < 1e-12, "char 3-cycle");
        // strict irrep blocks do not mix
        let block_of = |k: usize| if k <= 1 { 0 } else if k == 2 { 1 } else { 2 };
        for k in 0..9 {
            for l in 0..9 {
                if block_of(k) != block_of(l) {
                    assert!(rt[k][l].abs() < 1e-12 && rc[k][l].abs() < 1e-12);
                }
            }
        }
        // A2 is odd under transposition, even under the 3-cycle
        assert!((rt[2][2] + 1.0).abs() < 1e-12);
        assert!((rc[2][2] - 1.0).abs() < 1e-12);
        // legacy imag_A1 mixes into the legacy E imaginary copies
        let rl = rep_matrix(&lb, [1, 0, 2]);
        assert!((rl[2][2] - 1.0 / 3.0).abs() < 1e-9);
        assert!((rl[7][2] + 0.4714045207910317).abs() < 1e-9);
        assert!((rl[8][2] + 0.816496580927726).abs() < 1e-9);
        // exact strict-basis coefficients
        let su = coeffs(&hu, &sb);
        let sd = coeffs(&hd, &sb);
        assert!((su[1] + 4.752475726).abs() < 2e-6);
        assert!((sd[1] - 0.108527503).abs() < 2e-6);
        assert!((su[2] + 0.389697504).abs() < 2e-6);
        assert!((sd[2] - 0.007973197).abs() < 2e-6);
        // strict scale ratios
        let (ca1, _, _, _, _) = fit_scale(&su[1..2], &sd[1..2]);
        let (ca2, _, _, _, _) = fit_scale(&su[2..3], &sd[2..3]);
        let (ce, _, _, _, _) = fit_scale(&su[3..9], &sd[3..9]);
        assert!((ca1 / ce - 1.599303).abs() < 1e-4);
        assert!((ca2 / ce - 1.432900).abs() < 1e-4);
        assert!((ca1 / ca2 - 1.116131).abs() < 1e-4);
        // two-tensor fit (short run for the test)
        let lu = coeffs(&hu, &lb);
        let ld = coeffs(&hd, &lb);
        let au = linop_coeffs(up, &lb);
        let ad = linop_coeffs(down, &lb);
        let blocks = vec![vec![0, 1, 2], vec![3, 4, 5, 6, 7, 8]];
        let f = fit_shared_tensors(&au, &ad, &lu, &ld, &blocks, true, 6, 150);
        assert!(f.res2_up < 0.01 && f.res2_down < 0.01, "res2 {} {}", f.res2_up, f.res2_down);
        assert!((f.double_ratio - 1.104).abs() < 0.02, "double ratio {}", f.double_ratio);
        let (hu_b, hd_b) = reconstruct_fit(&f, &au, &ad, &blocks);
        let hu_s = to_strict_coeffs(&lb, &sb, &hu_b);
        let hd_s = to_strict_coeffs(&lb, &sb, &hd_b);
        let (c1, _, _, _, _) = fit_scale(&hu_s[1..2], &hd_s[1..2]);
        let (ce_fit, _, _, _, _) = fit_scale(&hu_s[3..9], &hd_s[3..9]);
        assert!((c1 / ce_fit - 1.6084).abs() < 0.01, "projected A1/E {}", c1 / ce_fit);
    }
}
