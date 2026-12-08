//! How many phase-breaking terms does the family sector need?
//!
//! The base potential is
//!   V0 = sum_i (-mu_i^2 |chi_i|^2 + lambda |chi_i|^4) + kappa Re(chi_1 chi_2 chi_3)
//! with lambda = 1 (the scale is fixed by the required moduli). At a prescribed
//! VEV the stationarity conditions dV/dchi_i = 0 are *linear* in
//! (mu_1^2, mu_2^2, mu_3^2, kappa), so adding a term g T(x) makes each
//! extension a linear least-squares problem: six real equations against
//! five (or six) unknowns. This example evaluates the residual at the VEVs
//! required by the exact family fit, for single terms and for pairs.

type Vec3 = [(f64, f64); 3];

const TARGET: Vec3 = [
    (-0.408176, -0.666138),
    (0.815769, -0.138611),
    (-0.307391, -0.496381),
];

fn cubic(x: &Vec3) -> f64 {
    // Re(chi_1 chi_2 chi_3)
    let (a, b, c) = (x[0], x[1], x[2]);
    (a.0 * b.0 - a.1 * b.1) * c.0 - (a.0 * b.1 + a.1 * b.0) * c.1
}

fn term(x: &Vec3, kind: usize) -> f64 {
    let (a, b, c) = (x[0], x[1], x[2]);
    match kind {
        0 => {
            // Re(chi_1^2 chi_2^*)
            let (u, v) = (a.0 * a.0 - a.1 * a.1, 2.0 * a.0 * a.1);
            u * b.0 + v * b.1
        }
        1 => {
            // Re(chi_1^3)
            a.0 * a.0 * a.0 - 3.0 * a.0 * a.1 * a.1
        }
        2 => {
            // Re(chi_1^2 chi_2)
            let (u, v) = (a.0 * a.0 - a.1 * a.1, 2.0 * a.0 * a.1);
            u * b.0 - v * b.1
        }
        3 => {
            // Re(chi_1 chi_2^*)
            a.0 * b.0 + a.1 * b.1
        }
        4 => {
            // Re(chi_1^2 chi_3^*)
            let (u, v) = (a.0 * a.0 - a.1 * a.1, 2.0 * a.0 * a.1);
            u * c.0 + v * c.1
        }
        _ => {
            // Re(chi_1 chi_2^2)
            let (u, v) = (b.0 * b.0 - b.1 * b.1, 2.0 * b.0 * b.1);
            a.0 * u - a.1 * v
        }
    }
}

fn term_names() -> [&'static str; 6] {
    [
        "Re(chi1^2 chi2*)",
        "Re(chi1^3)",
        "Re(chi1^2 chi2)",
        "Re(chi1 chi2*)",
        "Re(chi1^2 chi3*)",
        "Re(chi1 chi2^2)",
    ]
}

fn partials<F: Fn(&Vec3) -> f64>(f: F, x: &Vec3) -> [f64; 6] {
    let h = 1e-7;
    let mut g = [0.0_f64; 6];
    for i in 0..3 {
        for comp in 0..2 {
            let mut xp = *x;
            let mut xm = *x;
            if comp == 0 {
                xp[i].0 += h;
                xm[i].0 -= h;
            } else {
                xp[i].1 += h;
                xm[i].1 -= h;
            }
            g[2 * i + comp] = (f(&xp) - f(&xm)) / (2.0 * h);
        }
    }
    g
}

fn solve(a: &mut Vec<Vec<f64>>, b: &mut Vec<f64>) -> Vec<f64> {
    // Gaussian elimination with partial pivoting; a is square.
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        for r in (col + 1)..n {
            if a[r][col].abs() > a[piv][col].abs() { piv = r; }
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let d = a[col][col];
        if d.abs() < 1e-14 { continue; }
        for r in (col + 1)..n {
            let factor = a[r][col] / d;
            for c in col..n { a[r][c] -= factor * a[col][c]; }
            b[r] -= factor * b[col];
        }
    }
    let mut x = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n { s -= a[i][j] * x[j]; }
        x[i] = if a[i][i].abs() > 1e-14 { s / a[i][i] } else { 0.0 };
    }
    x
}

fn least_squares(base: &[f64; 6], cols: &[&Vec<f64>], rhs_known: &[f64; 6]) -> (f64, Vec<f64>) {
    // Stationarity: sum_k col_k * param_k + rhs_known = 0 for each of 6 equations.
    let n = cols.len();
    let mut ata = vec![vec![0.0_f64; n]; n];
    let mut atb = vec![0.0_f64; n];
    for i in 0..n {
        for j in 0..n {
            ata[i][j] = (0..6).map(|r| cols[i][r] * cols[j][r]).sum();
        }
        atb[i] = (0..6).map(|r| cols[i][r] * (-rhs_known[r])).sum();
    }
    let _ = base;
    let p = solve(&mut ata, &mut atb);
    // residual of the original system
    let mut res = 0.0;
    for r in 0..6 {
        let mut s = rhs_known[r];
        for i in 0..n { s += cols[i][r] * p[i]; }
        res += s * s;
    }
    (res.sqrt(), p)
}

/// RREF with partial pivoting; returns (rank, null-space basis vectors as
/// parameter vectors) for a square matrix.
fn null_space(mut a: Vec<Vec<f64>>) -> (usize, Vec<Vec<f64>>) {
    let nrows = a.len();
    let n = a[0].len();
    let mut pivot_col = vec![usize::MAX; n];
    let mut row = 0usize;
    for col in 0..n {
        if row >= nrows { break; }
        let mut piv = row;
        for r in row..nrows {
            if a[r][col].abs() > a[piv][col].abs() { piv = r; }
        }
        if a[piv][col].abs() < 1e-9 { continue; }
        a.swap(row, piv);
        let d = a[row][col];
        for c in col..n { a[row][c] /= d; }
        for r in 0..nrows {
            if r != row && a[r][col].abs() > 1e-12 {
                let f = a[r][col];
                for c in col..n { a[r][c] -= f * a[row][c]; }
            }
        }
        pivot_col[col] = row;
        row += 1;
    }
    let rank = row;
    let free: Vec<usize> = (0..n).filter(|c| pivot_col[*c] == usize::MAX).collect();
    let mut basis = Vec::new();
    for &f in &free {
        let mut v = vec![0.0_f64; n];
        v[f] = 1.0;
        for col in 0..n {
            let pr = pivot_col[col];
            if pr != usize::MAX { v[col] = -a[pr][f]; }
        }
        let nv: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in v.iter_mut() { *x /= nv; }
        basis.push(v);
    }
    (rank, basis)
}


fn potential(x: &Vec3, mu2: &[f64; 3], kappa: f64, g: &[f64], kinds: &[usize]) -> f64 {
    let mut v = 0.0;
    for i in 0..3 {
        let r2 = x[i].0 * x[i].0 + x[i].1 * x[i].1;
        v += -mu2[i] * r2 + r2 * r2;
    }
    v += kappa * cubic(x);
    for (j, k) in kinds.iter().enumerate() {
        v += g[j] * term(x, *k);
    }
    v
}

fn hessian(x: &Vec3, mu2: &[f64; 3], kappa: f64, g: &[f64], kinds: &[usize]) -> [[f64; 6]; 6] {
    let h = 1e-5;
    let mut grad = |y: &Vec3| -> [f64; 6] {
        let mut gr = [0.0_f64; 6];
        for i in 0..3 {
            for comp in 0..2 {
                let mut yp = *y;
                let mut ym = *y;
                if comp == 0 { yp[i].0 += h; ym[i].0 -= h; } else { yp[i].1 += h; ym[i].1 -= h; }
                gr[2 * i + comp] = (potential(&yp, mu2, kappa, g, kinds) - potential(&ym, mu2, kappa, g, kinds)) / (2.0 * h);
            }
        }
        gr
    };
    let mut hm = [[0.0_f64; 6]; 6];
    for a in 0..3 {
        for ca in 0..2 {
            let idx = 2 * a + ca;
            let mut xp = *x;
            let mut xm = *x;
            if ca == 0 { xp[a].0 += h; xm[a].0 -= h; } else { xp[a].1 += h; xm[a].1 -= h; }
            let gp = grad(&xp);
            let gm = grad(&xm);
            for b in 0..6 { hm[b][idx] = (gp[b] - gm[b]) / (2.0 * h); }
        }
    }
    hm
}

fn eig_min(a: [[f64; 6]; 6]) -> f64 {
    let mut m = a;
    for _ in 0..100 {
        let mut p = 0usize;
        let mut q = 1usize;
        let mut mx = 0.0_f64;
        for i in 0..6 {
            for j in (i + 1)..6 {
                if m[i][j].abs() > mx { mx = m[i][j].abs(); p = i; q = j; }
            }
        }
        if mx < 1e-12 { break; }
        let theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
        let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
        let c = 1.0 / (t * t + 1.0).sqrt();
        let s = t * c;
        for k in 0..6 {
            let (mkp, mkq) = (m[k][p], m[k][q]);
            m[k][p] = c * mkp - s * mkq;
            m[k][q] = s * mkp + c * mkq;
        }
        for k in 0..6 {
            let (mpk, mqk) = (m[p][k], m[q][k]);
            m[p][k] = c * mpk - s * mqk;
            m[q][k] = s * mpk + c * mqk;
        }
    }
    (0..6).map(|i| m[i][i]).fold(f64::INFINITY, f64::min)
}

fn main() {
    let x = TARGET;
    let mut known = [0.0_f64; 6];
    for i in 0..3 {
        let r2 = x[i].0 * x[i].0 + x[i].1 * x[i].1;
        known[2 * i] = 4.0 * r2 * x[i].0;
        known[2 * i + 1] = 4.0 * r2 * x[i].1;
    }
    let mut mu_cols: Vec<Vec<f64>> = Vec::new();
    for i in 0..3 {
        let mut c = vec![0.0_f64; 6];
        c[2 * i] = -2.0 * x[i].0;
        c[2 * i + 1] = -2.0 * x[i].1;
        mu_cols.push(c);
    }
    let cubic_col: Vec<f64> = partials(cubic, &x).to_vec();
    println!("# gradient scale at the target: {:.6}",
        known.iter().map(|v| v * v).sum::<f64>().sqrt());

    // Transpose convention: rows = equations, columns = parameters.
    let build = |cols: &[&Vec<f64>]| -> Vec<Vec<f64>> {
        let mut a = vec![vec![0.0_f64; cols.len()]; 6];
        for (j, c) in cols.iter().enumerate() {
            for r in 0..6 { a[r][j] = c[r]; }
        }
        a
    };

    // Singles with kappa free: five parameters for six equations.
    for kind in 0..6 {
        let t: Vec<f64> = partials(|y| term(y, kind), &x).to_vec();
        let cols: Vec<&Vec<f64>> = vec![&mu_cols[0], &mu_cols[1], &mu_cols[2], &cubic_col, &t];
        let (res, p) = least_squares(&known, &cols, &known);
        println!("# single {:<18} residual {:.2e} kappa={:+.4}", term_names()[kind], res, p[3]);
    }

    // Pairs with kappa free: six parameters for six equations. Check the null
    // space for a direction with non-zero kappa.
    let mut found_nonzero_kappa = false;
    for k1 in 0..6 {
        for k2 in (k1 + 1)..6 {
            let c1: Vec<f64> = partials(|y| term(y, k1), &x).to_vec();
            let c2: Vec<f64> = partials(|y| term(y, k2), &x).to_vec();
            let cols: Vec<&Vec<f64>> = vec![&mu_cols[0], &mu_cols[1], &mu_cols[2], &cubic_col, &c1, &c2];
            let a = build(&cols);
            let (rank, basis) = null_space(a);
            let kappa_max = basis.iter().map(|v| v[3].abs()).fold(0.0_f64, f64::max);
            if kappa_max > 1e-8 { found_nonzero_kappa = true; }
            println!("# pair {} + {} rank={} nullity={} max|kappa| in null space={:.3e}",
                term_names()[k1], term_names()[k2], rank, basis.len(), kappa_max);
        }
    }
    if !found_nonzero_kappa {
        println!("# no pair admits a stationary point with non-zero kappa");
    }

    // Triples: seven parameters for six equations; a null direction with
    // non-zero kappa would give a stationary point with the phases selected.
    let mut hits = 0usize;
    for k1 in 0..6 {
        for k2 in (k1 + 1)..6 {
            for k3 in (k2 + 1)..6 {
                let c1: Vec<f64> = partials(|y| term(y, k1), &x).to_vec();
                let c2: Vec<f64> = partials(|y| term(y, k2), &x).to_vec();
                let c3: Vec<f64> = partials(|y| term(y, k3), &x).to_vec();
                let cols: Vec<&Vec<f64>> = vec![&mu_cols[0], &mu_cols[1], &mu_cols[2], &cubic_col, &c1, &c2, &c3];
                let mut a = vec![vec![0.0_f64; cols.len()]; 6];
                for (j, c) in cols.iter().enumerate() {
                    for r in 0..6 { a[r][j] = c[r]; }
                }
                let (rank, basis) = null_space(a);
                let kappa_max = basis.iter().map(|v| v[3].abs()).fold(0.0_f64, f64::max);
                if kappa_max > 1e-8 {
                    hits += 1;
                    if hits <= 4 {
                        println!("# triple {} + {} + {} rank={} nullity={} max|kappa|={:.3e}",
                            term_names()[k1], term_names()[k2], term_names()[k3], rank, basis.len(), kappa_max);
                    }
                }
            }
        }
    }
    println!("# triples admitting a stationary point with non-zero kappa: {hits} of 20");

    // Verify one triple: build the parameters on the null direction with kappa
    // fixed at 0.5 and check the Hessian at the target.
    let kinds = [0usize, 2, 4];
    let c1: Vec<f64> = partials(|y| term(y, 0), &x).to_vec();
    let c2: Vec<f64> = partials(|y| term(y, 2), &x).to_vec();
    let c3: Vec<f64> = partials(|y| term(y, 4), &x).to_vec();
    let cols: Vec<&Vec<f64>> = vec![&mu_cols[0], &mu_cols[1], &mu_cols[2], &cubic_col, &c1, &c2, &c3];
    let mut a = vec![vec![0.0_f64; cols.len()]; 6];
    for (j, c) in cols.iter().enumerate() {
        for r in 0..6 { a[r][j] = c[r]; }
    }
    let (_, basis) = null_space(a);
    if let Some(v) = basis.first() {
        let t = 0.5 / v[3];
        let p0 = [2.0 * (x[0].0 * x[0].0 + x[0].1 * x[0].1),
                  2.0 * (x[1].0 * x[1].0 + x[1].1 * x[1].1),
                  2.0 * (x[2].0 * x[2].0 + x[2].1 * x[2].1), 0.0, 0.0, 0.0, 0.0];
        let params: Vec<f64> = (0..7).map(|i| p0[i] + t * v[i]).collect();
        let mu2 = [params[0], params[1], params[2]];
        let kappa = params[3];
        let g = [params[4], params[5], params[6]];
        println!("# triple parameters: mu^2=({:.3},{:.3},{:.3}) kappa={:.3} g=({:.3},{:.3},{:.3})",
            mu2[0], mu2[1], mu2[2], kappa, g[0], g[1], g[2]);
        let hm = hessian(&x, &mu2, kappa, &g, &kinds);
        println!("# Hessian minimum eigenvalue at the target: {:.4}", eig_min(hm));
    }

    // Four terms: eight parameters, six equations, two-dimensional null space.
    // Search the null space for a parameter set where the target is a minimum.
    let mut best = (f64::NEG_INFINITY, 0usize, [0usize; 4], [0.0_f64; 2], [0.0_f64; 8]);
    let mut combos = 0usize;
    for k1 in 0..6 {
        for k2 in (k1 + 1)..6 {
            for k3 in (k2 + 1)..6 {
                for k4 in (k3 + 1)..6 {
                    combos += 1;
                    let kinds = [k1, k2, k3, k4];
                    let c: Vec<Vec<f64>> = (0..4).map(|j| partials(|y| term(y, kinds[j]), &x).to_vec()).collect();
                    let cols: Vec<&Vec<f64>> = vec![&mu_cols[0], &mu_cols[1], &mu_cols[2], &cubic_col, &c[0], &c[1], &c[2], &c[3]];
                    let mut a = vec![vec![0.0_f64; cols.len()]; 6];
                    for (j, col) in cols.iter().enumerate() {
                        for r in 0..6 { a[r][j] = col[r]; }
                    }
                    let (_, basis) = null_space(a);
                    if basis.len() < 2 { continue; }
                    let p0 = [2.0 * (x[0].0 * x[0].0 + x[0].1 * x[0].1),
                              2.0 * (x[1].0 * x[1].0 + x[1].1 * x[1].1),
                              2.0 * (x[2].0 * x[2].0 + x[2].1 * x[2].1), 0.0, 0.0, 0.0, 0.0, 0.0];
                    for i1 in 0..=20 {
                        for i2 in 0..=20 {
                            let t1 = -2.0 + 4.0 * i1 as f64 / 20.0;
                            let t2 = -2.0 + 4.0 * i2 as f64 / 20.0;
                            let mut params = [0.0_f64; 8];
                            for j in 0..8 { params[j] = p0[j] + t1 * basis[0][j] + t2 * basis[1][j]; }
                            if params[3].abs() < 1e-3 { continue; }
                            if params[0] <= 0.0 || params[1] <= 0.0 || params[2] <= 0.0 { continue; }
                            let mu2 = [params[0], params[1], params[2]];
                            let g = [params[4], params[5], params[6], params[7]];
                            let hm = hessian(&x, &mu2, params[3], &g, &kinds);
                            let lam = eig_min(hm);
                            if lam > best.0 { best = (lam, combos, kinds, [t1, t2], params); }
                        }
                    }
                }
            }
        }
    }
    println!("# four-term search: best Hessian minimum eigenvalue {:.4} at kinds {:?} (t={:?})", best.0, best.2, best.3);
    println!("# full parameter set: mu^2=({:.6},{:.6},{:.6}) kappa={:.6}", best.4[0], best.4[1], best.4[2], best.4[3]);
    println!("# couplings g=({:+.6},{:+.6},{:+.6},{:+.6}) for kinds {:?}",
        best.4[4], best.4[5], best.4[6], best.4[7], best.2);
    // Structure tests on the couplings.
    let g = [best.4[4], best.4[5], best.4[6], best.4[7]];
    for (i, v) in g.iter().enumerate() {
        println!("# g[{}]={:+.6} |g|={:.6} arg={:+.6} |g|/|g0|={:.6}",
            i, v, v.abs(), if *v < 0.0 { std::f64::consts::PI } else { 0.0 },
            v / g[0]);
    }
    // Are those ratios invariant along the null-space family? Sample the family
    // and record the spread of the coupling ratios.
    let kinds_best = best.2;
    let c: Vec<Vec<f64>> = (0..4).map(|j| partials(|y| term(y, kinds_best[j]), &x).to_vec()).collect();
    let cols_f: Vec<&Vec<f64>> = vec![&mu_cols[0], &mu_cols[1], &mu_cols[2], &cubic_col, &c[0], &c[1], &c[2], &c[3]];
    let mut af = vec![vec![0.0_f64; cols_f.len()]; 6];
    for (j, col) in cols_f.iter().enumerate() {
        for r in 0..6 { af[r][j] = col[r]; }
    }
    let (_, bf) = null_space(af);
    let p0 = [2.0 * (x[0].0 * x[0].0 + x[0].1 * x[0].1),
              2.0 * (x[1].0 * x[1].0 + x[1].1 * x[1].1),
              2.0 * (x[2].0 * x[2].0 + x[2].1 * x[2].1), 0.0, 0.0, 0.0, 0.0, 0.0];
    let mut ratio_range = [(f64::INFINITY, f64::NEG_INFINITY); 4];
    let mut stable = 0usize;
    for i1 in 0..=40 {
        for i2 in 0..=40 {
            let t1 = -3.0 + 6.0 * i1 as f64 / 40.0;
            let t2 = -3.0 + 6.0 * i2 as f64 / 40.0;
            let mut params = [0.0_f64; 8];
            for j in 0..8 { params[j] = p0[j] + t1 * bf[0][j] + t2 * bf[1][j]; }
            if params[0] <= 0.0 || params[1] <= 0.0 || params[2] <= 0.0 { continue; }
            let mu2 = [params[0], params[1], params[2]];
            let gg = [params[4], params[5], params[6], params[7]];
            let hm = hessian(&x, &mu2, params[3], &gg, &kinds_best);
            if eig_min(hm) <= 0.0 { continue; }
            stable += 1;
            for j in 0..4 {
                let r = (gg[j] / gg[0]).abs();
                ratio_range[j].0 = ratio_range[j].0.min(r);
                ratio_range[j].1 = ratio_range[j].1.max(r);
            }
        }
    }
    println!("# stable (minimum) parameter sets found: {stable}");
    for j in 0..4 {
        println!("# ratio |g[{}]/g[0]| ranges over [{:.3}, {:.3}] along the family", j, ratio_range[j].0, ratio_range[j].1);
    }
    println!("# a residual structure would require these ratios to be fixed");
    if best.0 > 0.0 {
        println!("# the target is a local minimum with four phase-breaking terms");
    } else {
        println!("# even four terms leave the target a saddle");
    }
}
