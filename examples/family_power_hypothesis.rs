//! Can one complex order parameter generate the three family couplings?
//!
//! Exact family fit: b = (-0.408176,-0.666138), c = (0.815769,-0.138611),
//! d = (-0.307391,-0.496381). If b, c, d were powers of a single complex VEV
//! Phi, the six numbers would follow from two parameters. This example fits
//! several power maps by least squares and reports the residual, then runs the
//! rank/nullity test for a symmetry-fixed Z3 triplet potential.

type C = (f64, f64);

const B: C = (-0.408176, -0.666138);
const CC: C = (0.815769, -0.138611);
const D: C = (-0.307391, -0.496381);

fn add(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }
fn mul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn sub(a: C, b: C) -> C { (a.0 - b.0, a.1 - b.1) }
fn abs2(a: C) -> f64 { a.0 * a.0 + a.1 * a.1 }
fn conj(a: C) -> C { (a.0, -a.1) }

fn sq(a: C) -> C { mul(a, a) }
fn cube(a: C) -> C { mul(mul(a, a), a) }

fn inv(x: &[C; 3], k: usize) -> f64 {
    match k {
        0 => (0..3).map(|i| abs2(x[i])).sum(),
        1 => (0..3).map(|i| abs2(x[i]) * abs2(x[i])).sum(),
        2 => {
            let mut s = 0.0;
            for i in 0..3 {
                for j in (i + 1)..3 { s += abs2(x[i]) * abs2(x[j]); }
            }
            s
        }
        3 => {
            let t = mul(x[0], mul(x[1], x[2]));
            t.0
        }
        4 => (0..3).map(|i| cube(x[i]).0).sum(),
        _ => {
            // Re(chi1^2 chi2 + chi2^2 chi3 + chi3^2 chi1)
            let t = add(add(mul(sq(x[0]), x[1]), mul(sq(x[1]), x[2])), mul(sq(x[2]), x[0]));
            t.0
        }
    }
}

fn inv_partials(x: &[C; 3], k: usize) -> [f64; 6] {
    let h = 1e-7;
    let mut g = [0.0_f64; 6];
    for i in 0..3 {
        for comp in 0..2 {
            let mut xp = *x;
            let mut xm = *x;
            if comp == 0 { xp[i].0 += h; xm[i].0 -= h; } else { xp[i].1 += h; xm[i].1 -= h; }
            g[2 * i + comp] = (inv(&xp, k) - inv(&xm, k)) / (2.0 * h);
        }
    }
    g
}

fn main() {
    // Power maps: (b, c, d) as functions of Phi.
    let maps: [(&str, fn(C) -> C, fn(C) -> C, fn(C) -> C); 3] = [
        ("(Phi, Phi^2, Phi^3)", |p| p, sq, cube),
        ("(Phi, Phi^2, conj(Phi)^3)", |p| p, sq, |p| cube(conj(p))),
        ("(Phi, conj(Phi), Phi^3)", |p| p, |p| conj(p), cube),
    ];
    for (name, fb, fc, fd) in maps {
        let mut best = (f64::INFINITY, (0.0_f64, 0.0_f64));
        let mut x = -1.5_f64;
        while x <= 1.5 {
            let mut y = -1.5_f64;
            while y <= 1.5 {
                let p = (x, y);
                let rb = sub(fb(p), B);
                let rc = sub(fc(p), CC);
                let rd = sub(fd(p), D);
                let r = abs2(rb) + abs2(rc) + abs2(rd);
                if r < best.0 { best = (r, p); }
                y += 0.005;
            }
            x += 0.005;
        }
        let (r, p) = best;
        println!("# map {name}: best Phi=({:.5},{:.5}) squared residual {:.6e} (rms {:.4})",
            p.0, p.1, r, (r / 3.0).sqrt());
    }
    // Reference scale of the couplings.
    println!("# |b|^2+|c|^2+|d|^2 = {:.4}",
        abs2(B) + abs2(CC) + abs2(D));

    // Symmetry-fixed Z3 triplet: V = m2 sum|chi|^2 + l sum|chi|^4
    //   + l' sum_{i<j}|chi_i|^2|chi_j|^2 + k Re(chi1 chi2 chi3).
    // Stationarity is linear in (m2, l, l', k): six equations, four parameters.
    let x = [B, CC, D];
    let mut r2 = [0.0_f64; 3];
    for i in 0..3 { r2[i] = abs2(x[i]); }
    // gradient of sum|chi|^2
    let mut g_m = [0.0_f64; 6];
    // gradient of sum|chi|^4
    let mut g_l = [0.0_f64; 6];
    // gradient of sum_{i<j}|chi_i|^2|chi_j|^2
    let mut g_lp = [0.0_f64; 6];
    for i in 0..3 {
        g_m[2 * i] = 2.0 * x[i].0;
        g_m[2 * i + 1] = 2.0 * x[i].1;
        g_l[2 * i] = 4.0 * r2[i] * x[i].0;
        g_l[2 * i + 1] = 4.0 * r2[i] * x[i].1;
    }
    for i in 0..3 {
        let others = r2[(i + 1) % 3] + r2[(i + 2) % 3];
        g_lp[2 * i] = 2.0 * others * x[i].0;
        g_lp[2 * i + 1] = 2.0 * others * x[i].1;
    }
    // gradient of Re(chi1 chi2 chi3)
    let (a, b2, c2) = (x[0], x[1], x[2]);
    let g_k = [
        a.0 * b2.0 * c2.0 - a.0 * b2.1 * c2.1 - a.1 * b2.0 * c2.1 - a.1 * b2.1 * c2.0,
        a.0 * b2.0 * c2.1 + a.0 * b2.1 * c2.0 + a.1 * b2.0 * c2.0 - a.1 * b2.1 * c2.1,
        b2.0 * a.0 * c2.0 - b2.0 * a.1 * c2.1 - b2.1 * a.0 * c2.1 - b2.1 * a.1 * c2.0,
        b2.0 * a.0 * c2.1 + b2.0 * a.1 * c2.0 + b2.1 * a.0 * c2.0 - b2.1 * a.1 * c2.1,
        c2.0 * a.0 * b2.0 - c2.0 * a.1 * b2.1 - c2.1 * a.0 * b2.1 - c2.1 * a.1 * b2.0,
        c2.0 * a.0 * b2.1 + c2.0 * a.1 * b2.0 + c2.1 * a.0 * b2.0 - c2.1 * a.1 * b2.1,
    ];
    // Least squares for four parameters: columns g_m, g_l, g_lp, g_k; rhs = 0.
    let cols: [&[f64; 6]; 4] = [&g_m, &g_l, &g_lp, &g_k];
    let n = 4;
    let mut ata = [[0.0_f64; 4]; 4];
    let mut atb = [0.0_f64; 4];
    for i in 0..n {
        for j in 0..n {
            ata[i][j] = (0..6).map(|r| cols[i][r] * cols[j][r]).sum();
        }
        atb[i] = 0.0;
    }
    // Solve ata * p = 0 has only the trivial solution unless singular; use the
    // least-squares residual of the overdetermined system with the first
    // parameter fixed to 1 and the rest fitted (the equations are homogeneous,
    // so we test whether a non-trivial null vector exists).
    // Build the 6x4 matrix and compute its rank and null space.
    let mut m = vec![vec![0.0_f64; 4]; 6];
    for j in 0..4 { for i in 0..6 { m[i][j] = cols[j][i]; } }
    let (rank, nullity, kappa_max) = null_space_analysis(&m);
    println!("# Z3 triplet (4 params): rank={rank} nullity={nullity} max|k| in null space={kappa_max:.3e}");
    let _ = (ata, atb);

    // Full symmetry-allowed content: six invariants (three quadratic/quartic and
    // three cubic), six parameters for six equations.
    let x3: [C; 3] = [B, CC, D];
    let cols: Vec<[f64; 6]> = (0..6).map(|k| inv_partials(&x3, k)).collect();
    let mut m6 = vec![vec![0.0_f64; 6]; 6];
    for j in 0..6 { for i in 0..6 { m6[i][j] = cols[j][i]; } }
    let (rank6, nullity6, kappa6) = null_space_analysis(&m6);
    println!("# full symmetry-allowed content: rank={rank6} nullity={nullity6} max|cubic| in null space={kappa6:.3e}");
    // Report the null vector if the space is non-trivial.
    if nullity6 > 0 {
        // recompute the null vector explicitly
        let a = m6;
        let nrows = 6;
        let ncols = 6;
        let mut mm = a.clone();
        let mut pivots = vec![usize::MAX; ncols];
        let mut row = 0usize;
        for col in 0..ncols {
            if row >= nrows { break; }
            let mut piv = row;
            for r in row..nrows { if mm[r][col].abs() > mm[piv][col].abs() { piv = r; } }
            if mm[piv][col].abs() < 1e-9 { continue; }
            mm.swap(row, piv);
            let d = mm[row][col];
            for c in col..ncols { mm[row][c] /= d; }
            for r in 0..nrows {
                if r != row && mm[r][col].abs() > 1e-12 {
                    let f = mm[r][col];
                    for c in col..ncols { mm[r][c] -= f * mm[row][c]; }
                }
            }
            pivots[col] = row;
            row += 1;
        }
        for f in 0..ncols {
            if pivots[f] != usize::MAX { continue; }
            let mut v = vec![0.0_f64; ncols];
            v[f] = 1.0;
            for col in 0..ncols {
                if pivots[col] != usize::MAX { v[col] = -mm[pivots[col]][f]; }
            }
            println!("# null vector: {:?}", v.iter().map(|z| (z * 1000.0).round() / 1000.0).collect::<Vec<f64>>());
        }
    }
}

fn null_space_analysis(a: &Vec<Vec<f64>>) -> (usize, usize, f64) {
    let nrows = a.len();
    let ncols = a[0].len();
    let mut m = a.clone();
    let mut pivots = vec![usize::MAX; ncols];
    let mut row = 0usize;
    for col in 0..ncols {
        if row >= nrows { break; }
        let mut piv = row;
        for r in row..nrows { if m[r][col].abs() > m[piv][col].abs() { piv = r; } }
        if m[piv][col].abs() < 1e-9 { continue; }
        m.swap(row, piv);
        let d = m[row][col];
        for c in col..ncols { m[row][c] /= d; }
        for r in 0..nrows {
            if r != row && m[r][col].abs() > 1e-12 {
                let f = m[r][col];
                for c in col..ncols { m[r][c] -= f * m[row][c]; }
            }
        }
        pivots[col] = row;
        row += 1;
    }
    let rank = row;
    let free: Vec<usize> = (0..ncols).filter(|c| pivots[*c] == usize::MAX).collect();
    let mut kappa_max = 0.0_f64;
    for &f in &free {
        let mut v = vec![0.0_f64; ncols];
        v[f] = 1.0;
        for col in 0..ncols {
            if pivots[col] != usize::MAX { v[col] = -m[pivots[col]][f]; }
        }
        kappa_max = kappa_max.max(v[3].abs());
    }
    (rank, free.len(), kappa_max)
}
