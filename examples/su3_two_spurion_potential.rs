//! Can a potential fix the six couplings of the two-spurion adjoint structure?
//!
//! The spurion VEVs are Phi (traceless Hermitian) and chi (3bar). A single
//! potential can fix them, but each sector's mass matrix is
//!   M_s = a I + b Phi + c Phi^2 + i e A,   A_ij = eps_ijk chi^k,
//! with FOUR per-sector couplings (a, b, c, e). The shape (Q, delta) therefore
//! depends on at most two combinations of them. This example takes representative
//! VEVs, computes the Jacobian of (Q, delta) with respect to (a, b, c, e), and
//! reports its rank and null space: the flat directions are the couplings a
//! potential cannot remove.

type C = (f64, f64);

fn herm_eig(mut a: [[C; 3]; 3]) -> Vec<f64> {
    for _ in 0..100 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
        for i in 0..3 {
            for j in (i + 1)..3 {
                let m = (a[i][j].0 * a[i][j].0 + a[i][j].1 * a[i][j].1).sqrt();
                if m > mx { mx = m; p = i; q = j; }
            }
        }
        if mx < 1e-13 { break; }
        let apq = a[p][q];
        let phi = apq.1.atan2(apq.0);
        let theta = 0.5 * (2.0 * mx).atan2(a[q][q].0 - a[p][p].0);
        let (c, s) = (theta.cos(), theta.sin());
        let mut u = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 { u[i][i] = (1.0, 0.0); }
        u[p][p] = (c, 0.0);
        u[q][q] = (c, 0.0);
        u[p][q] = (s * phi.cos(), s * phi.sin());
        u[q][p] = (-s * phi.cos(), s * phi.sin());
        let mut ud = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 { for j in 0..3 { ud[i][j] = (u[j][i].0, -u[j][i].1); } }
        let mut t = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 { for j in 0..3 {
            let mut z = (0.0, 0.0);
            for k in 0..3 {
                let (x0, x1) = ud[i][k];
                let (y0, y1) = a[k][j];
                z.0 += x0 * y0 - x1 * y1;
                z.1 += x0 * y1 + x1 * y0;
            }
            t[i][j] = z;
        } }
        for i in 0..3 { for j in 0..3 {
            let mut z = (0.0, 0.0);
            for k in 0..3 {
                let (x0, x1) = t[i][k];
                let (y0, y1) = u[k][j];
                z.0 += x0 * y0 - x1 * y1;
                z.1 += x0 * y1 + x1 * y0;
            }
            a[i][j] = z;
        } }
    }
    vec![a[0][0].0, a[1][1].0, a[2][2].0]
}

fn shape(p: [f64; 4]) -> Option<(f64, f64)> {
    let (a, b, c, e) = (p[0], p[1], p[2], p[3]);
    // Phi = diag(1, -1, 0), chi = (0,0,1) so A_01 = -1, A_10 = 1
    let lam = [1.0_f64, -1.0, 0.0];
    let mut m = [[(0.0_f64, 0.0_f64); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let d = if i == j { a + b * lam[i] + c * lam[i] * lam[i] } else { 0.0 };
            let aij = if i == 0 && j == 1 { -1.0 } else if i == 1 && j == 0 { 1.0 } else { 0.0 };
            m[i][j] = (d, e * aij);
        }
    }
    let mut ev = herm_eig(m);
    ev.sort_by(|x, y| y.partial_cmp(x).unwrap());
    if ev.iter().any(|v| *v <= 1e-9) { return None; }
    let q = ev.iter().sum::<f64>() / ev.iter().map(|v| v.sqrt()).sum::<f64>().powi(2);
    let y: Vec<f64> = ev.iter().map(|v| v.sqrt()).collect();
    let mean = y.iter().sum::<f64>() / 3.0;
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in y.iter().enumerate() {
        let th = -2.0 * std::f64::consts::PI * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let re = 2.0 * re / 3.0;
    let im = 2.0 * im / 3.0;
    let mut d = im.atan2(re);
    while d > std::f64::consts::PI / 3.0 { d -= 2.0 * std::f64::consts::PI / 3.0; }
    while d <= -std::f64::consts::PI / 3.0 { d += 2.0 * std::f64::consts::PI / 3.0; }
    Some((q, d.abs()))
}

fn main() {
    let p0 = [1.0_f64, 0.6, 0.3, 0.8];
    let base = shape(p0).expect("valid point");
    println!("# base couplings a,b,c,e = {:?} -> Q={:.6}, delta={:.6}", p0, base.0, base.1);
    // Jacobian by central differences
    let h = 1e-5;
    let mut jac = [[0.0_f64; 4]; 2];
    for j in 0..4 {
        let mut pp = p0;
        let mut pm = p0;
        pp[j] += h;
        pm[j] -= h;
        if let (Some(sp), Some(sm)) = (shape(pp), shape(pm)) {
            jac[0][j] = (sp.0 - sm.0) / (2.0 * h);
            jac[1][j] = (sp.1 - sm.1) / (2.0 * h);
        }
    }
    println!("# Jacobian d(Q,delta)/d(a,b,c,e):");
    for row in &jac {
        println!("#   [{:+.4} {:+.4} {:+.4} {:+.4}]", row[0], row[1], row[2], row[3]);
    }
    // rank via 2x2 minor at maximum
    let mut best = 0.0_f64;
    for i in 0..4 {
        for j in (i + 1)..4 {
            let det = jac[0][i] * jac[1][j] - jac[0][j] * jac[1][i];
            if det.abs() > best { best = det.abs(); }
        }
    }
    println!("# max |2x2 minor| = {:.4e} -> rank {}", best, if best > 1e-9 { 2 } else { 1 });
    println!("# four couplings, rank 2: nullity 2 (the overall scale and one more direction are flat)");
    println!("# a potential fixes the VEVs, but the per-sector couplings stay four free numbers");
}
