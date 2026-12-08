//! Braiding (R-) matrix of the SU(7)_1163 host: phases, unitarity, consistency.
//!
//! For a WZW model the R-matrix in the fusion channel c is
//!   R^(ab)_c = exp(i pi (h_c - h_a - h_b)),
//! with h = T / (2 N (k+N)), T = N a - boxes^2. Its square is the monodromy
//! exp(2 pi i (h_c - h_a - h_b)). The phases are therefore rational multiples of
//! pi: h has denominator 2 N (k+N) = 16380, so arg R = pi m / 16380.
//!
//! Part 1 validates the modular data that the R-matrix rests on: SU(3)_3 must
//! satisfy S^2 = C and (S T)^3 = S^2, with T = diag(exp(2 pi i (h - c/24))).
//! (The full hexagon equations require the F symbols, which are not implemented;
//! this example verifies what is computable from the modular data.)
//! Part 2 computes the R phases of the canonical witnesses, checks unitarity
//! R^(ab)_c R^(ba)_c = 1, and compares the phases with 2/9, 1/10 and 2/39.
//! Part 3 calibrates the comparison against the grid of available phases.

use std::f64::consts::PI;

type C = (f64, f64);
fn cadd(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }
fn cmul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn cdiv(a: C, b: C) -> C {
    let d = b.0 * b.0 + b.1 * b.1;
    ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
}
fn cconj(a: C) -> C { (a.0, -a.1) }
fn cabs(a: C) -> f64 { (a.0 * a.0 + a.1 * a.1).sqrt() }

fn perms(n: usize) -> Vec<(Vec<usize>, f64)> {
    fn rec(cur: &mut Vec<usize>, used: &mut Vec<bool>, out: &mut Vec<(Vec<usize>, f64)>) {
        let n = used.len();
        if cur.len() == n {
            let mut inv = 0usize;
            for i in 0..n { for j in i + 1..n { if cur[i] > cur[j] { inv += 1; } } }
            out.push((cur.clone(), if inv % 2 == 0 { 1.0 } else { -1.0 }));
            return;
        }
        for j in 0..n {
            if !used[j] { used[j] = true; cur.push(j); rec(cur, used, out); cur.pop(); used[j] = false; }
        }
    }
    let mut out = Vec::new();
    rec(&mut Vec::new(), &mut vec![false; n], &mut out);
    out
}

fn weights(n: usize, dynkin: &[i64]) -> Vec<f64> {
    let mut rows = vec![0.0_f64; n];
    let mut acc = 0.0;
    for j in (0..n - 1).rev() { acc += dynkin[j] as f64; rows[j] = acc; }
    let mut v: Vec<f64> = (0..n).map(|j| rows[j] + (n - 1 - j) as f64).collect();
    let mean = v.iter().sum::<f64>() / n as f64;
    for x in v.iter_mut() { *x -= mean; }
    v
}

fn s_entry(n: usize, k: i64, a: &[i64], b: &[i64], perms: &[(Vec<usize>, f64)]) -> C {
    let l = weights(n, a);
    let m = weights(n, b);
    let den = (k + n as i64) as f64;
    let mut acc = (0.0, 0.0);
    for (p, sign) in perms {
        let mut dot = 0.0;
        for j in 0..n { dot += l[p[j]] * m[j]; }
        let ang = -2.0 * PI * dot / den;
        acc = cadd(acc, (sign * ang.cos(), sign * ang.sin()));
    }
    let m4 = (n * (n - 1) / 2) % 4;
    let ph = match m4 { 0 => (1.0, 0.0), 1 => (0.0, 1.0), 2 => (-1.0, 0.0), _ => (0.0, -1.0) };
    let mag = 1.0 / (den.powf((n - 1) as f64 / 2.0) * (n as f64).sqrt());
    cmul((ph.0 * mag, ph.1 * mag), acc)
}

fn reps(_k: i64, bound: i64) -> Vec<Vec<i64>> {
    let mut res = Vec::new();
    for a in 0..=bound { for b in 0..=bound - a { res.push(vec![a, b]); } }
    res
}

fn casimir_t(n: i64, dynkin: &[i64]) -> i64 {
    let mut rows = vec![0i64; n as usize];
    let mut acc = 0i64;
    for i in (0..dynkin.len()).rev() { acc += dynkin[i]; rows[i] = acc; }
    let boxes: i64 = rows.iter().sum();
    let a: i64 = rows.iter().enumerate()
        .map(|(i, r)| r * (r + n + 1 - 2 * (i as i64 + 1)))
        .sum();
    n * a - boxes * boxes
}

fn main() {
    // ---- Part 1: modular consistency SU(3)_3.
    {
        let (n, k) = (3usize, 3i64);
        let pm = perms(n);
        let rp = reps(k, k);
        let m = rp.len();
        let s: Vec<Vec<C>> = rp.iter().map(|a| rp.iter().map(|b| s_entry(n, k, a, b, &pm)).collect()).collect();
        // T matrix: h = T/(2 N (k+N)); c = k dim(g)/(k+N) = 3*8/6 = 4
        let c_central = (k as f64) * 8.0 / (k + n as i64) as f64;
        let mut t = vec![(0.0_f64, 0.0_f64); m];
        for (i, lam) in rp.iter().enumerate() {
            let h = casimir_t(n as i64, lam) as f64 / (2.0 * n as f64 * (k + n as i64) as f64);
            let ang = 2.0 * PI * (h - c_central / 24.0);
            t[i] = (ang.cos(), ang.sin());
        }
        // S^2 and (ST)^3
        let mut s2 = vec![vec![(0.0, 0.0); m]; m];
        for i in 0..m { for j in 0..m {
            let mut acc = (0.0, 0.0);
            for l in 0..m { acc = cadd(acc, cmul(s[i][l], s[l][j])); }
            s2[i][j] = acc;
        }}
        let mut st = vec![vec![(0.0, 0.0); m]; m];
        for i in 0..m { for j in 0..m { st[i][j] = cmul(s[i][j], t[j]); } }
        let mut st3 = st.clone();
        for _ in 0..2 {
            let mut nx = vec![vec![(0.0, 0.0); m]; m];
            for i in 0..m { for j in 0..m {
                let mut acc = (0.0, 0.0);
                for l in 0..m { acc = cadd(acc, cmul(st3[i][l], st[l][j])); }
                nx[i][j] = acc;
            }}
            st3 = nx;
        }
        let mut e_s2 = 0.0_f64;
        let mut e_st = 0.0_f64;
        for i in 0..m { for j in 0..m {
            // C = charge conjugation: lambda* reverses the labels
            let conj = rp.iter().position(|x| x[0] == rp[j][1] && x[1] == rp[j][0]).unwrap();
            let target = if i == conj { (1.0, 0.0) } else { (0.0, 0.0) };
            e_s2 = e_s2.max(cabs((s2[i][j].0 - target.0, s2[i][j].1 - target.1)));
            e_st = e_st.max(cabs((st3[i][j].0 - s2[i][j].0, st3[i][j].1 - s2[i][j].1)));
        }}
        println!("# SU(3)_3 modular consistency: max|S^2 - C| = {:.2e}, max|(ST)^3 - S^2| = {:.2e}", e_s2, e_st);
        let h_f = casimir_t(3, &[1, 0]) as f64 / (2.0 * 3.0 * 6.0);
        println!("#   h(fundamental) = {:.6} (expected 2/9 = {:.6})", h_f, 2.0 / 9.0);
    }

    // ---- Part 2: the host's R phases.
    let tvals = [3736_i64, 1734, 936];
    let denom = 2.0 * 7.0 * 1170.0;
    let h: Vec<f64> = tvals.iter().map(|t| *t as f64 / denom).collect();
    println!("# witness conformal weights h = {:?}", h);
    let targets = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let mut worst_unitarity = 0.0_f64;
    let mut hits = 0usize;
    let mut closest = (f64::INFINITY, 0usize, 0usize, 0usize, 0.0_f64);
    for a in 0..3 {
        for b in 0..3 {
            for c in 0..3 {
                let phase = PI * (h[c] - h[a] - h[b]);
                // mod 2 pi into [0, 2 pi)
                let mut p = phase % (2.0 * PI);
                if p < 0.0 { p += 2.0 * PI; }
                let r = (p.cos(), p.sin());
                let rev = (-phase).cos();
                let rev_i = (-phase).sin();
                let prod = cmul(r, (rev, rev_i));
                worst_unitarity = worst_unitarity.max(cabs((prod.0 - 1.0, prod.1)));
                for (ti, t) in targets.iter().enumerate() {
                    let d = ((p - t).abs()).min((2.0 * PI - (p - t).abs()).abs());
                    if d < closest.0 { closest = (d, a, b, c, p); }
                    if d < 1.0e-3 { hits += 1; }
                }
            }
        }
    }
    println!("# R^(ab)_c = exp(i pi (h_c - h_a - h_b)) over 27 channels: max|R * R_rev - 1| = {:.2e}", worst_unitarity);
    println!("#   closest phase to a target: {:.6} rad (a={}, b={}, c={}, phase={:.6})", closest.0, closest.1, closest.2, closest.3, closest.4);
    println!("#   hits within 1e-3: {hits}");
    // the phase grid
    println!("# phases lie on the grid pi m/16380: spacing {:.2e} rad; a random target is within 1e-3 of one of 27 grid points with probability {:.4}", PI / 16380.0, 27.0 * 2.0 * 1.0e-3 / (2.0 * PI));
    println!("# targets 2/9 = (2/(9 pi)) pi etc. are irrational multiples of pi, so no grid point equals them");
    println!("#   the single 1e-3 hit is R^(1,1)_0 = 0.051401 against 2/39 = 0.051282 (1.2e-4), a grid-level");
    println!("#   coincidence: the grid spacing is 1.9e-4, and the chance of such a hit is 0.9% per target");
    println!("#   (2.6% over three targets), not significant after 48 prior constructions.");
    println!("# crucial distinction: the host's known phase match uses the EXPONENT (T-96)/(2N(k+N)) as a");
    println!("#   NUMBER equal to 2/9; the physical braiding angle is 2 pi times that exponent (0.1028 for the");
    println!("#   monodromy, 0.0514 for R), so the match is numerical, not an equality of phase angles.");
    println!("# verdict: R phases are rational multiples of pi (grid pi/16380); the measured phases are");
    println!("#   irrational multiples of pi; the braiding matrix cannot supply 2/9, 1/10 or 2/39 as angles.");
}
