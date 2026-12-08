//! Modular S matrix of SU(7)_1163: do the Koide phases appear as S phases?
//!
//! The WZW host SU(7)_1163 realizes the three phases through its primaries
//! (canonical witnesses [0,0,2,11,2,1], [0,0,3,6,0,1], [0,0,0,6,0,0]). The
//! modular S matrix has not been tested. For SU(N)_k,
//!   S_{lambda mu} = i^{N(N-1)/2} / ((k+N)^{(N-1)/2} sqrt N)
//!                   * sum_{w in S_N} sign(w) exp(-2 pi i (w Lambda, Mu)/(k+N)),
//! with Lambda, Mu the highest weights shifted by rho and made traceless.
//!
//! Numerical caveat that shapes the design: for low-lying mu the Weyl sum is a
//! high-order alternating difference (~1e-14), so |S| ~ 1e-24 sits at the
//! double-precision cancellation floor and its phase is noise. The generic
//! entries (mu with O(100) labels) have |S| ~ 1e-8, sixteen orders above that
//! floor, so the statistics below sample generic representations.
//!
//! Part 0 validates the implementation (SU(2)_1 closed form, SU(3)_3 Verlinde
//! integers, SU(3)_3 unitarity). Part 1 checks the phase hits with a uniform
//! null. Part 2 tests the invariant content - a common shift aligning all
//! three witness phases at once - against an empirical null of random target
//! triples. Part 3 measures the look-elsewhere growth with the sample size.
//! Part 4 states the exact obstruction.

use std::f64::consts::PI;

type C = (f64, f64);

fn cadd(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }
fn cmul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn cdiv(a: C, b: C) -> C {
    let d = b.0 * b.0 + b.1 * b.1;
    ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
}
fn cconj(a: C) -> C { (a.0, -a.1) }

/// Highest weight shifted by rho, in the orthonormal epsilon basis, traceless.
fn weight_vector(n: usize, dynkin: &[i64]) -> Vec<f64> {
    let mut rows = vec![0.0_f64; n];
    let mut acc = 0.0;
    for j in (0..n - 1).rev() {
        acc += dynkin[j] as f64;
        rows[j] = acc;
    }
    let mut v: Vec<f64> = (0..n).map(|j| rows[j] + (n - 1 - j) as f64).collect();
    let mean = v.iter().sum::<f64>() / n as f64;
    for x in v.iter_mut() { *x -= mean; }
    v
}

fn permutations(n: usize) -> Vec<(Vec<usize>, f64)> {
    fn rec(cur: &mut Vec<usize>, used: &mut Vec<bool>, out: &mut Vec<(Vec<usize>, f64)>) {
        let n = used.len();
        if cur.len() == n {
            let mut inv = 0usize;
            for i in 0..n {
                for j in (i + 1)..n {
                    if cur[i] > cur[j] { inv += 1; }
                }
            }
            out.push((cur.clone(), if inv % 2 == 0 { 1.0 } else { -1.0 }));
            return;
        }
        for j in 0..n {
            if !used[j] {
                used[j] = true;
                cur.push(j);
                rec(cur, used, out);
                cur.pop();
                used[j] = false;
            }
        }
    }
    let mut out = Vec::new();
    rec(&mut Vec::new(), &mut vec![false; n], &mut out);
    out
}

fn s_entry(n: usize, k: i64, lam: &[i64], mu: &[i64], perms: &[(Vec<usize>, f64)]) -> C {
    let l = weight_vector(n, lam);
    let m = weight_vector(n, mu);
    let den = (k + n as i64) as f64;
    let mut acc = (0.0_f64, 0.0_f64);
    for (p, sign) in perms {
        let mut dot = 0.0;
        for j in 0..n { dot += l[p[j]] * m[j]; }
        let ang = -2.0 * PI * dot / den;
        acc = cadd(acc, (sign * ang.cos(), sign * ang.sin()));
    }
    let m4 = (n * (n - 1) / 2) % 4;
    let phase = match m4 { 0 => (1.0, 0.0), 1 => (0.0, 1.0), 2 => (-1.0, 0.0), _ => (0.0, -1.0) };
    let mag = 1.0 / (den.powf((n - 1) as f64 / 2.0) * (n as f64).sqrt());
    cmul((phase.0 * mag, phase.1 * mag), acc)
}

fn wrap(x: f64) -> f64 {
    let mut y = x;
    while y > PI { y -= 2.0 * PI; }
    while y <= -PI { y += 2.0 * PI; }
    y
}

fn reps(names: usize, bound: i64) -> Vec<Vec<i64>> {
    let mut out = Vec::new();
    fn rec(i: usize, left: i64, cur: &mut Vec<i64>, out: &mut Vec<Vec<i64>>) {
        if i == cur.len() { out.push(cur.clone()); return; }
        for v in 0..=left {
            cur[i] = v;
            rec(i + 1, left - v, cur, out);
        }
    }
    let mut cur = vec![0i64; names];
    rec(0, bound, &mut cur, &mut out);
    out
}

fn main() {
    // ---- Part 0a: SU(2)_1 closed form.
    {
        let (n, k) = (2usize, 1i64);
        let perms = permutations(n);
        let s00 = s_entry(n, k, &[0], &[0], &perms);
        let s01 = s_entry(n, k, &[0], &[1], &perms);
        let s11 = s_entry(n, k, &[1], &[1], &perms);
        let r = 1.0 / 2.0_f64.sqrt();
        println!("# validation SU(2)_1: S00={:.6} (1/sqrt2={:.6}), S01={:.6}, S11={:.6} (-1/sqrt2={:.6})",
            s00.0, r, s01.0, s11.0, -r);
    }
    // ---- Part 0b: SU(3)_3 Verlinde integrality and unitarity.
    {
        let (n, k) = (3usize, 3i64);
        let perms = permutations(n);
        let rp = reps(n - 1, k);
        let s: Vec<Vec<C>> = rp.iter().map(|i| rp.iter().map(|j| s_entry(n, k, i, j, &perms)).collect()).collect();
        let mut worst = 0.0_f64;
        let mut negative = 0usize;
        for i in 0..rp.len() {
            for j in 0..rp.len() {
                for kk in 0..rp.len() {
                    let mut acc = (0.0, 0.0);
                    for m in 0..rp.len() {
                        acc = cadd(acc, cdiv(cmul(cmul(s[i][m], s[j][m]), cconj(s[kk][m])), s[0][m]));
                    }
                    let dev = (acc.0 - acc.0.round()).abs().max((acc.1 - acc.1.round()).abs());
                    worst = worst.max(dev);
                    if acc.0.round() < -0.5 { negative += 1; }
                }
            }
        }
        let row: f64 = s[0].iter().map(|v| v.0 * v.0 + v.1 * v.1).sum();
        println!("# validation SU(3)_3 Verlinde: worst deviation from an integer {:.2e}, negative {negative}, row norm {:.9}",
            worst, row);
    }

    // ---- Generic representations of SU(7)_1163.
    let (n, k) = (7usize, 1163i64);
    let perms = permutations(n);
    let wit: [&[i64]; 3] = [
        &[0, 0, 2, 11, 2, 1],
        &[0, 0, 3, 6, 0, 1],
        &[0, 0, 0, 6, 0, 0],
    ];
    let targets = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut mus: Vec<Vec<i64>> = Vec::new();
    while mus.len() < 2000 {
        let mut mu = Vec::with_capacity(6);
        let mut sum = 0i64;
        for _ in 0..6 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let v = ((state >> 11) % 201) as i64;
            mu.push(v);
            sum += v;
        }
        if sum <= k { mus.push(mu); }
    }
    let mut phases = vec![[0.0_f64; 3]; mus.len()];
    let mut mags = vec![0.0_f64; mus.len()];
    for (mi, mu) in mus.iter().enumerate() {
        for (wi, w) in wit.iter().enumerate() {
            let s = s_entry(n, k, w, mu, &perms);
            phases[mi][wi] = s.1.atan2(s.0);
            if wi == 0 { mags[mi] = (s.0 * s.0 + s.1 * s.1).sqrt(); }
        }
    }
    mags.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let floor = 1.0e-16 * 5040.0 * 1.0 / (1170.0_f64.powi(3) * 7.0_f64.sqrt());
    println!("# SU(7)_1163: {} generic reps (labels uniform in 0..200, sum <= k)", mus.len());
    println!("# |S| for witness 0: min {:.2e}, median {:.2e}, max {:.2e}; cancellation floor ~{:.1e}",
        mags[0], mags[mags.len() / 2], mags[mags.len() - 1], floor);

    // ---- Part 1: direct phase hits.
    for (wi, t) in targets.iter().enumerate() {
        for tol in [1.0e-4_f64, 1.0e-6] {
            let hits = phases.iter().filter(|p| wrap(p[wi] - t).abs() < tol).count();
            let null = mus.len() as f64 * 2.0 * tol / (2.0 * PI);
            println!("#   witness {wi}: tol {tol:.0e} -> hits {hits}, uniform-null expectation {null:.3}");
        }
    }

    // ---- Part 2: common shift across the three witnesses.
    fn residual(p: &[f64; 3], t: &[f64; 3]) -> f64 {
        let (mut sr, mut cr) = (0.0, 0.0);
        for i in 0..3 {
            let d = t[i] - p[i];
            sr += d.sin();
            cr += d.cos();
        }
        let phi = sr.atan2(cr);
        let mut worst = 0.0_f64;
        for i in 0..3 { worst = worst.max(wrap(p[i] + phi - t[i]).abs()); }
        worst
    }
    let tv = [targets[0], targets[1], targets[2]];
    let mut best = (f64::INFINITY, 0usize);
    for (mi, p) in phases.iter().enumerate() {
        let r = residual(p, &tv);
        if r < best.0 { best = (r, mi); }
    }
    println!("# common-shift alignment of the three witness phases: best residual {:.4} rad", best.0);
    let mut null_vals: Vec<f64> = Vec::new();
    for _ in 0..200 {
        let mut t = [0.0_f64; 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            t[i] = -PI + 2.0 * PI * ((state >> 11) as f64 / (1u64 << 53) as f64);
        }
        let mut b = f64::INFINITY;
        for p in phases.iter() { b = b.min(residual(p, &t)); }
        null_vals.push(b);
    }
    null_vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let below = null_vals.iter().filter(|v| **v <= best.0).count();
    println!("# empirical null over 200 random target triples: median {:.4}, 5th percentile {:.4}; {} of 200 as small as the observed",
        null_vals[100], null_vals[10], below);

    // ---- Part 3: look-elsewhere growth.
    for m in [100usize, 200, 400, 800, 1600] {
        let mut mind = f64::INFINITY;
        for p in phases.iter().take(m) { mind = mind.min(wrap(p[0] - targets[0]).abs()); }
        println!("# sample {}: closest witness-0 phase to 2/9 = {:.2e} rad", m, mind);
    }

    // ---- Part 4: exact obstruction.
    println!("# every S entry is algebraic (Weyl sum of roots of unity times i^m/((k+N)^((N-1)/2) sqrt N)),");
    println!("# so S/|S| is algebraic while e^(i delta) is transcendental for algebraic delta != 0");
    println!("# (Lindemann-Weierstrass): an S phase can never EQUAL 2/9, 1/10 or 2/39 exactly.");
    println!("# the closest approaches above are look-elsewhere effects, not selections.");
}
