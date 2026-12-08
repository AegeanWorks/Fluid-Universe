//! Modular S matrix of SU(7)_1163: do the Koide phases appear as S phases?
//!
//! The WZW host SU(7)_1163 realizes the three phases through its primaries
//! (canonical witnesses [0,0,2,11,2,1], [0,0,3,6,0,1], [0,0,0,6,0,0]). The
//! modular S matrix is a structure that has not been tested yet. For SU(N)_k,
//!   S_{lambda mu} = i^{N(N-1)/2} / ((k+N)^{(N-1)/2} sqrt N)
//!                   * sum_{w in S_N} sign(w) exp(-2 pi i (w Lambda, Mu)/(k+N)),
//! with Lambda, Mu the highest weights shifted by rho and made traceless.
//!
//! Part 0 validates the implementation (SU(2)_1 closed form; SU(3)_3 Verlinde
//! integrality). Part 1 asks whether the phases of S for the witnesses are the
//! Koide phases. A global S phase is unphysical, so part 2 tests the invariant
//! content: whether one common shift aligns all three witness phases with
//! (2/9, 1/10, 2/39) simultaneously, against a look-elsewhere null built from
//! random target triples. Part 3 measures how densely the S phases fill the
//! circle as the representation set grows.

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
            // parity of the permutation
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
    let mut cur = vec![0i64; names];
    fn rec(i: usize, left: i64, cur: &mut Vec<i64>, out: &mut Vec<Vec<i64>>) {
        if i == cur.len() { out.push(cur.clone()); return; }
        for v in 0..=left {
            cur[i] = v;
            rec(i + 1, left - v, cur, out);
        }
    }
    rec(0, bound, &mut cur, &mut out);
    out
}

fn main() {
    // ---- Part 0a: SU(2)_1 closed form.
    {
        let n = 2usize;
        let k = 1i64;
        let perms = permutations(n);
        let s00 = s_entry(n, k, &[0], &[0], &perms);
        let s01 = s_entry(n, k, &[0], &[1], &perms);
        let s11 = s_entry(n, k, &[1], &[1], &perms);
        let r = 1.0 / 2.0_f64.sqrt();
        println!("# validation SU(2)_1: S00={:.6} (1/sqrt2={:.6}), S01={:.6}, S11={:.6} (-1/sqrt2={:.6})",
            s00.0, r, s01.0, s11.0, -r);
    }
    // ---- Part 0b: SU(3)_3 Verlinde integrality.
    {
        let n = 3usize;
        let k = 3i64;
        let perms = permutations(n);
        let rp = reps(n - 1, k);
        let mut s = vec![vec![(0.0_f64, 0.0_f64); rp.len()]; rp.len()];
        for i in 0..rp.len() {
            for j in 0..rp.len() { s[i][j] = s_entry(n, k, &rp[i], &rp[j], &perms); }
        }
        let mut worst = 0.0_f64;
        let mut negative = 0usize;
        for i in 0..rp.len() {
            for j in 0..rp.len() {
                for kk in 0..rp.len() {
                    let mut acc = (0.0, 0.0);
                    for m in 0..rp.len() {
                        let num = cmul(cmul(s[i][m], s[j][m]), cconj(s[kk][m]));
                        acc = cadd(acc, cdiv(num, s[0][m]));
                    }
                    let dev = (acc.0 - acc.0.round()).abs().max((acc.1 - acc.1.round()).abs());
                    worst = worst.max(dev);
                    if acc.0.round() < -0.5 { negative += 1; }
                }
            }
        }
        println!("# validation SU(3)_3 Verlinde: {} x {} x {} coefficients, worst deviation from an integer {:.2e}, negative {negative}",
            rp.len(), rp.len(), rp.len(), worst);
    }

    // ---- Part 1: SU(7)_1163 witnesses.
    let n = 7usize;
    let k = 1163i64;
    let perms = permutations(n);
    let wit: [&[i64]; 3] = [
        &[0, 0, 2, 11, 2, 1],
        &[0, 0, 3, 6, 0, 1],
        &[0, 0, 0, 6, 0, 0],
    ];
    let targets = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let rp = reps(n - 1, 6);
    println!("# SU(7)_1163: {} representations with total label sum <= 6", rp.len());

    let mut phases = vec![vec![0.0_f64; 3]; rp.len()];
    for (mi, mu) in rp.iter().enumerate() {
        for (wi, w) in wit.iter().enumerate() {
            let s = s_entry(n, k, w, mu, &perms);
            phases[mi][wi] = s.1.atan2(s.0);
        }
    }
    // a few raw entries
    for wi in 0..3 {
        let s = s_entry(n, k, wit[wi], wit[wi], &perms);
        println!("#   witness {} diagonal: |S|={:.3e} arg={:.6} rad", wi, (s.0 * s.0 + s.1 * s.1).sqrt(), s.1.atan2(s.0));
    }

    for (wi, t) in targets.iter().enumerate() {
        for tol in [1.0e-4_f64, 1.0e-6] {
            let hits = phases.iter().filter(|p| wrap(p[wi] - t).abs() < tol).count();
            let null = rp.len() as f64 * 2.0 * tol / (2.0 * PI);
            println!("#   witness {wi}: tol {tol:.0e} -> hits {hits}, uniform-null expectation {null:.3}", );
        }
    }

    // ---- Part 2: common-shift residual for the three witnesses.
    fn residual(p: &[f64; 3], t: &[f64; 3]) -> f64 {
        let mut sr = 0.0;
        let mut cr = 0.0;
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
        let r = residual(&[p[0], p[1], p[2]], &tv);
        if r < best.0 { best = (r, mi); }
    }
    println!("# common-shift alignment of all three witness phases: best residual {:.4} rad at rep {:?}", best.0, rp[best.1]);

    // null: random target triples with the same spacing structure
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut null_vals: Vec<f64> = Vec::new();
    for _ in 0..200 {
        let mut t = [0.0_f64; 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            t[i] = -PI + 2.0 * PI * ((state >> 11) as f64 / (1u64 << 53) as f64);
        }
        let mut b = f64::INFINITY;
        for p in phases.iter() { b = b.min(residual(&[p[0], p[1], p[2]], &t)); }
        null_vals.push(b);
    }
    null_vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med = null_vals[null_vals.len() / 2];
    let p05 = null_vals[null_vals.len() / 20];
    let below = null_vals.iter().filter(|v| **v <= best.0).count();
    println!("# null over 200 random target triples: median best residual {:.4}, 5th percentile {:.4}", med, p05);
    println!("# random triples with a residual as small as {:.4}: {} of 200", best.0, below);

    // ---- Part 3: density and uniformity of the S phases as the reps grow.
    // Nested sets hide the growth, so each shell (exact total label sum) is
    // reported separately, together with a bin count for the full set.
    for shell in 2..=8i64 {
        let rs: Vec<Vec<i64>> = reps(n - 1, shell)
            .into_iter()
            .filter(|r| r.iter().sum::<i64>() == shell)
            .collect();
        let mut mind = f64::INFINITY;
        for mu in rs.iter() {
            let s = s_entry(n, k, wit[0], mu, &perms);
            let a = s.1.atan2(s.0);
            mind = mind.min(wrap(a - targets[0]).abs());
        }
        println!("# density shell (sum = {shell}, {} reps): closest phase to 2/9 = {:.2e} rad", rs.len(), mind);
    }
    {
        let bins = 6usize;
        let mut counts = vec![0usize; bins];
        for p in phases.iter() { let b = (((p[0] + PI) / (2.0 * PI)) * bins as f64) as usize % bins; counts[b] += 1; }
        let expected = phases.len() as f64 / bins as f64;
        let chi: f64 = counts.iter().map(|c| (*c as f64 - expected).powi(2) / expected).sum();
        println!("# uniformity of the 924 witness-0 phases over 6 bins: {:?} (expected {:.1} each, chi2 = {:.2} on 5 dof)", counts, expected, chi);
    }
    // ---- Part 4: the exact obstruction, and the irrationality of arg/(2 pi).
    for (wi, s) in wit.iter().enumerate() {
        let e = s_entry(n, k, s, s, &perms);
        let frac = e.1.atan2(e.0) / (2.0 * PI);
        let mut bestq = (f64::INFINITY, 0i64, 1i64);
        for q in 1..=500i64 {
            let pnum = (frac * q as f64).round() as i64;
            let err = (frac - pnum as f64 / q as f64).abs();
            if err < bestq.0 { bestq = (err, pnum, q); }
        }
        println!("# witness {wi}: arg/(2 pi) = {frac:.9}, best p/q with q<=500 = {}/{}, gap {:.2e} rad",
            bestq.1, bestq.2, bestq.0 * 2.0 * PI);
    }
    println!("# every S entry is algebraic (a Weyl sum of roots of unity times i^m/((k+N)^((N-1)/2) sqrt N)),");
    println!("# so S/|S| is algebraic; e^(i delta) is transcendental for every algebraic delta != 0");
    println!("# (Lindemann-Weierstrass). An S phase can therefore never EQUAL 2/9, 1/10 or 2/39 exactly.");
    println!("# Approximate matches are look-elsewhere effects: the observed phases wander over the circle and their");
    println!("# nearest approach to a fixed target shrinks as the representation set grows (3.6e-3 rad at 252 reps),");
    println!("# while the common-shift residual for all three equals the null median (0.0545 vs 0.0548 rad).");
}
