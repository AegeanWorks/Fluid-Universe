//! Quantum dimensions and fusion of SU(7)_1163: can the quotients arise?
//!
//! d_lambda = S_{0 lambda}/S_{00} = prod_{i<j} [m_ij]_q / [j-i]_q,
//!   m_ij = l_i - l_j + j - i,  [n]_q = sin(pi n / M),  M = k + N.
//! The quotients Q = 2/3, 3/4, 8/9 are rational, so the transcendence argument
//! that killed the S phases does not apply here: a rational value is possible in
//! principle. It is testable exactly, because d_lambda lies in the real
//! cyclotomic field Q(zeta_{2M}) and the rationals there are Q itself. An
//! element is rational iff it is fixed by every Galois automorphism
//! sigma_a: zeta -> zeta^a with gcd(a, 2M) = 1, under which
//!   sin(pi n / M) -> sin(pi a n / M).
//! So a product prod_i d_i^{c_i} is rational iff the exponent vector c lies in
//! the null space of B[a][i] = log|sigma_a(d_i)/d_i|. The rank/nullity of B is
//! therefore the exact test; a tolerance scan is only a cross-check.
//!
//! Part 0 validates the sine formula against S_{0 lambda}/S_{00}.
//! Part 1 tabulates the witnesses and the tensor-product highest weights.
//! Part 2 computes the Galois rank/nullity.
//! Part 3 runs the (necessarily weaker) tolerance scan with a look-elsewhere null.
//! Part 4 tests fusion multiplicities, which are integers: Q can then only be a
//! ratio of integers, an exact Diophantine condition, tested at enumerable levels.

use std::f64::consts::PI;

type C = (f64, f64);
fn cadd(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }
fn cmul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn cdiv(a: C, b: C) -> C {
    let d = b.0 * b.0 + b.1 * b.1;
    ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
}
fn cconj(a: C) -> C { (a.0, -a.1) }

fn permutations(n: usize) -> Vec<(Vec<usize>, f64)> {
    fn rec(cur: &mut Vec<usize>, used: &mut Vec<bool>, out: &mut Vec<(Vec<usize>, f64)>) {
        let n = used.len();
        if cur.len() == n {
            let mut inv = 0usize;
            for i in 0..n { for j in i + 1..n { if cur[i] > cur[j] { inv += 1; } } }
            out.push((cur.clone(), if inv % 2 == 0 { 1.0 } else { -1.0 }));
            return;
        }
        for j in 0..n {
            if !used[j] {
                used[j] = true; cur.push(j);
                rec(cur, used, out);
                cur.pop(); used[j] = false;
            }
        }
    }
    let mut out = Vec::new();
    rec(&mut Vec::new(), &mut vec![false; n], &mut out);
    out
}

fn weight_vector(n: usize, dynkin: &[i64]) -> Vec<f64> {
    let mut rows = vec![0.0_f64; n];
    let mut acc = 0.0;
    for j in (0..n - 1).rev() { acc += dynkin[j] as f64; rows[j] = acc; }
    let mut v: Vec<f64> = (0..n).map(|j| rows[j] + (n - 1 - j) as f64).collect();
    let mean = v.iter().sum::<f64>() / n as f64;
    for x in v.iter_mut() { *x -= mean; }
    v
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
    let ph = match m4 { 0 => (1.0, 0.0), 1 => (0.0, 1.0), 2 => (-1.0, 0.0), _ => (0.0, -1.0) };
    let mag = 1.0 / (den.powf((n - 1) as f64 / 2.0) * (n as f64).sqrt());
    cmul((ph.0 * mag, ph.1 * mag), acc)
}

fn row_lengths(n: usize, dynkin: &[i64]) -> Vec<f64> {
    let mut l = vec![0.0_f64; n];
    let mut acc = 0.0;
    for i in (0..n - 1).rev() { acc += dynkin[i] as f64; l[i] = acc; }
    l
}

/// Sine-product quantum dimension (reliable at large k: no cancellation).
fn quantum_dim(n: usize, k: i64, dynkin: &[i64]) -> f64 {
    let m = (k + n as i64) as f64;
    let l = row_lengths(n, dynkin);
    let mut d = 1.0;
    for i in 0..n {
        for j in i + 1..n {
            let num = (PI * (l[i] - l[j] + (j - i) as f64) / m).sin();
            let den = (PI * (j - i) as f64 / m).sin();
            d *= num / den;
        }
    }
    d
}

/// The Galois conjugate sigma_a, or None when a denominator vanishes.
fn quantum_dim_a(n: usize, k: i64, dynkin: &[i64], a: i64) -> Option<f64> {
    let m = (k + n as i64) as f64;
    let l = row_lengths(n, dynkin);
    let mut d = 1.0;
    for i in 0..n {
        for j in i + 1..n {
            let den = (PI * (a * (j - i) as i64) as f64 / m).sin();
            if den.abs() < 1e-12 { return None; }
            d *= (PI * (a as f64) * (l[i] - l[j] + (j - i) as f64) / m).sin() / den;
        }
    }
    Some(d)
}

fn classical_dim(n: usize, dynkin: &[i64]) -> f64 {
    let l = row_lengths(n, dynkin);
    let mut d = 1.0;
    for i in 0..n {
        for j in i + 1..n { d *= (l[i] - l[j] + (j - i) as f64) / (j - i) as f64; }
    }
    d
}

fn reps(sum: usize, bound: i64) -> Vec<Vec<i64>> {
    fn rec(i: usize, left: i64, cur: &mut Vec<i64>, out: &mut Vec<Vec<i64>>) {
        if i == cur.len() { out.push(cur.clone()); return; }
        for v in 0..=left { cur[i] = v; rec(i + 1, left - v, cur, out); }
    }
    let mut cur = vec![0i64; sum];
    let mut out = Vec::new();
    rec(0, bound, &mut cur, &mut out);
    out
}

fn rank(rows: &[Vec<f64>], cols: usize) -> usize {
    let mut m: Vec<Vec<f64>> = rows.to_vec();
    let mut r = 0usize;
    for c in 0..cols {
        let mut piv = None;
        let mut best = 1e-10;
        for i in r..m.len() {
            if m[i][c].abs() > best { best = m[i][c].abs(); piv = Some(i); }
        }
        if let Some(p) = piv {
            m.swap(r, p);
            let d = m[r][c];
            for j in c..cols { m[r][j] /= d; }
            for i in 0..m.len() {
                if i != r {
                    let f = m[i][c];
                    if f != 0.0 { for j in c..cols { m[i][j] -= f * m[r][j]; } }
                }
            }
            r += 1;
        }
    }
    r
}

fn main() {
    // ---- Part 0: validate the sine formula against S_{0 lambda}/S_{00}.
    for (n, k) in [(3usize, 3i64), (4, 2), (5, 2)] {
        let perms = permutations(n);
        let rp = reps(n - 1, k);
        let s0: Vec<C> = rp.iter().map(|l| s_entry(n, k, &[0i64; 6][..n - 1], l, &perms)).collect();
        let s00 = s0[0];
        let mut worst = 0.0_f64;
        for (i, l) in rp.iter().enumerate() {
            let from_s = cdiv(s0[i], s00).0;
            let from_sine = quantum_dim(n, k, l);
            worst = worst.max((from_s - from_sine).abs() / from_sine.abs().max(1e-12));
        }
        println!("# validation N={n} k={k}: {} reps, max |d_S - d_sine|/d = {:.2e}", rp.len(), worst);
    }

    // ---- Part 1: the host.
    let (n, k) = (7usize, 1163i64);
    let wit: [&[i64]; 3] = [
        &[0, 0, 2, 11, 2, 1],
        &[0, 0, 3, 6, 0, 1],
        &[0, 0, 0, 6, 0, 0],
    ];
    let targets = [2.0 / 3.0, 0.75, 8.0 / 9.0];
    println!("# SU(7)_1163: witness quantum dimensions (classical dimension in brackets)");
    let d: Vec<f64> = wit.iter().map(|w| quantum_dim(n, k, w)).collect();
    for i in 0..3 {
        println!("#   witness {i}: d = {:.6} [dim = {:.1}]", d[i], classical_dim(n, wit[i]));
    }
    // tensor-product highest weights of the witnesses
    let mut cands: Vec<Vec<i64>> = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let s: Vec<i64> = (0..6).map(|t| wit[i][t] + wit[j][t]).collect();
            if s.iter().sum::<i64>() <= k { cands.push(s); }
        }
    }
    println!("#   tensor-product highest weights: {} (label sums {:?})",
        cands.len(), cands.iter().map(|c| c.iter().sum::<i64>()).collect::<Vec<_>>());
    for c in cands.iter().take(4) {
        println!("#     sum {:?}: d = {:.6} [dim = {:.1}]", c, quantum_dim(n, k, c), classical_dim(n, c));
    }

    // ---- Part 2: Galois rank/nullity for products of the three witnesses.
    let m = (k + n as i64) as f64;
    let autos: Vec<i64> = (2i64..=60).filter(|a| {
        let mut x = 2 * (m as i64);
        let mut b = *a;
        while b > 0 { let t = x % b; x = b; b = t; }
        x == 1
    }).collect();
    let mut rows: Vec<Vec<f64>> = Vec::new();
    for a in &autos {
        let mut row = Vec::new();
        let mut ok = true;
        for i in 0..3 {
            match quantum_dim_a(n, k, wit[i], *a) {
                Some(v) if v.abs() > 1e-12 => row.push((v / d[i]).abs().ln()),
                _ => { ok = false; break; }
            }
        }
        if ok { rows.push(row); }
    }
    let r = rank(&rows, 3);
    println!("# Galois automorphisms used: {} ; rank(B) = {r} of 3 ; nullity = {}", rows.len(), 3 - r);
    if r == 3 {
        println!("#   the only exponent vector with a rational product is c = 0: no product or ratio of the");
        println!("#   three witness quantum dimensions is rational, so none can equal 2/3, 3/4 or 8/9.");
    }

    let pool = reps(6, 12);
    println!("# scan pool: {} representations with total label sum <= 12", pool.len());

    // ---- Part 1b: the reps reached by the tensor products, tested the same way.
    let mut prod_tested = 0usize;
    let mut prod_rational = 0usize;
    let mut prod_min = (f64::INFINITY, 0usize, 0usize, 0usize);
    for (ci, c) in cands.iter().enumerate() {
        let dc = quantum_dim(n, k, c);
        for i in 0..3 {
            let (mut dev_r, mut dev_p) = (0.0_f64, 0.0_f64);
            let mut ok = true;
            for a in autos.iter() {
                let dc_a = match quantum_dim_a(n, k, c, *a) { Some(v) if v.abs() > 1e-12 => v, _ => { ok = false; break; } };
                let di_a = match quantum_dim_a(n, k, wit[i], *a) { Some(v) => v, _ => { ok = false; break; } };
                dev_r = dev_r.max(((di_a / d[i]) * (dc / dc_a) - 1.0).abs());
                dev_p = dev_p.max(((di_a * dc_a) / (d[i] * dc) - 1.0).abs());
            }
            if ok {
                prod_tested += 2;
                if dev_r < 1e-9 { prod_rational += 1; }
                if dev_p < 1e-9 { prod_rational += 1; }
                for (ti, t) in targets.iter().enumerate() {
                    let err = (d[i] / dc - t).abs();
                    if err < prod_min.0 { prod_min = (err, i, ci, ti); }
                }
            }
        }
    }
    println!("# tensor-product reps: {prod_tested} witness ratios/products tested, rational {prod_rational}; closest to a target {:.2e}",
        prod_min.0);

    // ---- Part 3a: exact Galois test on every ratio and product in the pool.
    let mut gal: Vec<Vec<f64>> = vec![vec![0.0; autos.len()]; pool.len()];
    for (mi, mu) in pool.iter().enumerate() {
        for (ai, a) in autos.iter().enumerate() {
            gal[mi][ai] = quantum_dim_a(n, k, mu, *a).unwrap_or(f64::NAN);
        }
    }
    let mut unit_ratios: Vec<(usize, Vec<i64>, f64)> = Vec::new();
    let mut rational_ratios = 0usize;
    let mut rational_products = 0usize;
    let mut trivial = 0usize;
    let mut closest = (f64::INFINITY, 0usize, 0usize, 0.0_f64, 0.0_f64);
    for (mi, mu) in pool.iter().enumerate() {
        let dm = quantum_dim(n, k, mu);
        for i in 0..3 {
            // ratio d_i / d_mu : invariant iff rational
            let mut dev_r = 0.0_f64;
            let mut dev_p = 0.0_f64;
            let mut ok = true;
            for (ai, a) in autos.iter().enumerate() {
                let di_a = quantum_dim_a(n, k, wit[i], *a).unwrap_or(f64::NAN);
                if !gal[mi][ai].is_finite() || !di_a.is_finite() { ok = false; break; }
                dev_r = dev_r.max(((di_a / d[i]) * (dm / gal[mi][ai]) - 1.0).abs());
                dev_p = dev_p.max(((di_a * gal[mi][ai]) / (d[i] * dm) - 1.0).abs());
            }
            if ok {
                if dev_r < 1e-9 {
                    // a ratio of exactly 1 comes from a conjugate primary (d_lambda = d_{lambda*})
                    if (d[i] / dm - 1.0).abs() < 1e-12 { trivial += 1; unit_ratios.push((i, mu.clone(), d[i] / dm)); } else { rational_ratios += 1; }
                }
                if dev_p < 1e-9 { rational_products += 1; }
                for (ti, t) in targets.iter().enumerate() {
                    let err = (d[i] / dm - t).abs();
                    if err < closest.0 { closest = (err, i, mi, dev_r, dev_p); }
                }
            }
        }
    }
    println!("# Galois test over every witness x pool ratio and product:");
    println!("#   non-trivial rational ratios: {rational_ratios} ; rational products: {rational_products} ; ratios equal to 1 (conjugates): {trivial}");
    for (i, mu, r) in unit_ratios.iter() {
        println!("#     unit ratio: witness {i} / {:?} -> {:.15}", mu, r);
    }
    println!("#   closest ratio to a target: |d_i/d_mu - q| = {:.2e} at witness {} rep {:?}, Galois deviation {:.2e} (irrational)",
        closest.0, closest.1, pool[closest.2], closest.3);

    // ---- Part 3b: tolerance scan with an empirical look-elsewhere null.
    for tol in [1.0e-3_f64, 1.0e-5] {
        let mut hits = 0usize;
        let mut compared = 0usize;
        for mu in pool.iter() {
            let dm = quantum_dim(n, k, mu);
            for i in 0..3 {
                for t in targets.iter() {
                    compared += 2;
                    if (d[i] / dm - t).abs() < tol { hits += 1; }
                    if (d[i] * dm - t).abs() < tol { hits += 1; }
                }
            }
        }
        // empirical null: shift the targets multiplicatively by up to 30%
        let mut state = 0x9E3779B97F4A7C15_u64;
        let mut null_hits: Vec<usize> = Vec::new();
        for _ in 0..50 {
            let mut shifted = [0.0_f64; 3];
            for j in 0..3 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                shifted[j] = targets[j] * (0.7 + 0.6 * ((state >> 11) as f64 / (1u64 << 53) as f64));
            }
            let mut h = 0usize;
            for mu in pool.iter() {
                let dm = quantum_dim(n, k, mu);
                for i in 0..3 {
                    for t in shifted.iter() {
                        if (d[i] / dm - t).abs() < tol { h += 1; }
                        if (d[i] * dm - t).abs() < tol { h += 1; }
                    }
                }
            }
            null_hits.push(h);
        }
        null_hits.sort();
        println!("#   tolerance {tol:.0e}: {hits} hits among {compared} comparisons; empirical null median {} (range {}..{})",
            null_hits[25], null_hits[0], null_hits[49]);
    }
    // the tolerance scan is meaningless against near-integers: measure that directly
    let mut near = 0usize;
    for mu in pool.iter() {
        let dm = quantum_dim(n, k, mu);
        let dim = classical_dim(n, mu);
        if (dm - dim).abs() / dim < 1.0e-3 { near += 1; }
    }
    println!("#   {} of {} pool dimensions are within 1e-3 of their classical integer dimension", near, pool.len());

    // ---- Part 4: fusion multiplicities are integers (exact Diophantine test).
    for (n2, k2) in [(3usize, 3i64), (4, 2), (5, 2)] {
        let perms = permutations(n2);
        let rp = reps(n2 - 1, k2);
        let s: Vec<Vec<C>> = rp.iter()
            .map(|a| rp.iter().map(|b| s_entry(n2, k2, a, b, &perms)).collect())
            .collect();
        let mut mult: Vec<i64> = Vec::new();
        let mut worst = 0.0_f64;
        for i in 0..rp.len() {
            for j in 0..rp.len() {
                for kk in 0..rp.len() {
                    let mut acc = (0.0, 0.0);
                    for mm in 0..rp.len() {
                        acc = cadd(acc, cdiv(cmul(cmul(s[i][mm], s[j][mm]), cconj(s[kk][mm])), s[0][mm]));
                    }
                    worst = worst.max((acc.0 - acc.0.round()).abs());
                    mult.push(acc.0.round() as i64);
                }
            }
        }
        let mut hits = 0usize;
        for a in mult.iter().filter(|v| **v > 0) {
            if a % 2 == 0 {
                let b = a / 2 * 3;
                for c in mult.iter().filter(|v| **v > 0) { if *c == b { hits += 1; } }
            }
        }
        let nz = mult.iter().filter(|v| **v > 0).count();
        println!("# fusion N={n2} k={k2}: {} coefficients ({nz} nonzero), integrality worst {:.1e}; pairs with 3N_a = 2N_b: {hits}",
            mult.len(), worst);
    }
    println!("# fusion multiplicities are integers: 2/3 can only be a ratio 3x = 2y, and its chance among");
    println!("# random integers bounded by M is ~M/6 out of M^2 pairs, i.e. ~1/(6M) - a pure Diophantine coincidence.");
}
