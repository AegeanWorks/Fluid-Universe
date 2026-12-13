//! Minimal U(1)^3 breaking: can one spurion and one discrete coupling fix the phases?
//!
//! With a spurion S of charge q and one invariant monomial
//!   Phi_1^a Phi_2^b Phi_3^c S,   q + a + b + c = 0,
//! the breaking potential is 2 lambda |A| cos(a theta_1 + b theta_2 + c theta_3 + phi_S):
//! ONE real condition on three phases. The phase Hessian at the minimum therefore
//! has rank 1 and nullity 2: the minimum is a two-dimensional flat manifold, not a
//! point. At simultaneous minima the independent charge vectors determine
//! Hessian rank. Full rank gives local isolation, with discrete global
//! degeneracies still possible.
//!
//! The observed phases (2/9, 1/10, 2/39) are rational, so exact integer relations
//! exist among them as rationals (e.g. 3*(2/9) - 13*(2/39) = 0). This example
//! computes those, the Hessian nullity for one/two/three monomials, and a null over
//! random rational triples for the relation count.

use std::f64::consts::PI;

fn jacobi(mut a: Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    for _ in 0..100 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
        for i in 0..n { for j in i + 1..n { if a[i][j].abs() > mx { mx = a[i][j].abs(); p = i; q = j; } } }
        if mx < 1e-13 { break; }
        let theta = 0.5 * (2.0 * a[p][q]).atan2(a[q][q] - a[p][p]);
        let (c, s) = (theta.cos(), theta.sin());
        for k in 0..n {
            let (akp, akq) = (a[k][p], a[k][q]);
            a[k][p] = c * akp - s * akq;
            a[k][q] = s * akp + c * akq;
        }
        for k in 0..n {
            let (apk, aqk) = (a[p][k], a[q][k]);
            a[p][k] = c * apk - s * aqk;
            a[q][k] = s * apk + c * aqk;
        }
    }
    (0..n).map(|i| a[i][i]).collect()
}

fn main() {
    // observed phases as exact rationals with common denominator 1170
    let num = [260_i64, 117, 60]; // 2/9, 1/10, 2/39
    let den = 1170_i64;
    println!("# phases 2/9, 1/10, 2/39 -> numerators {num:?} over {den}");

    // ---- exact integer relations among the phases (as rationals)
    let mut rels = Vec::new();
    for a in -20i64..=20 {
        for b in -20i64..=20 {
            for c in -20i64..=20 {
                if a == 0 && b == 0 && c == 0 { continue; }
                if num[0] * a + num[1] * b + num[2] * c == 0 { rels.push((a, b, c)); }
            }
        }
    }
    println!("# exact relations a*2/9 + b/10 + c*2/39 = 0 with |a|,|b|,|c| <= 20: {}", rels.len());
    for r in rels.iter().take(5) {
        println!("#   charges {:?}", r);
    }

    // ---- Hessian of one monomial at the minimum
    // For a cosine at its minimum the Hessian has a positive coefficient
    // times v v^T. Set that coefficient to one: eigenvalues 0,0,|v|^2.
    let v = rels[0];
    let mut h = vec![vec![0.0_f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let vi = [v.0, v.1, v.2][i] as f64;
            let vj = [v.0, v.1, v.2][j] as f64;
            h[i][j] = vi * vj;
        }
    }
    let mut ev = jacobi(h);
    ev.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let zeros = ev.iter().filter(|e| e.abs() < 1e-9).count();
    println!("# one monomial, charges {:?}: Hessian eigenvalues {:?}, nullity {zeros} of 3", v,
        ev.iter().map(|e| (e * 1000.0).round() / 1000.0).collect::<Vec<_>>());

    // ---- rank of k monomials
    let three = [(3i64, 0i64, -13i64), (0, 2, -5), (1, -3, 0)];
    let mut m = vec![vec![0.0_f64; 3]; 3];
    for (i, ch) in three.iter().enumerate() {
        for j in 0..3 { m[i][j] = [ch.0, ch.1, ch.2][j] as f64; }
    }
    let mut rank = 0usize;
    let mut mm = m.clone();
    for c in 0..3 {
        let mut piv = None;
        for i in rank..3 { if mm[i][c].abs() > 1e-12 { piv = Some(i); break; } }
        if let Some(p) = piv {
            mm.swap(rank, p);
            let d = mm[rank][c];
            for j in c..3 { mm[rank][j] /= d; }
            for i in 0..3 {
                if i != rank {
                    let f = mm[i][c];
                    if f != 0.0 { for j in c..3 { mm[i][j] -= f * mm[rank][j]; } }
                }
            }
            rank += 1;
        }
    }
    println!("# three monomials: rank {rank} of 3 -> nullity {} (full charge span; local rank at simultaneous minima)", 3 - rank);

    // ---- null over random rational triples: relation count with the same bound
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut counts = Vec::new();
    for _ in 0..2000 {
        let mut t = [0i64; 3];
        let mut dd = [0i64; 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            t[i] = 1 + (state >> 11) as i64 % 60;
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            dd[i] = 1 + (state >> 11) as i64 % 40;
        }
        let l = dd[0] * dd[1] * dd[2];
        let n = [t[0] * dd[1] * dd[2], t[1] * dd[0] * dd[2], t[2] * dd[0] * dd[1]];
        let _ = l;
        let mut cnt = 0usize;
        for a in -20i64..=20 { for b in -20i64..=20 { for c in -20i64..=20 {
            if a == 0 && b == 0 && c == 0 { continue; }
            if n[0] * a + n[1] * b + n[2] * c == 0 { cnt += 1; }
        }}}
        counts.push(cnt);
    }
    counts.sort();
    let mean = counts.iter().sum::<usize>() as f64 / counts.len() as f64;
    println!("# null over 2000 random rational triples: mean exact relations {:.2}, median {}, max {}",
        mean, counts[1000], counts[counts.len() - 1]);
    println!("# verdict: one spurion and one monomial give rank 1 and nullity 2 - the observed phases cannot");
    println!("#   be a unique minimum. Full Hessian rank requires three independent charge vectors.");
    println!("#   The exact relations among the phases are lattice identities of rationals (the null");
    println!("#   shows random rationals have as many), not a selection principle.");
}
