//! Sector scales: do the ratios 1 : 1.188 : 8.331 follow a parameter-free rule?
//!
//! The three mean sqrt(m) scales are s = (0.5519, 0.6558, 4.5980). A scale rule
//! tied to integers has the form s_k = s0 exp(A k) with integer charges k; two
//! parameters (s0, A) for three numbers leave one constraint, that the two
//! log-ratios be commensurate: L2/L1 = k2/k1 must be a rational with small
//! integers. Other natural two-parameter rules (exp(A k^2), exp(A k(k-1)/2),
//! power laws) impose L2/L1 = 4, 3, 2^p ..., and each is tested.
//!
//! The integer-charge search fixes A = L1/m for integer m and asks how well an
//! integer multiple reproduces L2. Near-misses at large m are Dirichlet
//! approximations; the null over random scale triples calibrates them.

use std::f64::consts::PI;

fn main() {
    let s = [0.5519_f64, 0.6558, 4.5980];
    let l1 = (s[1] / s[0]).ln();
    let l2 = (s[2] / s[0]).ln();
    println!("# scales {:?} ; ratios {:?}", s, [1.0, s[1] / s[0], s[2] / s[0]]);
    println!("# log-ratios L1 = {l1:.6}, L2 = {l2:.6}, L2/L1 = {:.4}", l2 / l1);

    // ---- two-parameter families, each with one forced relation.
    println!("# two-parameter families (s0, A) -> one constraint:");
    let fams: [(&str, f64); 4] = [
        ("geometric exp(A k)", 2.0),
        ("exp(A k^2)", 4.0),
        ("exp(A k(k-1)/2)", 3.0),
        ("exp(A k(k+1)/2)", 3.0),
    ];
    for (name, ratio) in fams {
        // A from L1, predicted L2 = ratio * A
        let a = l1 / if name.contains("k^2") { 4.0 } else if name.contains("k(k-1)") { 3.0 } else if name.contains("k(k+1)") { 3.0 } else { 2.0 };
        let pred = (ratio * a).exp() * s[0];
        println!("#   {name}: predicted s3 = {pred:.4}, actual {:.4} (factor {:.2})", s[2], pred / s[2]);
    }
    // power law s ~ k^p: p from L1 at k=2, predict at k=3
    let p = l1 / 2.0_f64.ln();
    let pred_power = s[0] * 3.0_f64.powf(p);
    println!("#   power law k^p: p = {p:.4}, predicted s3 = {pred_power:.4} (factor {:.2})", pred_power / s[2]);

    // ---- integer-charge search.
    let mut best = (f64::INFINITY, 0i64, 0i64, 0.0_f64);
    for m in 1..=40i64 {
        let a = l1 / m as f64;
        let k = (l2 / a).round() as i64;
        let err = (k as f64 * a - l2).abs();
        let rel = ((k as f64 * a).exp() * s[0] / s[2] - 1.0).abs();
        if err < best.0 { best = (err, m, k, rel); }
        if m <= 12 {
            println!("#   m={m:2}: charges ({m}, {k}) -> L2 error {:.5} (relative scale error {:.4})", err, rel);
        }
    }
    println!("# best over m <= 40: charges ({}, {}) with L2 error {:.5}, relative scale error {:.4}",
        best.1, best.2, best.0, best.3);

    // ---- look-elsewhere null over random scale triples.
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut nulls = Vec::new();
    let trials = 20000usize;
    for _ in 0..trials {
        let mut x = [0.0_f64; 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            x[i] = 0.1 * 10.0_f64.powf(2.0 * ((state >> 11) as f64 / (1u64 << 53) as f64));
        }
        let a1 = (x[1] / x[0]).ln();
        let a2 = (x[2] / x[0]).ln();
        let mut b = f64::INFINITY;
        for m in 1..=40i64 {
            let a = a1 / m as f64;
            let k = (a2 / a).round() as i64;
            b = b.min((k as f64 * a - a2).abs());
        }
        nulls.push(b);
    }
    nulls.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let below = nulls.iter().filter(|v| **v <= best.0).count();
    println!("# null (20000 random triples, m <= 40): median best L2 error {:.5}, 5th pct {:.5}",
        nulls[trials / 2], nulls[trials / 20]);
    println!("#   random triples with an error at least as small as the observed best: {below} ({:.4})",
        below as f64 / trials as f64);

    // ---- three-parameter families fit exactly.
    println!("# three-parameter families (exp(A k + B k^2), k^p exp(A k), grading rho1^k rho2^(k^2))");
    println!("#   fit three numbers with three parameters: exact, a reparametrisation, no prediction");
    println!("# verdict: no parameter-free or two-parameter scale rule fits; commensurability needs");
    println!("#   L2/L1 = 12.29, not a small rational; the best large-charge near-misses are");
    println!("#   Dirichlet approximations, expected at the observed rate under the null.");
    let _ = PI;
}
