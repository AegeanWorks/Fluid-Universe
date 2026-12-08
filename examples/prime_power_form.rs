//! The prime-power form of the quotients: 2/3 = 2^1/3^1, 3/4 = 3^1/2^2, 8/9 = 2^3/3^2.
//!
//! Because the three quotients are ratios of powers of 2 and 3, they satisfy exact
//! multiplicative identities. The two that matter:
//!   Q1 = Q2 * Q3      (2/3 = (3/4)(8/9))
//!   Q1 Q2 Q3 = 4/9 = (2/3)^2
//! This example verifies them in exact rational arithmetic, measures how well the
//! measured values satisfy them (the data are near-rational at the 1e-3 level),
//! extracts the exponents (alpha, beta) of 2 and 3, and checks whether simple
//! exponent rules or the pattern |alpha - beta| = 2, 3, 5 carry information under
//! a look-elsewhere null over random small rationals.

fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 { let t = a % b; a = b; b = t; }
    if a == 0 { 1 } else { a }
}

/// multiplicative order of prime p in a rational n/d (signed valuation)
fn valuation(mut n: i128, mut d: i128, p: i128) -> i64 {
    let mut e = 0i64;
    while n != 0 && n % p == 0 { n /= p; e += 1; }
    while d != 0 && d % p == 0 { d /= p; e -= 1; }
    e
}

fn main() {
    // exact targets
    let q = [(2i128, 3i128), (3, 4), (8, 9)];
    println!("# exact factorisations:");
    for (i, (n, d)) in q.iter().enumerate() {
        println!("#   Q{} = {}/{} = 2^{} 3^{}", i + 1, n, d, valuation(*n, *d, 2), valuation(*n, *d, 3));
    }
    // Q1 = Q2 Q3 exactly
    let prod23 = (q[1].0 * q[2].0, q[1].1 * q[2].1);
    let g = gcd(prod23.0, prod23.1);
    let prod23 = (prod23.0 / g, prod23.1 / g);
    println!("# Q2*Q3 = {}/{} ; Q1 = {}/{} ; equal: {}", prod23.0, prod23.1, q[0].0, q[0].1,
        prod23.0 * q[0].1 == q[0].0 * prod23.1);
    let all = (q[0].0 * q[1].0 * q[2].0, q[0].1 * q[1].1 * q[2].1);
    let g2 = gcd(all.0, all.1);
    let all = (all.0 / g2, all.1 / g2);
    println!("# Q1 Q2 Q3 = {}/{} ; (2/3)^2 = 4/9 ; equal: {}", all.0, all.1, all.0 * 9 == 4 * all.1);

    // measured values
    let qm = [0.6666645763246074_f64, 0.7480650548031402, 0.8875692313187327];
    let prod = qm[1] * qm[2];
    println!("# measured: Q2*Q3 = {:.9} vs Q1 = {:.9} -> relative deviation {:.2e}", prod, qm[0], (prod / qm[0] - 1.0).abs());
    let allm = qm[0] * qm[1] * qm[2];
    println!("# measured: Q1Q2Q3 = {:.9} vs 4/9 = {:.9} -> relative deviation {:.2e}", allm, 4.0 / 9.0, (allm / (4.0 / 9.0) - 1.0).abs());

    // exponents and the |alpha - beta| pattern
    let al: Vec<i64> = q.iter().map(|(n, d)| valuation(*n, *d, 2)).collect();
    let be: Vec<i64> = q.iter().map(|(n, d)| valuation(*n, *d, 3)).collect();
    println!("# exponents: alpha (2) = {:?}, beta (3) = {:?}", al, be);
    let diffs: Vec<i64> = (0..3).map(|i| (al[i] - be[i]).abs()).collect();
    println!("# |alpha - beta| = {:?} (Fibonacci 2, 3, 5)", diffs);

    // null: random small rationals, how often do the exponent differences match?
    let mut state = 0x9E3779B97F4A7C15_u64;
    let trials = 20000usize;
    let mut match_fib = 0usize;
    let mut match_relation = 0usize;
    for _ in 0..trials {
        let mut v = [(0i128, 1i128); 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let n = 1 + (state >> 11) as i128 % 9;
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let d = 1 + (state >> 11) as i128 % 9;
            v[i] = (n, d);
        }
        let mut ds = Vec::new();
        for i in 0..3 {
            let a = valuation(v[i].0, v[i].1, 2);
            let b = valuation(v[i].0, v[i].1, 3);
            ds.push((a - b).abs());
        }
        ds.sort();
        if ds == [2, 3, 5] { match_fib += 1; }
        // Q1 = Q2 Q3 ?
        let p = (v[1].0 * v[2].0, v[1].1 * v[2].1);
        if p.0 * v[0].1 == v[0].0 * p.1 { match_relation += 1; }
    }
    println!("# null over {trials} random small rationals: exponent differences equal (2,3,5): {match_fib} ({:.4})",
        match_fib as f64 / trials as f64);
    println!("#   Q1 = Q2 Q3 holds exactly for: {match_relation} ({:.4})", match_relation as f64 / trials as f64);
    println!("# verdict: the prime-power form is a restatement of (n+1)^2/(6n). The exact multiplicative");
    println!("#   identities hold for the rational targets but only to 4e-3 on the data (quark precision),");
    println!("#   and the Fibonacci-like exponent pattern occurs in {:.1}% of random small rationals.", 100.0 * match_fib as f64 / trials as f64);
}
