//! Can one CP-violating invariant generate the three phases 2/9, 1/10, 2/39?
//!
//! The couplings are c_n = (|c_n|/a) exp(i delta_n), with the moduli fixed by
//! Q(n) and the phases measured. A CP-odd invariant is a zero-charge monomial.
//! For charges (1, 1, -1) the triple product c1 c2 c3* is invariant and
//! Jarlskog-like: J = Im(c1 c2 c3*). It is one real condition on three phases.
//!
//! Part 1 evaluates the invariants at the measured couplings.
//! Part 2 computes the Hessian of V = (J - J_obs)^2 at the measured point and
//! reports its nullity: a flat direction means the invariant does not select.
//! Part 3 adds the second invariant and shows the nullity drops to one.
//! Part 4 counts the independent invariants from the charge lattice: for three
//! fields and one U(1) the relation lattice has rank 2, so at most two
//! independent phase conditions exist and one direction is never fixed.
//! Part 5 calibrates the invariant value against random phase triples.

use std::f64::consts::PI;

fn couplings() -> ([f64; 3], [f64; 3]) {
    let r: [f64; 3] = [(2.0_f64 / 4.0).sqrt(), (5.0_f64 / 8.0).sqrt(), (10.0_f64 / 12.0).sqrt()];
    let d: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    (r, d)
}

fn jarlskog(r: &[f64; 3], d: &[f64; 3]) -> f64 {
    r[0] * r[1] * r[2] * (d[0] + d[1] - d[2]).sin()
}

fn j_pair(r: &[f64; 3], d: &[f64; 3], i: usize, j: usize) -> f64 {
    r[i] * r[j] * (d[i] - d[j]).sin()
}

/// Eigenvalues of a symmetric 3x3 matrix.
fn eig3(mut a: [[f64; 3]; 3]) -> [f64; 3] {
    for _ in 0..60 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
        for i in 0..3 { for j in i + 1..3 { if a[i][j].abs() > mx { mx = a[i][j].abs(); p = i; q = j; } } }
        if mx < 1e-14 { break; }
        let theta = 0.5 * (2.0 * a[p][q]).atan2(a[q][q] - a[p][p]);
        let (c, s) = (theta.cos(), theta.sin());
        for k in 0..3 {
            let (akp, akq) = (a[k][p], a[k][q]);
            a[k][p] = c * akp - s * akq;
            a[k][q] = s * akp + c * akq;
        }
        for k in 0..3 {
            let (apk, aqk) = (a[p][k], a[q][k]);
            a[p][k] = c * apk - s * aqk;
            a[q][k] = s * apk + c * aqk;
        }
    }
    [a[0][0], a[1][1], a[2][2]]
}

fn hessian3(f: &dyn Fn(&[f64; 3]) -> f64, x: &[f64; 3]) -> [[f64; 3]; 3] {
    let h = 1.0e-4;
    let mut m = [[0.0_f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut pp = *x; let mut pm = *x; let mut a = *x; let mut b = *x;
            pp[i] += h; pp[j] += h;
            pm[i] += h; pm[j] -= h;
            a[i] -= h; a[j] += h;
            b[i] -= h; b[j] -= h;
            m[i][j] = (f(&pp) - f(&pm) - f(&a) + f(&b)) / (4.0 * h * h);
        }
    }
    m
}

fn main() {
    let (r, d) = couplings();
    println!("# couplings: r = {:?}, delta = {:?}", r, d);

    // ---- Part 1: the invariants.
    let a = r[0] * r[1] * r[2];
    let u = d[0] + d[1] - d[2];
    let j1 = jarlskog(&r, &d);
    let j2 = j_pair(&r, &d, 0, 2);
    let j3 = j_pair(&r, &d, 1, 2);
    println!("# Part 1: J1 = Im(c1 c2 c3*) = r1 r2 r3 sin(d1+d2-d3) = {j1:.6} (phase combination u = {u:.6})");
    println!("#   J2 = Im(c1 c3*) = {j2:.6} (d1-d3 = {:.6}) ; J3 = Im(c2 c3*) = {j3:.6} (d2-d3 = {:.6})",
        d[0] - d[2], d[1] - d[2]);
    println!("#   J1 alone fixes only the combination u; the individual phases stay free");

    // ---- Part 2: Hessian of V = (J1 - J1_obs)^2, nullity.
    let v1 = |x: &[f64; 3]| { let j = r[0] * r[1] * r[2] * (x[0] + x[1] - x[2]).sin(); (j - j1) * (j - j1) };
    let ev1 = eig3(hessian3(&v1, &d));
    let zeros1 = ev1.iter().filter(|v| v.abs() < 1e-6).count();
    println!("# Part 2: Hessian of (J1 - J1_obs)^2 at the measured point: eigenvalues {:?}",
        ev1.iter().map(|v| (v * 1000.0).round() / 1000.0).collect::<Vec<_>>());
    println!("#   nullity {zeros1} of 3: the invariant leaves a two-dimensional flat set of phase triples");

    // explicit demonstration: many triples with the same J1
    println!("#   same invariant, different phases:");
    for (d1n, d2n) in [(0.0_f64, 0.0_f64), (1.0, 0.5), (2.5, -1.0)] {
        let d3n = d1n + d2n - u;
        let j = r[0] * r[1] * r[2] * (d1n + d2n - d3n).sin();
        println!("#     delta = ({d1n:.3}, {d2n:.3}, {d3n:.3}) -> J1 = {j:.6}");
    }

    // ---- Part 3: two invariants.
    let v2 = |x: &[f64; 3]| {
        let j = r[0] * r[1] * r[2] * (x[0] + x[1] - x[2]).sin();
        let k = r[0] * r[2] * (x[0] - x[2]).sin();
        (j - j1) * (j - j1) + (k - j2) * (k - j2)
    };
    let ev2 = eig3(hessian3(&v2, &d));
    let zeros2 = ev2.iter().filter(|v| v.abs() < 1e-6).count();
    println!("# Part 3: adding J2: Hessian eigenvalues {:?}, nullity {zeros2} of 3",
        ev2.iter().map(|v| (v * 1000.0).round() / 1000.0).collect::<Vec<_>>());
    println!("#   one phase direction remains free");

    // ---- Part 4: the invariant lattice.
    // charges q = (1,1,-1): zero-charge integer vectors k satisfy k1+k2-k3 = 0,
    // a rank-2 lattice; the charge matrix has rank 1, so 3 - 1 = 2.
    let charge = [1i64, 1, -1];
    let rank = 1usize; // nonzero vector over Q
    println!("# Part 4: charges {charge:?}: charge matrix rank {rank}, invariant lattice rank {} = 3 - 1",
        3 - rank);
    println!("#   at most two independent phase conditions exist, so one direction is never fixed");

    // ---- Part 5: look-elsewhere null.
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut within = 0usize;
    let trials = 200000usize;
    for _ in 0..trials {
        let mut x = [0.0_f64; 3];
        for k in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            x[k] = 2.0 * PI * ((state >> 11) as f64 / (1u64 << 53) as f64);
        }
        if jarlskog(&r, &x).abs() <= j1.abs() { within += 1; }
    }
    println!("# Part 5: random phase triples: |J1| <= {:.6} in {within}/{trials} = {:.3}", j1,
        within as f64 / trials as f64);
    println!("# verdict: one invariant is one condition for three phases (nullity 2); two invariants");
    println!("#   still leave one direction free; the charge lattice admits no third. The mechanism");
    println!("#   cannot generate three independent phases, and the observed J1 is typical.");
}
