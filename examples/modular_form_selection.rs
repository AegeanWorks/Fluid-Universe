//! Finite modular symmetry selection: do the couplings follow modular forms?
//!
//! Assign the three couplings to the weight-2 modular forms of level 2 and
//! level 3 at a common modulus tau: c_n = y Y_n(tau). The rings carry exact,
//! tau-independent identities, so the assignment is testable without choosing
//! tau or normalising y:
//!   level 2, weight 2: the three forms e1, e2, e3 satisfy e1 + e2 + e3 = 0
//!     (M_2(Gamma(2)) is two-dimensional, spanned by the three half-period
//!     values of the Weierstrass function);
//!   level 3, weight 2: the triplet Y1, Y2, Y3 satisfies Y1^2 + 2 Y2 Y3 = 0
//!     (the standard relation of the A4 triplet in modular flavour models).
//! Both are homogeneous, so an overall complex y cancels.
//!
//! Parameter count: c = y Y(tau) has four real parameters (y in C, tau in C)
//! for six real observables, i.e. two constraints - exactly these identities.
//! If instead the three coefficients are free, the map is a reparametrisation
//! with six real parameters. The look-elsewhere null asks how often a random
//! complex triple with the same moduli comes closer to the identities.

use std::f64::consts::PI;

type C = (f64, f64);
fn cadd(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }
fn cmul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn cabs(a: C) -> f64 { (a.0 * a.0 + a.1 * a.1).sqrt() }

fn couplings() -> [C; 3] {
    let r: [f64; 3] = [(2.0_f64 / 4.0).sqrt(), (5.0_f64 / 8.0).sqrt(), (10.0_f64 / 12.0).sqrt()];
    let d: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    [0, 1, 2].map(|i| (r[i] * d[i].cos(), r[i] * d[i].sin()))
}

fn main() {
    let c = couplings();
    let mean_abs = (0..3).map(|i| cabs(c[i])).sum::<f64>() / 3.0;
    let scale2 = (0..3).map(|i| c[i].0 * c[i].0 + c[i].1 * c[i].1).sum::<f64>() / 3.0;
    println!("# couplings |c| = {:?}, delta = {:?}", (0..3).map(|i| cabs(c[i])).collect::<Vec<_>>(), [2.0 / 9.0, 0.1, 2.0 / 39.0]);

    // ---- level 2, weight 2: c1 + c2 + c3 = 0
    let s = cadd(cadd(c[0], c[1]), c[2]);
    println!("# Gamma(2), weight 2: |c1+c2+c3| = {:.6} ; normalised by mean |c| = {:.3}", cabs(s), cabs(s) / mean_abs);

    // ---- level 3, weight 2: c1^2 + 2 c2 c3 = 0 and the two permutations
    let ids = [
        cadd(cmul(c[0], c[0]), cmul((2.0, 0.0), cmul(c[1], c[2]))),
        cadd(cmul(c[1], c[1]), cmul((2.0, 0.0), cmul(c[0], c[2]))),
        cadd(cmul(c[2], c[2]), cmul((2.0, 0.0), cmul(c[0], c[1]))),
    ];
    for (i, v) in ids.iter().enumerate() {
        println!("# Gamma(3), weight 2, assignment {i}: |c_a^2 + 2 c_b c_c| = {:.6} ; normalised by mean |c|^2 = {:.3}",
            cabs(*v), cabs(*v) / scale2);
    }

    // ---- look-elsewhere null: random phases, same moduli.
    let mut state = 0x9E3779B97F4A7C15_u64;
    let trials = 200000usize;
    let (mut n2, mut n3) = (0usize, 0usize);
    for _ in 0..trials {
        let mut x = [(0.0_f64, 0.0_f64); 3];
        for k in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let th = -PI + 2.0 * PI * ((state >> 11) as f64 / (1u64 << 53) as f64);
            let r = cabs(c[k]);
            x[k] = (r * th.cos(), r * th.sin());
        }
        let ss = cadd(cadd(x[0], x[1]), x[2]);
        if cabs(ss) / mean_abs >= cabs(s) / mean_abs { n2 += 1; }
        let q = cadd(cmul(x[0], x[0]), cmul((2.0, 0.0), cmul(x[1], x[2])));
        if cabs(q) / scale2 >= cabs(ids[0]) / scale2 { n3 += 1; }
    }
    println!("# null (random phases, same moduli, {trials} trials):");
    println!("#   level-2 sum rule at least as badly violated: {n2} ({:.4})", n2 as f64 / trials as f64);
    println!("#   level-3 cone identity at least as badly violated: {n3} ({:.4})", n3 as f64 / trials as f64);

    println!("# parameter count: c = y Y(tau) has 4 real parameters (y, tau) for 6 observables,");
    println!("#   leaving exactly these two constraints; both are violated at O(1), so no tau fits.");
    println!("#   With three free coefficients the map has 6 real parameters for 6 observables: a");
    println!("#   reparametrisation, not a prediction.");
}
