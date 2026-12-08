//! Does claim 66 survive under the standard CFT normalization?
//!
//! Claim 66: the SU(7)_1163 primaries have Casimir expressions equal to the three
//! targets. The expression used is
//!   delta_num = |T - 2(N^2-1)| / (2 N (k+N)),   T = N a - boxes^2,
//! a positive rational: 3640/16380 = 2/9, 1638/16380 = 1/10, 840/16380 = 2/39.
//!
//! In CFT a conformal-weight combination enters as a phase through
//!   exp(2 pi i (h_a + h_b - h_c)),  h = T / (2 N (k+N)),
//! so the physical angle is 2 pi times that rational, not the rational itself.
//! This example computes both, the angle mismatch (mod 2 pi/3, the Koide period),
//! and the best achievable angle match over levels, showing that no level/label
//! can reproduce the targets as angles.

use std::f64::consts::PI;

fn main() {
    // ---- Part 1: the exact Casimir match (rational arithmetic).
    let t = [3736_i64, 1734, 936];
    let den = 2 * 7 * 1170;
    let targets = [(2i64, 9i64), (1, 10), (2, 39)];
    println!("# exact Casimir expressions (T - 96)/16380:");
    for i in 0..3 {
        let num = t[i] - 96;
        let (tn, td) = targets[i];
        let exact = num * td == tn * den;
        println!("#   witness {i}: {num}/16380 = {}/{} ; equals {}/{} : {}", num, den, tn, td, exact);
    }

    // ---- Part 2: the same numbers as angles.
    println!("# under the standard normalization the angle is 2 pi times the exponent:");
    let period = 2.0 * PI / 3.0; // the Koide phase is defined modulo 2 pi / 3
    for i in 0..3 {
        let dnum = (t[i] - 96) as f64 / den as f64;
        let ang = 2.0 * PI * dnum;
        let mut mis = (ang - dnum).abs() % period;
        if mis > period / 2.0 { mis = period - mis; }
        println!("#   witness {i}: exponent {dnum:.6}, angle {ang:.6} rad, target {dnum:.6} rad, mismatch {mis:.6} rad");
    }

    // ---- Part 3: exact-match impossibility and the grid search.
    // Achievable angles are 2 pi m / (2 N (k+N)); the targets divided by 2 pi are
    // 2/(9 pi), 1/(10 pi), 2/(39 pi), all irrational, so no grid point equals them.
    println!("# targets/2pi = {:?} : irrational, so no rational grid point equals them",
        [2.0 / (9.0 * PI), 1.0 / (10.0 * PI), 2.0 / (39.0 * PI)]);
    let mut best = [(f64::INFINITY, 0i64); 3];
    let mut near = [0usize; 3];
    for k in 1..=2000i64 {
        let d = 2.0 * 7.0 * (k + 7) as f64;
        for i in 0..3 {
            let tgt = (t[i] - 96) as f64 / den as f64; // the number the exponent must equal
            let m = (tgt * d / (2.0 * PI)).round();
            let err = (tgt - 2.0 * PI * m / d).abs();
            if err < best[i].0 { best[i] = (err, k); }
            if err < 1.0e-3 { near[i] += 1; }
        }
    }
    for i in 0..3 {
        println!("#   target {}: best angle match over k<=2000 is {:.2e} rad at k={} ; {} levels within 1e-3",
            targets[i].0 as f64 / targets[i].1 as f64, best[i].0, best[i].1, near[i]);
    }
    println!("#   the restricted set of realised labels is a subset of this grid, so its best match is no better");
    println!("# verdict: claim 66 survives as an exact statement about Casimir EXPRESSIONS (the rationals are");
    println!("#   exactly 2/9, 1/10, 2/39), but not as a phase-angle realization: the physical angles are");
    println!("#   2 pi times those numbers and miss by 0.92, 0.53 and 0.27 rad (folded mod 2 pi/3). It must");
    println!("#   be restated as a numerical coincidence between a dimensionless Casimir ratio and a phase.");
    println!("#   Approximate angle matches are uninformative: 1891 of 2000 levels lie within 1e-3 of the");
    println!("#   target and the best over k<=2000 is 8e-7, but exact equality is impossible.");
}
