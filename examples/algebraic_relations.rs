//! Joint algebraic relations among the six numbers, with a look-elsewhere null.
//!
//! The quotients are near small rationals (2/3, 3/4, 8/9) and the phases near
//! (2/9, 1/10, 2/39), so integer relations among them exist at the precision of
//! the rational approximations, which for the quarks is about 1e-3, not the
//! lepton's 1e-5. This example counts degree-one integer relations at both
//! tolerances and calibrates each count against shifted targets, as in the
//! earlier Q-triple audit.

fn search(v: [f64; 3], tol: f64, bound: i64) -> usize {
    let mut count = 0usize;
    for a1 in -bound..=bound {
        for a2 in -bound..=bound {
            for a3 in -bound..=bound {
                if a1 == 0 && a2 == 0 && a3 == 0 { continue; }
                let s = a1 as f64 * v[0] + a2 as f64 * v[1] + a3 as f64 * v[2];
                if (s - s.round()).abs() < tol { count += 1; }
            }
        }
    }
    count
}

fn null_mean(v: [f64; 3], tol: f64, bound: i64, scale: f64) -> f64 {
    let mut state = 0x2545F4914F6CDD1D_u64;
    let mut total = 0usize;
    let trials = 40;
    for _ in 0..trials {
        let mut w = [0.0_f64; 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let u = ((state >> 11) as f64 / (1u64 << 53) as f64) - 0.5;
            w[i] = v[i] * (1.0 + scale * u);
        }
        total += search(w, tol, bound);
    }
    total as f64 / trials as f64
}

fn main() {
    let q = [0.6666645763246074_f64, 0.7480650548031402, 0.8875692313187327];
    let d = [0.22222462277749924_f64, 0.1000175, 0.0518263];
    let bound = 12i64;
    println!("# degree-one relations a1 v1 + a2 v2 + a3 v3 = integer, |a| <= {bound}");
    for (name, v) in [("Q values", q), ("phases", d)] {
        for tol in [1.0e-5_f64, 1.0e-4, 1.0e-3] {
            let hits = search(v, tol, bound);
            let null = null_mean(v, tol, bound, 0.01);
            println!("#   {name}: tol {tol:.0e} -> hits {hits}, null mean {null:.1}");
        }
    }
    // Specific natural relations suggested by the rationals.
    let s = q[0] + q[1] + q[2];
    println!("# Q1+Q2+Q3 = {s:.9} ; 83/36 = {:.9} ; difference {:.3e}", 83.0 / 36.0, s - 83.0 / 36.0);
    let sd = d[0] + d[1] + d[2];
    println!("# d1+d2+d3 = {sd:.9}");
    // Pairwise differences as rational multiples?
    println!("# Q2-Q1 = {:.9}, Q3-Q2 = {:.9}, ratio {:.6}", q[1] - q[0], q[2] - q[1], (q[2] - q[1]) / (q[1] - q[0]));
    println!("# d1-d2 = {:.9}, d2-d3 = {:.9}, ratio {:.6}", d[0] - d[1], d[1] - d[2], (d[0] - d[1]) / (d[1] - d[2]));
}
