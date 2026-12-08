//! Anomaly-constrained gauged family symmetry versus the Koide structure.
//!
//! For a gauged U(1)_F acting on the three generations with charges q_i, the
//! anomaly cancellation conditions are
//!   sum_i q_i = 0            (U(1)_F x gravity)
//!   sum_i q_i^3 = 0          (U(1)_F^3)
//! (the mixed U(1)_F-SM anomalies vanish generation by generation in the SM).
//! A mass-matrix entry M_ij is allowed only if a spurion of charge s makes
//! q_i + q_j + s = 0. This example enumerates the anomaly-free charges, lists
//! the allowed entries for each spurion charge, and computes the resulting
//! spectrum, showing which structures the symmetry permits.

fn main() {
    // 1. anomaly-free integer charges
    let qmax = 12i64;
    let mut solutions: Vec<[i64; 3]> = Vec::new();
    for q1 in -qmax..=qmax {
        for q2 in -qmax..=qmax {
            let q3 = -q1 - q2;
            if q3.abs() > qmax { continue; }
            if q1 * q1 * q1 + q2 * q2 * q2 + q3 * q3 * q3 == 0 {
                solutions.push([q1, q2, q3]);
            }
        }
    }
    // deduplicate by normalised form (divide by gcd, sort by absolute pattern)
    println!("# anomaly-free charge triples with |q| <= {qmax}: {}", solutions.len());
    for s in solutions.iter().take(12) {
        println!("#   q = {:?}", s);
    }
    // The general solution is (a, -a, 0) up to permutation: verify.
    let mut all_of_form = true;
    for s in &solutions {
        let mut v = *s;
        v.sort();
        if !(v[1] == 0 && v[0] == -v[2]) { all_of_form = false; }
    }
    println!("# every solution is (a, -a, 0) up to permutation: {all_of_form}");

    // 2. for q = (a, -a, 0), list allowed entries for each spurion charge
    let a = 1i64;
    let q = [a, -a, 0i64];
    println!("# charges q = {:?}: allowed entries by spurion charge s", q);
    for s in -3..=3i64 {
        let mut entries = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                if q[i] + q[j] + s == 0 {
                    entries.push((i, j));
                }
            }
        }
        println!("#   s = {s:+}: entries {:?}", entries);
    }

    // 3. the s = 0 spectrum: M = [[0,m,0],[m,0,0],[0,0,n]]
    //    eigenvalues m, -m, n  -> masses m^2, m^2, n^2 (degenerate)
    println!("# s = 0 gives masses (m^2, m^2, n^2): two are degenerate");
    let m = 1.0_f64;
    for ratio in [0.1_f64, 0.5, 2.0, 8.24] {
        let n = ratio * m;
        let masses = [m * m, m * m, n * n];
        let qv = masses.iter().sum::<f64>() / masses.iter().map(|v| v.sqrt()).sum::<f64>().powi(2);
        println!("#   n/m = {ratio:5.2}: Q = {qv:.6} (degenerate pair)");
    }
    println!("# the Koide triple requires three distinct masses and a nonzero phase");
}
