//! Do the Koide phases arise as monodromy exponents in the minimal WZW hosts?
//!
//! For SU(2)_k the conformal weight of a primary is h_j = j(j+1)/(k+2), with
//! j = 0, 1/2, ..., k/2. A four-point monodromy exponent is a combination
//! h_a + h_b - h_c. This example asks whether 2/9, 1/10 and 2/39 occur as such
//! combinations in SU(2)_2338, and how many triples produce them: a unique
//! triple would be a derivation, many triples only a consistency check.
//!
//! Doubled spins J = 2j in [0, k] are used, with h = J(J+2)/(4(k+2)).
//! Multiplying by 4(k+2) = 9360 reduces the condition to
//!   Ja(Ja+2) + Jb(Jb+2) - Jc(Jc+2) = T,
//! where T = 9360 * (2/9, 1/10, 2/39) = (2080, 936, 480).

fn main() {
    let k = 2338i64;
    let scale = 4 * (k + 2); // 9360
    let targets = [(2.0 / 9.0, 2080i64), (0.1, 936i64), (2.0 / 39.0, 480i64)];
    for (t, tf) in targets {
        let target_int = (scale as f64 * t).round() as i64;
        assert!((target_int - tf).abs() <= 1, "target {t} scaled to {target_int}");
        let mut count = 0usize;
        let mut smallest = (i64::MAX, 0i64, 0i64, 0i64);
        // Ja, Jb in [0, k]; look up Jc by solving Jc(Jc+2) = D.
        for ja in 0..=k {
            let sa = ja * (ja + 2);
            for jb in 0..=k {
                let d = sa + jb * (jb + 2) - target_int;
                if d < 0 { continue; }
                // solve Jc^2 + 2 Jc - d = 0 -> Jc = -1 + sqrt(1+d)
                let disc = 1 + d;
                let r = (disc as f64).sqrt().round() as i64;
                if r * r == disc && r >= 1 {
                    let jc = r - 1;
                    if jc <= k {
                        count += 1;
                        let mx = ja.max(jb).max(jc);
                        if mx < smallest.0 { smallest = (mx, ja, jb, jc); }
                    }
                }
            }
        }
        println!("# target {} (scaled {})", t, target_int);
        println!("  triples (Ja, Jb, Jc) with h_a + h_b - h_c = target: {}", count);
        if count > 0 {
            let (_, ja, jb, jc) = smallest;
            println!("  smallest-spin solution: j = ({}, {}, {})/2", ja, jb, jc);
        }
    }
    println!("# the host has {} primaries; a unique representation would be a derivation", k + 1);
}
