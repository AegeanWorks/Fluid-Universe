//! Fusion-channel selection for the Koide phases in SU(2)_2338.
//!
//! The phases are realizable in 2929-3918 triples (h_a+h_b-h_c). A fusion
//! consistency condition requires c to appear in the fusion a x b:
//!   |j1 - j2| <= j <= min(j1 + j2, k - j1 - j2),  step 1.
//! This example counts how many of the realizing triples survive that
//! condition, i.e. whether a single consistent set of weights is selected.

fn main() {
    let k = 2338i64;
    let scale = 4 * (k + 2);
    let targets = [(2.0 / 9.0, 2080i64, "2/9"), (0.1, 936, "1/10"), (2.0 / 39.0, 480, "2/39")];
    for (t, tf, name) in targets {
        let target_int = (scale as f64 * t).round() as i64;
        assert!((target_int - tf).abs() <= 1);
        let mut total = 0usize;
        let mut fusion = 0usize;
        let mut examples: Vec<(i64, i64, i64)> = Vec::new();
        for ja in 0..=k {
            let sa = ja * (ja + 2);
            for jb in 0..=k {
                let d = sa + jb * (jb + 2) - target_int;
                if d < 0 { continue; }
                let disc = 1 + d;
                let r = (disc as f64).sqrt().round() as i64;
                if r * r != disc || r < 1 { continue; }
                let jc = r - 1;
                if jc > k { continue; }
                total += 1;
                // fusion rule in doubled spins
                let lo = (ja - jb).abs();
                let hi = (ja + jb).min(2 * k - ja - jb);
                if jc >= lo && jc <= hi && (jc - lo) % 2 == 0 {
                    fusion += 1;
                    if examples.len() < 5 { examples.push((ja, jb, jc)); }
                }
            }
        }
        println!("# phase {name}: realizing triples {} ; satisfying c in a x b: {}", total, fusion);
        if !examples.is_empty() {
            println!("  examples (doubled spins J): {:?}", examples);
        }
    }
    println!("# k = {k}: {} primaries", k + 1);
}
