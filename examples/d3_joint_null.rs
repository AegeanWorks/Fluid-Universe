//! Joint look-elsewhere test of the three-sector Q(n) pattern.
//! Enumerates canonical rational functions (pn+q)/(rn+s), |coeff| <= 20,
//! matching all three measured Koide ratios at once, then calibrates the
//! count against independently shifted targets.

fn gcd4(mut a: i64, mut b: i64, mut c: i64, mut d: i64) -> i64 {
    a = a.abs(); b = b.abs(); c = c.abs(); d = d.abs();
    fn g(x: i64, y: i64) -> i64 { if y == 0 { x } else { g(y, x % y) } }
    g(g(a, b), g(c, d))
}

fn main() {
    let q_lep = 0.6666644634145_f64;
    let q_down = 0.7480650548031402_f64;
    let q_up = 0.8875692313187327_f64;
    let targets = [q_lep, q_down, q_up];
    let eps = [1e-5_f64, 3e-3, 3e-3];
    let evaluate = |p: i64, q: i64, r: i64, s: i64| -> Option<[f64; 3]> {
        let mut out = [0.0; 3];
        for n in 1..=3i64 {
            let den = r * n + s;
            if den == 0 { return None; }
            out[(n - 1) as usize] = (p * n + q) as f64 / den as f64;
        }
        Some(out)
    };
    let matches = |vals: [f64; 3], tgt: [f64; 3]| -> bool {
        (0..3).all(|i| vals[i].is_finite() && (vals[i] / tgt[i] - 1.0).abs() <= eps[i])
    };
    let mut hits = 0usize;
    let mut examples: Vec<String> = Vec::new();
    for p in -20..=20i64 {
        for q in -20..=20i64 {
            for r in -20..=20i64 {
                if r == 0 { continue; }
                for s in -20..=20i64 {
                    if gcd4(p, q, r, s) != 1 { continue; }
                    if r < 0 || (r == 0 && s < 0) { continue; }
                    if let Some(vals) = evaluate(p, q, r, s) {
                        if matches(vals, targets) {
                            hits += 1;
                            if examples.len() < 8 {
                                examples.push(format!("({p}n+{q})/({r}n+{s}) -> {:.9}/{:.9}/{:.9}", vals[0], vals[1], vals[2]));
                            }
                        }
                    }
                }
            }
        }
    }
    let mut state = 20261208_u64;
    let mut null_total = 0usize;
    let trials = 200;
    for _ in 0..trials {
        let mut shifted = [0.0; 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let u = ((state >> 11) as f64 / (1u64 << 53) as f64) - 0.5;
            shifted[i] = targets[i] * (1.0 + 0.1 * u);
        }
        let mut count = 0usize;
        for p in -20..=20i64 {
            for q in -20..=20i64 {
                for r in -20..=20i64 {
                    if r == 0 { continue; }
                    for s in -20..=20i64 {
                        if gcd4(p, q, r, s) != 1 { continue; }
                        if r < 0 { continue; }
                        if let Some(vals) = evaluate(p, q, r, s) {
                            if matches(vals, shifted) { count += 1; }
                        }
                    }
                }
            }
        }
        null_total += count;
    }
    let null_mean = null_total as f64 / trials as f64;
    println!("joint_hits={hits} null_mean={null_mean:.2} ratio={:.2}", hits as f64 / null_mean.max(1e-9));
    for e in examples { println!("  {e}"); }
    println!("d3_formula (11-n)/(18-3n) -> {:.9}/{:.9}/{:.9}", 10.0/15.0, 9.0/12.0, 8.0/9.0);
    // Positivity bound: Q in [1/3, 1] for positive masses, so the rule
    // Q(n) = 1/3 + 10/(6(6-n)) is admissible only while Q(n) <= 1.
    for n in 0..=4i32 {
        let q = 1.0 / 3.0 + 10.0 / (6.0 * (6.0 - n as f64));
        println!("Q({n})={q:.9} admissible={}", q <= 1.0);
    }
}
