//! The three Q values do not determine a unique functional form.
//!
//! Two simple families each contain exactly one function matching the measured
//! Koide ratios at n = 1,2,3:
//!   linear/linear  (coeff <= 20): (11-n)/(18-3n), i.e. rho^2 = 5/(6-n)
//!   quadratic/linear (coeff <= 8): (n+1)^2/(6n), i.e. rho^2 = (n+1/n)/2
//! They agree on the three data points and differ elsewhere, so the rule's
//! values are constrained but its form is not.

fn gcd(a: i64, b: i64) -> i64 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 { let t = a % b; a = b; b = t; }
    a
}

fn main() {
    let target = [0.6666645763246074_f64, 0.7480650548031402, 0.8875692313187327];
    let tol = [1.0e-5_f64, 3.0e-3, 3.0e-3];
    // Linear over linear.
    let mut lin = Vec::new();
    for p in -20..=20i64 {
        for q in -20..=20i64 {
            for r in 1..=20i64 {
                for s in -20..=20i64 {
                    if gcd(gcd(p, q), gcd(r, s)) != 1 { continue; }
                    let v = [0, 1, 2].map(|k| {
                        let n = k as i64 + 1;
                        (p * n + q) as f64 / (r * n + s) as f64
                    });
                    if (0..3).all(|i| (v[i] / target[i] - 1.0).abs() <= tol[i]) {
                        lin.push(format!("({p}n{q:+})/({r}n{s:+})"));
                    }
                }
            }
        }
    }
    // Quadratic over linear.
    let mut quad = Vec::new();
    for a in -8..=8i64 {
        for b in -8..=8i64 {
            for c in -8..=8i64 {
                for d in 1..=8i64 {
                    for e in -8..=8i64 {
                        if gcd(gcd(gcd(a, b), gcd(c, d)), e) != 1 { continue; }
                        let v = [0, 1, 2].map(|k| {
                            let n = k as i64 + 1;
                            (a * n * n + b * n + c) as f64 / (d * n + e) as f64
                        });
                        if (0..3).all(|i| (v[i] / target[i] - 1.0).abs() <= tol[i]) {
                            quad.push(format!("({a}n^2{b:+}n{c:+})/({d}n{e:+})"));
                        }
                    }
                }
            }
        }
    }
    println!("linear/linear matches: {lin:?}");
    println!("quadratic/linear matches: {quad:?}");
    let f1 = |n: f64| (11.0 - n) / (18.0 - 3.0 * n);
    let f2 = |n: f64| (n + 1.0) * (n + 1.0) / (6.0 * n);
    println!("n  Q_form1   rho2_form1   Q_form2   rho2_form2");
    for n in [0.0_f64, 1.0, 2.0, 3.0, 4.0] {
        println!(
            "{n} {:.6} {:.6} {:.6} {:.6}",
            f1(n), 3.0 * f1(n) - 1.0, f2(n), 3.0 * f2(n) - 1.0
        );
    }
}
