//! Out-of-sample falsification test for Q(n) = (n+1)^2/(6n).
//!
//! The rule was fixed on the three charged sectors (n = 1, 2, 3). This example
//! asks what it predicts for data it was not fitted to:
//!   1. the physical domain: for positive masses Q in [1/3, 1] (Cauchy-Schwarz),
//!      so the rule must satisfy (n+1)^2 <= 6n, i.e. n in [2-sqrt3, 2+sqrt3];
//!   2. a hypothetical fourth generation, n = 4;
//!   3. the neutrino sector, normal and inverted ordering.
//! The rule is then inverted: n = 3Q - 1 +/- sqrt(3Q(3Q-2)), real only for
//! Q >= 2/3.

fn q_of(m: [f64; 3]) -> f64 {
    let s: f64 = m.iter().sum();
    let r: f64 = m.iter().map(|v| v.sqrt()).sum();
    s / (r * r)
}

fn q_rule(n: f64) -> f64 { (n + 1.0) * (n + 1.0) / (6.0 * n) }

/// Real inverse branches of Q(n), if any.
fn inverse(q: f64) -> (f64, f64) {
    // n^2 + (2 - 6q) n + 1 = 0
    let b = 6.0 * q - 2.0;
    let disc = b * b - 4.0;
    let re = b / 2.0;
    let im = (-disc).max(0.0).sqrt() / 2.0;
    (re, im)
}

fn main() {
    println!("# Q(n) = (n+1)^2/(6n) evaluated at integer labels");
    let mut physical = Vec::new();
    for n in 1..=8i64 {
        let q = q_rule(n as f64);
        let ok = q <= 1.0 + 1e-12;
        if ok { physical.push(n); }
        println!("#   n={n}: Q={:.6} ({}/{} exact) {}", q,
            (n + 1) * (n + 1), 6 * n, if ok { "physical" } else { "NOT physical (Q > 1)" });
    }
    let lo = 2.0 - 3.0_f64.sqrt();
    let hi = 2.0 + 3.0_f64.sqrt();
    println!("# physical window Q <= 1 <=> n in [{lo:.6}, {hi:.6}]; integers inside: {physical:?}");

    // Cauchy-Schwarz check: Q in [1/3, 1] for positive masses.
    let mut state = 0x9E3779B97F4A7C15_u64;
    let (mut qmin, mut qmax) = (f64::INFINITY, 0.0_f64);
    for _ in 0..20000 {
        let mut m = [0.0_f64; 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let u = (state >> 11) as f64 / (1u64 << 53) as f64;
            m[i] = 10.0_f64.powf(-6.0 + 9.0 * u);
        }
        let q = q_of(m);
        qmin = qmin.min(q);
        qmax = qmax.max(q);
    }
    println!("# 20000 random positive triples: Q in [{qmin:.6}, {qmax:.6}] (theory [1/3, 1])");

    // Neutrino sector from oscillation data.
    let dm21 = 7.42e-5_f64;
    let dm31 = 2.517e-3_f64;
    let nh = [0.0, dm21.sqrt(), dm31.sqrt()];
    let ih = [(dm31 - dm21).sqrt(), dm31.sqrt(), 0.0];
    for (name, m) in [("normal ordering (m1=0)", nh), ("inverted ordering (m3=0)", ih)] {
        let q = q_of(m);
        let (re, im) = inverse(q);
        let disc = 12.0 * q * (3.0 * q - 2.0);
        if im == 0.0 {
            println!("# neutrino {name}: Q={q:.6} ; real n = {:.6} and {:.6}", re + im, re - im);
        } else {
            println!("# neutrino {name}: Q={q:.6} ; discriminant 12Q(3Q-2)={disc:.4} < 0 -> no real n (complex {re:.4} +/- {im:.4}i)",
                );
        }
    }
    println!("# rule minimum on n>0: Q = 2/3 at n = 1 (derivative (n^2-1)/(6n^2)); every Q < 2/3 has no real n");

    // Is the rule falsifiable out of sample at all?
    println!("# surviving out-of-sample predictions: 0 - the only physical integer labels are 1, 2, 3,");
    println!("#   n = 4 gives 25/24 > 1 (impossible for positive masses), and the neutrino Q is below");
    println!("#   the rule's minimum, so it is not even in the image of the function.");
}
