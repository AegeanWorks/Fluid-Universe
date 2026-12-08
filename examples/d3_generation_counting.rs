//! Generation counting: is the rule's n = 0 slot compatible with neutrino data?
//!
//! For positive masses Q lies in [1/3, 1], so Q(n) = 1/3 + 10/(6(6-n)) is
//! admissible only while Q(n) <= 1: Q(3) = 8/9 passes and Q(4) = 7/6 fails, so
//! no fourth generation. The remaining slot n = 0 predicts Q = 11/18 = 0.6111.
//! This example evaluates the neutrino Koide quotient from oscillation data for
//! both orderings and for a range of the lightest mass, and compares it with
//! the prediction.

fn q(m: [f64; 3]) -> f64 {
    let s: f64 = m.iter().sum();
    let r: f64 = m.iter().map(|v| v.sqrt()).sum();
    s / (r * r)
}

fn main() {
    let dm21 = 7.42e-5_f64;
    let dm31 = 2.517e-3_f64;
    let rule = 11.0 / 18.0;
    println!("# rule slots");
    for n in 0..=4 {
        let qn = 1.0 / 3.0 + 10.0 / (6.0 * (6.0 - n as f64));
        println!("Q({n})={qn:.9} admissible={}", qn <= 1.0);
    }
    println!("# neutrino Q from oscillation data (eV)");
    println!("# normal ordering, m1 = lightest");
    for m1 in [0.0_f64, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.04] {
        let m2 = (dm21 + m1 * m1).sqrt();
        let m3 = (dm31 + m1 * m1).sqrt();
        let qv = q([m1, m2, m3]);
        println!("m1={m1:.4} Q={qv:.6} gap_to_11/18={:+.4}", qv - rule);
    }
    let m3i = 0.0_f64;
    let m2i = dm31.sqrt();
    let m1i = (dm31 - dm21).sqrt();
    println!("inverted, m3=0: Q={:.6} gap_to_11/18={:+.4}", q([m1i, m2i, m3i]), q([m1i, m2i, m3i]) - rule);

    // The n = -1 extension: Q = 4/7 fixes rho^2 = 5/7, and the phase delta
    // then fixes the scale-free ratio dm2_31/dm2_21 that oscillation data pin.
    let rho = (5.0_f64 / 7.0).sqrt();
    let masses = |delta: f64| -> [f64; 3] {
        let mut m = [0.0_f64; 3];
        for k in 0..3 {
            let c = (delta + 2.0 * std::f64::consts::PI * k as f64 / 3.0).cos();
            m[k] = (1.0 + 2.0_f64.sqrt() * rho * c).powi(2);
        }
        m.sort_by(|a, b| b.partial_cmp(a).unwrap());
        m
    };
    let ratio = |delta: f64| -> f64 {
        let m = masses(delta);
        (m[0] * m[0] - m[2] * m[2]) / (m[1] * m[1] - m[2] * m[2])
    };
    let observed = dm31 / dm21;
    println!("# n = -1 extension: Q=4/7, observed dm2_31/dm2_21={observed:.2}");
    println!("  delta=2/11 (natural extrapolation) -> ratio={:.2}", ratio(2.0 / 11.0));
    let mut best = (f64::INFINITY, 0.0_f64);
    for i in 1..20000 {
        let d = std::f64::consts::PI / 3.0 * i as f64 / 20000.0;
        let e = (ratio(d) - observed).abs();
        if e < best.0 { best = (e, d); }
    }
    println!("  delta needed for the observed ratio = {:.4} rad (ratio {:.2})", best.1, ratio(best.1));
}
