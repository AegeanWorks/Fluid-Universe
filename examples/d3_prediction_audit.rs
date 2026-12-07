//! Numerological null model for the d=3 framework's claimed predictions.
//!
//! Enumerates simple formulas built from d=3 ingredients (small integers,
//! pi, sqrt2, e, phi, Fibonacci numbers) up to three atoms and counts how
//! many distinct values hit each target at the claimed precision. A match
//! is only evidence if such formulas are rare; this example measures the
//! density instead of asserting significance.

use std::f64::consts::{E, PI};

fn main() {
    let atoms: Vec<(f64, u32)> = {
        let mut a: Vec<(f64, u32)> = (1..=13).map(|n| (n as f64, 1)).collect();
        a.extend([
            (PI, 1),
            (2.0_f64.sqrt(), 1),
            (E, 1),
            ((1.0 + 5.0_f64.sqrt()) / 2.0, 2),
            (2.0 * PI, 2),
            (PI * PI, 2),
            (3.0_f64.sqrt(), 1),
            (5.0_f64.sqrt(), 1),
            (2.0_f64.ln(), 1),
            (21.0, 1), (34.0, 1), (55.0, 1), (89.0, 1), (144.0, 1), (233.0, 1),
        ]);
        a
    };
    let mut values: Vec<(f64, u32)> = atoms.clone();
    // Two- and three-atom combinations with a small operator set.
    let mut add = |v: f64, c: u32, out: &mut Vec<(f64, u32)>| {
        if v.is_finite() && v != 0.0 && v.abs() < 1e7 { out.push((v, c)); }
    };
    let ops: [fn(f64, f64) -> f64; 4] = [
        |a, b| a + b, |a, b| a - b, |a, b| a * b, |a, b| if b != 0.0 { a / b } else { f64::NAN },
    ];
    let mut level2: Vec<(f64, u32)> = Vec::new();
    for (a, ca) in &atoms {
        for (b, cb) in &atoms {
            for op in ops {
                add(op(*a, *b), ca + cb + 1, &mut level2);
            }
            add(a.powf(*b), ca + cb + 1, &mut level2);
        }
        add(a.sqrt(), ca + 2, &mut level2);
        add(a * a, ca + 2, &mut level2);
        add(1.0 / a, ca + 2, &mut level2);
    }
    values.extend(level2.iter().copied());
    let mut level3: Vec<(f64, u32)> = Vec::new();
    for (a, ca) in &level2 {
        for (b, cb) in &atoms {
            for op in ops {
                add(op(*a, *b), ca + cb + 1, &mut level3);
            }
        }
    }
    values.extend(level3.iter().copied());
    // Deduplicate by relative value so the count is distinct formulas.
    values.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    let mut distinct: Vec<(f64, u32)> = Vec::new();
    for (v, c) in values {
        match distinct.last() {
            Some((last, _)) if (v - last).abs() <= 1e-12 * last.abs().max(1.0) => {}
            _ => distinct.push((v, c)),
        }
    }
    println!("distinct_values={}", distinct.len());
    let targets = [
        ("alpha_inv", 137.035999084, 137.04, 3.0e-5),
        ("sin2tw", 0.231453, 3.0 / 13.0, 3.0e-3),
        ("alpha_s", 0.1176, 2.0_f64.sqrt() / 12.0, 3.0e-3),
        ("mp_over_me", 1836.15267343, 6.0 * PI.powi(5), 2.0e-5),
        ("m_higgs_v", 125.25 / 246.22, (2.0 / PI).powf(1.5), 3.0e-4),
        ("m_w", 80.377, 80.31, 1.0e-3),
        ("m_z", 91.1876, 80.31 * (13.0f64 / 10.0).sqrt(), 5.0e-3),
    ];
    for (name, obs, claimed, eps) in targets {
        let mut hits = 0usize;
        let mut simplest = u32::MAX;
        let mut within_half = 0usize;
        for (v, c) in &distinct {
            let rel = (v / obs - 1.0).abs();
            if rel <= eps {
                hits += 1;
                if *c < simplest { simplest = *c; }
            }
            if rel <= 0.5 * eps { within_half += 1; }
        }
        // Null calibration: how many hits would a nearby value get?
        let mut state = 20261208_u64;
        let mut null_total = 0usize;
        let mut null_trials = 0usize;
        for _ in 0..200 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let u = ((state >> 11) as f64 / (1u64 << 53) as f64) - 0.5;
            let shifted = obs * (1.0 + 0.2 * u);
            let mut count = 0usize;
            for (v, _) in &distinct {
                if (v / shifted - 1.0).abs() <= eps { count += 1; }
            }
            null_total += count;
            null_trials += 1;
        }
        let null_mean = null_total as f64 / null_trials as f64;
        println!(
            "target={name} claimed_rel_error={:.2e} eps={eps:.1e} distinct_hits={hits} half_window_hits={within_half} simplest_complexity={simplest} null_mean_hits={null_mean:.2}",
            (claimed / obs - 1.0).abs()
        );
    }
}
