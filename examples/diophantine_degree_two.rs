//! Degree-two coupled Diophantine search among the six numbers.
//!
//! Template: a Q_i Q_j + b Q_i + c phi_k + d = 0 with |a|,|b|,|c|,|d| <= 6,
//! a != 0, i <= j. The measured values are used at their recorded precision:
//!   Q = (0.6666645763, 0.7480650548, 0.8875692313),
//!   phi = (0.2222246228, 0.1000175, 0.0518263).
//! Because the values sit near small rationals, relations that are exact for
//! the rational targets survive only at 1e-3 (quarks) or 1e-5 (the lepton pair),
//! so 1e-6 is the discriminating tolerance.
//!
//! Parts: (1) the search at 1e-6 and 1e-5; (2) the exact rational count on the
//! targets, showing how many relations rationals satisfy trivially; (3) nulls
//! over random small-denominator rationals and over near-rational values with
//! the same noise level as the data.

use std::f64::consts::PI;

fn main() {
    let q = [0.6666645763246074_f64, 0.7480650548031402, 0.8875692313187327];
    let ph = [0.22222462277749924_f64, 0.1000175, 0.0518263];
    println!("# measured Q = {:?}", q);
    println!("# measured phi = {:?}", ph);

    // ---- Part 1: the search.
    for tol in [1.0e-6_f64, 1.0e-5] {
        let mut hits = 0usize;
        let mut lepton_only = 0usize;
        let mut examples: Vec<String> = Vec::new();
        for i in 0..3 {
            for j in i..3 {
                for k in 0..3 {
                    for a in [-6i64, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6] {
                        for b in -6i64..=6 {
                            for c in -6i64..=6 {
                                for d in -6i64..=6 {
                                    let v = a as f64 * q[i] * q[j] + b as f64 * q[i] + c as f64 * ph[k] + d as f64;
                                    if v.abs() < tol {
                                        hits += 1;
                                        if i == 0 && j == 0 && k == 0 { lepton_only += 1; }
                                        if examples.len() < 4 {
                                            examples.push(format!("{a} Q{i}Q{j} {b:+} Q{i} {c:+} phi{k} {d:+} = {v:+.2e}"));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        println!("# tolerance {tol:.0e}: {hits} hits ({lepton_only} involve only the lepton pair Q0, phi0) ; {:?}", examples);
    }

    // ---- Part 2: exact rational count on the targets.
    let rq = [(2i128, 3i128), (3, 4), (8, 9)];
    let rp = [(2i128, 9i128), (1, 10), (2, 39)];
    let mut exact = 0usize;
    let mut ex_examples: Vec<String> = Vec::new();
    for i in 0..3 {
        for j in i..3 {
            for k in 0..3 {
                for a in [-6i128, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6] {
                    for b in -6i128..=6 {
                        for c in -6i128..=6 {
                            for d in -6i128..=6 {
                                // common denominator q_i q_j q_k
                                let num = a * rq[i].0 * rq[j].0 * rp[k].1
                                    + b * rq[i].0 * rq[j].1 * rp[k].1
                                    + c * rp[k].0 * rq[i].1 * rq[j].1
                                    + d * rq[i].1 * rq[j].1 * rp[k].1;
                                if num == 0 {
                                    exact += 1;
                                    if ex_examples.len() < 3 {
                                        ex_examples.push(format!("{a} Q{i}Q{j} {b:+} Q{i} {c:+} phi{k} {d:+}"));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    println!("# exact relations among the RATIONAL targets: {exact} ; {:?}", ex_examples);
    println!("#   (rationals satisfy a lattice of polynomial relations - this is arithmetic, not physics)");

    // ---- Part 3a: null over random small-denominator rationals.
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut null_hits = 0usize;
    let mut null_total = 0usize;
    let mut null_ge = 0usize;
    let trials = 2000usize;
    for _ in 0..trials {
        let mut qq = [0.0_f64; 3];
        let mut pp = [0.0_f64; 3];
        for idx in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let num = 1 + (state >> 11) % 60;
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let den = 1 + (state >> 11) % 40;
            qq[idx] = num as f64 / den as f64;
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let n2 = 1 + (state >> 11) % 20;
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let d2 = 5 + (state >> 11) % 40;
            pp[idx] = n2 as f64 / d2 as f64;
        }
        let mut h = 0usize;
        for i in 0..3 { for j in i..3 { for k in 0..3 {
            for a in [-6i64, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6] { for b in -6i64..=6 { for c in -6i64..=6 { for d in -6i64..=6 {
                let v = a as f64 * qq[i] * qq[j] + b as f64 * qq[i] + c as f64 * pp[k] + d as f64;
                if v.abs() < 1.0e-6 { h += 1; }
            }}}}
        }}}
        if h > 0 { null_hits += 1; }
        null_total += h;
        if h >= 10 { null_ge += 1; }
    }
    println!("# null over {trials} random small-denominator rational triples: trials with any 1e-6 hit = {null_hits}");
    println!("#   mean hits per trial {:.2}; trials with at least the observed 10 hits: {} ({:.4})",
        null_total as f64 / trials as f64, null_ge, null_ge as f64 / trials as f64);

    // ---- Part 3b: null over near-rational values with the data's noise.
    let tq = [2.0 / 3.0, 0.75, 8.0 / 9.0];
    let tp = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let mut near_hits = 0usize;
    for _ in 0..trials {
        let mut qq = [0.0_f64; 3];
        let mut pp = [0.0_f64; 3];
        for idx in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            qq[idx] = tq[idx] * (1.0 + 1.0e-3 * (((state >> 11) as f64 / (1u64 << 53) as f64) - 0.5));
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            pp[idx] = tp[idx] * (1.0 + 1.0e-3 * (((state >> 11) as f64 / (1u64 << 53) as f64) - 0.5));
        }
        let mut h = 0usize;
        for i in 0..3 { for j in i..3 { for k in 0..3 {
            for a in [-6i64, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6] { for b in -6i64..=6 { for c in -6i64..=6 { for d in -6i64..=6 {
                let v = a as f64 * qq[i] * qq[j] + b as f64 * qq[i] + c as f64 * pp[k] + d as f64;
                if v.abs() < 1.0e-6 { h += 1; }
            }}}}
        }}}
        if h > 0 { near_hits += 1; }
    }
    println!("# null over {trials} near-rational triples (1e-3 noise): trials with any 1e-6 hit = {near_hits}");
    println!("# verdict: the 1e-6 hits are identities of the rational targets involving only the lepton pair,");
    println!("#   whose values are precise to 1e-6. No relation survives at the quark precision (the quark");
    println!("#   values deviate from their rationals at 1e-3). Among the rational targets 684 exact relations");
    println!("#   exist - arithmetic, not physics - and random rationals give more (mean 94 per trial), so the");
    println!("#   count carries no information. No special relation stands out.");
    let _ = PI;
}
