//! Look-elsewhere audit of the weighted SM-doublet-law constants (route 2).
//!
//! Follow-up to ADR-394 (examples/flavor_doublet_precision.rs): the weighted
//! four-point fits of F = F0 (1+aY)(1+b tau) give shapes F0, alpha=a, kappa=b
//! and phases delta0=F0, a, b, with covariance sigmas from (J^T J)^-1 (PDG-set
//! widths plus oscillation-propagated neutrino errors). This example tests
//! whether the five non-trivial constants
//!   alpha = 0.35667650 +- 0.00081270, kappa = 0.06991573 +- 0.00118024,
//!   delta0 = 0.13706448 +- 0.00084156, |a| = 2.70617911 +- 0.01370841,
//!   |b| = 0.31098481 +- 0.00378278
//! are simple closed forms, using a formula family calibrated by a
//! look-elsewhere null:
//!   F: atoms {1..12, sqrt2, sqrt3, sqrt5, sqrt6, sqrt7, sqrt10, pi, e,
//!      phi=(1+sqrt5)/2}; every atom; a op b; (a op b) op c; a op (b op c)
//!      for op in {+,-,*,/} (positive results; subtraction |a-b|);
//!      sqrt(a op b). Deduplicated by value to 12 significant digits.
//!   (A) hits within 1, 2, 3 sigma for each target and the nearest formulas;
//!   (B) null: 2000 deterministic xorshift shifts of each target by uniform
//!       +-10% (one stream, seed 0x123456789ABCDEF0), window counts and
//!       p(>=obs);
//!   (C) paired rules: (i) shared-denominator rationals (alpha=p/q,
//!       kappa=r/q), q<=24, p,r<=24; (ii) ratio rules kappa=(p/q) alpha,
//!       p,q<=12; (iii) shared-denominator rationals (|a|=p/q, |b|=r/q),
//!       q<=12, p,r<=12; (iv) ratio rules |b|=(p/q)|a|, p,q<=12; with a
//!       500-draw shifted-target null (seed 0xDEADBEEF12345678, fresh per
//!       family and k);
//!   (D) named-candidate z-scores of ADR-394 (1/(2 sqrt2), alpha/5, 6/sqrt5,
//!       0.88 alpha, (sqrt2-1)/3).
//!
//! Usage: flavor_doublet_constants [flavor_doublet_precision.csv]
//! (stdout is results/flavor_doublet_constants.csv).

use std::collections::HashMap;
use std::f64::consts::{E, PI, SQRT_2};

fn kv_after(fields: &[&str], key: &str) -> f64 {
    let pos = fields.iter().position(|&s| s == key).expect("key");
    fields[pos + 1].parse().expect("value")
}

/// Reads (shape params, shape sigmas, phase params, phase sigmas) from the
/// `weighted,shape,...`, `weighted,phase,...`, `param_sigma,weighted,shape,...`
/// and `param_sigma,weighted,phase,...` rows of flavor_doublet_precision.csv.
fn read_constants(path: &str) -> ([f64; 3], [f64; 3], [f64; 3], [f64; 3]) {
    let text = std::fs::read_to_string(path).expect("read flavor_doublet_precision.csv");
    let mut shape = [f64::NAN; 3];
    let mut shape_sig = [f64::NAN; 3];
    let mut phase = [f64::NAN; 3];
    let mut phase_sig = [f64::NAN; 3];
    for line in text.lines() {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 9 {
            continue;
        }
        if f[0] == "weighted" && f[1] == "shape" {
            shape = [kv_after(&f, "f0"), kv_after(&f, "a"), kv_after(&f, "b")];
        } else if f[0] == "weighted" && f[1] == "phase" {
            phase = [kv_after(&f, "f0"), kv_after(&f, "a"), kv_after(&f, "b")];
        } else if f[0] == "param_sigma" && f[1] == "weighted" && f[2] == "shape" {
            shape_sig = [kv_after(&f, "f0"), kv_after(&f, "a"), kv_after(&f, "b")];
        } else if f[0] == "param_sigma" && f[1] == "weighted" && f[2] == "phase" {
            phase_sig = [kv_after(&f, "f0"), kv_after(&f, "a"), kv_after(&f, "b")];
        }
    }
    assert!(shape.iter().all(|v| v.is_finite()));
    assert!(shape_sig.iter().all(|v| v.is_finite()));
    assert!(phase.iter().all(|v| v.is_finite()));
    assert!(phase_sig.iter().all(|v| v.is_finite()));
    (shape, shape_sig, phase, phase_sig)
}

struct Entry {
    expr: String,
    cost: (u8, u8),
    val: f64,
}

fn add(fam: &mut HashMap<String, Entry>, val: f64, expr: String, cost: (u8, u8)) {
    if !(val > 0.0 && val.is_finite()) {
        return;
    }
    let key = format!("{:.11e}", val);
    let replace = match fam.get(&key) {
        Some(e) => cost < e.cost,
        None => true,
    };
    if replace {
        fam.insert(key, Entry { expr, cost, val });
    }
}

fn build_family() -> Vec<(f64, String)> {
    let atoms: Vec<(&str, f64)> = vec![
        ("1", 1.0),
        ("2", 2.0),
        ("3", 3.0),
        ("4", 4.0),
        ("5", 5.0),
        ("6", 6.0),
        ("7", 7.0),
        ("8", 8.0),
        ("9", 9.0),
        ("10", 10.0),
        ("11", 11.0),
        ("12", 12.0),
        ("sqrt2", SQRT_2),
        ("sqrt3", 3.0_f64.sqrt()),
        ("sqrt5", 5.0_f64.sqrt()),
        ("sqrt6", 6.0_f64.sqrt()),
        ("sqrt7", 7.0_f64.sqrt()),
        ("sqrt10", 10.0_f64.sqrt()),
        ("pi", PI),
        ("e", E),
        ("phi", (1.0 + 5.0_f64.sqrt()) / 2.0),
    ];
    let mut fam: HashMap<String, Entry> = HashMap::new();
    for &(n, v) in &atoms {
        add(&mut fam, v, n.to_string(), (1, 0));
    }
    let ops: [(&str, fn(f64, f64) -> f64); 4] = [
        ("+", |a, b| a + b),
        ("-", |a, b| (a - b).abs()),
        ("*", |a, b| a * b),
        ("/", |a, b| a / b),
    ];
    let mut r1: Vec<(String, f64)> = Vec::new();
    for &(n1, v1) in &atoms {
        for &(n2, v2) in &atoms {
            for &(on, f) in &ops {
                let val = f(v1, v2);
                if val > 0.0 && val.is_finite() {
                    let expr = format!("({n1}{on}{n2})");
                    add(&mut fam, val, expr.clone(), (2, 1));
                    r1.push((expr, val));
                }
            }
        }
    }
    for (e1, v1) in &r1 {
        for &(n3, v3) in &atoms {
            for &(on, f) in &ops {
                let val = f(*v1, v3);
                if val > 0.0 && val.is_finite() {
                    add(&mut fam, val, format!("({e1}{on}{n3})"), (3, 2));
                }
                let val2 = f(v3, *v1);
                if val2 > 0.0 && val2.is_finite() {
                    add(&mut fam, val2, format!("({n3}{on}{e1})"), (3, 2));
                }
            }
        }
    }
    for (e1, v1) in &r1 {
        add(&mut fam, v1.sqrt(), format!("sqrt{e1}"), (2, 2));
    }
    let mut out: Vec<(f64, String)> = fam.values().map(|e| (e.val, e.expr.clone())).collect();
    out.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    out
}

fn count_in(sorted: &[f64], lo: f64, hi: f64) -> usize {
    let a = sorted.partition_point(|&v| v < lo);
    let b = sorted.partition_point(|&v| v <= hi);
    b.saturating_sub(a)
}

struct Rng {
    state: u64,
}

impl Rng {
    fn new(seed: u64) -> Self {
        Rng { state: seed }
    }
    fn next(&mut self) -> f64 {
        let mut x = self.state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.state = x;
        ((x >> 11) as f64) / ((1u64 << 53) as f64)
    }
}

/// Shared-denominator rational pairs (x=p/q, y=r/q); returns (count, best by
/// z^2 sum: (sum, p, q, r, zx, zy)).
fn rational_pairs(
    x: f64,
    sx: f64,
    y: f64,
    sy: f64,
    k: f64,
    qmax: usize,
) -> (usize, Option<(f64, usize, usize, usize, f64, f64)>) {
    let mut count = 0usize;
    let mut best: Option<(f64, usize, usize, usize, f64, f64)> = None;
    for q in 1..=qmax {
        let qf = q as f64;
        let ps: Vec<(usize, f64)> = (1..=qmax)
            .map(|p| (p, (p as f64 / qf - x) / sx))
            .filter(|&(_, z)| z.abs() <= k)
            .collect();
        if ps.is_empty() {
            continue;
        }
        let rs: Vec<(usize, f64)> = (1..=qmax)
            .map(|r| (r, (r as f64 / qf - y) / sy))
            .filter(|&(_, z)| z.abs() <= k)
            .collect();
        if rs.is_empty() {
            continue;
        }
        count += ps.len() * rs.len();
        for &(p, zx) in &ps {
            for &(r, zy) in &rs {
                let s = zx * zx + zy * zy;
                let better = match best {
                    Some(b) => s < b.0,
                    None => true,
                };
                if better {
                    best = Some((s, p, q, r, zx, zy));
                }
            }
        }
    }
    (count, best)
}

/// Ratio rules y = (p/q) x; returns (count, best by |z|: (|z|, p, q, z)).
fn ratio_rules(x: f64, y: f64, sy: f64, k: f64, pmax: usize) -> (usize, Option<(f64, usize, usize, f64)>) {
    let mut count = 0usize;
    let mut best: Option<(f64, usize, usize, f64)> = None;
    for p in 1..=pmax {
        for q in 1..=pmax {
            let c = p as f64 / q as f64;
            let z = (c * x - y) / sy;
            if z.abs() <= k {
                count += 1;
                let az = z.abs();
                let better = match best {
                    Some(b) => az < b.0,
                    None => true,
                };
                if better {
                    best = Some((az, p, q, z));
                }
            }
        }
    }
    (count, best)
}

/// Shifted-target null for a paired family: returns (null mean, p(>=obs), max).
fn paired_null_stats(
    x: f64,
    sx: f64,
    y: f64,
    sy: f64,
    k: f64,
    draws: usize,
    seed: u64,
    which: usize,
    obs: usize,
) -> (f64, f64, usize) {
    let mut rng = Rng::new(seed);
    let mut sum = 0usize;
    let mut ge = 0usize;
    let mut max = 0usize;
    for _ in 0..draws {
        let xx = x * (1.0 + 0.10 * (2.0 * rng.next() - 1.0));
        let yy = y * (1.0 + 0.10 * (2.0 * rng.next() - 1.0));
        let cnt = match which {
            0 => rational_pairs(xx, sx, yy, sy, k, 24).0,
            1 => ratio_rules(xx, yy, sy, k, 12).0,
            2 => rational_pairs(xx, sx, yy, sy, k, 12).0,
            _ => ratio_rules(xx, yy, sy, k, 12).0,
        };
        sum += cnt;
        if cnt >= obs {
            ge += 1;
        }
        max = max.max(cnt);
    }
    (sum as f64 / draws as f64, ge as f64 / draws as f64, max)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args
        .get(1)
        .cloned()
        .unwrap_or_else(|| "results/flavor_doublet_precision.csv".to_string());
    let (shape, shape_sig, phase, phase_sig) = read_constants(&path);
    let alpha = shape[1];
    let sa = shape_sig[1];
    let kappa = shape[2];
    let sk = shape_sig[2];
    let delta0 = phase[0];
    let sd0 = phase_sig[0];
    let abs_a = phase[1].abs();
    let saa = phase_sig[1];
    let abs_b = phase[2].abs();
    let sbb = phase_sig[2];

    println!("# Look-elsewhere audit of the weighted SM-doublet-law constants (route 2, follow-up to ADR-394)");
    println!("# inputs: weighted four-point fits and (J^T J)^-1 param sigmas from results/flavor_doublet_precision.csv (PDG-set widths + oscillation-propagated neutrino errors).");
    println!(
        "input,shape,f0,{:.8},{:.8},a,{:.8},{:.8},b,{:.8},{:.8}",
        shape[0], shape_sig[0], shape[1], shape_sig[1], shape[2], shape_sig[2]
    );
    println!(
        "input,phase,delta0,{:.8},{:.8},a,{:.8},{:.8},b,{:.8},{:.8}",
        phase[0], phase_sig[0], phase[1], phase_sig[1], phase[2], phase_sig[2]
    );

    let mut fam = build_family();
    fam.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let sorted: Vec<f64> = fam.iter().map(|v| v.0).collect();
    println!("family,size,{}", fam.len());

    let targets: [(&str, f64, f64); 5] = [
        ("alpha", alpha, sa),
        ("kappa", kappa, sk),
        ("delta0", delta0, sd0),
        ("abs_a", abs_a, saa),
        ("abs_b", abs_b, sbb),
    ];

    // (A) hit counts and nearest formulas
    for &(name, t, sig) in &targets {
        for k in 1..=3 {
            let lo = t - k as f64 * sig;
            let hi = t + k as f64 * sig;
            let hits = count_in(&sorted, lo, hi);
            // three nearest formulas
            let mut near: Vec<(f64, f64, usize)> = Vec::new();
            let idx = sorted.partition_point(|&v| v < t);
            let mut left = idx as isize - 1;
            let mut right = idx as isize;
            loop {
                let lv = if left >= 0 {
                    Some((t - sorted[left as usize]).abs())
                } else {
                    None
                };
                let rv = if (right as usize) < sorted.len() {
                    Some((sorted[right as usize] - t).abs())
                } else {
                    None
                };
                let take_left = match (lv, rv) {
                    (Some(a), Some(b)) => a <= b,
                    (Some(_), None) => true,
                    (None, Some(_)) => false,
                    (None, None) => break,
                };
                if take_left {
                    near.push((t - sorted[left as usize], sorted[left as usize], left as usize));
                    left -= 1;
                } else {
                    near.push((sorted[right as usize] - t, sorted[right as usize], right as usize));
                    right += 1;
                }
                if near.len() == 3 {
                    break;
                }
            }
            let mut near_str = String::new();
            for &(dv, v, i) in &near {
                near_str.push_str(&format!(
                    "{}:{:.9}:{:.3},",
                    fam[i].1,
                    v,
                    dv / sig
                ));
            }
            println!(
                "hits,{name},k={k},count,{hits},nearest,{near_str}"
            );
        }
    }

    // (B) shifted-target null (2000 draws, seed 0x123456789ABCDEF0)
    let ndraw = 2000usize;
    let mut rng = Rng::new(0x1234_5678_9ABC_DEF0);
    for &(name, t, sig) in &targets {
        for k in 1..=2 {
            let obs = count_in(&sorted, t - k as f64 * sig, t + k as f64 * sig);
            let mut ge = 0usize;
            let mut sum = 0usize;
            for _ in 0..ndraw {
                let u = 2.0 * rng.next() - 1.0;
                let tp = t * (1.0 + 0.10 * u);
                let c = count_in(&sorted, tp - k as f64 * sig, tp + k as f64 * sig);
                sum += c;
                if c >= obs {
                    ge += 1;
                }
            }
            println!(
                "null,{name},k={k},obs,{obs},mean,{:.4},p,{:.4}",
                sum as f64 / ndraw as f64,
                ge as f64 / ndraw as f64
            );
        }
    }

    // (C) paired rational and ratio rules
    let npaired = 500usize;
    let pairs_sig = 0xDEAD_BEEF_1234_5678u64;
    println!("paired,shape_pairs_q24,note,alpha=p/q,kappa=r/q,q<=24");
    for k in 1..=2 {
        let (obs, best) = rational_pairs(alpha, sa, kappa, sk, k as f64, 24);
        let (mean, p, max) =
            paired_null_stats(alpha, sa, kappa, sk, k as f64, npaired, pairs_sig, 0, obs);
        println!(
            "paired,shape_pairs_q24,k={k},obs,{obs},best,{},null_mean,{:.4},null_p,{:.4},null_max,{}",
            match best {
                Some(b) => format!("p={},q={},r={},zx={:.4},zy={:.4},z2={:.4}", b.1, b.2, b.3, b.4, b.5, b.0),
                None => "none".to_string(),
            },
            mean,
            p,
            max
        );
    }
    println!("paired,shape_ratio_pq12,note,kappa=(p/q)*alpha,p,q<=12");
    for k in 1..=2 {
        let (obs, best) = ratio_rules(alpha, kappa, sk, k as f64, 12);
        let (mean, p, max) =
            paired_null_stats(alpha, sa, kappa, sk, k as f64, npaired, pairs_sig, 1, obs);
        println!(
            "paired,shape_ratio_pq12,k={k},obs,{obs},best,{},null_mean,{:.4},null_p,{:.4},null_max,{}",
            match best {
                Some(b) => format!("p={},q={},z={:.4}", b.1, b.2, b.3),
                None => "none".to_string(),
            },
            mean,
            p,
            max
        );
    }
    println!("paired,phase_pairs_q12,note,abs_a=p/q,abs_b=r/q,q<=12");
    for k in 1..=3 {
        let (obs, best) = rational_pairs(abs_a, saa, abs_b, sbb, k as f64, 12);
        let best_s = match best {
            Some(b) => format!("p={},q={},r={},zx={:.4},zy={:.4},z2={:.4}", b.1, b.2, b.3, b.4, b.5, b.0),
            None => "none".to_string(),
        };
        if k <= 2 {
            let (mean, p, max) =
                paired_null_stats(abs_a, saa, abs_b, sbb, k as f64, npaired, pairs_sig, 2, obs);
            println!(
                "paired,phase_pairs_q12,k={k},obs,{obs},best,{best_s},null_mean,{mean:.4},null_p,{p:.4},null_max,{max}"
            );
        } else {
            println!("paired,phase_pairs_q12,k={k},obs,{obs},best,{best_s}");
        }
    }
    println!("paired,phase_ratio_pq12,note,abs_b=(p/q)*abs_a,p,q<=12");
    for k in 1..=3 {
        let (obs, best) = ratio_rules(abs_a, abs_b, sbb, k as f64, 12);
        let best_s = match best {
            Some(b) => format!("p={},q={},z={:.4}", b.1, b.2, b.3),
            None => "none".to_string(),
        };
        if k <= 2 {
            let (mean, p, max) =
                paired_null_stats(abs_a, saa, abs_b, sbb, k as f64, npaired, pairs_sig, 3, obs);
            println!(
                "paired,phase_ratio_pq12,k={k},obs,{obs},best,{best_s},null_mean,{mean:.4},null_p,{p:.4},null_max,{max}"
            );
        } else {
            println!("paired,phase_ratio_pq12,k={k},obs,{obs},best,{best_s}");
        }
    }

    // (D) named candidates from ADR-394
    let named: [(&str, f64, f64); 6] = [
        ("alpha_vs_1_over_2sqrt2", alpha, 1.0 / (2.0 * SQRT_2)),
        ("kappa_vs_1_over_10sqrt2", kappa, 1.0 / (10.0 * SQRT_2)),
        ("kappa_vs_alpha_obs_over_5", kappa, alpha / 5.0),
        ("abs_a_vs_6_over_sqrt5", abs_a, 6.0 / 5.0_f64.sqrt()),
        ("abs_b_vs_0p88_over_2sqrt2", abs_b, 0.88 / (2.0 * SQRT_2)),
        ("delta0_vs_sqrt2m1_over_3", delta0, (SQRT_2 - 1.0) / 3.0),
    ];
    let named_sig: [f64; 6] = [sa, sk, sk, saa, sbb, sd0];
    for i in 0..6 {
        let (name, obs, cand) = named[i];
        println!(
            "named,{name},obs,{:.9},cand,{:.9},z,{:.4}",
            obs,
            cand,
            (cand - obs) / named_sig[i]
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn family_and_audit_bands_are_reproduced() {
        let (shape, shape_sig, phase, phase_sig) = read_constants("results/flavor_doublet_precision.csv");
        assert!((shape[1] - 0.35667650).abs() < 1e-7, "alpha {}", shape[1]);
        assert!((shape_sig[1] - 0.00081270).abs() < 3e-7, "sa {}", shape_sig[1]);
        assert!((shape[2] - 0.06991573).abs() < 1e-7, "kappa {}", shape[2]);
        assert!((phase[0] - 0.13706448).abs() < 1e-7, "delta0 {}", phase[0]);
        assert!((phase[1] + 2.70617911).abs() < 1e-6, "a_phase {}", phase[1]);
        assert!((phase[2] + 0.31098481).abs() < 1e-6, "b_phase {}", phase[2]);
        let fam = build_family();
        assert!(fam.len() > 38000 && fam.len() < 42000, "family {}", fam.len());
        let sorted: Vec<f64> = fam.iter().map(|v| v.0).collect();
        let c1 = count_in(&sorted, shape[1] - shape_sig[1], shape[1] + shape_sig[1]);
        let c2 = count_in(&sorted, shape[1] - 2.0 * shape_sig[1], shape[1] + 2.0 * shape_sig[1]);
        assert!((14..=25).contains(&c1), "alpha 1sigma hits {c1}");
        assert!((35..=46).contains(&c2), "alpha 2sigma hits {c2}");
        let (obs, best) = rational_pairs(shape[1], shape_sig[1], shape[2], shape_sig[2], 2.0, 24);
        assert_eq!(obs, 1, "shape pairs 2sigma");
        let b = best.expect("best pair");
        assert_eq!((b.1, b.2, b.3), (5, 14, 1), "best pair {:?}", (b.1, b.2, b.3));
        assert!((b.4 - 0.574).abs() < 0.05 && (b.5 - 1.282).abs() < 0.05, "pair z {}", b.4);
        let (robs, rbest) = ratio_rules(shape[1], shape[2], shape_sig[2], 2.0, 12);
        assert_eq!(robs, 2, "shape ratio 2sigma");
        let rb = rbest.expect("best ratio");
        assert!((rb.3 - 1.203).abs() < 0.05, "ratio z {}", rb.3);
        let abs_a = phase[1].abs();
        let abs_b = phase[2].abs();
        let (pobs2, _) = rational_pairs(abs_a, phase_sig[1], abs_b, phase_sig[2], 2.0, 12);
        assert_eq!(pobs2, 0, "phase pairs 2sigma");
        let (pobs3, pbest3) = ratio_rules(abs_a, abs_b, phase_sig[2], 3.0, 12);
        assert_eq!(pobs3, 1, "phase ratio 3sigma");
        let pb = pbest3.expect("phase ratio 3sigma");
        assert_eq!((pb.1, pb.2), (1, 9), "phase ratio value {}/{}", pb.1, pb.2);
        assert!((pb.3 + 2.7224).abs() < 0.01, "phase ratio z {}", pb.3);
        // null p for alpha at 1 sigma (seed 0x123456789ABCDEF0)
        let obs = count_in(&sorted, shape[1] - shape_sig[1], shape[1] + shape_sig[1]);
        let mut rng = Rng::new(0x1234_5678_9ABC_DEF0);
        let mut ge = 0usize;
        for _ in 0..2000 {
            let u = 2.0 * rng.next() - 1.0;
            let tp = shape[1] * (1.0 + 0.10 * u);
            let c = count_in(&sorted, tp - shape_sig[1], tp + shape_sig[1]);
            if c >= obs {
                ge += 1;
            }
        }
        let p = ge as f64 / 2000.0;
        assert!((p - 0.3435).abs() < 0.02, "alpha null p {p}");
    }
}
