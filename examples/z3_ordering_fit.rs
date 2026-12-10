//! Analysis of the B10 ordering series: exponent drift, peak, and threshold crossings.
//!
//! Reads `results/z3_ordering_n128_series.csv` (chunk,t,E,H,Z3,force_rms,max_bond,
//! min_pre_norm,chunk_drift) and reports the quantities the write-up quotes, so that
//! none of them is hand-computed:
//!
//!   * the local growth exponent `p(t)` over successive unit windows, and its drift;
//!   * the per-chunk increment of `Z3`, its linear fit, and the implied peak;
//!   * the first time each production criterion is met and the first time it fails;
//!   * the horizon of a window in which order and topology coexist.
//!
//! Usage: z3_ordering_fit [path]

use std::fs;

struct Row {
    t: f64,
    h: f64,
    z3: f64,
    bond: f64,
}

fn fit_slope(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let (mut sxy, mut sxx) = (0.0, 0.0);
    for i in 0..xs.len() {
        sxy += (xs[i] - mx) * (ys[i] - my);
        sxx += (xs[i] - mx) * (xs[i] - mx);
    }
    let slope = sxy / sxx;
    (slope, my - slope * mx)
}

fn main() {
    let path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "results/z3_ordering_n128_series.csv".to_string());
    let text = fs::read_to_string(&path).expect("read series csv");
    let mut rows = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("chunk,") {
            continue;
        }
        let f: Vec<f64> = line.split(',').filter_map(|s| s.parse().ok()).collect();
        if f.len() >= 7 {
            rows.push(Row { t: f[1], h: f[3], z3: f[4], bond: f[6] });
        }
    }
    let n = rows.len();
    assert!(n > 4, "need at least five rows, got {n}");
    println!("rows={n}  t={:.1}..{:.1}", rows[0].t, rows[n - 1].t);

    // Local exponent over successive unit (two-chunk) windows.
    let mut wt = Vec::new();
    let mut wp = Vec::new();
    for i in 2..n {
        let (a, b) = (&rows[i - 2], &rows[i]);
        let p = (b.z3 / a.z3).ln() / (b.t / a.t).ln();
        println!("p_window t={:.1}-{:.1}  p={p:.4}", a.t, b.t);
        wt.push((a.t + b.t) / 2.0);
        wp.push(p);
    }
    let (pslope, pints) = fit_slope(&wt, &wp);
    println!("p(t) = {pints:.4} {}{:.4} t  (p reaches zero at t={:.1})", if pslope < 0.0 { "-" } else { "+" }, pslope.abs(), -pints / pslope);

    // Increment fit over the last third of the series, and the implied peak.
    let start = n * 2 / 3;
    let mut it = Vec::new();
    let mut id = Vec::new();
    for i in start..n {
        it.push(rows[i].t);
        id.push(rows[i].z3 - rows[i - 1].z3);
    }
    let (islope, iint) = fit_slope(&it, &id);
    let t_zero = -iint / islope;
    let mut z = rows[n - 1].z3;
    let mut t = rows[n - 1].t;
    let mut k = 0;
    while t < t_zero && k < 400 {
        let inc = iint + islope * t;
        if inc <= 0.0 {
            break;
        }
        z += inc;
        t += 0.5;
        k += 1;
    }
    println!("increment(t) = {iint:.6} {}{:.6} t  -> zero at t={t_zero:.2}", if islope < 0.0 { "-" } else { "+" }, islope.abs());
    println!("Z3 peak ~ {z:.3} at t ~ {t:.1}");

    // Threshold crossings, with linear interpolation.
    let cross = |pick: &dyn Fn(&Row) -> f64, level: f64, rising: bool| -> Option<f64> {
        for i in 1..n {
            let (a, b) = (pick(&rows[i - 1]), pick(&rows[i]));
            let hit = if rising { a < level && b >= level } else { a >= level && b < level };
            if hit {
                let frac = (level - a) / (b - a);
                return Some(rows[i - 1].t + frac * 0.5);
            }
        }
        None
    };
    println!("t(Z3>=0.5)  = {:?}", cross(&|r| r.z3, 0.5, true));
    println!("t(Z3>=0.8)  = {:?}", cross(&|r| r.z3, 0.8, true));
    println!("t(H<0.995)  = {:?}", cross(&|r| r.h, 0.995, false));
    println!("t(bond>0.5) = {:?}", cross(&|r| r.bond, 0.5, true));
    println!("t(bond>1.0) = {:?}", cross(&|r| r.bond, 1.0, true));
}