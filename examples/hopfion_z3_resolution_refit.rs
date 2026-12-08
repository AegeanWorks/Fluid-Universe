//! Four-point refit of the claim-15 Z3 resolution law at t = 1.5.
//!
//! The three-point fit (N = 64/96/128) gave Z3 ~ N^-2.845 with R^2 = 0.9996 and
//! extrapolated Z3(256) = 0.0103. A power law through three points can be an
//! accident, so a fourth point was run: N = 144, ten 300-step chunks
//! (t = 0.15 per chunk, 1.50 total) from the analytic field, mu = 20, L = 10,
//! dt = 5e-4, seed 20261026, native spectral Hopf charge
//! (examples/hopfion_n144_rerun.rs, two identical chains; the N = 160 attempt
//! was measured at 1275 s for a 500-step chunk, over the 900 s cap, and is the
//! documented fallback).
//!
//! Recorded Z3 at t = 1.5:
//!   N = 64   0.5282258210976286   results/hopfion3d_convergence.json (low.final)
//!   N = 96   0.1720714887132303   results/hopfion3d_convergence.json (high.final)
//!   N = 128  0.073235123          examples/hopfion_n128_rerun.rs (chain finals)
//!   N = 144  0.051497912          examples/hopfion_n144_rerun.rs (chunk 10, chain A)
//!
//! The chunk rows print `t = chunk * 0.5` because that line was copied from the
//! N = 128 driver (1000 steps per chunk there); at 300 steps the advance is
//! 0.15 per chunk, so chunk 10 is t = 1.5. The labels were corrected after the
//! run; the arithmetic is unchanged and the values are identical across the
//! two chains.

#[derive(Clone, Copy)]
struct Point {
    n: f64,
    z3: f64,
}

fn fit(points: &[Point]) -> (f64, f64, f64) {
    let m = points.len() as f64;
    let xs: Vec<f64> = points.iter().map(|p| p.n.ln()).collect();
    let ys: Vec<f64> = points.iter().map(|p| p.z3.ln()).collect();
    let xbar = xs.iter().sum::<f64>() / m;
    let ybar = ys.iter().sum::<f64>() / m;
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    for i in 0..points.len() {
        sxy += (xs[i] - xbar) * (ys[i] - ybar);
        sxx += (xs[i] - xbar) * (xs[i] - xbar);
    }
    let slope = sxy / sxx;
    let intercept = ybar - slope * xbar;
    let mut ss_res = 0.0;
    let mut ss_tot = 0.0;
    for i in 0..points.len() {
        let pred = intercept + slope * xs[i];
        ss_res += (ys[i] - pred) * (ys[i] - pred);
        ss_tot += (ys[i] - ybar) * (ys[i] - ybar);
    }
    (slope, intercept, 1.0 - ss_res / ss_tot)
}

fn main() {
    let points = [
        Point { n: 64.0, z3: 0.5282258210976286 },
        Point { n: 96.0, z3: 0.1720714887132303 },
        Point { n: 128.0, z3: 0.073235123 },
        Point { n: 144.0, z3: 0.051497912 },
    ];
    let three = &points[..3];
    let (p3, a3, r3) = fit(three);
    let (p4, a4, r4) = fit(&points);
    println!("three_point_p={p3:.4} r2={r3:.6}");
    println!("four_point_p={p4:.4} r2={r4:.6}");
    for w in points.windows(2) {
        let pair = (w[1].z3 / w[0].z3).ln() / (w[1].n / w[0].n).ln();
        println!("pair {:.0}->{:.0} p={pair:.4}", w[0].n, w[1].n);
    }
    let predicted_144 = (a3 + p3 * 144.0_f64.ln()).exp();
    println!(
        "three_point_prediction_Z3_144={predicted_144:.9} observed={:.9} miss_pct={:.2}",
        points[3].z3,
        (points[3].z3 / predicted_144 - 1.0) * 100.0
    );
    for n in [256.0_f64, 512.0] {
        println!(
            "extrapolated_Z3_{n:.0} three_point={:.6} four_point={:.6}",
            (a3 + p3 * n.ln()).exp(),
            (a4 + p4 * n.ln()).exp()
        );
    }
    println!(
        "exponent_trend=({:.4},{:.4},{:.4}) steepening={}",
        (points[1].z3 / points[0].z3).ln() / (points[1].n / points[0].n).ln(),
        (points[2].z3 / points[1].z3).ln() / (points[2].n / points[1].n).ln(),
        (points[3].z3 / points[2].z3).ln() / (points[3].n / points[2].n).ln(),
        {
            let s1 = (points[1].z3 / points[0].z3).ln() / (points[1].n / points[0].n).ln();
            let s3 = (points[3].z3 / points[2].z3).ln() / (points[3].n / points[2].n).ln();
            s3 < s1
        }
    );
}