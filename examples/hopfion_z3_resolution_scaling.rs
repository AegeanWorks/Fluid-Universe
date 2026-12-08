//! Resolution scaling of the claim-15 Z3 order parameter.
//!
//! Claim 15's coexistence diagnostic is recorded only qualitatively: "Z3 lags
//! further at higher resolution". The recorded runs share one physical setup
//! (mu = 20, length 10, dt = 5e-4, seed 20261026) and give Z3 at matched
//! physical times, which is enough to test whether the order parameter has a
//! finite continuum limit or scales towards zero. A power law Z3 ~ N^-p is fit
//! by least squares in log space for each physical time, with the pairwise
//! slopes, R^2, the H trend and the Z3 = 0.5 crossing time reported.
//!
//! Limits stated up front: three grid points at t = 1.5 and two at t = 6.0, one
//! seed, one scheme, a fixed box. A power law cannot separate numerical
//! diffusion from a genuine continuum order that grows more slowly; the claim-15
//! verdict stays UNVERIFIED. The numbers are read from the recorded runs, not
//! recomputed here:
//!   t = 1.5  N = 64, 96   results/hopfion3d_convergence.json (low/high final)
//!            N = 128       examples/hopfion_n128_rerun.rs (three 1000-step chunks)
//!   t = 3.0, 4.5, 6.0  N = 96   results/hopfion3d_extension.json (four chunks)
//!            N = 128       examples/hopfion_n128_extension.rs (twelve chunks)

#[derive(Clone, Copy)]
struct Point {
    n: f64,
    t: f64,
    h: f64,
    z3: f64,
}

const POINTS: [Point; 5] = [
    Point { n: 64.0, t: 1.5, h: 0.9369645073325255, z3: 0.5282258210976286 },
    Point { n: 96.0, t: 1.5, h: 0.9999421437257694, z3: 0.1720714887132303 },
    Point { n: 128.0, t: 1.5, h: 0.999998095, z3: 0.073235123 },
    Point { n: 96.0, t: 6.0, h: 0.9726237881979717, z3: 0.5986895803815288 },
    Point { n: 128.0, t: 6.0, h: 0.999931623, z3: 0.284741579 },
];

/// Recorded (t, Z3) series at fixed resolution, for the crossing-time estimate.
const N96_TRACK: [(f64, f64); 4] = [
    (1.5, 0.1720714887132303),
    (3.0, 0.3339424744123914),
    (4.5, 0.4777920101542584),
    (6.0, 0.5986895803815288),
];
const N128_TRACK: [(f64, f64); 2] = [(1.5, 0.073235123), (6.0, 0.284741579)];

/// Least-squares slope of ln(z3) against ln(n), with the intercept and R^2.
fn log_fit(points: &[Point]) -> (f64, f64, f64) {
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
    let slope = if sxx > 0.0 { sxy / sxx } else { f64::NAN };
    let intercept = ybar - slope * xbar;
    let mut ss_res = 0.0;
    let mut ss_tot = 0.0;
    for i in 0..points.len() {
        let pred = intercept + slope * xs[i];
        ss_res += (ys[i] - pred) * (ys[i] - pred);
        ss_tot += (ys[i] - ybar) * (ys[i] - ybar);
    }
    let r2 = if ss_tot > 0.0 { 1.0 - ss_res / ss_tot } else { 1.0 };
    (slope, intercept, r2)
}

/// First linear-in-t crossing of `level` in a recorded (t, Z3) series.
fn crossing_time(track: &[(f64, f64)], level: f64) -> Option<f64> {
    for w in track.windows(2) {
        let (t0, z0) = w[0];
        let (t1, z1) = w[1];
        if z1 != z0 && (z0 - level) * (z1 - level) <= 0.0 {
            return Some(t0 + (level - z0) / (z1 - z0) * (t1 - t0));
        }
    }
    None
}

fn main() {
    for p in &POINTS {
        println!("point n={} t={:.1} H={:.9} Z3={:.9}", p.n, p.t, p.h, p.z3);
    }

    for t in [1.5_f64, 6.0] {
        let owned: Vec<Point> = POINTS.iter().copied().filter(|p| p.t == t).collect();
        let (slope, intercept, r2) = log_fit(&owned);
        println!("t={t:.1} grid_points={} power_law_p={slope:.3} r2={r2:.6}", owned.len());
        for w in owned.windows(2) {
            let pair = (w[1].z3 / w[0].z3).ln() / (w[1].n / w[0].n).ln();
            println!("  pair {:.0}->{:.0} p={pair:.3}", w[0].n, w[1].n);
        }
        for n in [256.0_f64, 512.0] {
            println!("  extrapolated Z3(N={n:.0})={:.6}", (intercept + slope * n.ln()).exp());
        }
    }

    for (label, track) in [("N=96", &N96_TRACK[..]), ("N=128", &N128_TRACK[..])] {
        match crossing_time(track, 0.5) {
            Some(tc) => println!("{label} Z3_crosses_0.5_at_t={tc:.3} (linear between recorded rows)"),
            None => println!("{label} Z3 does not cross 0.5 in the recorded window"),
        }
        let (t0, z0) = track[track.len() - 2];
        let (t1, z1) = track[track.len() - 1];
        println!("{label} last_segment_rate_per_t={:.4}", (z1 - z0) / (t1 - t0));
    }

    let ratio_1p5 = 0.1720714887132303 / 0.073235123;
    let ratio_6p0 = 0.5986895803815288 / 0.284741579;
    println!("z3_ratio_96_over_128 t=1.5 {ratio_1p5:.3} t=6.0 {ratio_6p0:.3}");
    println!("pure_power_ratio(4/3)^2.85 {:.3}", (4.0_f64 / 3.0).powf(2.85));

    let h_1p5: Vec<f64> = POINTS.iter().filter(|p| p.t == 1.5).map(|p| p.h).collect();
    println!("H_increases_with_N_at_t1.5={}", h_1p5.windows(2).all(|w| w[1] > w[0]));

    let (p15, _, r2) = log_fit(&[POINTS[0], POINTS[1], POINTS[2]]);
    println!("continuum_Z3_zero_under_fit={}", p15 < 0.0);
    println!("verdict=Z3_at_fixed_time_scales_as_N^{p15:.2} (r2={r2:.4}); 3 and 2 grid points, one seed; claim 15 stays UNVERIFIED");
}