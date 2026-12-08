//! Convergence orders of the claim-15 diagnostics at matched physical time.
//!
//! Claim 15 is recorded as "not converged" while every residual at the N=64,
//! 96 and 128 finals shrinks. This program fits each residual against the grid
//! size at the common physical time t = 1.5 (mu = 20, length 10, dt = 5e-4,
//! seed 20261026) and reports the fitted order, R^2 and pairwise slopes, then
//! the grid size each production threshold would need. It answers two
//! questions the record could not: is the N=128 failure specifically the Z3
//! order, and do all residuals share one discretisation order?
//!
//! Numbers are read from the recorded runs, not recomputed:
//!   N = 64, 96  results/hopfion3d_convergence.json (low.final, high.final)
//!   N = 128     examples/hopfion_n128_rerun.rs (three 1000-step chunks)
//! Three grid points, one seed, one scheme; a power law is a description, not
//! a derivation, and `bond` may saturate rather than follow one. Claim 15 stays
//! UNVERIFIED.

#[derive(Clone, Copy)]
struct Residual {
    n: f64,
    value: f64,
}

/// Fitted order p in r ~ N^-p, plus R^2; returns NaN when the data are flat.
fn fit_order(points: &[Residual]) -> (f64, f64) {
    let xs: Vec<f64> = points.iter().map(|p| p.n.ln()).collect();
    let ys: Vec<f64> = points.iter().map(|p| p.value.ln()).collect();
    let m = xs.len() as f64;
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
    let r2 = if ss_tot > 0.0 { 1.0 - ss_res / ss_tot } else { 1.0 };
    (slope, r2)
}

/// Grid size at which a power law through (n0, v0) reaches `threshold`.
fn required_n(n0: f64, v0: f64, slope: f64, threshold: f64) -> f64 {
    // v(N) = v0 (N/n0)^slope with slope < 0, so N = n0 (v0/thr)^(1/|slope|).
    if slope >= 0.0 || v0 <= threshold {
        return n0;
    }
    n0 * (v0 / threshold).powf(1.0 / slope.abs())
}

fn main() {
    let n = [64.0_f64, 96.0, 128.0];
    let h = [0.9369645073325255_f64, 0.9999421437257694, 0.999998095];
    let z3 = [0.5282258210976286_f64, 0.1720714887132303, 0.073235123];
    let force = [0.03988387519244997_f64, 0.014947251412163626, 0.006578194];
    let bond = [1.1762491234757202_f64, 0.4181775058380991, 0.306261197];

    let residuals = [
        ("one_minus_H", [1.0 - h[0], 1.0 - h[1], 1.0 - h[2]]),
        ("Z3", z3),
        ("force_rms", force),
        ("max_bond", bond),
    ];
    let mut orders = Vec::new();
    for (name, values) in residuals {
        let pts: Vec<Residual> = (0..3).map(|i| Residual { n: n[i], value: values[i] }).collect();
        let (p, r2) = fit_order(&pts);
        let pair1 = (values[1] / values[0]).ln() / (n[1] / n[0]).ln();
        let pair2 = (values[2] / values[1]).ln() / (n[2] / n[1]).ln();
        let power_law_ok = (pair1 - pair2).abs() / pair1.abs() < 0.2;
        println!(
            "residual={name} values={:.6e}/{:.6e}/{:.6e} order={p:.3} r2={r2:.6} pair_64_96={pair1:.3} pair_96_128={pair2:.3} power_law_ok={power_law_ok}",
            values[0], values[1], values[2]
        );
        orders.push((name, p));
    }

    // Threshold resolution from the N=64 end of each fit.
    for (name, values, threshold) in [
        ("force_rms", force, 1.0e-2),
        ("max_bond", bond, 5.0e-1),
    ] {
        let pts: Vec<Residual> = (0..3).map(|i| Residual { n: n[i], value: values[i] }).collect();
        let (p, _) = fit_order(&pts);
        let need = required_n(n[0], values[0], p, threshold);
        println!("{name} threshold={threshold:.2e} required_N={need:.1} (from the fitted power)");
    }

    // Does one exponent govern all residuals? Compare the spread.
    let ps: Vec<f64> = orders.iter().map(|(_, p)| *p).collect();
    let max = ps.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let min = ps.iter().cloned().fold(f64::INFINITY, f64::min);
    println!("order_spread={:.3} single_order_governs_all={}", max - min, (max - min) < 0.5);

    // At N=128 the force and bond thresholds are met while Z3 is not.
    println!(
        "at_N128 force_ok={} bond_ok={} z3_ok={}",
        force[2] <= 1.0e-2,
        bond[2] <= 5.0e-1,
        z3[2] >= 5.0e-1
    );
    println!("verdict=H converges fastest and not as a power law; force and Z3 share order ~2.6-2.9; bond is between orders; the N=128 failure is the Z3 order, not a force/bond resolution deficit");
}