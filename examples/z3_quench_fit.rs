//! Least-squares asymptote fits to a Z3w time series, so the quoted numbers are
//! reproducible instead of hand-fit.
//!
//! Reads a `results/z3_quench_gauss.csv`-style series (`chunk,t,Z3w,...`) and
//! compares three saturating forms on the same rows:
//!   * single exponential `A - B exp(-t/tau)`;
//!   * stretched exponential `A - B exp(-(t/tau)^beta)`;
//!   * algebraic `A - B / t^p`.
//! The nonlinear parameters are grid-searched and `A`, `B` are solved by linear
//! least squares for each grid point, so no fit depends on an initial guess.
//!
//! Usage: z3_quench_fit <csv> [t_min]
//! Prints one CSV row per model with the shared schema
//! `model,A,B,C,tau1,tau2,beta,p,rms,max_abs,res_last`.

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let path = args
        .get(1)
        .cloned()
        .unwrap_or_else(|| "results/z3_quench_gauss.csv".to_string());
    let t_min: f64 = args.get(2).and_then(|v| v.parse().ok()).unwrap_or(0.0);
    let col: usize = args.get(3).and_then(|v| v.parse().ok()).unwrap_or(2);
    let text = std::fs::read_to_string(&path).expect("read series csv");
    let mut rows: Vec<(f64, f64)> = Vec::new();
    for line in text.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<f64> = line.split(',').filter_map(|s| s.parse().ok()).collect();
        if f.len() > col && !line.starts_with("chunk") && f[1] >= t_min {
            rows.push((f[1], f[col]));
        }
    }
    assert!(rows.len() >= 4, "need at least four rows");

    let solve = |xs: &[f64], ys: &[f64]| -> (f64, f64) {
        // y = A + C x, least squares.
        let n = xs.len() as f64;
        let sx: f64 = xs.iter().sum();
        let sy: f64 = ys.iter().sum();
        let sxx: f64 = xs.iter().map(|x| x * x).sum();
        let sxy: f64 = xs.iter().zip(ys).map(|(x, y)| x * y).sum();
        let det = n * sxx - sx * sx;
        let a = (sxx * sy - sx * sxy) / det;
        let c = (n * sxy - sx * sy) / det;
        (a, c)
    };
    let stats = |pred: &dyn Fn(f64) -> f64| -> (f64, f64, f64) {
        let mut sse = 0.0;
        let mut max_abs: f64 = 0.0;
        let mut last = 0.0;
        for (i, (t, y)) in rows.iter().enumerate() {
            let r = pred(*t) - y;
            sse += r * r;
            max_abs = max_abs.max(r.abs());
            if i + 1 == rows.len() {
                last = r;
            }
        }
        ((sse / rows.len() as f64).sqrt(), max_abs, last)
    };

    let ts: Vec<f64> = rows.iter().map(|r| r.0).collect();
    let ys: Vec<f64> = rows.iter().map(|r| r.1).collect();

    // Single exponential: grid tau, linear in (A, C) with x = exp(-t/tau).
    let mut best = (f64::INFINITY, 0.0, 0.0, 0.0, 0.0, 0.0);
    let mut tau = 1.0;
    while tau <= 40.0 {
        let xs: Vec<f64> = ts.iter().map(|t| (-t / tau).exp()).collect();
        let (a, c) = solve(&xs, &ys);
        let pred = |t: f64| a + c * (-t / tau).exp();
        let (rms, max_abs, last) = stats(&pred);
        if rms < best.0 {
            best = (rms, a, -c, tau, max_abs, last);
        }
        tau += 0.01;
    }
    let (rms, a, b, tau, max_abs, last) = best;
    println!("exp,{:.4},{:.4},,{:.2},,,,{:.4},{:.4},{:.4}", a, b, tau, rms, max_abs, last);

    // Stretched exponential: grid (tau, beta).
    let mut best = (f64::INFINITY, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    let mut tau = 2.0;
    while tau <= 20.0 {
        let mut beta = 0.30;
        while beta <= 1.60 {
            let xs: Vec<f64> = ts.iter().map(|t| (-(t / tau).powf(beta)).exp()).collect();
            let (a, c) = solve(&xs, &ys);
            let pred = |t: f64| a + c * (-(t / tau).powf(beta)).exp();
            let (rms, max_abs, last) = stats(&pred);
            if rms < best.0 {
                best = (rms, a, -c, tau, beta, max_abs, last);
            }
            beta += 0.01;
        }
        tau += 0.05;
    }
    let (rms, a, b, tau, beta, max_abs, last) = best;
    println!("stretched,{:.4},{:.4},,{:.2},,{:.2},,{:.4},{:.4},{:.4}", a, b, tau, beta, rms, max_abs, last);

    // Algebraic: grid p, x = 1/t^p.
    let mut best = (f64::INFINITY, 0.0, 0.0, 0.0, 0.0, 0.0);
    let mut p = 0.10;
    while p <= 2.00 {
        let xs: Vec<f64> = ts.iter().map(|t| 1.0 / t.powf(p)).collect();
        let (a, c) = solve(&xs, &ys);
        let pred = |t: f64| a + c / t.powf(p);
        let (rms, max_abs, last) = stats(&pred);
        if rms < best.0 {
            best = (rms, a, -c, p, max_abs, last);
        }
        p += 0.005;
    }
    let (rms, a, b, p, max_abs, last) = best;
    println!("algebraic,{:.4},{:.4},,,,,{:.3},{:.4},{:.4},{:.4}", a, b, p, rms, max_abs, last);

    // Two exponentials (DH-1): grid (tau_f, tau_s), linear in (A, a, b).
    let mut best = (f64::INFINITY, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    let mut tf = 0.5;
    while tf <= 6.0 {
        let mut ts_slow = 6.0;
        while ts_slow <= 100.0 {
            let (mut a11, mut a12, mut a13) = (0.0, 0.0, 0.0);
            let (mut a22, mut a23, mut a33) = (0.0, 0.0, 0.0);
            let (mut b1, mut b2, mut b3) = (0.0, 0.0, 0.0);
            for (t, y) in ts.iter().zip(&ys) {
                let x1 = (-t / tf).exp();
                let x2 = (-t / ts_slow).exp();
                a11 += 1.0;
                a12 += x1;
                a13 += x2;
                a22 += x1 * x1;
                a23 += x1 * x2;
                a33 += x2 * x2;
                b1 += y;
                b2 += y * x1;
                b3 += y * x2;
            }
            let det = a11 * (a22 * a33 - a23 * a23) - a12 * (a12 * a33 - a23 * a13)
                + a13 * (a12 * a23 - a22 * a13);
            if det.abs() > 1e-12 {
                let a = (b1 * (a22 * a33 - a23 * a23) - a12 * (b2 * a33 - a23 * b3)
                    + a13 * (b2 * a23 - a22 * b3)) / det;
                let c1 = (a11 * (b2 * a33 - a23 * b3) - b1 * (a12 * a33 - a23 * a13)
                    + a13 * (a12 * b3 - b2 * a13)) / det;
                let c2 = (a11 * (a22 * b3 - b2 * a23) - a12 * (a12 * b3 - b2 * a13)
                    + b1 * (a12 * a23 - a22 * a13)) / det;
                let pred = |t: f64| a + c1 * (-t / tf).exp() + c2 * (-t / ts_slow).exp();
                let (rms, max_abs, last) = stats(&pred);
                if rms < best.0 {
                    best = (rms, a, -c1, -c2, tf, ts_slow, max_abs, last);
                }
            }
            ts_slow += 0.5;
        }
        tf += 0.05;
    }
    let (rms, a, b, c, tf, ts_slow, max_abs, last) = best;
    println!("twoexp,{:.4},{:.4},{:.4},{:.2},{:.2},,,{:.4},{:.4},{:.4}", a, b, c, tf, ts_slow, rms, max_abs, last);
}
