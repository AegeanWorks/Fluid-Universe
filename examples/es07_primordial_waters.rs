//! ES-07 Primordial waters: Cahn-Hilliard domain growth and its null control.
//!
//! Runs the conserved phase-separation model from src/esoteric/primordial_waters
//! and reports the domain scale L(t) and the fitted growth exponent. The known
//! asymptotics is L ~ t^(1/3). The null control is linear diffusion from the
//! same initial condition: if it showed the same domains, the experiment would
//! be inconclusive (programme section 5).

use fluid_universe::esoteric::primordial_waters::Waters;

fn fit_exponent(ts: &[f64], ls: &[f64], t_min: f64) -> f64 {
    let (mut sx, mut sy, mut sxx, mut sxy, mut m) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for (t, l) in ts.iter().zip(ls.iter()) {
        // Skip the t = 0 point (ln 0) and the initial transient; the
        // Lifshitz-Slyozov window is the coarsening regime.
        if *t < t_min || *l <= 0.0 || !l.is_finite() {
            continue;
        }
        let x = t.ln();
        let y = l.ln();
        sx += x;
        sy += y;
        sxx += x * x;
        sxy += x * y;
        m += 1.0;
    }
    (m * sxy - sx * sy) / (m * sxx - sx * sx)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let total: usize = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(6000);
    let n: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(128);
    let length: f64 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(100.0);
    let kappa: f64 = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(1.0);
    let dt = 0.05;
    let sample = (total / 60).max(50);

    let mut w = Waters::new(n, length, 0.05, 0.2, 20261209);
    let m0 = w.mass();
    let e0 = w.free_energy(kappa);
    let mut ts = Vec::new();
    let mut ls = Vec::new();
    println!("# ES-07 primordial waters (Cahn-Hilliard) N={n} L={length} dt={dt} kappa={kappa}");
    for step in 0..=total {
        if step % sample == 0 {
            let t = step as f64 * dt;
            let l = w.domain_size();
            ts.push(t);
            ls.push(l);
            println!(
                "step={step} t={t:.1} L={l:.4} mass={:.10} energy={:.6}",
                w.mass(),
                w.free_energy(kappa)
            );
        }
        if step < total {
            w.step(dt, kappa, true);
        }
    }
    let p = fit_exponent(&ts, &ls, 25.0);
    let t_final = total as f64 * dt;
    let p_late = fit_exponent(&ts, &ls, t_final / 5.0);
    println!(
        "chi2_kind=domain_growth exponent={p:.4} exponent_late={p_late:.4} t_final={t_final:.1} L_final={:.4} mass_drift={:.3e} energy_change={:.3e}",
        w.domain_size(),
        (w.mass() - m0).abs(),
        (w.free_energy(kappa) - e0).abs()
    );

    // Null control: linear diffusion from the same seed.
    let mut null = Waters::new(n, length, 0.05, 0.2, 20261209);
    for _ in 0..total {
        null.step(dt, kappa, false);
    }
    let var_null = null
        .phi
        .iter()
        .map(|v| (v - null.mass()).powi(2))
        .sum::<f64>()
        / null.phi.len() as f64;
    let var_domains = w
        .phi
        .iter()
        .map(|v| (v - w.mass()).powi(2))
        .sum::<f64>()
        / w.phi.len() as f64;
    println!(
        "null_variance={var_null:.3e} domains_variance={var_domains:.3e} null_suppressed={}",
        var_null < 0.1 * var_domains
    );
}