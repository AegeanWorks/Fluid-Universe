//! DH-3: what does the SM doublet structure actually organize in the sector
//! shapes? Reads the four required circulant shapes from
//! `results/h1_charge_fit.csv` and tests three nested models.
//!
//! The four sectors sit in two SM doublets with a measured "heaviness" sign
//! `tau = +1` for the heavier member (e, u) and `tau = -1` for the lighter
//! (nu, d), the same sign the fixed-fraction model needed (ADR-329).
//!
//! Test A: is the doublet splitting additive (constant offset, the
//! ADR-329 delta) or multiplicative (proportional to the doublet center)?
//! Test B: r = r0 (1 + alpha Y) (1 + kappa tau), conventional SM
//! hypercharge Y (doublets -1/2 and +1/6). Three parameters, one degree of
//! freedom. Compared with the hypothesis alpha = 1/(2 sqrt 2), kappa =
//! alpha/5, r0 free (one free scale).
//! Test C: out-of-sample. Fix r0 and kappa from the lepton doublet alone and
//! predict the quark doublet's center and splitting.
//!
//! Usage: dh3_doublet_relation [path-to-h1_charge_fit.csv]
//! The first results are written to stdout as CSV so the record is
//! reproducible; `results/dh3_doublet_relation.csv` is this output.

use std::f64::consts::SQRT_2;

struct Sector {
    name: &'static str,
    y: f64,
    tau: f64,
    r: f64,
}

fn main() {
    let path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "results/h1_charge_fit.csv".to_string());
    let text = std::fs::read_to_string(&path).expect("read h1_charge_fit.csv");
    let mut sectors: Vec<Sector> = Vec::new();
    for line in text.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 4 || f[0].starts_with("sector") {
            continue;
        }
        let name: &'static str = match f[0] {
            "leptons" => "leptons",
            "neutrinos" => "neutrinos",
            "up" => "up",
            "down" => "down",
            _ => continue,
        };
        // The CSV uses the doubled hypercharge convention (doublets -1 and
        // +1/3); halve it to the conventional SM normalisation.
        let y_file: f64 = f[1].parse().expect("Y");
        let r: f64 = f[3].parse().expect("r_required");
        let tau = if name == "leptons" || name == "up" { 1.0 } else { -1.0 };
        sectors.push(Sector { name, y: y_file / 2.0, tau, r });
    }
    assert_eq!(sectors.len(), 4, "expected four sectors");
    let get = |name: &str| sectors.iter().find(|s| s.name == name).expect(name);
    let (l, nu, u, d) = (get("leptons"), get("neutrinos"), get("up"), get("down"));

    // ---- Test A: additive vs multiplicative splitting ----
    let center_l = (l.r + nu.r) / 2.0;
    let center_q = (u.r + d.r) / 2.0;
    let split_l = (l.r - nu.r) / 2.0;
    let split_q = (u.r - d.r) / 2.0;
    let additive_dev = (split_q - split_l).abs() / ((split_q + split_l) / 2.0);
    let kappa_l = split_l / center_l;
    let kappa_q = split_q / center_q;
    let multiplicative_dev = (kappa_q - kappa_l).abs() / ((kappa_q + kappa_l) / 2.0);
    println!("# DH-3 doublet structure, read from {path}");
    println!("# tau = +1 for the heavier member of each doublet (e, u), -1 for (nu, d).");
    println!("# Y = conventional SM hypercharge (CSV convention halved).");
    println!("# columns: quantity,value,value2,unit,note");
    println!(
        "A_centers,{center_l:.6},{center_q:.6},r,smooth-mass doublet centers"
    );
    println!("A_splittings,{split_l:.6},{split_q:.6},r,half-differences");
    println!(
        "A_additive_deviation,{additive_dev:.6},{:.4},relative,|dQ-dL|/mean",
        split_q / split_l
    );
    println!(
        "A_multiplicative_kappa,{kappa_l:.6},{kappa_q:.6},relative,splitting/center"
    );
    println!(
        "A_multiplicative_deviation,{multiplicative_dev:.6},{:.4},relative,|kQ-kL|/mean",
        kappa_q / kappa_l
    );

    // ---- Test B: r = r0 (1+alpha Y)(1+kappa tau) ----
    // Grid (alpha, kappa); r0 solved by least squares in closed form.
    let fit = |alpha: f64, kappa: f64| -> (f64, f64, f64) {
        let mut swr = 0.0;
        let mut sww = 0.0;
        let mut sse = 0.0;
        let mut max_abs: f64 = 0.0;
        for s in &sectors {
            let w = (1.0 + alpha * s.y) * (1.0 + kappa * s.tau);
            swr += w * s.r;
            sww += w * w;
        }
        let r0 = swr / sww;
        for s in &sectors {
            let w = (1.0 + alpha * s.y) * (1.0 + kappa * s.tau);
            let resid = r0 * w - s.r;
            sse += resid * resid;
            max_abs = max_abs.max(resid.abs());
        }
        (r0, (sse / sectors.len() as f64).sqrt(), max_abs)
    };
    let mut best = (f64::INFINITY, 0.0, 0.0, 0.0);
    let mut alpha = -0.6;
    while alpha <= 0.6 {
        let mut kappa = -0.20;
        while kappa <= 0.20 {
            let (r0, rms, _max_abs) = fit(alpha, kappa);
            if rms < best.0 {
                best = (rms, alpha, kappa, r0);
            }
            kappa += 0.0005;
        }
        alpha += 0.0005;
    }
    let (rms_free, alpha_free, kappa_free, r0_free) = best;
    let (_, _, max_free) = fit(alpha_free, kappa_free);
    println!(
        "B_free_fit,{r0_free:.6},{alpha_free:.6},{kappa_free:.6},,3 params 1 dof"
    );
    println!(
        "B_free_fit_residuals,{rms_free:.6},{max_free:.6},r,RMS and max over four shapes"
    );

    // Hypothesis model: alpha = 1/(2 sqrt 2), kappa = alpha/5, r0 free.
    let alpha_h = 1.0 / (2.0 * SQRT_2);
    let kappa_h = alpha_h / 5.0;
    let (r0_h, rms_h, max_h) = fit(alpha_h, kappa_h);
    println!("B_hypothesis_alpha,{alpha_h:.6},{:.3},1/(2 sqrt 2),post-hoc match", alpha_h - alpha_free);
    println!("B_hypothesis_kappa,{kappa_h:.6},{:.3},alpha/5,post-hoc match", kappa_h - kappa_free);
    println!("B_hypothesis_r0,{r0_h:.6},,r,only free scale");
    println!("B_hypothesis_residuals,{rms_h:.6},{max_h:.6},r,RMS and max over four shapes");
    for s in &sectors {
        let pred = r0_h * (1.0 + alpha_h * s.y) * (1.0 + kappa_h * s.tau);
        println!("B_hypothesis_sector_{},{:.6},,", s.name, pred - s.r);
    }

    // ---- Test C: out-of-sample quark prediction from the lepton doublet ----
    let r0_c = center_l / (1.0 + alpha_h * l.y);
    let kappa_c = kappa_l;
    let pred_center_q = r0_c * (1.0 + alpha_h * u.y);
    let pred_split_q = kappa_c * pred_center_q;
    let center_resid = pred_center_q - center_q;
    let split_resid = pred_split_q - split_q;
    println!(
        "C_quark_center_pred,{pred_center_q:.6},{center_q:.6},r,pred vs measured; rel {:.4}",
        center_resid.abs() / center_q
    );
    println!(
        "C_quark_split_pred,{pred_split_q:.6},{split_q:.6},r,pred vs measured; rel {:.4}",
        split_resid.abs() / split_q
    );
    println!(
        "C_quark_split_pred_alpha5,{:.6},{split_q:.6},r,kappa=alpha/5 instead; rel {:.4}",
        kappa_h * pred_center_q,
        (kappa_h * pred_center_q - split_q).abs() / split_q
    );
}
