//! D7: how much a mirror sector may contribute to N_eff.

use fluid_universe::mirror::{delta_n_eff, temperature_ratio_bound};

fn main() {
    println!("# D7 mirror-sector accounting, BBN bound Delta N_eff < 0.3");
    for &(g, name) in &[
        (1.0f64, "one scalar"),
        (2.0, "mirror photon"),
        (106.75, "full mirror SM"),
    ] {
        println!(
            "experiment=D7 version=1 sector={name} g_bosonic={g} delta_n_eff={:.4} allowed_at_same_T={}",
            delta_n_eff(g, 1.0),
            delta_n_eff(g, 1.0) < 0.3
        );
    }
    for &(g, name) in &[(2.0f64, "mirror photon"), (106.75, "full mirror SM")] {
        println!(
            "experiment=D7 version=2 sector={name} max_temperature_ratio={:.4}",
            temperature_ratio_bound(g, 0.3)
        );
    }
    println!(
        "chi2_kind=mirror_accounting delta_n_eff_mirror_photon={:.4} max_ratio={:.4}",
        delta_n_eff(2.0, 1.0),
        temperature_ratio_bound(2.0, 0.3)
    );
}