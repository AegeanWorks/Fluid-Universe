//! Do the d=3 closed-form "predictions" survive the measurement uncertainties?
//!
//! The framework quotes seven matches at the 0.003%-0.4% level. Percent-level
//! agreement is not agreement within the experimental precision. This example
//! compares each quoted form with the measured central value and its
//! uncertainty, in units of sigma.

fn main() {
    let pi = std::f64::consts::PI;
    let v = 246.22_f64;
    // (label, prediction, measured, sigma, is_derived_from_an_input)
    let rows: [(&str, f64, f64, f64, &str); 6] = [
        ("sin^2 theta_W(M_Z) = 3/13", 3.0 / 13.0, 0.23122, 0.00004, "exact d=3"),
        ("alpha_s(M_Z) = sqrt2/12", 2.0_f64.sqrt() / 12.0, 0.1179, 0.0009, "exact d=3"),
        ("m_W = 80.31", 80.31, 80.3692, 0.0134, "80.31 is an input"),
        ("m_Z = m_W sqrt(13/10)", 80.31 * (13.0_f64 / 10.0).sqrt(), 91.1876, 0.0021, "uses the m_W input"),
        ("m_H = v (2/pi)^(3/2)", v * (2.0 / pi).powf(1.5), 125.25, 0.17, "v is an input"),
        ("m_p/m_e = 6 pi^5", 6.0 * pi.powi(5), 1836.15267343, 1.0e-8, "pure number"),
    ];
    println!("# match  prediction  measured  rel_error  z_sigma  basis");
    for (label, pred, obs, sig, basis) in rows {
        let z = (pred - obs) / sig;
        println!(
            "{label:28} {pred:.9} {obs:.9} {:+.3e} {z:+.3} {basis}",
            pred / obs - 1.0
        );
    }
    // The framework's own comparison value for sin^2 theta_W.
    println!(
        "note: the repository compares 3/13 with 0.231453 -> z={:+.2}",
        (3.0 / 13.0 - 0.231453) / 0.00004
    );
}
