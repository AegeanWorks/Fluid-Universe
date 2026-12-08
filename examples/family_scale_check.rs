//! Does the family embedding describe the sector mass scales?
//!
//! The exact family fit fixed a = 1 and b = (-0.408176,-0.666138), c, d. The
//! sector mass matrices are M_k = a_k I + c_k (P + P^dag) with a_k = 1 + omega^k b,
//! so the sector scale is |a_k|. The observed scales (mean of sqrt(m)) are
//! 0.5519 (lepton), 0.6558 (down) and 4.5980 (up) in GeV^1/2. This example
//! compares the ratios.

fn main() {
    let b = (-0.408176_f64, -0.666138_f64);
    let observed = [0.5519_f64, 0.6558, 4.5980];
    println!("# sector  |a_k|  |a_k|/|a_0|  observed_scale  obs/obs_0");
    let mut scales = [0.0_f64; 3];
    for k in 0..3 {
        let ang = 2.0 * std::f64::consts::PI * k as f64 / 3.0;
        let (ca, sa) = (ang.cos(), ang.sin());
        let ak = (1.0 + ca * b.0 - sa * b.1, ca * b.1 + sa * b.0);
        scales[k] = (ak.0 * ak.0 + ak.1 * ak.1).sqrt();
    }
    for k in 0..3 {
        println!("  {k}  {:.4}  {:.4}  {:.4}  {:.4}",
            scales[k], scales[k] / scales[0], observed[k], observed[k] / observed[0]);
    }
    let model_ratio = scales.iter().cloned().fold(0.0_f64, f64::max)
        / scales.iter().cloned().fold(f64::INFINITY, f64::min);
    let obs_ratio = observed.iter().cloned().fold(0.0_f64, f64::max)
        / observed.iter().cloned().fold(f64::INFINITY, f64::min);
    println!("# model largest scale ratio {:.3}, observed {:.3}", model_ratio, obs_ratio);
    println!("# the embedding matches the shapes (rho^2, delta) but not the sector scales");
}
