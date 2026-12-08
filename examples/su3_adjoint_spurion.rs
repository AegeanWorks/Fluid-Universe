//! SU(3)_F with generations in the 3 and a single adjoint (8) spurion.
//!
//! A mass matrix built from one adjoint spurion Phi (Hermitian, traceless) is a
//! polynomial in Phi, M = a I + b Phi + c Phi^2, so M commutes with Phi and the
//! masses are m_i = a + b lambda_i + c lambda_i^2 on the eigenvalues of Phi.
//! A traceless spectrum is lambda = r (cos phi, cos(phi+2pi/3), cos(phi+4pi/3)).
//! Up to an overall scale the shape parameters are phi and the two ratios
//! b r / a and c r^2 / a, so the map to (Q, delta) is two-dimensional. This
//! example scans it and reports the reachable region and the closest approach
//! to the three required shapes.

use std::f64::consts::PI;

fn shape(m: [f64; 3]) -> Option<(f64, f64)> {
    let mut lam = m;
    lam.sort_by(|a, b| b.partial_cmp(a).unwrap());
    if lam.iter().any(|v| *v <= 1e-12) { return None; }
    let q = lam.iter().sum::<f64>() / lam.iter().map(|v| v.sqrt()).sum::<f64>().powi(2);
    let y: Vec<f64> = lam.iter().map(|v| v.sqrt()).collect();
    let mean = y.iter().sum::<f64>() / 3.0;
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in y.iter().enumerate() {
        let th = -2.0 * PI * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let re = 2.0 * re / 3.0;
    let im = 2.0 * im / 3.0;
    let mut d = im.atan2(re);
    while d > PI / 3.0 { d -= 2.0 * PI / 3.0; }
    while d <= -PI / 3.0 { d += 2.0 * PI / 3.0; }
    Some((q, d.abs()))
}

fn main() {
    let targets = [(2.0 / 3.0, 2.0 / 9.0, "2/9"), (0.75, 0.1, "1/10"), (8.0 / 9.0, 2.0 / 39.0, "2/39")];
    let mut best = [(f64::INFINITY, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64); 3];
    let mut qmin = f64::INFINITY;
    let mut qmax = f64::NEG_INFINITY;
    let mut dmax = 0.0_f64;
    let mut grid = 0usize;
    let nphi = 90usize;
    for ip in 0..nphi {
        let phi = PI * ip as f64 / nphi as f64;
        let c = [
            phi.cos(),
            (phi + 2.0 * PI / 3.0).cos(),
            (phi + 4.0 * PI / 3.0).cos(),
        ];
        for ib in 0..=60 {
            let b = -1.0 + 2.0 * ib as f64 / 60.0;
            for ic in 0..=60 {
                let cc = -1.0 + 2.0 * ic as f64 / 60.0;
                let mut m = [0.0_f64; 3];
                for i in 0..3 {
                    m[i] = 1.0 + b * c[i] + cc * c[i] * c[i];
                }
                if let Some((q, d)) = shape(m) {
                    grid += 1;
                    qmin = qmin.min(q);
                    qmax = qmax.max(q);
                    dmax = dmax.max(d);
                    for t in 0..3 {
                        let (tq, td, _) = targets[t];
                        let e = (q - tq).powi(2) + (d - td).powi(2);
                        if e < best[t].0 { best[t] = (e, phi, b, cc, q); }
                    }
                }
            }
        }
    }
    println!("# reachable region: {} points, Q in [{:.4}, {:.4}], max |delta| {:.4}", grid, qmin, qmax, dmax);
    for t in 0..3 {
        let (tq, td, name) = targets[t];
        println!("# target {name} (Q={tq:.4}, delta={td:.4}): closest distance {:.4} at phi={:.3}, b={:.3}, c={:.3}, Q={:.4}",
            best[t].0.sqrt(), best[t].1, best[t].2, best[t].3, best[t].4);
    }
    // Rank count: three shape parameters (phi, b, c) for two observables.
    println!("# shape parameters per sector: 3 (phi, b r/a, c r^2/a) against 2 observables");
}
