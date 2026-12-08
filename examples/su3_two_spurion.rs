//! Two-spurion SU(3) family model: does the invariant structure give the shapes?
//!
//! Generations are an SU(3) triplet; the mass matrix transforms as 3 x 3 =
//! 6 + 3bar, so two spurions suffice: chi in the 3bar and eta in the 6. The
//! mass matrix is the sum of the two invariants,
//!   M(r) = eta + r S(chi chi),
//! where S(chi chi) is the symmetric product. With the alignments fixed by the
//! group and only the ratio r free per sector, the Koide shape traces a curve
//! (Q(r), delta(r)) in the plane. Six observables (Q and delta for three
//! sectors) are then fitted by three ratios, so the model is predictive if the
//! curve passes through all three required points.
//!
//! Alignments tested: eta diagonal with a fixed spectrum d, chi = (1,1,1) so
//! S(chi chi) = J (the all-ones matrix). Then M(r) = diag(d) + r J.

use std::f64::consts::PI;

fn eig3(m: [[f64; 3]; 3]) -> [f64; 3] {
    let mut a = m;
    for _ in 0..100 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
        for i in 0..3 {
            for j in (i + 1)..3 {
                if a[i][j].abs() > mx { mx = a[i][j].abs(); p = i; q = j; }
            }
        }
        if mx < 1e-14 { break; }
        let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
        let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
        let c = 1.0 / (t * t + 1.0).sqrt();
        let s = t * c;
        for k in 0..3 {
            let (akp, akq) = (a[k][p], a[k][q]);
            a[k][p] = c * akp - s * akq;
            a[k][q] = s * akp + c * akq;
        }
        for k in 0..3 {
            let (apk, aqk) = (a[p][k], a[q][k]);
            a[p][k] = c * apk - s * aqk;
            a[q][k] = s * apk + c * aqk;
        }
    }
    [a[0][0], a[1][1], a[2][2]]
}

fn shape(d: [f64; 3], r: f64) -> Option<(f64, f64)> {
    let mut m = [[0.0_f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = if i == j { d[i] } else { 0.0 } + r;
        }
    }
    let mut lam = eig3(m);
    lam.sort_by(|a, b| b.partial_cmp(a).unwrap());
    if lam.iter().any(|v| *v <= 0.0) { return None; }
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
    let mut dl = im.atan2(re);
    while dl > PI / 3.0 { dl -= 2.0 * PI / 3.0; }
    while dl <= -PI / 3.0 { dl += 2.0 * PI / 3.0; }
    Some((q, dl))
}

fn main() {
    let targets = [(2.0 / 3.0, 2.0 / 9.0), (0.75, 0.1), (8.0 / 9.0, 2.0 / 39.0)];
    let spectra = [
        [1.0_f64, 2.0, 4.0],
        [1.0, 2.0, 3.0],
        [1.0, 1.0, 2.0],
        [1.0, 4.0, 9.0],
        [2.0, 3.0, 5.0],
    ];
    for d in spectra {
        // find, for each target, the closest point on the curve
        let mut devs = Vec::new();
        for (tq, td) in targets {
            let mut best = (f64::INFINITY, 0.0_f64, 0.0_f64, 0.0_f64);
            let mut r = -1.5_f64;
            while r <= 3.0 {
                if let Some((q, dd)) = shape(d, r) {
                    let e = (q - tq).powi(2) + (dd - td).powi(2);
                    if e < best.0 { best = (e, r, q, dd); }
                }
                r += 0.0005;
            }
            devs.push(best);
        }
        let worst: f64 = devs.iter().map(|b| b.0.sqrt()).fold(0.0, f64::max);
        println!("# eta spectrum {:?}: worst shape distance {:.4}", d, worst);
        for (i, b) in devs.iter().enumerate() {
            println!("   target {:?}: closest r={:.4} Q={:.4} delta={:+.4} distance {:.4}",
                targets[i], b.1, b.2, b.3, b.0.sqrt());
        }
    }
    println!("# required (Q, delta): (0.6667,0.2222) (0.7500,0.1000) (0.8889,0.0513)");
}
