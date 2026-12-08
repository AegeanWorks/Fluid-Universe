//! Cross-sector model: one family-symmetric operator with a shared coupling.
//!
//! Take a 9x9 mass operator on (family x generation) = (3 x 3) with a Z3
//! family symmetry:  M = I_family (x) A + T (x) B,  where T is the family
//! 3-cycle and A, B are generation matrices. The physical sectors are the
//! three family Fourier modes, so
//!   M_k = A + omega^k B,   omega = exp(2 pi i / 3),   k = 0,1,2.
//! With one shared coupling, A = a I + c (P + P^dag) and B = b I (b real),
//! each M_k is a circulant with
//!   a_k = a + omega^k b,   c_k = c,
//! so  rho_k^2 = 2|c|^2/|a_k|^2  and  delta_k = arg(c) - arg(a_k).
//! Setting a = 1 and b = r e^{i beta}, the shape parameters are (r, beta) and
//! the two normalisations (|c|, arg c) are fitted linearly. Six observables
//! (three amplitudes, three phases) against four parameters leaves two
//! independent conditions, so a match would be a genuine success rather than
//! a fit. The scan covers all six assignments of modes to sectors.

const TARGET_RHO2: [f64; 3] = [1.0, 5.0 / 4.0, 5.0 / 3.0];
const TARGET_DELTA: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];
const TAU: f64 = std::f64::consts::TAU;

fn main() {
    let perms: [[usize; 3]; 6] = [
        [0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0],
    ];
    let mut best = (f64::INFINITY, 0.0_f64, 0.0_f64, 0usize, 0.0_f64, 0.0_f64);
    let mut r = 0.0_f64;
    while r <= 2.0 {
        let mut beta = 0.0_f64;
        while beta < TAU {
            // a_k = 1 + r e^{i(beta + 2 pi k/3)}
            let mut a2 = [0.0_f64; 3];
            let mut ph = [0.0_f64; 3];
            for k in 0..3 {
                let ang = beta + TAU * k as f64 / 3.0;
                let (re, im) = (1.0 + r * ang.cos(), r * ang.sin());
                a2[k] = re * re + im * im;
                ph[k] = im.atan2(re);
            }
            for (pi, perm) in perms.iter().enumerate() {
                // rho_k^2 = x / a2[k] with x = 2|c|^2; least squares for x.
                let mut num = 0.0;
                let mut den = 0.0;
                for k in 0..3 {
                    let t = TARGET_RHO2[perm[k]];
                    num += t / a2[k];
                    den += 1.0 / (a2[k] * a2[k]);
                }
                let x = num / den;
                // delta_k = gamma - ph[k]; least squares for gamma.
                let mut g = 0.0;
                for k in 0..3 {
                    g += ph[k] + TARGET_DELTA[perm[k]];
                }
                g /= 3.0;
                let mut worst = 0.0_f64;
                for k in 0..3 {
                    let rho2 = x / a2[k];
                    let t = TARGET_RHO2[perm[k]];
                    let d = (rho2 / t - 1.0).abs();
                    let dp = ((g - ph[k]) - TARGET_DELTA[perm[k]]).abs();
                    worst = worst.max(d).max(dp);
                }
                if worst < best.0 {
                    best = (worst, r, beta, pi, x, g);
                }
            }
            beta += 0.002;
        }
        r += 0.002;
    }
    println!("# best max error {:.5} at r={:.3} beta={:.3} assignment={:?}", best.0, best.1, best.2, perms[best.3]);
    println!("# fitted 2|c|^2={:.6} arg(c)={:.6}", best.4, best.5);
    let r = best.1;
    let beta = best.2;
    let perm = perms[best.3];
    println!("# n(mode)  rho^2_model  rho^2_target  delta_model  delta_target");
    for k in 0..3 {
        let ang = beta + TAU * k as f64 / 3.0;
        let (re, im) = (1.0 + r * ang.cos(), r * ang.sin());
        let a2 = re * re + im * im;
        let ph = im.atan2(re);
        println!(
            "  k={k}  {:.6}     {:.6}     {:.6}     {:.6}",
            best.4 / a2,
            TARGET_RHO2[perm[k]],
            best.5 - ph,
            TARGET_DELTA[perm[k]]
        );
    }
}
