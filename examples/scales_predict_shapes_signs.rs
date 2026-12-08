//! Can a sign flip or permutation repair the scale-driven shape construction?
//!
//! For M_s = a_s I + Phi with a traceless spectrum lambda the sqrt-masses are
//! a_s + lambda_i. Then
//!   Q = sum (a_s + lambda_i)^2 / (3 a_s)^2 = 1/3 + sum lambda_i^2 / (9 a_s^2),
//! exactly, so Q is a monotone decreasing function of a_s for EVERY lambda, and
//! flipping the sign or permuting the spectrum leaves sum lambda_i^2 unchanged.
//! This example verifies the identity numerically, tests both signs and all
//! permutations, and reports the best possible fit (a single constant
//! C = sum lambda^2/9) against the three required quotients.

fn main() {
    let scales = [0.5519_f64, 0.6558, 4.5980];
    let targets = [2.0 / 3.0, 0.75, 8.0 / 9.0];
    // identity check for several spectra and both signs
    println!("# identity check Q = 1/3 + sum(lambda^2)/(9 a^2)");
    for lam in [[0.1_f64, -0.05, -0.05], [0.3, 0.1, -0.4], [-0.2, 0.05, 0.15]] {
        let s2: f64 = lam.iter().map(|v| v * v).sum();
        for sign in [1.0_f64, -1.0] {
            let a = 1.3_f64;
            let chi = [a + sign * lam[0], a + sign * lam[1], a + sign * lam[2]];
            let q = chi.iter().map(|v| v * v).sum::<f64>() / chi.iter().sum::<f64>().powi(2);
            let formula = 1.0 / 3.0 + s2 / (9.0 * a * a);
            println!("#   lambda={:?} sign={:+.0}: Q={:.12} formula={:.12} diff={:.1e}",
                lam, sign, q, formula, (q - formula).abs());
        }
    }
    // permutations do not change sum lambda^2; check one
    let lam = [0.3_f64, -0.1, -0.2];
    let perms = [[0usize, 1, 2], [1, 0, 2], [2, 1, 0], [0, 2, 1], [1, 2, 0], [2, 0, 1]];
    println!("# permutation invariance of Q at a = 1.0:");
    for p in perms {
        let a = 1.0_f64;
        let chi = [a + lam[p[0]], a + lam[p[1]], a + lam[p[2]]];
        let q = chi.iter().map(|v| v * v).sum::<f64>() / chi.iter().sum::<f64>().powi(2);
        println!("#   {:?} -> Q = {:.9}", p, q);
    }
    // best fit with the single constant C = sum lambda^2 / 9
    let mut num = 0.0;
    let mut den = 0.0;
    for s in 0..3 {
        let w = 1.0 / (scales[s] * scales[s]);
        num += (targets[s] - 1.0 / 3.0) * w;
        den += w * w;
    }
    let c = num / den;
    println!("# best single constant C = {:.6}", c);
    let mut worst = 0.0_f64;
    for s in 0..3 {
        let q = 1.0 / 3.0 + c / (scales[s] * scales[s]);
        worst = worst.max((q - targets[s]).abs());
        println!("#   sector {s} (a={:.4}): Q_pred={:.4} Q_req={:.4}", scales[s], q, targets[s]);
    }
    println!("# worst error {:.4}: Q is forced to decrease with a, the data increase", worst);
    println!("# sign flip and permutation cannot change sum lambda^2, hence cannot change the trend");
}
