//! Can one gauge-invariant Kaehler potential with a discrete R-symmetry select
//! the three sector couplings?
//!
//! The three couplings are c_n = (|c_n|/a) exp(i delta_n), six real data. A
//! selection mechanism must make them simultaneous stationary points with no
//! parameters tuned per observable. Four R-symmetric constructions are tested
//! explicitly:
//!   A. canonical K, W = sum y_n Phi_n^2 (all R-charge 1, R(W) = 2);
//!   B. canonical K, one spurion S with R-charge 2 - p, W = S sum y_n Phi_n^2;
//!   C. a permutation-symmetric potential (the discrete symmetry permutes the
//!      sectors), which forces equal moduli at the minimum;
//!   D. distinct R-charges, which make the sectors independent.
//! Part B computes the 6x6 Hessian at the stationary manifold and reports its
//! nullity; part C checks the equal-modulus prediction against the observed
//! spread; part D counts parameters against the six observables.

use std::f64::consts::PI;

fn main() {
    // ---- A: W = sum y_n Phi_n^2, V = sum |2 y_n Phi_n|^2.
    {
        let y = [0.7_f64, 1.1, 1.6];
        let mut h = [0.0_f64; 3];
        for n in 0..3 { h[n] = 4.0 * y[n] * y[n]; }
        println!("# A: W = sum y_n Phi_n^2, V = sum 4|y_n|^2 |Phi_n|^2");
        println!("#   Hessian eigenvalues {:?}; unique stationary point Phi = 0, no VEV", h);
    }

    // ---- B: shared spurion, W = S sum y_n Phi_n^2, V = |sum y_n Phi_n^2|^2 + ...
    // At S = 0 the potential is V = |Q|^2 with Q = sum Phi_n^2 (y = 1). The
    // stationary set is Q = 0, a complex hypersurface of 4 real dimensions.
    {
        let v = |p: &[f64; 6]| -> f64 {
            let x = [p[0], p[2], p[4]];
            let y = [p[1], p[3], p[5]];
            let re: f64 = (0..3).map(|k| x[k] * x[k] - y[k] * y[k]).sum();
            let im: f64 = 2.0 * (0..3).map(|k| x[k] * y[k]).sum::<f64>();
            re * re + im * im
        };
        let p0 = [1.0_f64, 0.0, 0.0, 1.0, 0.0, 0.0]; // Phi = (1, i, 0): Q = 0
        println!("# B: W = S sum Phi_n^2 ; at S=0, V = |sum Phi_n^2|^2 ; sample point Phi=(1,i,0), V={:.1e}", v(&p0));
        let hstep = 1.0e-4;
        let mut hm = [[0.0_f64; 6]; 6];
        for i in 0..6 {
            for j in 0..6 {
                let mut pp = p0; let mut pm = p0; let mut a = p0; let mut b = p0;
                pp[i] += hstep; pp[j] += hstep;
                pm[i] += hstep; pm[j] -= hstep;
                a[i] -= hstep; a[j] += hstep;
                b[i] -= hstep; b[j] -= hstep;
                hm[i][j] = (v(&pp) - v(&pm) - v(&a) + v(&b)) / (4.0 * hstep * hstep);
            }
        }
        // Jacobi eigenvalues of the symmetric 6x6
        let mut a = hm;
        for _ in 0..100 {
            let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
            for i in 0..6 { for j in i + 1..6 { if a[i][j].abs() > mx { mx = a[i][j].abs(); p = i; q = j; } } }
            if mx < 1e-14 { break; }
            let theta = 0.5 * (2.0 * a[p][q]).atan2(a[q][q] - a[p][p]);
            let (c, s) = (theta.cos(), theta.sin());
            for k in 0..6 {
                let (akp, akq) = (a[k][p], a[k][q]);
                a[k][p] = c * akp - s * akq;
                a[k][q] = s * akp + c * akq;
            }
            for k in 0..6 {
                let (apk, aqk) = (a[p][k], a[q][k]);
                a[p][k] = c * apk - s * aqk;
                a[q][k] = s * apk + c * aqk;
            }
        }
        let mut ev: Vec<f64> = (0..6).map(|i| a[i][i]).collect();
        ev.sort_by(|u, w| u.partial_cmp(w).unwrap());
        let zeros = ev.iter().filter(|x| x.abs() < 1e-6).count();
        println!("#   Hessian eigenvalues {:?}", ev.iter().map(|x| (x * 1000.0).round() / 1000.0).collect::<Vec<_>>());
        println!("#   nullity {zeros} of 6: the VEV magnitudes and phases are flat directions, not predictions");
    }

    // ---- C: permutation-symmetric potential, equal moduli at the minimum.
    {
        // V = sum (-|Phi|^2 + |Phi|^4) + kappa |sum Phi^2|^2, kappa = 0.5.
        let kappa = 0.5_f64;
        let v = |p: &[f64; 6]| -> f64 {
            let mut t = 0.0;
            for k in 0..3 {
                let x = p[2 * k]; let y = p[2 * k + 1];
                let r2 = x * x + y * y;
                t += -r2 + r2 * r2;
            }
            let re: f64 = (0..3).map(|k| p[2 * k] * p[2 * k] - p[2 * k + 1] * p[2 * k + 1]).sum();
            let im: f64 = 2.0 * (0..3).map(|k| p[2 * k] * p[2 * k + 1]).sum::<f64>();
            t + kappa * (re * re + im * im)
        };
        let mut state = 0x2545F4914F6CDD1D_u64;
        let mut worst_spread: f64 = 0.0;
        for _ in 0..20 {
            let mut p = [0.0_f64; 6];
            for k in 0..6 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                p[k] = -1.5 + 3.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
            }
            // gradient descent with a fixed step
            for _ in 0..20000 {
                let mut g = [0.0_f64; 6];
                let hstep = 1.0e-5;
                for k in 0..6 {
                    let mut pp = p; let mut pm = p;
                    pp[k] += hstep; pm[k] -= hstep;
                    g[k] = (v(&pp) - v(&pm)) / (2.0 * hstep);
                }
                let norm: f64 = g.iter().map(|x| x * x).sum::<f64>().sqrt();
                if norm < 1e-9 { break; }
                for k in 0..6 { p[k] -= 0.05 * g[k] / norm.max(1.0); }
            }
            let r: Vec<f64> = (0..3).map(|k| (p[2 * k] * p[2 * k] + p[2 * k + 1] * p[2 * k + 1]).sqrt()).collect();
            let mean = r.iter().sum::<f64>() / 3.0;
            let spread = (r.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - r.iter().cloned().fold(f64::INFINITY, f64::min)) / mean;
            worst_spread = worst_spread.max(spread);
            let _ = &r;
        }
        let obs: [f64; 3] = [(2.0_f64 / 4.0).sqrt(), (5.0_f64 / 8.0).sqrt(), (10.0_f64 / 12.0).sqrt()];
        let mean = obs.iter().sum::<f64>() / 3.0;
        let obs_spread = (obs.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - obs.iter().cloned().fold(f64::INFINITY, f64::min)) / mean;
        println!("# C: permutation-symmetric V: worst relative spread of |Phi_n| over 20 minima = {:.1e}", worst_spread);
        println!("#   observed spread of |c_n|/a = {:.3} (0.7071, 0.7906, 0.9129): the symmetric minimum is excluded", obs_spread);
    }

    // ---- D: parameter count with distinct R-charges.
    println!("# D: distinct R-charges give each sector its own operator and couplings:");
    println!("#   one complex parameter per sector fixes |c_n| and arg c_n, so 6 real data need 6 parameters.");
    println!("#   A shared Kaehler potential with a discrete R-symmetry therefore either forces equal");
    println!("#   moduli (C), leaves flat directions (B, nullity 4), or costs one parameter per observable (D).");
    let _ = PI;
}
