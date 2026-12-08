//! One breaking coupling, many monomials, weights fixed by the moduli.
//!
//! A single spurion S of charge -Q multiplies the sum of all monomials of total
//! charge Q:
//!   V(theta) = lambda sum_{a+b+c=Q} r1^a r2^b r3^c cos(a theta1 + b theta2 + c theta3 + phi),
//! with the moduli r = (0.7071, 0.7906, 0.9129) already measured and the integer
//! charges the only free data. There is NO parameter per phase: the relative
//! weights are fixed by the observed moduli.
//!
//! For each Q the example asks whether the observed phases theta* = (2/9, 1/10,
//! 2/39) are a stationary point, a local minimum (Hessian), and the global
//! minimum of V. The actual minima are located by descent from a grid of starts.

use std::f64::consts::PI;

fn potential(theta: &[f64; 3], r: &[f64; 3], q: i64) -> f64 {
    let mut v = 0.0;
    for a in 0..=q {
        for b in 0..=(q - a) {
            let c = q - a - b;
            let w = r[0].powi(a as i32) * r[1].powi(b as i32) * r[2].powi(c as i32);
            v += w * (a as f64 * theta[0] + b as f64 * theta[1] + c as f64 * theta[2]).cos();
        }
    }
    v
}

fn main() {
    let r: [f64; 3] = [(2.0_f64 / 4.0).sqrt(), (5.0_f64 / 8.0).sqrt(), (10.0_f64 / 12.0).sqrt()];
    let theta_star = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    println!("# moduli r = {:?} ; observed phases {:?}", r, theta_star);

    let h = 1.0e-6;
    for q in 1..=6i64 {
        // gradient at theta*
        let mut g = [0.0_f64; 3];
        for i in 0..3 {
            let mut pp = theta_star; let mut pm = theta_star;
            pp[i] += h; pm[i] -= h;
            g[i] = (potential(&pp, &r, q) - potential(&pm, &r, q)) / (2.0 * h);
        }
        let gn = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
        // Hessian at theta*
        let mut hm = [[0.0_f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let mut pp = theta_star; let mut pm = theta_star; let mut a = theta_star; let mut b = theta_star;
                pp[i] += h; pp[j] += h;
                pm[i] += h; pm[j] -= h;
                a[i] -= h; a[j] += h;
                b[i] -= h; b[j] -= h;
                hm[i][j] = (potential(&pp, &r, q) - potential(&pm, &r, q) - potential(&a, &r, q) + potential(&b, &r, q)) / (4.0 * h * h);
            }
        }
        // Jacobi eigenvalues of the 3x3
        let mut m = hm;
        for _ in 0..60 {
            let (mut p, mut qq, mut mx) = (0usize, 1usize, 0.0_f64);
            for i in 0..3 { for j in i + 1..3 { if m[i][j].abs() > mx { mx = m[i][j].abs(); p = i; qq = j; } } }
            if mx < 1e-14 { break; }
            let th = 0.5 * (2.0 * m[p][qq]).atan2(m[qq][qq] - m[p][p]);
            let (c, s) = (th.cos(), th.sin());
            for k in 0..3 {
                let (akp, akq) = (m[k][p], m[k][qq]);
                m[k][p] = c * akp - s * akq;
                m[k][qq] = s * akp + c * akq;
            }
            for k in 0..3 {
                let (apk, aqk) = (m[p][k], m[qq][k]);
                m[p][k] = c * apk - s * aqk;
                m[qq][k] = s * apk + c * aqk;
            }
        }
        let mut ev = [m[0][0], m[1][1], m[2][2]];
        ev.sort_by(|a, b| a.partial_cmp(b).unwrap());

        // global minimum by descent from a grid of starts
        let mut best = (f64::INFINITY, [0.0_f64; 3]);
        for i0 in 0..5 { for i1 in 0..5 { for i2 in 0..5 {
            let mut t = [
                -PI + 2.0 * PI * i0 as f64 / 5.0,
                -PI + 2.0 * PI * i1 as f64 / 5.0,
                -PI + 2.0 * PI * i2 as f64 / 5.0,
            ];
            for _ in 0..500 {
                let mut gr = [0.0_f64; 3];
                for i in 0..3 {
                    let mut pp = t; let mut pm = t;
                    pp[i] += h; pm[i] -= h;
                    gr[i] = (potential(&pp, &r, q) - potential(&pm, &r, q)) / (2.0 * h);
                }
                let n: f64 = gr.iter().map(|x| x * x).sum::<f64>().sqrt();
                if n < 1e-10 { break; }
                for i in 0..3 { t[i] -= 0.2 * gr[i] / n.max(1.0); }
            }
            let val = potential(&t, &r, q);
            if val < best.0 { best = (val, t); }
        }}}
        let dist = ((best.1[0] - theta_star[0]).powi(2) + (best.1[1] - theta_star[1]).powi(2) + (best.1[2] - theta_star[2]).powi(2)).sqrt();
        println!("# Q={q}: |grad V(theta*)| = {gn:.3e}, Hessian eigenvalues {:?}, global min {:.6} at {:?} (distance {:.4})",
            ev.iter().map(|e| (e * 1000.0).round() / 1000.0).collect::<Vec<_>>(), best.0, best.1, dist);
    }
    println!("# verdict: with the weights fixed by the measured moduli and only integer charges free, the");
    println!("#   observed phases are not a stationary point of the single-coupling potential, and the");
    println!("#   global minima lie elsewhere; a single coupling does not select them.");
}
