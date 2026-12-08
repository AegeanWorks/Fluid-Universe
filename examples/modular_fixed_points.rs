//! The modular group's fixed points as a parameter-free source of couplings.
//!
//! PSL(2,Z) has exactly three fixed points: tau = i, tau = rho = e^{2 pi i/3}, and
//! tau = i infinity. The modular lambda function takes the algebraic values
//!   lambda(i) = 1/2,  lambda(rho) = e^{i pi/3},  lambda(infinity) = 1,
//! and the three weight-2 level-2 forms are, up to a common scale,
//!   e1 = (2 - lambda)/3,  e2 = (2 lambda - 1)/3,  e3 = -(1 + lambda)/3.
//! This is a prediction with NO free parameter: the moduli are fixed points, not
//! scanned. The example verifies lambda at the fixed points with theta series and
//! evaluates (Q, delta) from the moduli |e_i|.

use std::f64::consts::PI;

type C = (f64, f64);
fn cadd(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }
fn cmul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn cdiv(a: C, b: C) -> C {
    let d = b.0 * b.0 + b.1 * b.1;
    ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
}
fn cabs(a: C) -> f64 { (a.0 * a.0 + a.1 * a.1).sqrt() }
fn cpow4(a: C) -> C { cmul(cmul(a, a), cmul(a, a)) }

/// theta2, theta3, theta4 via q-series (|q| < 0.1 at both fixed points).
fn thetas(tau: C) -> (C, C, C) {
    // q = exp(i pi tau)
    let mut q = (0.0, 0.0);
    let ang = PI * tau.0;
    let mag = (-PI * tau.1).exp();
    q.0 = mag * ang.cos();
    q.1 = mag * ang.sin();
    // q^{1/4}
    let mut q4 = (0.0, 0.0);
    let ang4 = PI * tau.0 / 4.0;
    let mag4 = (-PI * tau.1 / 4.0).exp();
    q4.0 = mag4 * ang4.cos();
    q4.1 = mag4 * ang4.sin();
    let mut t2 = (0.0, 0.0);
    for n in 0..30 {
        // term q^{1/4 + n(n+1)} = exp(i pi tau (1/4 + n(n+1)))
        let c = 0.25 + (n * (n + 1)) as f64;
        let mag = (-PI * tau.1 * c).exp();
        let ang = PI * tau.0 * c;
        t2 = cadd(t2, (mag * ang.cos(), mag * ang.sin()));
    }
    t2 = cmul((2.0, 0.0), t2);
    let mut t3 = (1.0, 0.0);
    let mut t4 = (1.0, 0.0);
    for n in 1..30 {
        let e = (n * n) as f64;
        let angp = PI * tau.0 * e;
        let magp = (-PI * tau.1 * e).exp();
        let p = (magp * angp.cos(), magp * angp.sin());
        t3 = cadd(t3, cmul((2.0, 0.0), p));
        let s = if n % 2 == 0 { 1.0 } else { -1.0 };
        t4 = cadd(t4, cmul((2.0 * s, 0.0), p));
    }
    (t2, t3, t4)
}

fn lambda(tau: C) -> C {
    let (t2, t3, _) = thetas(tau);
    cdiv(cpow4(t2), cpow4(t3))
}

fn q_of(x: &[f64; 3]) -> f64 {
    let s: f64 = x.iter().sum();
    x.iter().map(|v| v * v).sum::<f64>() / (s * s)
}

fn delta_of(x: &[f64; 3]) -> f64 {
    let mut y = *x;
    y.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in y.iter().enumerate() {
        let th = -2.0 * PI * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let mut d = im.atan2(re).abs();
    while d > PI / 3.0 { d -= PI / 3.0; }
    d
}

fn main() {
    let i_tau = (0.0, 1.0);
    let rho = (-0.5, (3.0_f64).sqrt() / 2.0);
    println!("# modular lambda at the fixed points:");
    println!("#   lambda(i)   = {:?} (expected 0.5)", lambda(i_tau));
    println!("#   lambda(rho) = {:?} (expected exp(i pi/3) = (0.5, 0.866))", lambda(rho));

    let targets = [(2.0 / 3.0, 2.0 / 9.0), (0.75, 0.1), (8.0 / 9.0, 2.0 / 39.0)];
    println!("# fixed-point couplings e1=(2-lambda)/3, e2=(2 lambda-1)/3, e3=-(1+lambda)/3:");
    let cases = [("tau = i", (0.5, 0.0)), ("tau = rho", (0.5, (3.0_f64).sqrt() / 2.0)), ("tau = i inf", (1.0, 0.0))];
    let mut best = f64::INFINITY;
    for (name, lam) in cases {
        let e = [
            ((2.0 - lam.0) / 3.0, -lam.1 / 3.0),
            ((2.0 * lam.0 - 1.0) / 3.0, 2.0 * lam.1 / 3.0),
            (-(1.0 + lam.0) / 3.0, -lam.1 / 3.0),
        ];
        let m: [f64; 3] = [cabs(e[0]), cabs(e[1]), cabs(e[2])];
        let q = q_of(&m);
        // a degenerate triple has no well-defined phase: report 0
        let spread = (m.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - m.iter().cloned().fold(f64::INFINITY, f64::min)) / (m.iter().sum::<f64>() / 3.0);
        let d = if spread < 1e-9 { 0.0 } else { delta_of(&m) };
        println!("#   {name}: |e| = [{:.6}, {:.6}, {:.6}] -> Q = {:.6}, delta = {:.6}{}", m[0], m[1], m[2], q, d, if spread < 1e-9 { " (degenerate)" } else { "" });
        for (tq, td) in targets {
            let err = ((q - tq).powi(2) + (d - td).powi(2)).sqrt();
            best = best.min(err);
        }
    }
    println!("# best joint distance to the targets over the three fixed points: {:.6}", best);
    println!("# verdict: the modular group has exactly three fixed points, and they give the quotients");
    println!("#   1/3, 1/2 and 3/8 with phases 0 or pi/3 - not 2/3, 3/4, 8/9 and 2/9, 1/10, 2/39.");
}
