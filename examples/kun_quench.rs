//! The kun quench: an instantaneous versus a ramped command.
//!
//! "Be, and it is" (Q 36:82) is a quench. The model is given a bias
//!   V_b = -b rho^2 cos(3 phi - psi)
//! with psi switched from 0 to 2 pi/3; the Z3 order parameter is invariant
//! under that rotation, so the observable is the **defect density**: a fast
//! switch leaves the phase lagging the moving vacuum and produces a vortex
//! network, a slow one lets the field follow adiabatically.
//!
//! Initial state: rho = 0.8 with deterministic white-noise phase (a hash, so it
//! is reproducible), settled with the bias OFF so domains and vortices form,
//! then the bias is ramped from 0 to B over tau steps (a symmetry-breaking
//! quench) and held. The first design had the bias on during the settle; that
//! pre-aligned the field and produced no defects at any rate, so the experiment
//! was rebuilt as a symmetry-breaking quench. Kibble-Zurek would make the defect
//! density fall as a power of tau.
//!
//! Usage: kun_quench <N> <tau> [settle=400] [hold=400]
//! mu = 20, K = kappa = 1, dt = 5e-4, b = 40, L = 10, fixed faces.

use fluid_universe::simulation::{force_field, normalize_field, Field3};
use std::f64::consts::PI;
use std::time::Instant;

const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;
const B_BIAS: f64 = 40.0;
const EPS_NOISE: f64 = 0.6;

fn hash01(x: usize, y: usize, z: usize) -> f64 {
    let s = (x as f64 * 12.9898 + y as f64 * 78.233 + z as f64 * 37.719).sin() * 43758.5453;
    s - s.floor()
}

fn build(n: usize) -> Field3 {
    let rho = 0.8_f64;
    let mut data = vec![[0.0; 3]; n * n * n];
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                let phi = EPS_NOISE * (2.0 * hash01(x, y, z) - 1.0);
                let third = (1.0 - rho * rho).sqrt();
                data[(x * n + y) * n + z] = [rho * phi.cos(), rho * phi.sin(), third];
            }
        }
    }
    Field3 { n, dx: LENGTH / n as f64, data }
}

fn bias_force(v: [f64; 3], psi: f64, amp: f64) -> [f64; 3] {
    let (a, b) = (v[0], v[1]);
    let rho2 = a * a + b * b;
    if rho2 < 1e-18 {
        return [0.0; 3];
    }
    let phi = b.atan2(a);
    let c = (3.0 * phi - psi).cos();
    let s = (3.0 * phi - psi).sin();
    let b = amp;
    [
        2.0 * b * c * a + 3.0 * b * s * v[1],
        2.0 * b * c * v[1] - 3.0 * b * s * a,
        0.0,
    ]
}

fn step(field: &mut Field3, psi: f64, amp: f64) {
    let n = field.n;
    let force = force_field(field, MU, 1.0, 1.0);
    for site in 0..field.data.len() {
        let i = site / (n * n);
        let j = (site / n) % n;
        let k = site % n;
        if i == 0 || j == 0 || k == 0 || i == n - 1 || j == n - 1 || k == n - 1 {
            continue;
        }
        let nv = field.data[site];
        let bf = bias_force(nv, psi, amp);
        let total = [
            force[site][0] + bf[0],
            force[site][1] + bf[1],
            force[site][2] + bf[2],
        ];
        let radial = total[0] * nv[0] + total[1] * nv[1] + total[2] * nv[2];
        for c in 0..3 {
            field.data[site][c] -= DT * (total[c] - radial * nv[c]);
        }
    }
    normalize_field(field);
}

fn order(field: &Field3) -> f64 {
    let (mut re, mut im, mut wt) = (0.0, 0.0, 0.0);
    for v in &field.data {
        let (a, b) = (v[0], v[1]);
        let rho2 = a * a + b * b;
        if rho2 < 1e-12 { continue; }
        let phi = b.atan2(a);
        re += rho2 * (3.0 * phi).cos();
        im += rho2 * (3.0 * phi).sin();
        wt += rho2;
    }
    if wt > 0.0 { (re * re + im * im).sqrt() / wt } else { 0.0 }
}

fn defects(field: &Field3) -> f64 {
    let n = field.n;
    let at = |i: usize, j: usize, k: usize| (i * n + j) * n + k;
    let ph = |s: usize| field.data[s][1].atan2(field.data[s][0]);
    let wrap = |d: f64| {
        let mut x = d;
        while x > PI { x -= 2.0 * PI; }
        while x <= -PI { x += 2.0 * PI; }
        x
    };
    let (mut count, mut total) = (0usize, 0usize);
    for x in 1..n - 2 {
        for y in 1..n - 2 {
            for z in 1..n - 2 {
                for plane in 0..3 {
                    let (a, b, c, d) = match plane {
                        0 => (at(x,y,z), at(x+1,y,z), at(x+1,y+1,z), at(x,y+1,z)),
                        1 => (at(x,y,z), at(x,y+1,z), at(x,y+1,z+1), at(x,y,z+1)),
                        _ => (at(x,y,z), at(x,y,z+1), at(x+1,y,z+1), at(x+1,y,z)),
                    };
                    let w = wrap(ph(b)-ph(a)) + wrap(ph(c)-ph(b)) + wrap(ph(d)-ph(c)) + wrap(ph(a)-ph(d));
                    let q = w / (2.0 * PI / 3.0);
                    total += 1;
                    if q.abs() > 0.5 { count += 1; }
                }
            }
        }
    }
    count as f64 / total as f64
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() >= 3, "usage: kun_quench <N> <tau> [settle] [hold]");
    let n: usize = args[1].parse().expect("N");
    let tau: usize = args[2].parse().expect("tau");
    let settle: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(400);
    let hold: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(400);
    let started = Instant::now();
    let mut field = build(n);
    // Settle with the bias OFF: the standard Z3 model with hash noise, so the
    // field forms domains and vortices instead of being pre-aligned.
    for _ in 0..settle { step(&mut field, 0.0, 0.0); }
    let o_settled = order(&field);
    let d_settled = defects(&field);
    // Symmetry-breaking quench: ramp the bias from 0 to B_BIAS at psi = 0.
    if tau == 0 {
        step(&mut field, 0.0, B_BIAS);
    } else {
        for s in 0..tau {
            let amp = B_BIAS * (s as f64 / tau as f64);
            step(&mut field, 0.0, amp);
        }
    }
    for _ in 0..hold { step(&mut field, 0.0, B_BIAS); }
    println!(
        "N={n} tau={tau} settle={settle} hold={hold} order_settled={o_settled:.6} defects_settled={d_settled:.6e} order_final={:.6} defects_final={:.6e} elapsed_s={:.1}",
        order(&field),
        defects(&field),
        started.elapsed().as_secs_f64()
    );
}