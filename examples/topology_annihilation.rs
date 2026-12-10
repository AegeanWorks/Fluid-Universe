//! Does disorder consume topological charge? The defect channel, and its control.
//!
//! In the normalised O(3) model the Hopf charge is an integer invariant and the
//! amplitude can never vanish, so there is no route for charge to be destroyed.
//! A Ginzburg-Landau field is different: its amplitude is dynamical, defects exist,
//! and opposite charges can annihilate.
//!
//! Two gases are seeded identically and relaxed for the same time:
//!
//!   dipoles    (+1/-1 pairs)   defects 28 -> 16 -> 12 -> 12 -> 12  (16 annihilated)
//!   same-sign  (all +1)        defects 24 -> 24 -> 24 -> 24 -> 24  (none)
//!
//! The control is what makes this a measurement rather than a demonstration: the
//! same-sign gas loses just as much energy (773 -> 503 against 499 -> 310) while
//! losing no charge at all. So relaxation is not consumption; annihilation is, and
//! it needs opposite charges to be present.
//!
//! Specification: paper/nested_vortices_spec.md.

use fluid_universe::superfluid::Superfluid;
use std::f64::consts::PI;

/// Seed a gas of vortices at given positions and charges using a product form:
/// amplitude = prod f(r_k), phase = sum q_k atan2.
fn seed(n: usize, length: f64, xi: f64, vort: &[(f64, f64, i32)]) -> Superfluid {
    let mut f = Superfluid::new(n, length);
    let dx = length / n as f64;
    let mut phases = vec![0.0f64; n * n];
    let mut amps = vec![1.0f64; n * n];
    for &(vx, vy, q) in vort {
        for i in 0..n {
            for j in 0..n {
                let x = (i as f64 + 0.5) * dx;
                let y = (j as f64 + 0.5) * dx;
                let mut ddx = x - vx;
                let mut ddy = y - vy;
                if ddx > length / 2.0 { ddx -= length; }
                if ddx < -length / 2.0 { ddx += length; }
                if ddy > length / 2.0 { ddy -= length; }
                if ddy < -length / 2.0 { ddy += length; }
                let r = (ddx * ddx + ddy * ddy).sqrt();
                let k = i * n + j;
                phases[k] += q as f64 * ddy.atan2(ddx);
                amps[k] *= (r / (r * r + xi * xi).sqrt()).min(1.0);
            }
        }
    }
    for k in 0..n * n {
        f.re[k] = amps[k] * phases[k].cos();
        f.im[k] = amps[k] * phases[k].sin();
    }
    f
}

fn run(label: &str, vort: Vec<(f64, f64, i32)>, steps: usize) {
    let n = 128usize;
    let l = 100.0;
    let mut f = seed(n, l, 1.5, &vort);
    print!("{label} t=0 defects={} net={}", f.defects(), f.contour_winding(45.0));
    for k in 1..=4 {
        for _ in 0..steps / 4 { f.relax(1, 0.02); }
        print!(" | t={:.0} d={} net={} E={:.1}", (k * steps / 4) as f64, f.defects(), f.contour_winding(45.0), f.energy());
    }
    println!();
}

fn main() {
    // Dipole gas: eight +1/-1 pairs, so annihilation is possible and net charge is 0.
    let mut dipoles = Vec::new();
    let mut same = Vec::new();
    for a in 0..8 {
        let ang = 2.0 * PI * a as f64 / 8.0;
        let (cx, cy) = (50.0 + 20.0 * ang.cos(), 50.0 + 20.0 * ang.sin());
        dipoles.push((cx - 3.0, cy, 1));
        dipoles.push((cx + 3.0, cy, -1));
    }
    for a in 0..16 {
        let ang = 2.0 * PI * a as f64 / 16.0;
        same.push((50.0 + 25.0 * ang.cos(), 50.0 + 25.0 * ang.sin(), 1));
    }
    run("dipoles  ", dipoles, 2000);
    run("same-sign", same, 2000);
}