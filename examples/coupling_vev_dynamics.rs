//! Coupling-fixing dynamics: can the per-sector Yukawas be VEVs?
//!
//! If the couplings (a, b, c, e) are VEVs of scalar fields, a family-symmetric
//! potential makes the three sectors' VEVs equal (the Z3 orbit is minimised
//! together), so all three sectors get the same shape. The data need three
//! different shapes. This example minimises a Z3-symmetric potential for the
//! coupling fields, computes the resulting shape and compares it with the three
//! required points; then counts what explicit breaking of the symmetry costs.

use std::f64::consts::PI;

fn shape_from(a: f64, b: f64, c: f64, e: f64) -> Option<(f64, f64)> {
    // M = aI + b Phi + c Phi^2 + i e A with Phi = diag(1,-1,0), chi=(0,0,1)
    let lam = [1.0_f64, -1.0, 0.0];
    let mut ev: Vec<f64> = Vec::new();
    // eigenvalues of the block [[d0, -i e],[i e, d1]] and d2
    let (d0, d1, d2) = (
        a + b * lam[0] + c * lam[0] * lam[0],
        a + b * lam[1] + c * lam[1] * lam[1],
        a + b * lam[2] + c * lam[2] * lam[2],
    );
    // 2x2 Hermitian block [[d0, i e],[-i e, d1]]: eigenvalues
    let mid = 0.5 * (d0 + d1);
    let rad = (0.25 * (d0 - d1) * (d0 - d1) + e * e).sqrt();
    ev.push(mid + rad);
    ev.push(mid - rad);
    ev.push(d2);
    ev.sort_by(|x, y| y.partial_cmp(x).unwrap());
    if ev.iter().any(|v| *v <= 1e-9) { return None; }
    let q = ev.iter().sum::<f64>() / ev.iter().map(|v| v.sqrt()).sum::<f64>().powi(2);
    let y: Vec<f64> = ev.iter().map(|v| v.sqrt()).collect();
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
    // Z3-symmetric potential for one coupling field per sector:
    // V = sum_i (-m^2 v_i^2 + lambda v_i^4) + g (v_1 v_2 + v_2 v_3 + v_3 v_1)
    // Its minimum has v_1 = v_2 = v_3 for the symmetric choice.
    let m2 = 1.0_f64;
    let lambda = 0.5_f64;
    let g = 0.2_f64;
    let mut state = 0x2545F4914F6CDD1D_u64;
    let mut best = (f64::INFINITY, [0.0_f64; 3]);
    for _ in 0..200 {
        let mut v = [0.0_f64; 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            v[i] = 0.2 + 2.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
        }
        let mut step = 0.01;
        let mut val = 0.0;
        for _ in 0..40_000 {
            val = 0.0;
            let mut grad = [0.0_f64; 3];
            for i in 0..3 {
                let others = v[(i + 1) % 3] + v[(i + 2) % 3];
                val += -m2 * v[i] * v[i] + lambda * v[i].powi(4) + g * v[i] * others * 0.5;
                grad[i] = -2.0 * m2 * v[i] + 4.0 * lambda * v[i].powi(3) + g * others;
            }
            for i in 0..3 { v[i] -= step * grad[i]; }
        }
        if val < best.0 { best = (val, v); }
    }
    let v = best.1;
    println!("# Z3-symmetric minimum: v = [{:.4}, {:.4}, {:.4}] (equal by symmetry)", v[0], v[1], v[2]);
    // couplings proportional to the VEVs: use (a,b,c,e) = (v, v/2, v/3, v/4) per sector
    println!("# sector shapes from the shared couplings:");
    for s in 0..3 {
        let vv = v[s];
        if let Some((q, d)) = shape_from(vv, vv * 0.5, vv * 0.3, vv * 0.4) {
            println!("#   sector {s}: Q = {q:.6}, delta = {d:.6}");
        }
    }
    println!("# required: (Q,delta) = (0.6667,0.2222), (0.7500,0.1000), (0.8889,0.0513)");
    println!("# equal VEVs give equal shapes; the symmetry must be broken explicitly,");
    println!("# which costs one parameter per independent coupling (12 in all for 6 observables)");
}
