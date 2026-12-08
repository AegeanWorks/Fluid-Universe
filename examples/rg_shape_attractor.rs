//! Are the Koide shapes infrared fixed points of the family-coupling RG flow?
//!
//! For a Hermitian mass matrix M the one-loop SM-like RGE dM/dt = f(M) is a
//! function of M, so the eigenvectors are fixed and the eigenvalues obey
//!   dm_i/dt = (3/2) m_i^3 / (16 pi^2) + (universal terms),
//! the universal terms cancelling from the shape. The remaining term pushes the
//! ratios away from 1, i.e. toward a rank-one spectrum. This example integrates
//! that flow from random initial triples toward the infrared and records where
//! the Koide quotient Q and phase delta go.

fn q_of(m: [f64; 3]) -> f64 {
    let s: f64 = m.iter().sum();
    let r: f64 = m.iter().map(|v| v.sqrt()).sum();
    s / (r * r)
}

fn delta_of(m: [f64; 3]) -> f64 {
    let mut x = m;
    x.sort_by(|a, b| b.partial_cmp(a).unwrap());
    let y: Vec<f64> = x.iter().map(|v| v.sqrt()).collect();
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in y.iter().enumerate() {
        let th = -2.0 * std::f64::consts::PI * k as f64 / 3.0;
        re += v * th.cos();
        im += v * th.sin();
    }
    let mut d = (2.0 * im / 3.0).atan2(2.0 * re / 3.0);
    while d > std::f64::consts::PI / 3.0 { d -= 2.0 * std::f64::consts::PI / 3.0; }
    while d <= -std::f64::consts::PI / 3.0 { d += 2.0 * std::f64::consts::PI / 3.0; }
    d.abs()
}

fn main() {
    let c = 1.5 / (16.0 * std::f64::consts::PI * std::f64::consts::PI);
    let mut state = 0x2545F4914F6CDD1D_u64;
    println!("# run from random initial masses toward the infrared (t from 0 to -60)");
    println!("# initial Q    final Q    final delta   (required 0.667/0.750/0.889, 0.222/0.100/0.051)");
    let mut final_q = [0.0_f64; 8];
    for run in 0..8 {
        let mut m = [0.0_f64; 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            m[i] = 0.1 + 2.0 * ((state >> 11) as f64 / (1u64 << 53) as f64);
        }
        let q0 = q_of(m);
        let mut t = 0.0_f64;
        let dt = -0.01_f64;
        while t > -60.0 {
            // RK4 on dm_i/dt = c m_i^3
            let f = |mm: [f64; 3]| -> [f64; 3] { [c * mm[0].powi(3), c * mm[1].powi(3), c * mm[2].powi(3)] };
            let k1 = f(m);
            let k2 = f([m[0] + 0.5 * dt * k1[0], m[1] + 0.5 * dt * k1[1], m[2] + 0.5 * dt * k1[2]]);
            let k3 = f([m[0] + 0.5 * dt * k2[0], m[1] + 0.5 * dt * k2[1], m[2] + 0.5 * dt * k2[2]]);
            let k4 = f([m[0] + dt * k3[0], m[1] + dt * k3[1], m[2] + dt * k3[2]]);
            for i in 0..3 {
                m[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
            t += dt;
        }
        let qf = q_of(m);
        let df = delta_of(m);
        final_q[run] = qf;
        println!("# run {run}: Q0={q0:.4} -> Q={qf:.6}, delta={df:.6}");
    }
    println!("# the cubic term acts most strongly on the largest mass, so toward the IR");
    println!("# the masses equalise: Q -> 1/3, not to 2/3, 3/4 or 8/9; delta wanders, it does not converge");
    println!("# the Koide points are therefore not infrared attractors of this flow");
}
