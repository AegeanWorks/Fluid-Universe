//! DH-4 trajectory test: time-resolved, seed-resolved and stiffness-resolved
//! response of the family shape to the two minimal Z3-preserving texture
//! operators (ADR-336/338).
//!
//! Three spectator fields `lambda_k(x)` carry the circulant family matrix; the
//! shape `r = c/a` and phase are read by a k-DFT over the interior sites. A
//! confining potential anchors the DH-3 vacuum shape; the texture operator
//! tilts it:
//!
//!   op 1: `g * T(x) * (l1^2 + l2^2 - 2 l0^2)`  with T = local Z3 order or wall
//!   op 2: `g * |grad n|^2(x) * (l0^2 + l1^2 + l2^2)`
//!
//! For each frozen background the example prints the response `r(g)` and the
//! linear slope `K = d(r - r0)/dg` through the origin. The DH-4 signal for a
//! pair of backgrounds is the slope difference; this example only emits the
//! per-background rows and slopes.
//!
//! Usage:
//!   dh4_transfer_trajectory <N> <mu2> <u> <kappa> <gs_csv> <label|dir|chunk>...
//! Example:
//!   dh4_transfer_trajectory 64 1 5 0.5 0.01,0.05 \
//!     smooth|C:/.../ctrl_analytic_s1|10 quench_t3|C:/.../n64q_clean|10
//!
//! Prints CSV: label,chunk,t,op,measure,mu2,u,kappa,g,r,a,c,phase,wall,z3w
//! and slope rows: K,label,op,measure,mu2,u,kappa,K,r0,nonlin_0p05,wall,z3w

use fluid_universe::simulation::Field3;
use std::f64::consts::PI;

const LENGTH: f64 = 10.0;
const A_VAC: f64 = 0.803018;
const R_VAC: f64 = 0.70710;
const DT: f64 = 0.05;
const SWEEPS: usize = 200;

fn load_checkpoint(path: &str, n: usize) -> Field3 {
    let bytes = std::fs::read(path).expect("read checkpoint");
    let count = n * n * n;
    assert_eq!(bytes.len(), count * 3 * 8, "checkpoint size mismatch");
    let mut data = vec![[0.0; 3]; count];
    for (i, slot) in data.iter_mut().enumerate() {
        for c in 0..3 {
            let off = (i * 3 + c) * 8;
            slot[c] = f64::from_le_bytes(bytes[off..off + 8].try_into().unwrap());
        }
    }
    Field3 { n, dx: LENGTH / n as f64, data }
}

fn idx(n: usize, x: usize, y: usize, z: usize) -> usize {
    (x * n + y) * n + z
}

fn vacuum_label(a: f64, b: f64) -> usize {
    let phi = b.atan2(a);
    let step = 2.0 * PI / 3.0;
    let shifted = (phi + PI / 3.0).rem_euclid(2.0 * PI);
    ((shifted / step).floor() as i64 % 3) as usize
}

/// Per-site local texture measures: (local Z3 order, local label wall,
/// |grad n|^2), each averaged over the six periodic neighbours plus the site.
fn texture_measures(field: &Field3) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = field.n;
    let count = n * n * n;
    let mut z3w = vec![0.0; count];
    let mut wall = vec![0.0; count];
    let mut grad2 = vec![0.0; count];
    let neighbours = |i: usize| -> Vec<usize> {
        let x = i / (n * n);
        let y = (i / n) % n;
        let z = i % n;
        vec![
            idx(n, (x + 1) % n, y, z),
            idx(n, (x + n - 1) % n, y, z),
            idx(n, x, (y + 1) % n, z),
            idx(n, x, (y + n - 1) % n, z),
            idx(n, x, y, (z + 1) % n),
            idx(n, x, y, (z + n - 1) % n),
        ]
    };
    for i in 0..count {
        let nb = neighbours(i);
        let mut re = 0.0;
        let mut im = 0.0;
        let mut wsum = 0.0;
        let mut labels = [0usize; 7];
        let mut g2 = 0.0;
        let here = field.data[i];
        labels[0] = vacuum_label(here[0], here[1]);
        for (j, &o) in nb.iter().enumerate() {
            let v = field.data[o];
            let rho2 = v[0] * v[0] + v[1] * v[1];
            let phi = v[1].atan2(v[0]);
            re += rho2 * (3.0 * phi).cos();
            im += rho2 * (3.0 * phi).sin();
            wsum += rho2;
            labels[j + 1] = vacuum_label(v[0], v[1]);
            for c in 0..3 {
                let d = here[c] - v[c];
                g2 += d * d;
            }
        }
        z3w[i] = if wsum > 0.0 {
            (re * re + im * im).sqrt() / wsum
        } else {
            0.0
        };
        let differing = labels.iter().skip(1).filter(|&&l| l != labels[0]).count();
        wall[i] = differing as f64 / 6.0;
        grad2[i] = g2 / 6.0;
    }
    (z3w, wall, grad2)
}

/// Relax the three spectator fields on a frozen background and return
/// (r, a, c, phase) read by the k-DFT over interior sites.
fn relax(
    n: usize,
    t_field: &[f64],
    op: u8,
    g: f64,
    mu2: f64,
    u: f64,
    kappa: f64,
) -> (f64, f64, f64, f64) {
    let count = n * n * n;
    let c0 = R_VAC * A_VAC;
    let mut lam = [vec![0.0f64; count], vec![0.0f64; count], vec![0.0f64; count]];
    for k in 0..3 {
        let angle = 2.0 * PI * k as f64 / 3.0;
        let value = A_VAC + 2.0 * c0 * angle.cos();
        lam[k].iter_mut().for_each(|v| *v = value);
    }
    let target = [lam[0].clone(), lam[1].clone(), lam[2].clone()];
    let neighbour_sum = |field: &[f64], i: usize| -> f64 {
        let x = i / (n * n);
        let y = (i / n) % n;
        let z = i % n;
        let mut sum = 0.0;
        for (dx, dy, dz) in [
            (1i64, 0i64, 0i64),
            (-1, 0, 0),
            (0, 1, 0),
            (0, -1, 0),
            (0, 0, 1),
            (0, 0, -1),
        ] {
            let nx = ((x as i64 + dx).rem_euclid(n as i64)) as usize;
            let ny = ((y as i64 + dy).rem_euclid(n as i64)) as usize;
            let nz = ((z as i64 + dz).rem_euclid(n as i64)) as usize;
            sum += field[idx(n, nx, ny, nz)];
        }
        sum
    };
    for _ in 0..SWEEPS {
        for k in 0..3 {
            let mut next = lam[k].clone();
            for i in 0..count {
                let l = lam[k][i];
                let d = l - target[k][i];
                let lap = neighbour_sum(&lam[k], i) - 6.0 * l;
                let mut grad = -kappa * lap + mu2 * d + u * d * d * d;
                let t = t_field[i];
                grad += match op {
                    1 => {
                        let df = if k == 0 { -4.0 * l } else { 2.0 * l };
                        g * t * df
                    }
                    _ => 2.0 * g * t * l,
                };
                next[i] = l - DT * grad;
            }
            lam[k] = next;
        }
    }
    let mut sum_a = 0.0;
    let mut sum_re = 0.0;
    let mut sum_im = 0.0;
    let mut used = 0.0;
    for i in 0..count {
        let x = i / (n * n);
        let y = (i / n) % n;
        let z = i % n;
        if x < 2 || y < 2 || z < 2 || x + 2 >= n || y + 2 >= n || z + 2 >= n {
            continue;
        }
        sum_a += (lam[0][i] + lam[1][i] + lam[2][i]) / 3.0;
        let mut re = 0.0;
        let mut im = 0.0;
        for k in 0..3 {
            let angle = -2.0 * PI * k as f64 / 3.0;
            re += lam[k][i] * angle.cos();
            im += lam[k][i] * angle.sin();
        }
        sum_re += re / 3.0;
        sum_im += im / 3.0;
        used += 1.0;
    }
    let a = sum_a / used;
    let re = sum_re / used;
    let im = sum_im / used;
    let c = (re * re + im * im).sqrt();
    (c / a, a, c, im.atan2(re))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(
        args.len() >= 7,
        "usage: dh4_transfer_trajectory <N> <mu2> <u> <kappa> <gs_csv> <label|dir|chunk>..."
    );
    let n: usize = args[1].parse().expect("N");
    let mu2: f64 = args[2].parse().expect("mu2");
    let u: f64 = args[3].parse().expect("u");
    let kappa: f64 = args[4].parse().expect("kappa");
    let gs: Vec<f64> = args[5]
        .split(',')
        .map(|s| s.parse().expect("g"))
        .collect();
    assert!(!gs.is_empty(), "at least one g");
    let mut specs: Vec<(String, String, String)> = Vec::new();
    for spec in &args[6..] {
        let parts: Vec<&str> = spec.split('|').collect();
        assert_eq!(parts.len(), 3, "spec must be label|dir|chunk: {spec}");
        specs.push((
            parts[0].to_string(),
            parts[1].to_string(),
            parts[2].to_string(),
        ));
    }
    println!("# DH-4 trajectory test: spectator-root transfer response on frozen backgrounds.");
    println!("# op 0 = baseline (g=0 control); op 1 = g*T*(l1^2+l2^2-2l0^2); op 2 = g*|grad n|^2*sum l^2.");
    println!("# columns: label,chunk,t,op,measure,mu2,u,kappa,g,r,a,c,phase,wall,z3w");
    for (label, dir, chunk_s) in &specs {
        let chunk: usize = chunk_s.parse().expect("chunk");
        let t = chunk as f64 * 0.3;
        let field = load_checkpoint(&format!("{dir}/field_{chunk}.bin"), n);
        let (z3w, wall, grad2) = texture_measures(&field);
        let count = (n * n * n) as f64;
        let mean_wall = wall.iter().sum::<f64>() / count;
        let mean_z3w = z3w.iter().sum::<f64>() / count;
        // g=0 control (same relaxation, no tilt): must return R_VAC.
        let (r0, a0, c0, p0) = relax(n, &z3w, 1, 0.0, mu2, u, kappa);
        println!(
            "{label},{chunk},{t:.1},0,none,{mu2},{u},{kappa},0.00,{r0:.6},{a0:.6},{c0:.6},{p0:.6},{mean_wall:.4},{mean_z3w:.4}"
        );
        for (op, measure, t_field) in [
            (1u8, "z3w", &z3w),
            (1u8, "wall", &wall),
            (2u8, "grad2", &grad2),
        ] {
            let mut rs = Vec::new();
            let mut gs_used = Vec::new();
            for &g in &gs {
                let (r, a, c, phase) = relax(n, t_field, op, g, mu2, u, kappa);
                println!(
                    "{label},{chunk},{t:.1},{op},{measure},{mu2},{u},{kappa},{g:.5},{r:.6},{a:.6},{c:.6},{phase:.6},{mean_wall:.4},{mean_z3w:.4}"
                );
                rs.push(r);
                gs_used.push(g);
            }
            let sgg: f64 = gs_used.iter().map(|g| g * g).sum();
            let kg: f64 = gs_used
                .iter()
                .zip(rs.iter())
                .map(|(g, r)| g * (r - r0))
                .sum();
            let k_slope = if sgg > 0.0 { kg / sgg } else { 0.0 };
            let nonlin = gs_used
                .iter()
                .zip(rs.iter())
                .map(|(g, r)| ((r - r0) - k_slope * g).abs())
                .fold(0.0_f64, f64::max);
            println!(
                "K,{label},{op},{measure},{mu2},{u},{kappa},{k_slope:.6},{r0:.6},{nonlin:.6},{mean_wall:.4},{mean_z3w:.4}"
            );
        }
    }
}
