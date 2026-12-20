//! Chunked domain-structure run; N defaults to 64 and can be given as the 5th argument.
//!
//! Usage: hopfion_n64_domains <dir> <chunk> [quench|periodic|mix] [seed] [N] [eps].
//! `mix` seeds the smooth analytic field plus `eps` times an isotropic Gaussian
//! noise direction at each interior site (the DH-2 basin-boundary test).
//! Each invocation runs 600 raw gradient steps at dt=5e-4 (t=0.3 per chunk),
//! prints the production metrics, and saves field_<chunk>.bin in the same
//! site-major f64 format as the long drivers. The recorded N=64 production
//! rows are the control; this driver only adds the intermediate checkpoints.

use fluid_universe::simulation::{
    analytic_field, energy_terms, force_field, hopf_charge_spectral, normalize_field, z3_order,
    Field3,
};
use std::time::Instant;

const DEFAULT_N: usize = 64;
const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;
const STEPS: usize = 600;
const CHUNKS: usize = 2300;

fn tangential_force(field: &Field3) -> Vec<[f64; 3]> {
    let force = force_field(field, MU, 1.0, 1.0);
    force
        .iter()
        .zip(field.data.iter())
        .map(|(fv, nv)| {
            let radial = fv[0] * nv[0] + fv[1] * nv[1] + fv[2] * nv[2];
            [fv[0] - radial * nv[0], fv[1] - radial * nv[1], fv[2] - radial * nv[2]]
        })
        .collect()
}

fn max_bond(field: &Field3) -> f64 {
    let n = field.n;
    let idx = |x: usize, y: usize, z: usize| (x * n + y) * n + z;
    let mut worst = 0.0_f64;
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                let here = field.data[idx(x, y, z)];
                for (nx, ny, nz) in [
                    ((x + 1) % n, y, z),
                    (x, (y + 1) % n, z),
                    (x, y, (z + 1) % n),
                ] {
                    let other = field.data[idx(nx, ny, nz)];
                    for c in 0..3 {
                        worst = worst.max((here[c] - other[c]).abs());
                    }
                }
            }
        }
    }
    worst
}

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

fn save_checkpoint(path: &str, field: &Field3) {
    let mut bytes = Vec::with_capacity(field.data.len() * 24);
    for v in &field.data {
        for c in 0..3 {
            bytes.extend_from_slice(&v[c].to_le_bytes());
        }
    }
    std::fs::write(path, bytes).expect("write checkpoint");
}

/// Deterministic random unit field for a quench: white-noise interior,
/// [0,0,1] on the masked boundary shell.
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E3779B97F4A7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}

fn random_field(seed: u64, periodic: bool, n: usize) -> Field3 {    let mut state = seed;
    // Isotropic Gaussian direction (Box-Muller). Independent uniform
    // [-1,1] components are NOT isotropic: their azimuth is biased toward
    // the square diagonals, and the two diagonal peaks land in the vacuum-0
    // bin. See ADR-318.
    let mut gauss = || {
        let z = splitmix64(&mut state);
        let u1 = (z as f64 + 0.5) / (u64::MAX as f64 + 1.0);
        let z = splitmix64(&mut state);
        let u2 = (z as f64 + 0.5) / (u64::MAX as f64 + 1.0);
        let r = (-2.0 * u1.ln()).sqrt();
        let t = 2.0 * std::f64::consts::PI * u2;
        (r * t.cos(), r * t.sin())
    };
    let mut data = vec![[0.0; 3]; n * n * n];
    for (i, v) in data.iter_mut().enumerate() {
        let x = i / (n * n);
        let y = (i / n) % n;
        let z = i % n;
        if !periodic && (x == 0 || y == 0 || z == 0 || x == n - 1 || y == n - 1 || z == n - 1) {
            *v = [0.0, 0.0, 1.0];
            continue;
        }
        let mut a = {
            let (x0, x1) = gauss();
            let (x2, _) = gauss();
            [x0, x1, x2]
        };
        let m = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        if m > 1e-12 {
            for c in 0..3 {
                a[c] /= m;
            }
        } else {
            a = [0.0, 0.0, 1.0];
        }
        *v = a;
    }
    Field3 { n, dx: LENGTH / n as f64, data }
}

/// Smooth analytic seed plus `eps` times an isotropic Gaussian noise
/// direction per interior site; the fixed [0,0,1] boundary is untouched.
fn mixed_field(seed: u64, eps: f64, n: usize) -> Field3 {
    let mut field = analytic_field(n, LENGTH, false);
    let mut state = seed;
    let mut gauss = || {
        let z = splitmix64(&mut state);
        let u1 = (z as f64 + 0.5) / (u64::MAX as f64 + 1.0);
        let z = splitmix64(&mut state);
        let u2 = (z as f64 + 0.5) / (u64::MAX as f64 + 1.0);
        let r = (-2.0 * u1.ln()).sqrt();
        let t = 2.0 * std::f64::consts::PI * u2;
        (r * t.cos(), r * t.sin())
    };
    for (i, v) in field.data.iter_mut().enumerate() {
        let x = i / (n * n);
        let y = (i / n) % n;
        let z = i % n;
        if x == 0 || y == 0 || z == 0 || x == n - 1 || y == n - 1 || z == n - 1 {
            continue;
        }
        let (x0, x1) = gauss();
        let (x2, _) = gauss();
        v[0] += eps * x0;
        v[1] += eps * x1;
        v[2] += eps * x2;
    }
    field
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() >= 3, "usage: hopfion_n64_domains <dir> <chunk> [quench|shell|periodic|mix] [seed] [N] [eps]");
    let dir = args[1].clone();
    let chunk: usize = args[2].parse().expect("chunk index");
    assert!((1..=CHUNKS).contains(&chunk), "chunk must be 1..={CHUNKS}");
    // `quench`/`periodic` are fully periodic: white-noise interior everywhere and
    // every site updated. `shell` is the Dirichlet variant: a frozen [0,0,1]
    // boundary shell and interior-only update. `mix` keeps its frozen shell by
    // design (the DH-2 basin sweep). Before ADR-342 the shell was tied to the
    // `quench` name, which silently froze the outer layer of the continuation
    // runs and made the mode ambiguous.
    let mode = args.get(3).map(String::as_str).unwrap_or("analytic");
    let quench = mode == "quench";
    let periodic = mode == "periodic";
    let mix = mode == "mix";
    let frozen_shell = mode == "shell" || mix;
    let seed: u64 = args.get(4).and_then(|v| v.parse().ok()).unwrap_or(1);
    let n: usize = args.get(5).and_then(|v| v.parse().ok()).unwrap_or(DEFAULT_N);
    let eps: f64 = args.get(6).and_then(|v| v.parse().ok()).unwrap_or(0.0);
    std::fs::create_dir_all(&dir).expect("create checkpoint dir");
    let started = Instant::now();
    let mut field = if chunk == 1 {
        let mut f = if mix {
            mixed_field(seed, eps, n)
        } else if quench || periodic || mode == "shell" {
            random_field(seed, !frozen_shell, n)
        } else {
            analytic_field(n, LENGTH, false)
        };
        normalize_field(&mut f);
        f
    } else {
        load_checkpoint(&format!("{dir}/field_{}.bin", chunk - 1), n)
    };
    let energy_start = energy_terms(&field, MU, 1.0, 1.0).total;
    for _ in 0..STEPS {
        let force = tangential_force(&field);
        for site in 0..field.data.len() {
            let i = site / (n * n);
            let j = (site / n) % n;
            let k = site % n;
            if frozen_shell && (i == 0 || j == 0 || k == 0 || i == n - 1 || j == n - 1 || k == n - 1) {
                continue;
            }
            for c in 0..3 {
                field.data[site][c] -= DT * force[site][c];
            }
        }
        normalize_field(&mut field);
    }
    let terms = energy_terms(&field, MU, 1.0, 1.0);
    let h = hopf_charge_spectral(&field);
    let z3 = z3_order(&field);
    let force_rms = {
        let force = tangential_force(&field);
        (force
            .iter()
            .map(|v| v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
            .sum::<f64>()
            / (force.len() as f64 * 3.0))
            .sqrt()
    };
    let bond = max_bond(&field);
    let drift = (terms.total - energy_start).abs() / energy_start.max(1.0);
    println!(
        "chunk={chunk} t={:.1} E={:.9} H={h:.9} Z3={z3:.9} force_rms={force_rms:.9} max_bond={bond:.9} drift={drift:.9} elapsed_s={:.1}",
        chunk as f64 * 0.3,
        terms.total,
        started.elapsed().as_secs_f64()
    );
    save_checkpoint(&format!("{dir}/field_{chunk}.bin"), &field);
}
