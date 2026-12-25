//! Resolved (low-passed) observables of the completed N=160 FN+Z3
//! stationarity run (n160q_stat, chunks 59..90; ADR-403 follow-up, wave 35).
//!
//! The full-band force_rms and chunk_drift at t=40..45 are computed on a field
//! whose max_bond exceeds 0.5 from chunk 69 (t=34.5), so they mix the resolved
//! core with the unresolved high-k tail. The low-pass Hopf charge (ADR-403)
//! showed the unit charge lives in kc <= 64. Here the same observables are
//! recomputed on the field and on the tangential force low-passed at kc = 48
//! (main) and kc = 32 (cutoff sensitivity): the spectral low-pass zeroes every
//! Fourier mode with max(|kx|,|ky|,|kz|) > kc (same convention as
//! hopf_charge_lowpass; the FFT is a radix-2/5 transform, N = 160 = 5 * 32).
//!
//! Output (stdout is results/z3_ordering_n160_resolved.csv):
//!   chunk rows: chunk,t,E_full,E32,E48,frac48,E2_48,E4_48,V_48,Z3_full,
//!     Z3_48,Z3_32,wall_full,wall_48,wall_32,bond_full,bond_48,bond_32,
//!     force_full,force_48,force_32
//!   drift rows (consecutive pairs in the chunk list):
//!     pair,t,drift_full,drift_32,drift_48
//!     with drift = (E_prev - E_cur) / (0.5 * E_prev), the relative energy
//!     change per unit t over the chunk.
//!
//! The wall is the label-wall fraction of z3_domain_metrics (mean over the
//! three axes of the fraction of 6-neighbour pairs whose vacuum label
//! differs); it is phase-noise sensitive once high-k modes are removed and is
//! reported for the record only.
//!
//! Usage: z3_ordering_n160_resolved <checkpoint_dir> [chunk,chunk,...]
//!        (default chunks 59,60,69,70,79,80,89,90)

use fluid_universe::fft::signed_k;
use fluid_universe::simulation::{energy_terms, force_field, z3_order, Field3};
use std::f64::consts::PI;

const MU: f64 = 20.0;
const LENGTH: f64 = 10.0;
const DT_CHUNK: f64 = 0.5;
const KC_MAIN: i32 = 48;
const KC_ALT: i32 = 32;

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
    Field3 {
        n,
        dx: LENGTH / n as f64,
        data,
    }
}

/// Complex FFT along one line for n = 5 * 2^m (radix-5 split of five
/// stride-5 subsequences through the crate radix-2 FFT and a radix-5
/// combine) or n = 2^m (crate radix-2 FFT). Same sign/scaling convention:
/// forward exp(-2 pi i k/n), inverse exp(+2 pi i k/n)/n.
fn fft1d_radix5(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    if n.is_power_of_two() {
        fluid_universe::fft::fft1d(re, im, inverse);
        return;
    }
    assert!(
        n % 5 == 0 && (n / 5).is_power_of_two(),
        "fft1d_radix5: n must be 5*2^m or 2^m"
    );
    let m = n / 5;
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut parts: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(5);
    for q in 0..5 {
        let mut sr: Vec<f64> = (0..m).map(|k| re[q + 5 * k]).collect();
        let mut si: Vec<f64> = (0..m).map(|k| im[q + 5 * k]).collect();
        fluid_universe::fft::fft1d(&mut sr, &mut si, inverse);
        parts.push((sr, si));
    }
    let scale = if inverse { 1.0 / 5.0 } else { 1.0 };
    for k in 0..n {
        let km = k % m;
        let a = sign * 2.0 * PI * k as f64 / n as f64;
        let (wr, wi) = (a.cos(), a.sin());
        let mut acc_r = parts[0].0[km];
        let mut acc_i = parts[0].1[km];
        let (mut pr, mut pi_) = (1.0_f64, 0.0_f64);
        for q in 1..5 {
            let nr = pr * wr - pi_ * wi;
            let ni = pr * wi + pi_ * wr;
            pr = nr;
            pi_ = ni;
            acc_r += parts[q].0[km] * pr - parts[q].1[km] * pi_;
            acc_i += parts[q].0[km] * pi_ + parts[q].1[km] * pr;
        }
        re[k] = scale * acc_r;
        im[k] = scale * acc_i;
    }
}

fn fft3d_radix5(re: &mut [f64], im: &mut [f64], n: usize, inverse: bool) {
    let count = n * n * n;
    assert_eq!(re.len(), count);
    assert_eq!(im.len(), count);
    let at = |x: usize, y: usize, z: usize| (x * n + y) * n + z;
    // axis 0
    {
        let mut lr = vec![0.0; n];
        let mut li = vec![0.0; n];
        for y in 0..n {
            for z in 0..n {
                for x in 0..n {
                    lr[x] = re[at(x, y, z)];
                    li[x] = im[at(x, y, z)];
                }
                fft1d_radix5(&mut lr, &mut li, inverse);
                for x in 0..n {
                    re[at(x, y, z)] = lr[x];
                    im[at(x, y, z)] = li[x];
                }
            }
        }
    }
    // axis 1
    {
        let mut lr = vec![0.0; n];
        let mut li = vec![0.0; n];
        for x in 0..n {
            for z in 0..n {
                for y in 0..n {
                    lr[y] = re[at(x, y, z)];
                    li[y] = im[at(x, y, z)];
                }
                fft1d_radix5(&mut lr, &mut li, inverse);
                for y in 0..n {
                    re[at(x, y, z)] = lr[y];
                    im[at(x, y, z)] = li[y];
                }
            }
        }
    }
    // axis 2
    for x in 0..n {
        for y in 0..n {
            let base = (x * n + y) * n;
            fft1d_radix5(&mut re[base..base + n], &mut im[base..base + n], inverse);
        }
    }
}

/// Spectral low-pass of a 3-component real field in place: keep only modes
/// with max(|kx|,|ky|,|kz|) <= kc.
fn lowpass(data: &mut [[f64; 3]], n: usize, kc: i32) {
    let count = n * n * n;
    let mut re = vec![0.0_f64; count];
    let mut im = vec![0.0_f64; count];
    let mask: Vec<bool> = (0..count)
        .map(|slot| {
            let x = slot / (n * n);
            let y = (slot / n) % n;
            let z = slot % n;
            let kx = signed_k(x, n) as i32;
            let ky = signed_k(y, n) as i32;
            let kz = signed_k(z, n) as i32;
            kx.abs().max(ky.abs()).max(kz.abs()) <= kc
        })
        .collect();
    for component in 0..3 {
        for slot in 0..count {
            re[slot] = data[slot][component];
            im[slot] = 0.0;
        }
        fft3d_radix5(&mut re, &mut im, n, false);
        for slot in 0..count {
            if !mask[slot] {
                re[slot] = 0.0;
                im[slot] = 0.0;
            }
        }
        fft3d_radix5(&mut re, &mut im, n, true);
        for slot in 0..count {
            data[slot][component] = re[slot];
        }
    }
}

fn tangential_force(field: &Field3) -> Vec<[f64; 3]> {
    let force = force_field(field, MU, 1.0, 1.0);
    force
        .iter()
        .zip(field.data.iter())
        .map(|(fv, nv)| {
            let radial = fv[0] * nv[0] + fv[1] * nv[1] + fv[2] * nv[2];
            [
                fv[0] - radial * nv[0],
                fv[1] - radial * nv[1],
                fv[2] - radial * nv[2],
            ]
        })
        .collect()
}

fn rms_force(force: &[[f64; 3]]) -> f64 {
    (force
        .iter()
        .map(|v| v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
        .sum::<f64>()
        / (force.len() as f64 * 3.0))
        .sqrt()
}

/// Label-wall fraction (z3_domain_metrics definition).
fn wall(field: &Field3) -> f64 {
    let n = field.n;
    let sites = (n * n * n) as f64;
    let step = 2.0 * PI / 3.0;
    let mut labels = vec![0u8; n * n * n];
    for (i, v) in field.data.iter().enumerate() {
        let phi = v[1].atan2(v[0]);
        let shifted = (phi + PI / 3.0).rem_euclid(2.0 * PI);
        let k = ((shifted / step).floor() as i64 % 3) as u8;
        labels[i] = k;
    }
    let mut total = 0.0;
    for axis in 0..3 {
        let stride = n.pow(axis as u32);
        let period = stride * n;
        let mut differing = 0u64;
        for i in 0..n * n * n {
            let coord = (i / stride) % n;
            let next = if coord + 1 == n {
                i + stride - period
            } else {
                i + stride
            };
            if labels[i] != labels[next] {
                differing += 1;
            }
        }
        total += differing as f64 / sites;
    }
    total / 3.0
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

#[derive(Clone, Debug)]
struct Row {
    chunk: usize,
    t: f64,
    e_full: f64,
    e32: f64,
    e48: f64,
    e2_48: f64,
    e4_48: f64,
    v_48: f64,
    z3_full: f64,
    z3_48: f64,
    z3_32: f64,
    wall_full: f64,
    wall_48: f64,
    wall_32: f64,
    bond_full: f64,
    bond_48: f64,
    bond_32: f64,
    force_full: f64,
    force_48: f64,
    force_32: f64,
}

fn measure(dir: &str, chunk: usize, n: usize) -> Row {
    let field = load_checkpoint(&format!("{dir}/field_{chunk}.bin"), n);
    let e_full = energy_terms(&field, MU, 1.0, 1.0);
    let z3_full = z3_order(&field);
    let wall_full = wall(&field);
    let bond_full = max_bond(&field);
    let mut force = tangential_force(&field);
    let force_full = rms_force(&force);

    let mut f32 = field.clone();
    lowpass(&mut f32.data, n, KC_ALT);
    let e32 = energy_terms(&f32, MU, 1.0, 1.0);
    let z3_32 = z3_order(&f32);
    let wall_32 = wall(&f32);
    let bond_32 = max_bond(&f32);

    let mut f48 = field.clone();
    lowpass(&mut f48.data, n, KC_MAIN);
    let e48 = energy_terms(&f48, MU, 1.0, 1.0);
    let z3_48 = z3_order(&f48);
    let wall_48 = wall(&f48);
    let bond_48 = max_bond(&f48);

    let mut force32 = force.clone();
    lowpass(&mut force32, n, KC_ALT);
    let force_32 = rms_force(&force32);

    lowpass(&mut force, n, KC_MAIN);
    let force_48 = rms_force(&force);

    Row {
        chunk,
        t: chunk as f64 * DT_CHUNK,
        e_full: e_full.total,
        e32: e32.total,
        e48: e48.total,
        e2_48: e48.e2,
        e4_48: e48.e4,
        v_48: e48.potential,
        z3_full,
        z3_48,
        z3_32,
        wall_full,
        wall_48,
        wall_32,
        bond_full,
        bond_48,
        bond_32,
        force_full,
        force_48,
        force_32,
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let dir = args
        .get(1)
        .cloned()
        .unwrap_or_else(|| "n160q_stat".to_string());
    let chunk_spec = args
        .get(2)
        .cloned()
        .unwrap_or_else(|| "59,60,69,70,79,80,89,90".to_string());
    let chunks: Vec<usize> = chunk_spec
        .split(',')
        .map(|s| s.trim().parse::<usize>().expect("chunk index"))
        .collect();
    let n = 160usize;
    let mut rows: Vec<Row> = Vec::new();
    for &chunk in &chunks {
        let r = measure(&dir, chunk, n);
        rows.push(r);
    }
    println!("# Resolved (low-passed) observables of the completed N=160 FN+Z3 run (n160q_stat, ADR-403 follow-up).");
    println!("# Low-pass: keep Fourier modes with max(|kx|,|ky|,|kz|) <= kc (kc=48 main, kc=32 sensitivity); field and tangential force low-passed separately.");
    println!("# Energy/potential: energy_terms(mu=20,k=1,kappa=1), L=10, N=160; Z3: z3_order; wall: label-wall fraction; bond: max component neighbour difference.");
    println!("# force: rms of tangential force_field components after low-pass; drift = (E_prev - E_cur)/(0.5*E_prev), per unit t.");
    println!("kind,chunk,t,E_full,E32,E48,frac48,E2_48,E4_48,V_48,Z3_full,Z3_48,Z3_32,wall_full,wall_48,wall_32,bond_full,bond_48,bond_32,force_full,force_48,force_32");
    for r in &rows {
        println!(
            "chunk,{},{:.1},{:.9},{:.9},{:.9},{:.7},{:.6},{:.6},{:.6},{:.9},{:.9},{:.9},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.9},{:.9},{:.9}",
            r.chunk,
            r.t,
            r.e_full,
            r.e32,
            r.e48,
            r.e48 / r.e_full,
            r.e2_48,
            r.e4_48,
            r.v_48,
            r.z3_full,
            r.z3_48,
            r.z3_32,
            r.wall_full,
            r.wall_48,
            r.wall_32,
            r.bond_full,
            r.bond_48,
            r.bond_32,
            r.force_full,
            r.force_48,
            r.force_32
        );
    }
    // Drift rows for consecutive chunk pairs present in the list.
    let mut drift_rows = Vec::new();
    for i in 1..rows.len() {
        let (a, b) = (&rows[i - 1], &rows[i]);
        if b.chunk == a.chunk + 1 {
            let d = |e0: f64, e1: f64| (e0 - e1) / (DT_CHUNK * e0);
            drift_rows.push((a.chunk, b.chunk, b.t, d(a.e_full, b.e_full), d(a.e32, b.e32), d(a.e48, b.e48)));
        }
    }
    for (ca, cb, t, df, d32, d48) in &drift_rows {
        println!("drift,{}..{},{:.1},0,{:.9},{:.9},0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0", ca, cb, t, d32, d48);
        let _ = df;
    }
    // Print a compact summary on stderr-free stdout comment lines.
    if let Some(last) = rows.last() {
        println!("# last chunk {} t={:.1} E_full={:.6} E48={:.6} frac48={:.6} Z3_48={:.6} bond48={:.4} force_full={:.6e} force_48={:.6e}", last.chunk, last.t, last.e_full, last.e48, last.e48 / last.e_full, last.z3_48, last.bond_48, last.force_full, last.force_48);
    }
    for (ca, cb, t, df, d32, d48) in &drift_rows {
        println!("# drift {}..{} t={:.1} full={:.6} kc32={:.6} kc48={:.6}", ca, cb, t, df, d32, d48);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn radix5_fft_round_trips() {
        for &n in &[10usize, 20, 40] {
            let mut re: Vec<f64> = (0..n).map(|i| ((i * 7 + 3) % 13) as f64 - 6.0).collect();
            let mut im: Vec<f64> = (0..n).map(|i| ((i * 5 + 1) % 11) as f64 - 5.0).collect();
            let r0 = re.clone();
            let i0 = im.clone();
            fft1d_radix5(&mut re, &mut im, false);
            fft1d_radix5(&mut re, &mut im, true);
            let mut err = 0.0_f64;
            for i in 0..n {
                err = err.max((re[i] - r0[i]).abs()).max((im[i] - i0[i]).abs());
            }
            assert!(err < 1e-10, "n={n} round-trip error {err}");
        }
    }

    #[test]
    fn lowpass_removes_high_modes_and_keeps_low() {
        let n = 10usize;
        let kc = 2i32;
        let count = n * n * n;
        let mut data = vec![[0.0_f64; 3]; count];
        for x in 0..n {
            for y in 0..n {
                for z in 0..n {
                    let slot = (x * n + y) * n + z;
                    let low = (2.0 * PI * 1.0 * x as f64 / n as f64).cos();
                    let high = (2.0 * PI * 4.0 * x as f64 / n as f64).cos();
                    data[slot][0] = 1.0 + low;
                    data[slot][1] = high;
                    data[slot][2] = 0.0;
                }
            }
        }
        let orig = data.clone();
        lowpass(&mut data, n, kc);
        let mut err_low = 0.0_f64;
        let mut high_left = 0.0_f64;
        for slot in 0..count {
            err_low = err_low.max((data[slot][0] - orig[slot][0]).abs());
            high_left = high_left.max(data[slot][1].abs());
        }
        assert!(err_low < 1e-9, "low mode changed by {err_low}");
        assert!(high_left < 1e-9, "high mode left at {high_left}");
    }
}
