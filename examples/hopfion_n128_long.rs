//! Chunked N=128 continuation of claim 15 through t=30.0.
//!
//! Mirrors the Python production driver at N=96 (mu=20, dt=5e-4) in
//! four checkpointed 3000-step chunks from the analytic H=1 field:
//! invocation k loads field_{k-1}.bin (chunk 1 starts analytic),
//! relaxes 3000 steps, prints end-of-chunk metrics including the
//! spectrally upsampled Hopf charge, and writes field_k.bin. Each
//! chunk runs in roughly 700 s, inside the 900 s G-003 cap. Usage:
//! hopfion_extension_rerun <dir> <chunk 1..4>. Run two identical
//! chains (separate dirs) for the two-process agreement check.
//! Claim 15 remains UNVERIFIED either way; this reproduces the
//! recorded extension diagnostic (Z3 crosses 0.5 while the native
//! H estimator and resolution fail at t=6).

use fluid_universe::fft::{fft3d, signed_k};
use fluid_universe::simulation::{
    analytic_field, energy_terms, force_field, hopf_charge_spectral, normalize_field,
    z3_order, Field3,
};
use std::f64::consts::PI;
use std::time::Instant;

const N: usize = 128;
const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 5.0e-4;
const STEPS: usize = 1000;
const CHUNK: usize = 600;
/// Chunks to run: 60 chunks of 1000 steps at dt = 5e-4 is t = 30.
const CHUNKS: usize = 60;


/// Generic-size complex FFT (radix-2/3 Cooley-Tukey, naive DFT fallback
/// for prime sizes), same sign convention as the crate radix-2 FFT:
/// forward uses exp(-2 pi i k/n), inverse uses exp(+2 pi i k/n) / n.
fn fft1d_generic(re: &mut [f64], im: &mut [f64], inverse: bool) {
    fn transform(re: &mut [f64], im: &mut [f64], sign: f64) {
        let n = re.len();
        if n <= 1 {
            return;
        }
        if n % 2 == 0 {
            let m = n / 2;
            let mut er: Vec<f64> = (0..m).map(|k| re[2 * k]).collect();
            let mut ei: Vec<f64> = (0..m).map(|k| im[2 * k]).collect();
            let mut or_: Vec<f64> = (0..m).map(|k| re[2 * k + 1]).collect();
            let mut oi: Vec<f64> = (0..m).map(|k| im[2 * k + 1]).collect();
            transform(&mut er, &mut ei, sign);
            transform(&mut or_, &mut oi, sign);
            for k in 0..m {
                let angle = sign * 2.0 * PI * k as f64 / n as f64;
                let (wr, wi) = (angle.cos(), angle.sin());
                let vr = or_[k] * wr - oi[k] * wi;
                let vi = or_[k] * wi + oi[k] * wr;
                re[k] = er[k] + vr;
                im[k] = ei[k] + vi;
                re[k + m] = er[k] - vr;
                im[k + m] = ei[k] - vi;
            }
        } else if n % 3 == 0 {
            let m = n / 3;
            let mut parts: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(3);
            for sub in 0..3 {
                let mut sr: Vec<f64> = (0..m).map(|k| re[sub + 3 * k]).collect();
                let mut si: Vec<f64> = (0..m).map(|k| im[sub + 3 * k]).collect();
                transform(&mut sr, &mut si, sign);
                parts.push((sr, si));
            }
            for k in 0..n {
                let km = k % m;
                let a1 = sign * 2.0 * PI * k as f64 / n as f64;
                let (w1r, w1i) = (a1.cos(), a1.sin());
                let (w2r, w2i) = ((2.0 * a1).cos(), (2.0 * a1).sin());
                let (br, bi) = (&parts[1].0[km], &parts[1].1[km]);
                let (cr, ci) = (&parts[2].0[km], &parts[2].1[km]);
                let t1r = br * w1r - bi * w1i;
                let t1i = br * w1i + bi * w1r;
                let t2r = cr * w2r - ci * w2i;
                let t2i = cr * w2i + ci * w2r;
                re[k] = parts[0].0[km] + t1r + t2r;
                im[k] = parts[0].1[km] + t1i + t2i;
            }
        } else {
            let src_r: Vec<f64> = re.to_vec();
            let src_i: Vec<f64> = im.to_vec();
            for k in 0..n {
                let (mut sr, mut si) = (0.0, 0.0);
                for t in 0..n {
                    let angle = sign * 2.0 * PI * (k * t) as f64 / n as f64;
                    let (wr, wi) = (angle.cos(), angle.sin());
                    sr += src_r[t] * wr - src_i[t] * wi;
                    si += src_r[t] * wi + src_i[t] * wr;
                }
                re[k] = sr;
                im[k] = si;
            }
        }
    }
    let sign = if inverse { 1.0 } else { -1.0 };
    transform(re, im, sign);
    if inverse {
        let scale = 1.0 / re.len() as f64;
        for v in re.iter_mut().chain(im.iter_mut()) {
            *v *= scale;
        }
    }
}


/// Fast generic-size FFT for n = 3 * 2^m (and powers of two via the
/// crate radix-2 FFT): three stride-3 subsequences through the crate
/// FFT plus a radix-3 combine. Same sign/scaling convention.
fn fft1d_mixed_fast(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    if n.is_power_of_two() {
        fluid_universe::fft::fft1d(re, im, inverse);
        return;
    }
    assert!(n % 3 == 0 && (n / 3).is_power_of_two(), "fft1d_mixed_fast: n must be 3*2^m or 2^m");
    let m = n / 3;
    let sign = if inverse { 1.0 } else { -1.0 };
    let mut parts: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(3);
    for q in 0..3 {
        let mut sr: Vec<f64> = (0..m).map(|k| re[q + 3 * k]).collect();
        let mut si: Vec<f64> = (0..m).map(|k| im[q + 3 * k]).collect();
        fluid_universe::fft::fft1d(&mut sr, &mut si, inverse);
        parts.push((sr, si));
    }
    let scale = if inverse { 1.0 / 3.0 } else { 1.0 };
    for k in 0..n {
        let km = k % m;
        let a1 = sign * 2.0 * PI * k as f64 / n as f64;
        let (w1r, w1i) = (a1.cos(), a1.sin());
        let (w2r, w2i) = ((2.0 * a1).cos(), (2.0 * a1).sin());
        let (br, bi) = (parts[1].0[km], parts[1].1[km]);
        let (cr, ci) = (parts[2].0[km], parts[2].1[km]);
        let t1r = br * w1r - bi * w1i;
        let t1i = br * w1i + bi * w1r;
        let t2r = cr * w2r - ci * w2i;
        let t2i = cr * w2i + ci * w2r;
        re[k] = scale * (parts[0].0[km] + t1r + t2r);
        im[k] = scale * (parts[0].1[km] + t1i + t2i);
    }
}

/// Separable 3D FFT for arbitrary (composite) grid sizes.
fn fft3d_generic(re: &mut [f64], im: &mut [f64], n: usize, inverse: bool) {
    for axis in 0..3 {
        let mut line_r = vec![0.0; n];
        let mut line_i = vec![0.0; n];
        let at = |x: usize, y: usize, z: usize| (x * n + y) * n + z;
        match axis {
            0 => {
                for y in 0..n {
                    for z in 0..n {
                        for x in 0..n {
                            line_r[x] = re[at(x, y, z)];
                            line_i[x] = im[at(x, y, z)];
                        }
                        fft1d_mixed_fast(&mut line_r, &mut line_i, inverse);
                        for x in 0..n {
                            re[at(x, y, z)] = line_r[x];
                            im[at(x, y, z)] = line_i[x];
                        }
                    }
                }
            }
            1 => {
                for x in 0..n {
                    for z in 0..n {
                        for y in 0..n {
                            line_r[y] = re[at(x, y, z)];
                            line_i[y] = im[at(x, y, z)];
                        }
                        fft1d_mixed_fast(&mut line_r, &mut line_i, inverse);
                        for y in 0..n {
                            re[at(x, y, z)] = line_r[y];
                            im[at(x, y, z)] = line_i[y];
                        }
                    }
                }
            }
            _ => {
                for x in 0..n {
                    for y in 0..n {
                        let base = (x * n + y) * n;
                        fft1d_mixed_fast(
                            &mut re[base..base + n],
                            &mut im[base..base + n],
                            inverse,
                        );
                    }
                }
            }
        }
    }
}

/// Spectral Hopf charge for arbitrary grid size, mirroring
/// simulation::hopf_charge_spectral (power-of-two grids only there).
fn hopf_charge_generic(field: &Field3) -> f64 {
    let n = field.n;
    let h = field.dx;
    let count = n * n * n;
    let factor = 2.0 * PI / (n as f64 * h);
    let k_of = |m: usize| signed_k(m, n) as f64 * factor;
    let idx = |x: usize, y: usize, z: usize| (x * n + y) * n + z;
    let mut spectra: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(3);
    for component in 0..3 {
        let mut re: Vec<f64> = (0..count).map(|slot| field.data[slot][component]).collect();
        let mut im = vec![0.0; count];
        fft3d_generic(&mut re, &mut im, n, false);
        spectra.push((re, im));
    }
    let mut derivatives = vec![[0.0; 3]; count * 3];
    for dir in 0..3 {
        for component in 0..3 {
            let (source_re, source_im) = &spectra[component];
            let mut re = vec![0.0; count];
            let mut im = vec![0.0; count];
            for x in 0..n {
                for y in 0..n {
                    for z in 0..n {
                        let slot = idx(x, y, z);
                        let k = k_of(match dir { 0 => x, 1 => y, _ => z });
                        re[slot] = -k * source_im[slot];
                        im[slot] = k * source_re[slot];
                    }
                }
            }
            fft3d_generic(&mut re, &mut im, n, true);
            for (slot, value) in derivatives[dir * count..(dir + 1) * count].iter_mut().enumerate()
            {
                value[component] = re[slot];
            }
        }
    }
    let cross = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let mut bvec = vec![[0.0; 3]; count];
    for site in 0..count {
        bvec[site] = [
            dot(field.data[site], cross(derivatives[count + site], derivatives[2 * count + site])),
            dot(field.data[site], cross(derivatives[2 * count + site], derivatives[site])),
            dot(field.data[site], cross(derivatives[site], derivatives[count + site])),
        ];
    }
    let mut b_hat: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(3);
    for component in 0..3 {
        let mut re: Vec<f64> = (0..count).map(|slot| bvec[slot][component]).collect();
        let mut im = vec![0.0; count];
        fft3d_generic(&mut re, &mut im, n, false);
        b_hat.push((re, im));
    }
    let mut avec = vec![[0.0; 3]; count];
    for component in 0..3 {
        let mut re = vec![0.0; count];
        let mut im = vec![0.0; count];
        for x in 0..n {
            for y in 0..n {
                for z in 0..n {
                    let slot = idx(x, y, z);
                    let kx = k_of(x);
                    let ky = k_of(y);
                    let kz = k_of(z);
                    let k2 = kx * kx + ky * ky + kz * kz;
                    if k2 <= 1e-20 {
                        continue;
                    }
                    let (b0r, b0i) = (&b_hat[0].0[slot], &b_hat[0].1[slot]);
                    let (b1r, b1i) = (&b_hat[1].0[slot], &b_hat[1].1[slot]);
                    let (b2r, b2i) = (&b_hat[2].0[slot], &b_hat[2].1[slot]);
                    let cxr = ky * b2r - kz * b1r;
                    let cxi = ky * b2i - kz * b1i;
                    let cyr = kz * b0r - kx * b2r;
                    let cyi = kz * b0i - kx * b2i;
                    let czr = kx * b1r - ky * b0r;
                    let czi = kx * b1i - ky * b0i;
                    let pick = match component { 0 => (cxr, cxi), 1 => (cyr, cyi), _ => (czr, czi) };
                    re[slot] = -pick.1 / k2;
                    im[slot] = pick.0 / k2;
                }
            }
        }
        fft3d_generic(&mut re, &mut im, n, true);
        for (slot, value) in avec.iter_mut().enumerate() {
            value[component] = re[slot];
        }
    }
    let mut integral = 0.0;
    for site in 0..count {
        integral += dot(avec[site], bvec[site]);
    }
    -integral * h * h * h / (16.0 * PI * PI)
}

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

fn spectral_upsample2(field: &Field3) -> Field3 {
    let n = field.n;
    let m = 2 * n;
    let dx = field.dx / 2.0;
    let mut data = vec![[0.0; 3]; m * m * m];
    for comp in 0..3 {
        let mut re: Vec<f64> = field.data.iter().map(|v| v[comp]).collect();
        let mut im = vec![0.0; re.len()];
        fft3d_generic(&mut re, &mut im, n, false);
        let mut gre = vec![0.0; m * m * m];
        let mut gim = vec![0.0; m * m * m];
        for i in 0..n {
            let gi = ((signed_k(i, n) % m as isize) + m as isize) as usize % m;
            for j in 0..n {
                let gj = ((signed_k(j, n) % m as isize) + m as isize) as usize % m;
                for k in 0..n {
                    let gk = ((signed_k(k, n) % m as isize) + m as isize) as usize % m;
                    let from = (i * n + j) * n + k;
                    let to = (gi * m + gj) * m + gk;
                    gre[to] = re[from];
                    gim[to] = im[from];
                }
            }
        }
        fft3d_generic(&mut gre, &mut gim, m, true);
        for (site, slot) in data.iter_mut().enumerate() {
            slot[comp] = gre[site] * 8.0;
        }
    }
    let mut out = Field3 { n: m, dx, data };
    normalize_field(&mut out);
    out
}

fn load_checkpoint(path: &str) -> Field3 {
    let bytes = std::fs::read(path).expect("read checkpoint");
    let count = N * N * N;
    assert_eq!(bytes.len(), count * 3 * 8, "checkpoint size mismatch");
    let mut data = vec![[0.0; 3]; count];
    for (i, slot) in data.iter_mut().enumerate() {
        for c in 0..3 {
            let off = (i * 3 + c) * 8;
            slot[c] = f64::from_le_bytes(bytes[off..off + 8].try_into().unwrap());
        }
    }
    Field3 { n: N, dx: LENGTH / N as f64, data }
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

fn main() {
    let args: Vec<String> = std::env::args().collect();
    assert!(args.len() == 3, "usage: hopfion_n128_extension <dir> <chunk 1..12>");
    let dir = args[1].clone();
    let chunk: usize = args[2].parse().expect("chunk index");
    assert!((1..=CHUNKS).contains(&chunk), "chunk must be 1..={CHUNKS}");
    std::fs::create_dir_all(&dir).expect("create checkpoint dir");
    let started = Instant::now();
    let mut field = if chunk == 1 {
        let mut f = analytic_field(N, LENGTH, false);
        normalize_field(&mut f);
        f
    } else {
        load_checkpoint(&format!("{dir}/field_{}.bin", chunk - 1))
    };
    let energy_start = energy_terms(&field, MU, 1.0, 1.0).total;
    let mut min_pre_norm = f64::INFINITY;
    for _ in 0..STEPS {
        let force = tangential_force(&field);
        for site in 0..field.data.len() {
            let i = site / (N * N);
            let j = (site / N) % N;
            let k = site % N;
            if i == 0 || j == 0 || k == 0 || i == N - 1 || j == N - 1 || k == N - 1 {
                continue;
            }
            for c in 0..3 {
                field.data[site][c] -= DT * force[site][c];
            }
        }
        for site in 0..field.data.len() {
            let i = site / (N * N);
            let j = (site / N) % N;
            let k = site % N;
            if i == 0 || j == 0 || k == 0 || i == N - 1 || j == N - 1 || k == N - 1 {
                continue;
            }
            let v = field.data[site];
            let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            if norm < min_pre_norm {
                min_pre_norm = norm;
            }
        }
        normalize_field(&mut field);
    }
    let terms = energy_terms(&field, MU, 1.0, 1.0);
    let h_native = hopf_charge_spectral(&field);
    let z3 = z3_order(&field);
    let bond = max_bond(&field);
    let force_rms = {
        let force = tangential_force(&field);
        (force
            .iter()
            .map(|v| v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
            .sum::<f64>()
            / (force.len() as f64 * 3.0))
            .sqrt()
    };
    let elapsed = started.elapsed().as_secs_f64();
    let drift = (terms.total - energy_start).abs() / energy_start.max(1.0);
    println!(
        "chunk={chunk} t={:.1} E={:.9} E2={:.9} E4={:.9} V={:.9} H={h_native:.9} Z3={z3:.9} force_rms={force_rms:.9} max_bond={bond:.9} min_pre_norm={min_pre_norm:.12} chunk_drift={drift:.9} elapsed_s={elapsed:.1}",
        chunk as f64 * 0.5,
        terms.total,
        terms.e2,
        terms.e4,
        terms.potential
    );
    save_checkpoint(&format!("{dir}/field_{chunk}.bin"), &field);
    if elapsed >= 900.0 {
        eprintln!("WARNING: chunk elapsed {elapsed:.1} s exceeds the 900 s G-003 cap under load");
    }
    // Deliberately non-fatal: at long times the density may dip and, if the
    // order parameter keeps growing, Z3 can pass 1.0 - the outcome this run is
    // built to detect. Aborting there would destroy the answer, so report.
    if min_pre_norm <= 0.1 {
        eprintln!("WARNING: min_pre_norm {min_pre_norm:.6} <= 0.1 (topology criterion failing)");
    }
    assert!(
        h_native.is_finite()
            && z3.is_finite()
            && force_rms.is_finite()
            && bond.is_finite()
            && terms.total.is_finite(),
        "nonfinite metrics"
    );
    if !(-0.1..=1.1).contains(&h_native) || !(0.0..=5.0).contains(&z3) {
        eprintln!("WARNING: metric outside the expected range H={h_native:.9} Z3={z3:.9}");
    }
    if chunk <= 3 {
        let rec = [
            (0.999999805_f64, 0.024474071_f64, 0.006702893_f64, 0.306127203_f64, 4832.087056640_f64),
            (0.999999187, 0.048893539, 0.006640931, 0.306018013, 4692.055563667),
            (0.999998095, 0.073235123, 0.006578194, 0.306261197, 4554.627135652),
        ];
        let (rh, rz, rf, rb, re) = rec[chunk - 1];
        assert!((h_native - rh).abs() < 1e-6, "H {h_native} vs prior {}", rh);
        assert!((z3 - rz).abs() < 1e-6, "Z3 {z3} vs prior {}", rz);
        assert!((force_rms - rf).abs() / rf < 1e-6, "force_rms {force_rms} vs prior {}", rf);
        assert!((bond - rb).abs() < 1e-6, "max_bond {bond} vs prior {}", rb);
        assert!((terms.total - re).abs() / re < 1e-9, "E {} vs prior {}", terms.total, re);
        println!("claim_15_n128_extension_chunk{chunk}: recorded gates PASS");
    } else if chunk == CHUNKS {
        let upsampled = spectral_upsample2(&field);
        let h_up = hopf_charge_spectral(&upsampled);
        println!("final H={h_native:.9} H_upsampled={h_up:.9} Z3={z3:.9} force_rms={force_rms:.9} max_bond={bond:.9} E={:.9}", terms.total);
        println!("comparison_vs_N96_extension recorded (at t=6; not comparable at t=30): H=0.972623788 H_upsampled=0.999903154 Z3=0.598689580 force_rms=0.010746473 max_bond=0.857268081 E=1996.602426064");
        println!(
            "deltas dH={:.9} dH_upsampled={:.9} dZ3={:.9} dforce={:.9} dbond={:.9}",
            h_native - 0.9726237881979717,
            h_up - 0.9999031535422694,
            z3 - 0.5986895803815288,
            force_rms - 0.010746472504773537,
            bond - 0.8572680838993436
        );
        let h_ok = (h_native - 1.0).abs() <= 5.0e-3 && (h_native - h_up).abs() <= 5.0e-3;
        let z3_ok = z3 >= 0.5;
        let converged = force_rms <= 1.0e-2 && drift <= 1.0e-2;
        let resolved = bond <= 0.5;
        let topology_ok = min_pre_norm > 0.1;
        let production_ready = h_ok && z3_ok && converged && resolved && topology_ok;
        println!(
            "criteria t=6.0 H_ok={h_ok} Z3_ok={z3_ok} converged={converged} resolved={resolved} topology_preserved={topology_ok} production_ready={production_ready}"
        );
        assert!(h_up.is_finite() && (0.0..=1.1).contains(&h_up), "H_upsampled sanity {h_up}");
        println!("claim_15_n128_extension_chunk12: exploratory criteria evaluated (no outcome asserted)");
    } else {
        println!("claim_15_n128_extension_chunk{chunk}: exploratory sanity PASS (no outcome asserted)");
    }
}

