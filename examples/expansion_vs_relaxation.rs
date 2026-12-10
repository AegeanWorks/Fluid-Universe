//! Expansion versus relaxation: is the smoothing a redshift or a damping?
//!
//! The two operations make a field look smoother in different ways, and the
//! difference is measurable in the spectrum:
//!
//!   expansion   k -> k/a : the peak MOVES to larger scales, power preserved
//!   relaxation  amplitude at fixed k decays, high k first
//!
//! Measured on the claim-15 field (analytic seed against the t=30 snapshot of the
//! B10 run), normalised fluctuation spectra:
//!
//!   k     seed      relaxed   what a 2x expansion would give
//!   1     1.00000   1.00000   0.50000
//!   2     0.19576   0.28239   1.00000
//!   3     0.02926   0.06089   0.59788
//!
//! The peak stays at k=1 and the total fluctuation power falls to 0.855 of its
//! initial value: a damping. A doubling of the scale factor would have moved the
//! peak to k=2. So the ordering this programme measures is not a redshift.
//!
//! The second test needs no new run: the B10 evolution has no expansion in it at
//! all (fixed box, no scale factor), and it orders anyway. A phenomenon that occurs
//! with H = 0 cannot be expansion, and its rate is set by the grid (lambda ~ N^-2.76)
//! rather than by any cosmological rate.
//!
//! Specification: paper/fluid_mechanics_spec.md (D23).

use fluid_universe::fft::{fft3d, signed_k};
use fluid_universe::simulation::{analytic_field, normalize_field, Field3};

fn load(path: &str, n: usize) -> Field3 {
    let bytes = std::fs::read(path).expect("read");
    let mut data = vec![[0.0f64; 3]; n * n * n];
    for site in 0..n * n * n {
        for c in 0..3 {
            let off = (site * 3 + c) * 8;
            let mut b = [0u8; 8];
            b.copy_from_slice(&bytes[off..off + 8]);
            data[site][c] = f64::from_le_bytes(b);
        }
    }
    Field3 { n, dx: 10.0 / n as f64, data }
}

/// Radial spectrum of the fluctuations (mean subtracted).
fn radial_fluct(field: &Field3) -> Vec<f64> {
    let n = field.n;
    let nk = n / 2 + 1;
    let mut acc = vec![0.0f64; nk];
    let mut mean = [0.0f64; 3];
    for v in &field.data { for c in 0..3 { mean[c] += v[c]; } }
    for c in 0..3 { mean[c] /= field.data.len() as f64; }
    for c in 0..3 {
        let mut re: Vec<f64> = field.data.iter().map(|v| v[c] - mean[c]).collect();
        let mut im = vec![0.0; re.len()];
        fft3d(&mut re, &mut im, n, false);
        for i in 0..n {
            let ki = signed_k(i, n) as f64;
            for j in 0..n {
                let kj = signed_k(j, n) as f64;
                for k in 0..n {
                    let kk = signed_k(k, n) as f64;
                    let mag = (ki * ki + kj * kj + kk * kk).sqrt().round() as usize;
                    if mag < nk && mag > 0 {
                        let at = (i * n + j) * n + k;
                        acc[mag] += re[at] * re[at] + im[at] * im[at];
                    }
                }
            }
        }
    }
    acc
}

fn main() {
    let n = 128usize;
    let mut f0 = analytic_field(n, 10.0, false);
    normalize_field(&mut f0);
    let f1 = load("C:\\Users\\Yunus-Emre\\AppData\\Local\\Temp\\opencode\\snap60.bin", n);
    let s0 = radial_fluct(&f0);
    let s1 = radial_fluct(&f1);
    let norm = |s: &[f64]| -> Vec<f64> {
        let m = s.iter().cloned().fold(0.0f64, f64::max);
        s.iter().map(|v| v / m).collect()
    };
    let (a, b) = (norm(&s0), norm(&s1));
    // Dilation signature: expansion by a factor 2 moves S(k) -> S(k/2).
    let dilate = |s: &[f64], k: f64| -> f64 {
        let x = k / 2.0;
        let i = x.floor() as usize;
        if i + 1 >= s.len() { return 0.0; }
        let t = x - i as f64;
        s[i] * (1.0 - t) + s[i + 1] * t
    };
    println!("# normalised fluctuation spectra; dilation = what a 2x expansion would do");
    println!("# k  seed   relaxed   seed(k/2)");
    for k in 1..=12 {
        println!("k={k:<3} {:.5}  {:.5}  {:.5}", a[k], b[k], dilate(&a, k as f64));
    }
    let total0: f64 = s0.iter().sum();
    let total1: f64 = s1.iter().sum();
    println!("# total fluctuation power: seed {total0:.3e} relaxed {total1:.3e} ratio {:.4e}", total1 / total0);
}