//! Minimal FFT for 3D grids, any size. No external crates.
//!
//! Radix-2 for power-of-two lengths, mixed-radix 2/3/5 with a naive DFT for
//! the remaining prime factor otherwise, so the spectral Hopf estimator runs
//! on grids such as 112 = 2^4 * 7.
//!
//! Used by the spectral Hopf estimator to solve the periodic Poisson problem
//! exactly for each Fourier mode, replacing the slow Jacobi iteration.

use std::f64::consts::PI;

fn bit_reversed(n: usize, i: usize) -> usize {
    let mut value = 0usize;
    let mut index = i;
    let mut bits = n.trailing_zeros();
    while bits > 0 {
        bits -= 1;
        value = (value << 1) | (index & 1);
        index >>= 1;
    }
    value
}

/// In-place complex radix-2 FFT along one line. `inverse=true` divides by n.
pub fn fft1d(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    assert!(n.is_power_of_two() && n > 1 && im.len() == n);
    for i in 0..n {
        let j = bit_reversed(n, i);
        if j > i {
            re.swap(i, j);
            im.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        let angle = if inverse { 2.0 * PI / len as f64 } else { -2.0 * PI / len as f64 };
        let (wr_step, wi_step) = (angle.cos(), angle.sin());
        for start in (0..n).step_by(len) {
            let mut wr = 1.0f64;
            let mut wi = 0.0f64;
            for k in 0..len / 2 {
                let a = start + k;
                let b = a + len / 2;
                let vr = re[b] * wr - im[b] * wi;
                let vi = re[b] * wi + im[b] * wr;
                let ur = re[a];
                let ui = im[a];
                re[a] = ur + vr;
                im[a] = ui + vi;
                re[b] = ur - vr;
                im[b] = ui - vi;
                let next = wr * wr_step - wi * wi_step;
                wi = wr * wi_step + wi * wr_step;
                wr = next;
            }
        }
        len *= 2;
    }
    if inverse {
        let scale = 1.0 / n as f64;
        for i in 0..n {
            re[i] *= scale;
            im[i] *= scale;
        }
    }
}

/// Complex FFT along one line for ANY length.
///
/// Mixed-radix Cooley-Tukey (radix 2, 3 and 5) with a naive DFT for the
/// remaining prime factor. The radix-2 code path is the one above; this
/// variant exists so the spectral Hopf estimator can run on grids such as
/// 112 = 2^4 * 7, where the charge can no longer be measured by the
/// finite-difference fallback (its error is O(h^2) and reached 3% at 128^3).
pub fn fft1d_any(re: &mut [f64], im: &mut [f64], inverse: bool) {
    let n = re.len();
    assert!(n > 0 && im.len() == n);
    let sign = if inverse { 1.0 } else { -1.0 };
    transform_any(re, im, sign);
    if inverse {
        let scale = 1.0 / n as f64;
        for i in 0..n {
            re[i] *= scale;
            im[i] *= scale;
        }
    }
}

fn transform_any(re: &mut [f64], im: &mut [f64], sign: f64) {
    let n = re.len();
    if n <= 1 {
        return;
    }
    let radix = if n % 2 == 0 {
        2
    } else if n % 3 == 0 {
        3
    } else if n % 5 == 0 {
        5
    } else {
        0
    };
    if radix == 0 {
        dft_naive(re, im, sign);
        return;
    }
    let m = n / radix;
    let mut parts: Vec<(Vec<f64>, Vec<f64>)> = Vec::with_capacity(radix);
    for sub in 0..radix {
        let mut sr: Vec<f64> = (0..m).map(|k| re[sub + radix * k]).collect();
        let mut si: Vec<f64> = (0..m).map(|k| im[sub + radix * k]).collect();
        transform_any(&mut sr, &mut si, sign);
        parts.push((sr, si));
    }
    let mut out_r = vec![0.0; n];
    let mut out_i = vec![0.0; n];
    for k in 0..n {
        let km = k % m;
        let mut acc_r = 0.0;
        let mut acc_i = 0.0;
        for (sub, (sr, si)) in parts.iter().enumerate() {
            let angle = sign * 2.0 * PI * (sub * k % n) as f64 / n as f64;
            let (wr, wi) = (angle.cos(), angle.sin());
            acc_r += sr[km] * wr - si[km] * wi;
            acc_i += sr[km] * wi + si[km] * wr;
        }
        out_r[k] = acc_r;
        out_i[k] = acc_i;
    }
    re.copy_from_slice(&out_r);
    im.copy_from_slice(&out_i);
}

fn dft_naive(re: &mut [f64], im: &mut [f64], sign: f64) {
    let n = re.len();
    let (src_r, src_i) = (re.to_vec(), im.to_vec());
    for k in 0..n {
        let mut acc_r = 0.0;
        let mut acc_i = 0.0;
        for j in 0..n {
            let angle = sign * 2.0 * PI * ((j * k) % n) as f64 / n as f64;
            let (wr, wi) = (angle.cos(), angle.sin());
            acc_r += src_r[j] * wr - src_i[j] * wi;
            acc_i += src_r[j] * wi + src_i[j] * wr;
        }
        re[k] = acc_r;
        im[k] = acc_i;
    }
}

/// 3D FFT over a flat row-major `(x*n + y)*n + z` field.
pub fn fft3d(re: &mut [f64], im: &mut [f64], n: usize, inverse: bool) {
    assert!(n >= 2, "fft3d: n must be at least 2");
    assert_eq!(re.len(), n * n * n);
    assert_eq!(im.len(), re.len());
    for axis in 0..3 {
        let mut line_r = vec![0.0; n];
        let mut line_i = vec![0.0; n];
        match axis {
            0 => {
                for y in 0..n {
                    for z in 0..n {
                        for x in 0..n {
                            let at = (x * n + y) * n + z;
                            line_r[x] = re[at];
                            line_i[x] = im[at];
                        }
                        if n.is_power_of_two() { fft1d(&mut line_r, &mut line_i, inverse) } else { fft1d_any(&mut line_r, &mut line_i, inverse) };
                        for x in 0..n {
                            let at = (x * n + y) * n + z;
                            re[at] = line_r[x];
                            im[at] = line_i[x];
                        }
                    }
                }
            }
            1 => {
                for x in 0..n {
                    for z in 0..n {
                        for y in 0..n {
                            let at = (x * n + y) * n + z;
                            line_r[y] = re[at];
                            line_i[y] = im[at];
                        }
                        if n.is_power_of_two() { fft1d(&mut line_r, &mut line_i, inverse) } else { fft1d_any(&mut line_r, &mut line_i, inverse) };
                        for y in 0..n {
                            let at = (x * n + y) * n + z;
                            re[at] = line_r[y];
                            im[at] = line_i[y];
                        }
                    }
                }
            }
            _ => {
                for x in 0..n {
                    for y in 0..n {
                        let base = (x * n + y) * n;
                        if n.is_power_of_two() {
                            fft1d(&mut re[base..base + n], &mut im[base..base + n], inverse);
                        } else {
                            fft1d_any(&mut re[base..base + n], &mut im[base..base + n], inverse);
                        }
                    }
                }
            }
        }
    }
}

/// Signed wave-number index for a Fourier mode `m` on a periodic grid.
pub fn signed_k(m: usize, n: usize) -> isize {
    if m <= n / 2 { m as isize } else { m as isize - n as isize }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fft_round_trip() {
        let n = 8usize;
        let mut re: Vec<f64> = (0..n * n * n).map(|i| ((i % 17) as f64) * 0.01).collect();
        let original = re.clone();
        let mut im = vec![0.0; re.len()];
        fft3d(&mut re, &mut im, n, false);
        fft3d(&mut re, &mut im, n, true);
        for (a, b) in re.iter().zip(original.iter()) {
            assert!((a - b).abs() < 1e-12);
        }
    }

    #[test]
    fn fft_round_trip_on_composite_sizes() {
        // 10 = 2 * 5 and 12 = 2^2 * 3 both use the mixed-radix path.
        for n in [10usize, 12] {
            let mut re: Vec<f64> =
                (0..n * n * n).map(|i| ((i % 13) as f64) * 0.01 + 0.03).collect();
            let original = re.clone();
            let mut im = vec![0.0; re.len()];
            fft3d(&mut re, &mut im, n, false);
            fft3d(&mut re, &mut im, n, true);
            for (a, b) in re.iter().zip(original.iter()) {
                assert!((a - b).abs() < 1e-12, "n={n}: {a} vs {b}");
            }
        }
    }

    #[test]
    fn fft_isolates_a_single_mode_on_a_composite_grid() {
        let n = 12usize;
        let mut re = vec![0.0; n * n * n];
        for x in 0..n {
            let value = (2.0 * PI * x as f64 / n as f64).cos();
            for y in 0..n {
                for z in 0..n {
                    re[(x * n + y) * n + z] = value;
                }
            }
        }
        let mut im = vec![0.0; re.len()];
        fft3d(&mut re, &mut im, n, false);
        let energy = |m: usize| re[m] * re[m] + im[m] * im[m];
        // x-mode 1 lives at flat index (1*n + 0)*n + 0; its conjugate at n-1.
        // A unit cosine carries amplitude n^3/2 in each of the two modes.
        let want = (n * n * n) as f64 / 2.0;
        assert!((energy(n * n).sqrt() - want).abs() < 1e-6);
        assert!((energy((n - 1) * n * n).sqrt() - want).abs() < 1e-6);
        for m in 0..n * n * n {
            if m != n * n && m != (n - 1) * n * n {
                assert!(energy(m) < 1e-6, "mode {m} carries {}", energy(m));
            }
        }
    }

    #[test]
    fn fft_detects_constant_mode() {
        let n = 8usize;
        let mut re = vec![1.0; n * n * n];
        let mut im = vec![0.0; re.len()];
        fft3d(&mut re, &mut im, n, false);
        assert!((re[0] - (n * n * n) as f64).abs() < 1e-9);
        for (i, value) in re.iter().enumerate().skip(1) {
            assert!(value.abs() < 1e-9, "mode {i} = {value}");
        }
    }
}
