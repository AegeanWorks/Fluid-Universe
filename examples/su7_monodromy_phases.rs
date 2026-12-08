//! Monodromy exponents in SU(7)_1163: are the Koide phases representable, and
//! uniquely?
//!
//! For SU(N) at level k the conformal weight is h_lambda = C2(lambda)/(k+N).
//! The quadratic Casimir in Dynkin labels is
//!   C2 = c * [ sum_ij A^-1_ij lambda_i lambda_j + 2 sum_ij A^-1_ij lambda_i ],
//! with A^-1_ij = min(i,j) - i j / N and c fixed by C2(fundamental) = (N^2-1)/(2N).
//! This example enumerates primaries with Dynkin labels in [0, L]^6, computes
//! their weights and counts the triples with h_a + h_b - h_c equal to the Koide
//! phases.

const N: usize = 7;
const K: i64 = 1163;

fn inv_cartan() -> [[f64; 6]; 6] {
    let mut a = [[0.0_f64; 6]; 6];
    for i in 1..=6 {
        for j in 1..=6 {
            let m = i.min(j) as f64;
            a[i - 1][j - 1] = m - (i * j) as f64 / N as f64;
        }
    }
    a
}

fn casimir(lambda: &[i64; 6], a: &[[f64; 6]; 6], scale: f64) -> f64 {
    let mut q = 0.0;
    for i in 0..6 {
        for j in 0..6 {
            q += a[i][j] * lambda[i] as f64 * lambda[j] as f64;
            q += 2.0 * a[i][j] * lambda[i] as f64;
        }
    }
    scale * q
}

fn main() {
    let a = inv_cartan();
    // calibration: C2(fundamental) = (N^2-1)/(2N)
    let fund = [1i64, 0, 0, 0, 0, 0];
    let q_fund: f64 = {
        let mut q = 0.0;
        for i in 0..6 {
            for j in 0..6 {
                q += a[i][j] * fund[i] as f64 * fund[j] as f64;
                q += 2.0 * a[i][j] * fund[i] as f64;
            }
        }
        q
    };
    let target_c2 = (N as f64 * N as f64 - 1.0) / (2.0 * N as f64);
    let scale = target_c2 / q_fund;
    println!("# calibration: Q(fund)={:.6} scale={:.6} -> C2(fund)={:.6}", q_fund, scale, scale * q_fund);

    let lmax = 3i64;
    let mut reps: Vec<[i64; 6]> = Vec::new();
    for a1 in 0..=lmax {
        for a2 in 0..=lmax {
            for a3 in 0..=lmax {
                for a4 in 0..=lmax {
                    for a5 in 0..=lmax {
                        for a6 in 0..=lmax {
                            reps.push([a1, a2, a3, a4, a5, a6]);
                        }
                    }
                }
            }
        }
    }
    let h: Vec<f64> = reps.iter().map(|l| casimir(l, &a, scale) / (K as f64 + N as f64)).collect();
    let hmax = h.iter().cloned().fold(0.0_f64, f64::max);
    println!("# reps enumerated: {}  max h = {:.6}", reps.len(), hmax);

    let targets = [(2.0 / 9.0, "2/9"), (0.1, "1/10"), (2.0 / 39.0, "2/39")];
    for (t, name) in targets {
        let mut count = 0usize;
        for i in 0..h.len() {
            for j in 0..h.len() {
                let want = h[i] + h[j] - t;
                if want < 0.0 { continue; }
                // count reps with h within 1e-12 of want
                for v in &h {
                    if (v - want).abs() < 1e-12 { count += 1; }
                }
            }
        }
        println!("# target {} : triples found in the enumerated set: {}", name, count);
    }
}
