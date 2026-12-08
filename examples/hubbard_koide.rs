//! Interacting 3-site / 6-mode Hubbard model: do the Koide shapes appear?
//!
//! Six modes = three sites x two orbitals. The Hamiltonian is
//!   H = -t sum_{<ij>,alpha} (e^{i phi} c^dag_{i alpha} c_{j alpha} + h.c.)
//!       + U sum_i n_i (n_i - 1) / 2,     n_i = n_{i1} + n_{i2},
//! on a 3-site ring with flux phi. For a fixed filling N the model is solved by
//! exact diagonalisation of the Fock space (21 states at N=2, 56 at N=3). The
//! site density matrix is M_ij = sum_alpha <c^dag_{i alpha} c_{j alpha}>; by
//! translation invariance it is a circulant with a = M_00 and c = M_01, so the
//! Koide shape is rho^2 = 2|c|^2/a^2 and delta = arg(c).
//!
//! The example scans U at several fluxes and reports the accessible (rho^2,
//! delta) region against the required (1, 5/4, 5/3) and (2/9, 1/10, 2/39).

use std::f64::consts::TAU;

const NMODE: usize = 6;

fn basis(n: usize) -> Vec<[u8; NMODE]> {
    fn rec(pos: usize, left: usize, cur: &mut [u8; NMODE], out: &mut Vec<[u8; NMODE]>) {
        if pos == NMODE - 1 {
            cur[pos] = left as u8;
            out.push(*cur);
            return;
        }
        for k in 0..=left {
            cur[pos] = k as u8;
            rec(pos + 1, left - k, cur, out);
        }
    }
    let mut out = Vec::new();
    let mut cur = [0u8; NMODE];
    rec(0, n, &mut cur, &mut out);
    out
}

fn index_of(b: &[[u8; NMODE]], s: &[u8; NMODE]) -> Option<usize> {
    b.iter().position(|x| x == s)
}

fn main() {
    let t = 1.0_f64;
    let mut all: Vec<(f64, f64, usize, f64, f64)> = Vec::new();
    for nfill in [1usize, 2, 3] {
        let b = basis(nfill);
        let dim = b.len();
        println!("# filling N={nfill}: Fock dimension {dim}");
        for phi in [0.0_f64, TAU / 6.0, TAU / 3.0] {
            // off-diagonal hopping phases: site i -> i+1
            let mut his = vec![vec![0.0_f64; dim]; dim];
            // build real 2*dim x 2*dim representation of the complex H
            let mut hr = vec![vec![0.0_f64; 2 * dim]; 2 * dim];
            for (si, s) in b.iter().enumerate() {
                // diagonal interaction
                let mut e = 0.0;
                for i in 0..3 {
                    let ni = (s[2 * i] + s[2 * i + 1]) as f64;
                    e += 0.5 * 1.0 * ni * (ni - 1.0); // U = 1 here; scaled below
                }
                his[si][si] = e;
                hr[si][si] += e;
                hr[dim + si][dim + si] += e;
                // hopping, complex
                for i in 0..3 {
                    let j = (i + 1) % 3;
                    for a in 0..2 {
                        let m = 2 * i + a;
                        let n = 2 * j + a;
                        // c^dag_m c_n  and c^dag_n c_m
                        for (p, q, conj) in [(m, n, false), (n, m, true)] {
                            if s[q] >= 1 {
                                let mut s2 = *s;
                                s2[q] -= 1;
                                s2[p] += 1;
                                if let Some(sj) = index_of(&b, &s2) {
                                    // -t e^{i phi} for (p,q)=(m,n); -t e^{-i phi} otherwise
                                    let ph = if conj { -phi } else { phi };
                                    let amp = -t * (s[q] as f64).sqrt() * ((s2[p]) as f64).sqrt();
                                    let re = amp * ph.cos();
                                    let im = amp * ph.sin();
                                    // H[si][sj] += re + i im
                                    hr[si][sj] += re;
                                    hr[dim + si][dim + sj] += re;
                                    // imaginary part goes to the rotation block
                                    hr[si][dim + sj] -= im;
                                    hr[dim + si][sj] += im;
                                }
                            }
                        }
                    }
                }
            }
            // interaction strength scaled by U: we rebuild per U below instead.
            let _ = his;
            // The real representation above already contains U = 1; for a scan we
            // rebuild the diagonal part per U.
            let mut results = Vec::new();
            for u in [0.0_f64, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0] {
                let mut h = hr.clone();
                // add (U - 1) * interaction to the diagonal
                for si in 0..dim {
                    let s = b[si];
                    let mut n2 = 0.0;
                    for i in 0..3 {
                        let ni = (s[2 * i] + s[2 * i + 1]) as f64;
                        n2 += 0.5 * ni * (ni - 1.0);
                    }
                    h[si][si] += (u - 1.0) * n2;
                    h[dim + si][dim + si] += (u - 1.0) * n2;
                }
                // Jacobi for the real symmetric 2dim x 2dim matrix
                let m = 2 * dim;
                let mut v = vec![vec![0.0_f64; m]; m];
                for i in 0..m { v[i][i] = 1.0; }
                for _ in 0..60 {
                    let mut p = 0usize;
                    let mut q = 1usize;
                    let mut mx = 0.0_f64;
                    for i in 0..m {
                        for j in (i + 1)..m {
                            if h[i][j].abs() > mx { mx = h[i][j].abs(); p = i; q = j; }
                        }
                    }
                    if mx < 1e-12 { break; }
                    let theta = (h[q][q] - h[p][p]) / (2.0 * h[p][q]);
                    let tt = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                    let c = 1.0 / (tt * tt + 1.0).sqrt();
                    let sn = tt * c;
                    for k in 0..m {
                        let (hkp, hkq) = (h[k][p], h[k][q]);
                        h[k][p] = c * hkp - sn * hkq;
                        h[k][q] = sn * hkp + c * hkq;
                    }
                    for k in 0..m {
                        let (hpk, hqk) = (h[p][k], h[q][k]);
                        h[p][k] = c * hpk - sn * hqk;
                        h[q][k] = sn * hpk + c * hqk;
                    }
                    for k in 0..m {
                        let (vkp, vkq) = (v[k][p], v[k][q]);
                        v[k][p] = c * vkp - sn * vkq;
                        v[k][q] = sn * vkp + c * vkq;
                    }
                }
                // lowest eigenvalue and its eigenvector
                let mut best = 0usize;
                for i in 1..m { if h[i][i] < h[best][best] { best = i; } }
                // ground state: u + i v
                let mut psi = vec![(0.0_f64, 0.0_f64); dim];
                for s in 0..dim {
                    psi[s] = (v[s][best], v[dim + s][best]);
                }
                // density matrix M_00 and M_01
                let mut m00 = 0.0_f64;
                let mut m01 = (0.0_f64, 0.0_f64);
                for (si, s) in b.iter().enumerate() {
                    let amp = psi[si];
                    let p2 = amp.0 * amp.0 + amp.1 * amp.1;
                    m00 += p2 * (s[0] + s[1]) as f64;
                    // c^dag_{ia} c_{ja} for all three directed bonds
                    for a in 0..2 {
                        for (mi, ni) in [(0usize, 1usize), (1, 2), (2, 0)] {
                        let m = 2 * mi + a;
                        let n = 2 * ni + a;
                        if s[n] >= 1 {
                            let mut s2 = *s;
                            s2[n] -= 1;
                            s2[m] += 1;
                            if let Some(sj) = index_of(&b, &s2) {
                                let amp2 = psi[sj];
                                let w = (s[n] as f64).sqrt() * (s2[m] as f64).sqrt();
                                m01.0 += w * (amp.0 * amp2.0 + amp.1 * amp2.1);
                                m01.1 += w * (amp.0 * amp2.1 - amp.1 * amp2.0);
                            }
                        }
                        }
                    }
                }
                m01.0 /= 3.0;
                m01.1 /= 3.0;
                // exact sum rule: tr M / 3 = N / 3 for any state in the N sector
                let a = nfill as f64 / 3.0;
                let _ = m00;
                let c2 = m01.0 * m01.0 + m01.1 * m01.1;
                if a.abs() < 1e-12 {
                    results.push((u, f64::NAN, 0.0, h[best][best]));
                    continue;
                }
                let rho2 = 2.0 * c2 / (a * a);
                let mut d = m01.1.atan2(m01.0);
                while d > std::f64::consts::PI / 3.0 { d -= TAU / 3.0; }
                while d <= -std::f64::consts::PI / 3.0 { d += TAU / 3.0; }
                results.push((u, rho2, d, h[best][best]));
                all.push((phi, u, nfill, rho2, d));
            }
            println!("# phi={:.4}", phi);
            for (u, rho2, d, e) in results {
                println!("  U={u:5.1}  rho^2={rho2:.6}  delta={d:+.6}  E0={e:.4}");
            }
        }
    }
    println!("# required rho^2 (1, 1.25, 1.666667); required delta (0.222222, 0.1, 0.051282)");
    // Search for a single (phi, U) whose three fillings match the three targets
    // in any order.
    let trho = [1.0_f64, 1.25, 5.0 / 3.0];
    let tdel = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let mut best = (f64::INFINITY, 0.0_f64, 0.0_f64, [0usize; 3]);
    for &(phi, u, _, _, _) in &all {
        // collect the three fillings at this (phi, U)
        let vals: Vec<(usize, f64, f64)> = all.iter()
            .filter(|(p2, u2, _, _, _)| (*p2 - phi).abs() < 1e-12 && (*u2 - u).abs() < 1e-12)
            .map(|(_, _, n, r, d)| (*n, *r, *d)).collect();
        if vals.len() != 3 { continue; }
        for order in [[0usize, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            let mut err = 0.0;
            for s in 0..3 {
                let (_, r, d) = vals[order[s]];
                err += (r - trho[s]).powi(2) + (d - tdel[s]).powi(2);
            }
            if err < best.0 { best = (err, phi, u, order); }
        }
    }
    println!("# best single-U triple: phi={:.4} U={:.1} assignment {:?} residual {:.4e}",
        best.1, best.2, best.3, best.0);
    println!("# (residual is a sum over 3 fillings of (rho^2-rho^2_t)^2 + (delta-delta_t)^2)");
}
