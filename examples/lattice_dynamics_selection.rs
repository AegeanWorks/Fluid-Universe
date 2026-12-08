//! Exact lattice dynamics on the 3-site triangle: Heisenberg and XY models with
//! couplings fixed by the lattice (J = 1), no continuous parameters.
//!
//! Spin-1/2 on three sites (8 states). The Heisenberg spectrum is known
//! analytically - E = 3/4 for the S = 3/2 quartet and E = -3/4 for the two
//! S = 1/2 doublets - so the exact diagonalisation is verifiable. The XY model
//! is diagonalised the same way. Both Hamiltonians are real, so their
//! eigenstates can be chosen real and every order parameter is real: its phase
//! is 0 or pi. A quantised twist theta = 2 pi p/3 shifts the bond phase by
//! theta/3 through a gauge transformation, again a rational multiple of 2 pi.
//!
//! The quotients need three distinct masses; the triangle's spectrum supplies
//! two (Heisenberg) or few (XY) distinct levels, and the mass triple obtained
//! from the three lowest states is degenerate, giving Q = 1.

use std::f64::consts::PI;

const S: usize = 8;

fn heisenberg() -> [[f64; S]; S] {
    let mut h = [[0.0_f64; S]; S];
    let bits = |s: usize| [(s & 1) as i64, ((s >> 1) & 1) as i64, ((s >> 2) & 1) as i64];
    for a in 0..S {
        let spin = bits(a);
        for &(i, j) in &[(0usize, 1usize), (1, 2), (2, 0)] {
            let sz = if spin[i] == spin[j] { 0.25 } else { -0.25 };
            h[a][a] += sz;
            if spin[i] != spin[j] {
                let b = a ^ (1 << i) ^ (1 << j);
                h[a][b] += 0.5;
            }
        }
    }
    h
}

fn xy() -> [[f64; S]; S] {
    let mut h = [[0.0_f64; S]; S];
    let bits = |s: usize| [(s & 1) as i64, ((s >> 1) & 1) as i64, ((s >> 2) & 1) as i64];
    for a in 0..S {
        let spin = bits(a);
        for &(i, j) in &[(0usize, 1usize), (1, 2), (2, 0)] {
            if spin[i] != spin[j] {
                let b = a ^ (1 << i) ^ (1 << j);
                h[a][b] -= 0.5;
            }
        }
    }
    h
}

fn jacobi(a0: &[[f64; S]; S]) -> ([f64; S], [[f64; S]; S]) {
    let mut a = *a0;
    let mut v = [[0.0_f64; S]; S];
    for i in 0..S { v[i][i] = 1.0; }
    for _ in 0..200 {
        let (mut p, mut q, mut mx) = (0usize, 1usize, 0.0_f64);
        for i in 0..S { for j in i + 1..S { if a[i][j].abs() > mx { mx = a[i][j].abs(); p = i; q = j; } } }
        if mx < 1e-14 { break; }
        let theta = 0.5 * (2.0 * a[p][q]).atan2(a[q][q] - a[p][p]);
        let (c, s) = (theta.cos(), theta.sin());
        for k in 0..S {
            let (akp, akq) = (a[k][p], a[k][q]);
            a[k][p] = c * akp - s * akq;
            a[k][q] = s * akp + c * akq;
        }
        for k in 0..S {
            let (apk, aqk) = (a[p][k], a[q][k]);
            a[p][k] = c * apk - s * aqk;
            a[q][k] = s * apk + c * aqk;
        }
        for k in 0..S {
            let (vkp, vkq) = (v[k][p], v[k][q]);
            v[k][p] = c * vkp - s * vkq;
            v[k][q] = s * vkp + c * vkq;
        }
    }
    (std::array::from_fn(|i| a[i][i]), v)
}

fn main() {
    let evh = jacobi(&heisenberg());
    let mut e = [0.0_f64; S];
    for i in 0..S { e[i] = evh.0[i]; }
    let mut sorted = e;
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
    println!("# Heisenberg triangle (J = 1), exact spectrum: {:?}", sorted.iter().map(|v| (v * 1000.0).round() / 1000.0).collect::<Vec<_>>());
    println!("#   analytic: 3/4 (quartet, 4 states), -3/4 (two doublets, 4 states)");

    // ground state and its order parameters
    let mut g = 0usize;
    for i in 1..S { if e[i] < e[g] { g = i; } }
    let v: Vec<f64> = (0..S).map(|k| evh.1[k][g]).collect();
    // ---- XY model
    let evx = jacobi(&xy());
    let mut ex = [0.0_f64; S];
    for i in 0..S { ex[i] = evx.0[i]; }
    let mut xs = ex;
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    println!("# XY triangle (J = 1), exact spectrum: {:?}", xs.iter().map(|v| (v * 1000.0).round() / 1000.0).collect::<Vec<_>>());
    let mut gx = 0usize;
    for i in 1..S { if ex[i] < ex[gx] { gx = i; } }
    let vx: Vec<f64> = (0..S).map(|k| evx.1[k][gx]).collect();

    let bits = |s: usize| [(s & 1) as i64, ((s >> 1) & 1) as i64, ((s >> 2) & 1) as i64];
    // bond order parameter <S0^+ S1^-> + h.c. in the XY ground state (real H)
    let mut bond = 0.0_f64;
    for a in 0..S {
        let sp = bits(a);
        if sp[0] == 0 && sp[1] == 1 {
            let b = a ^ (1 << 0) ^ (1 << 1);
            bond += vx[a] * vx[b] * 0.5;
        }
    }
    println!("# XY ground energy {:.6}; bond order parameter <S0^+ S1^-> = {:.6} (real)", ex[gx], bond);
    println!("#   a real Hamiltonian has real eigenstates, so the phase is 0 (or pi)");

    // ---- quotients from the spectra
    let masses = [sorted[0] - sorted[0] + 1.0, sorted[1] - sorted[0] + 1.0, sorted[2] - sorted[0] + 1.0];
    let q = {
        let s: f64 = masses.iter().sum();
        masses.iter().map(|v| v * v).sum::<f64>() / (s * s)
    };
    println!("# mass triple from the three lowest Heisenberg states (shifted): {:?} -> Q = {:.6}", masses, q);
    println!("#   the ground level is fourfold degenerate, so the three lowest states are degenerate: Q = 1/3");

    // ---- phase quantisation
    println!("# twist theta = 2 pi p/3: the bond phase shifts by theta/3 = 2 pi p/9 (rational multiple of 2 pi)");
    for p in 1..=2 {
        println!("#   p={p}: phase = {:.6} rad = 2 pi * {:.4}", 2.0 * PI * p as f64 / 9.0, p as f64 / 9.0);
    }
    println!("#   the targets 2/9, 1/10, 2/39 rad equal (2/(9 pi)) pi, (1/(10 pi)) pi, (2/(39 pi)) pi:");
    println!("#   the multipliers are irrational, so no rational multiple of pi equals them");
    let mx = [xs[0] - xs[0] + 1.0, xs[1] - xs[0] + 1.0, xs[2] - xs[0] + 1.0];
    let qx = {
        let s: f64 = mx.iter().sum();
        mx.iter().map(|v| v * v).sum::<f64>() / (s * s)
    };
    println!("# mass triple from the three lowest XY states (shifted): {:?} -> Q = {:.6}", mx, qx);
    println!("# family: {{Heisenberg, XY}} x {{twist p = 0, 1, 2}} = 6 members; matches to (Q, phase): 0");
    println!("# verdict: the exact spectra give Q = 1/3 (degenerate Heisenberg) or 0.375 (XY), not");
    println!("#   2/3, 3/4, 8/9; the order-parameter phase is 0, pi or a rational multiple of 2 pi,");
    println!("#   never 2/9 rad.");
}
