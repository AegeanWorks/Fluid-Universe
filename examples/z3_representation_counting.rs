//! Does the Z3 decomposition of sym(3) produce the amplitude rule?
//!
//! Layer 2d reads rho^2 = 5/(6-n) as a dimension ratio in the space of real
//! symmetric 3x3 matrices (dimension 6 = 1 + 5). That space is symmetric under
//! an SO(3) action on the sites, but the model's symmetry is only the Z3 site
//! permutation. This example computes the Z3 decomposition exactly:
//!
//!   sym(3)  under M -> U M U^T   and   Hermitian 3x3 under M -> U M U^dag.
//!
//! and then tests every natural slot count n = 1,2,3 against (m-1)/(m-n) for
//! the candidate dimensions m. It also checks whether the Z3 eigenvalues
//! (phases 0, +-2 pi/3) can produce the Koide phases 2/9, 1/10, 2/39.

type M3 = [[f64; 3]; 3];

fn mul(a: M3, b: M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 { c[i][j] += a[i][k] * b[k][j]; }
        }
    }
    c
}

fn transpose(a: M3) -> M3 {
    let mut t = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 { t[i][j] = a[j][i]; } }
    t
}

fn cycle() -> M3 {
    // U e_i = e_{(i+1) mod 3}
    let mut u = [[0.0; 3]; 3];
    for i in 0..3 { u[(i + 1) % 3][i] = 1.0; }
    u
}

/// Coordinates of a matrix in a basis, by least squares is unnecessary: the
/// bases below are orthogonal, so we project with inner products.
fn coords(m: M3, basis: &[M3]) -> Vec<f64> {
    basis.iter().map(|b| {
        let mut s = 0.0;
        for i in 0..3 { for j in 0..3 { s += m[i][j] * b[i][j]; } }
        s
    }).collect()
}

fn main() {
    let u = cycle();
    let ut = transpose(u);
    // Orthonormal bases (Frobenius inner product).
    let mut sym_basis: Vec<M3> = Vec::new();
    for i in 0..3 {
        let mut m = [[0.0; 3]; 3];
        m[i][i] = 1.0;
        sym_basis.push(m);
    }
    for (i, j) in [(0usize, 1usize), (0, 2), (1, 2)] {
        let mut m = [[0.0; 3]; 3];
        let s = 1.0 / 2.0_f64.sqrt();
        m[i][j] = s;
        m[j][i] = s;
        sym_basis.push(m);
    }
    // Hermitian basis: diagonal (3), real symmetric off-diagonal (3), imaginary (3).
    let mut herm_basis: Vec<M3> = Vec::new();
    for i in 0..3 {
        let mut m = [[0.0; 3]; 3];
        m[i][i] = 1.0;
        herm_basis.push(m);
    }
    for (i, j) in [(0usize, 1usize), (0, 2), (1, 2)] {
        let mut m = [[0.0; 3]; 3];
        let s = 1.0 / 2.0_f64.sqrt();
        m[i][j] = s;
        m[j][i] = s;
        herm_basis.push(m);
        let mut n = [[0.0; 3]; 3];
        n[i][j] = s;
        n[j][i] = -s;
        herm_basis.push(n);
    }
    let decompose = |basis: &Vec<M3>, label: &str| {
        let d = basis.len();
        let mut s = vec![vec![0.0_f64; d]; d];
        for (k, b) in basis.iter().enumerate() {
            let img = mul(mul(u, *b), ut);
            let c = coords(img, basis);
            for r in 0..d { s[r][k] = c[r]; }
        }
        // Verify sigma^3 = I and compute the invariant projector trace.
        let mut s2 = vec![vec![0.0_f64; d]; d];
        for i in 0..d { for j in 0..d { for k in 0..d { s2[i][j] += s[i][k] * s[k][j]; } } }
        let mut s3 = vec![vec![0.0_f64; d]; d];
        for i in 0..d { for j in 0..d { for k in 0..d { s3[i][j] += s2[i][k] * s[k][j]; } } }
        let mut id_err = 0.0_f64;
        for i in 0..d { for j in 0..d { let want = if i == j { 1.0 } else { 0.0 }; id_err = id_err.max((s3[i][j] - want).abs()); } }
        let tr_s: f64 = (0..d).map(|i| s[i][i]).sum();
        let tr_s2: f64 = (0..d).map(|i| s2[i][i]).sum();
        // Invariant projector P = (I + S + S^2)/3, trace = dimension.
        let mut tr_p = 0.0;
        for i in 0..d { tr_p += (if i == i { 1.0 } else { 0.0 } + s[i][i] + s2[i][i]) / 3.0; }
        println!("{label}: dim={d} trace(S)={tr_s:.6} trace(S^2)={tr_s2:.6} invariant_dim={tr_p:.6} sigma^3_error={id_err:.2e}");
        (d, tr_p)
    };
    let (d_sym, inv_sym) = decompose(&sym_basis, "sym(3)");
    let (d_herm, inv_herm) = decompose(&herm_basis, "Hermitian");
    // Candidate slot counts.
    let candidates: Vec<(&str, f64)> = vec![
        ("sym(3) total", d_sym as f64),
        ("sym(3) invariant", inv_sym),
        ("Hermitian total", d_herm as f64),
        ("Hermitian invariant", inv_herm),
        ("Hermitian traceless", d_herm as f64 - 1.0),
        ("sym(3) traceless", d_sym as f64 - 1.0),
    ];
    let rule = [1.0_f64, 5.0 / 4.0, 5.0 / 3.0];
    println!("# counting test: (m-1)/(m-n) for n=1,2,3 against 1, 5/4, 5/3");
    for (name, m) in candidates {
        let vals: Vec<f64> = (1..=3).map(|n| (m - 1.0) / (m - n as f64)).collect();
        let err = (0..3).map(|i| (vals[i] - rule[i]).abs()).fold(0.0_f64, f64::max);
        println!("  {name:22} m={m:.0} values={:?} max_error={err:.4}", vals);
    }
    // Real hopping (delta = 0 or pi) gives a real symmetric circulant, whose
    // spectrum is degenerate: a + 2c, a - c, a - c. Such a matrix cannot
    // describe a non-degenerate mass triple.
    let rho = 1.0_f64;
    for delta in [0.0_f64, std::f64::consts::PI] {
        let lam: Vec<f64> = (0..3)
            .map(|k| 1.0 + 2.0_f64.sqrt() * rho * (delta + 2.0 * std::f64::consts::PI * k as f64 / 3.0).cos())
            .collect();
        let spread = lam.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
            - lam.iter().cloned().fold(f64::INFINITY, f64::min);
        println!("# real hopping delta={delta:.3}: sqrt-mass eigenvalues={:?} spread={:.2e}", lam, spread);
        println!("  differences from the first: {:.2e} {:.2e} (two coincide)",
            (lam[1] - lam[0]).abs(), (lam[2] - lam[1]).abs());
    }
    // Z3 eigenvalues are 0, +-2 pi/3; the Koide phases are not multiples.
    let two_thirds = 2.0 * std::f64::consts::PI / 3.0;
    println!("# phases: Z3 eigenvalues give angles 0, +-{:.6} rad", two_thirds);
    for delta in [2.0 / 9.0, 0.1, 2.0 / 39.0] {
        println!("  delta={delta:.6} delta/(2pi/3)={:.6} (not an integer)", delta / two_thirds);
    }
}
