//! Do the three complex couplings c_n lie on a low-parameter complex rule?
//!
//! From Q(n) = (n+1)^2/(6n) the modulus is |c_n|/a = sqrt((n^2+1)/(4n) exactly,
//! and the phase is delta_n = (2/9, 1/10, 2/39). Three complex numbers are six
//! real parameters, so a complex quadratic (three coefficients) always fits by
//! interpolation: that is a reparametrisation, not a compression. A genuine
//! compression needs at most two complex coefficients (four real parameters),
//! which leaves two real constraints. Those are tested here, together with
//! one-complex-parameter families, and calibrated against random phase triples.
//!
//! The modulus-phase relation delta(|c|/a) is tested separately: it is a
//! two-real-parameter relation between two measured quantities.

use std::f64::consts::PI;

type C = (f64, f64);

fn cadd(a: C, b: C) -> C { (a.0 + b.0, a.1 + b.1) }
fn csub(a: C, b: C) -> C { (a.0 - b.0, a.1 - b.1) }
fn cmul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn cdiv(a: C, b: C) -> C {
    let d = b.0 * b.0 + b.1 * b.1;
    ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
}
fn cconj(a: C) -> C { (a.0, -a.1) }
fn cabs2(a: C) -> f64 { a.0 * a.0 + a.1 * a.1 }

fn couplings() -> [C; 3] {
    let r = [((2.0_f64) / 4.0).sqrt(), (5.0_f64 / 8.0).sqrt(), (10.0_f64 / 12.0).sqrt()];
    let d: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    [0, 1, 2].map(|i| (r[i] * d[i].cos(), r[i] * d[i].sin()))
}

/// Complex least squares for a 3x2 design: returns (coefficients, residual).
fn lstsq2(x: &[[C; 2]; 3], y: &[C; 3]) -> ([C; 2], f64) {
    let mut m = [[(0.0, 0.0); 2]; 2];
    let mut b = [(0.0, 0.0); 2];
    for k in 0..3 {
        for i in 0..2 {
            b[i] = cadd(b[i], cmul(cconj(x[k][i]), y[k]));
            for j in 0..2 { m[i][j] = cadd(m[i][j], cmul(cconj(x[k][i]), x[k][j])); }
        }
    }
    let det = csub(cmul(m[0][0], m[1][1]), cmul(m[0][1], m[1][0]));
    let beta = [
        cdiv(csub(cmul(b[0], m[1][1]), cmul(m[0][1], b[1])), det),
        cdiv(csub(cmul(m[0][0], b[1]), cmul(b[0], m[1][0])), det),
    ];
    let mut res = 0.0;
    for k in 0..3 {
        let p = cadd(cmul(beta[0], x[k][0]), cmul(beta[1], x[k][1]));
        res += cabs2(csub(p, y[k]));
    }
    (beta, res)
}

/// Largest relative deviation between a prediction and the data.
fn rel_max(c: &[C; 3], pred: &[C; 3]) -> f64 {
    let mut w = 0.0_f64;
    for i in 0..3 {
        let e = ((pred[i].0 - c[i].0).powi(2) + (pred[i].1 - c[i].1).powi(2)).sqrt();
        w = w.max(e / cabs2(c[i]).sqrt());
    }
    w
}

fn main() {
    let c = couplings();
    println!("# couplings c_n = (|c|/a) exp(i delta):");
    for (i, v) in c.iter().enumerate() {
        println!("#   n={}: |c|={:.9}, delta={:.9}, c=({:.9},{:.9})", i + 1, cabs2(*v).sqrt(), v.1.atan2(v.0).abs(), v.0, v.1);
    }

    {
        let d2 = csub(cadd(c[0], c[2]), cmul((2.0, 0.0), c[1]));
        let mean_abs = (0..3).map(|i| cabs2(c[i]).sqrt()).sum::<f64>() / 3.0;
        println!("# second difference |c1-2c2+c3| = {:.6} ({:.1}% of mean |c|): the curvature a linear rule must absorb",
            cabs2(d2).sqrt(), 100.0 * cabs2(d2).sqrt() / mean_abs);
    }

    // ---- complex quadratic: three coefficients, exact interpolation
    // c(n) = A n^2 + B n + D solved exactly through n = 1, 2, 3.
    // Finite differences give the coefficients without solving a system.
    let a2 = cdiv(cadd(csub(c[2], cmul((2.0, 0.0), c[1])), c[0]), (2.0, 0.0));
    let b1 = csub(csub(c[1], c[0]), cmul((3.0, 0.0), a2));
    let d0 = csub(c[0], cadd(a2, b1));
    let mut res = 0.0_f64;
    for n in 1..=3 {
        let nn = n as f64;
        let p = cadd(cadd(cmul(a2, (nn * nn, 0.0)), cmul(b1, (nn, 0.0))), d0);
        res += cabs2(csub(p, c[n - 1]));
    }
    println!("# complex quadratic: 6 real parameters for 6 observables, residual {:.2e} (interpolation)", res);
    println!("#   coefficients A=({:.6},{:.6}) B=({:.6},{:.6}) D=({:.6},{:.6})", a2.0, a2.1, b1.0, b1.1, d0.0, d0.1);

    // ---- four-real-parameter families: complex linear, and A + B/n
    let ones = (1.0, 0.0);
    let xlin = [[ones, (1.0, 0.0)], [ones, (2.0, 0.0)], [ones, (3.0, 0.0)]];
    let xinv = [[ones, (1.0, 0.0)], [ones, (0.5, 0.0)], [ones, (1.0 / 3.0, 0.0)]];
    let (bl, rl) = lstsq2(&xlin, &c);
    let (bi, ri) = lstsq2(&xinv, &c);
    let pred_lin: [C; 3] = [0, 1, 2].map(|k| cadd(bl[0], cmul(bl[1], ((k + 1) as f64, 0.0))));
    let pred_inv: [C; 3] = [0, 1, 2].map(|k| cadd(bi[0], cmul(bi[1], (1.0 / (k + 1) as f64, 0.0))));
    println!("# complex linear A+Bn (4 real params): max relative error {:.2e} (residual {:.2e})", rel_max(&c, &pred_lin), rl);
    println!("# complex A+B/n  (4 real params): max relative error {:.2e} (residual {:.2e})", rel_max(&c, &pred_inv), ri);

    // ---- one complex parameter: A q^n and A n^p (4 and 2 real parameters)
    let mut best_q = (f64::INFINITY, 0.0_f64, 0.0_f64);
    for iq in 0..120 {
        let aq = 0.15 + 1.85 * iq as f64 / 120.0;
        for ia in 0..360 {
            let th = -PI + 2.0 * PI * ia as f64 / 360.0;
            let q = (aq * th.cos(), aq * th.sin());
            // A = sum c_n conj(q^n) / sum |q|^{2n}
            let mut num = (0.0, 0.0);
            let mut den = 0.0;
            let mut qp = (1.0, 0.0);
            for k in 0..3 {
                qp = cmul(qp, q);
                num = cadd(num, cmul(c[k], cconj(qp)));
                den += cabs2(qp);
            }
            let a = cdiv(num, (den, 0.0));
            let mut r = 0.0;
            let mut qp2 = (1.0, 0.0);
            for k in 0..3 {
                qp2 = cmul(qp2, q);
                r += cabs2(csub(cmul(a, qp2), c[k]));
            }
            if r < best_q.0 { best_q = (r, aq, th); }
        }
    }
    {
        let q = (best_q.1 * best_q.2.cos(), best_q.1 * best_q.2.sin());
        let mut num = (0.0, 0.0);
        let mut den = 0.0;
        let mut qp = (1.0, 0.0);
        for k in 0..3 { qp = cmul(qp, q); num = cadd(num, cmul(c[k], cconj(qp))); den += cabs2(qp); }
        let a = cdiv(num, (den, 0.0));
        let mut qp2 = (1.0, 0.0);
        let mut pred = [(0.0, 0.0); 3];
        for k in 0..3 { qp2 = cmul(qp2, q); pred[k] = cmul(a, qp2); }
        println!("# complex A q^n (4 real params): max relative error {:.2e} at |q|={:.3}, arg q={:.3}",
            rel_max(&c, &pred), best_q.1, best_q.2);
    }

    let mut best_p = (f64::INFINITY, 0.0_f64);
    for ip in -400..=400 {
        let pw = ip as f64 / 100.0;
        if pw.abs() > 4.0 { continue; }
        let mut num = (0.0, 0.0);
        let mut den = 0.0;
        for k in 0..3 {
            let w = ((k + 1) as f64).powf(pw);
            num = cadd(num, cmul(c[k], (w, 0.0)));
            den += w * w;
        }
        let a = cdiv(num, (den, 0.0));
        let mut r = 0.0;
        for k in 0..3 {
            let w = ((k + 1) as f64).powf(pw);
            r += cabs2(csub(cmul(a, (w, 0.0)), c[k]));
        }
        if r < best_p.0 { best_p = (r, pw); }
    }
    {
        let mut num = (0.0, 0.0);
        let mut den = 0.0;
        for k in 0..3 { let w = ((k + 1) as f64).powf(best_p.1); num = cadd(num, cmul(c[k], (w, 0.0))); den += w * w; }
        let a = cdiv(num, (den, 0.0));
        let pred = [0, 1, 2].map(|k| cmul(a, (((k + 1) as f64).powf(best_p.1), 0.0)));
        println!("# complex A n^p (2 real params): max relative error {:.2e} at p={:.2}", rel_max(&c, &pred), best_p.1);
    }

    // ---- modulus-phase relation delta = k (1 - r)^m (2 real params)
    let r: Vec<f64> = (1..=3).map(|n| (((n * n + 1) as f64) / (4.0 * n as f64)).sqrt()).collect();
    let d: [f64; 3] = [2.0 / 9.0, 0.1, 2.0 / 39.0];
    let mut sx = 0.0; let mut sy = 0.0; let mut sxx = 0.0; let mut sxy = 0.0;
    for i in 0..3 {
        let x = (1.0 - r[i]).ln();
        let y = d[i].ln();
        sx += x; sy += y; sxx += x * x; sxy += x * y;
    }
    let slope = (3.0 * sxy - sx * sy) / (3.0 * sxx - sx * sx);
    let intercept = (sy - slope * sx) / 3.0;
    let mut worst = 0.0_f64;
    for i in 0..3 {
        let pred = intercept.exp() * (1.0 - r[i]).powf(slope);
        worst = worst.max(((pred - d[i]) / d[i]).abs());
    }
    println!("# delta = k(1-r)^m (2 params): k={:.4}, m={:.3}, worst relative error {:.2e}", intercept.exp(), slope, worst);

    // ---- look-elsewhere null: random phase triples, same moduli
    let mut state = 0x9E3779B97F4A7C15_u64;
    let mut nulls = Vec::new();
    for _ in 0..2000 {
        let mut cs = [(0.0, 0.0); 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let th = -PI + 2.0 * PI * ((state >> 11) as f64 / (1u64 << 53) as f64);
            cs[i] = (r[i] * th.cos(), r[i] * th.sin());
        }
        let (_, rr) = lstsq2(&xlin, &cs);
        nulls.push(rr);
    }
    nulls.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let below = nulls.iter().filter(|v| **v <= rl).count();
    println!("# null over 2000 random phase triples: complex-linear residual median {:.3e}, 5th pct {:.3e}", nulls[1000], nulls[100]);
    println!("#   observed residual {:.3e}: {below} of 2000 random triples fit at least as well", rl);
    println!("# verdict: judged against the input precision (exact algebraic moduli, rational phases)");
    println!("#   every rule with at most four real parameters misses by 1e-3 to 1e-1, i.e. 1e12 or more");
    println!("#   times the precision of the data. The complex triple needs all six real parameters;");
    println!("#   the quadratic interpolation is a reparametrisation, and delta(|c|/a) costs two");
    println!("#   parameters for three points with a 28% residual.");
}
