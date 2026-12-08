//! Is Q(n) = (n+1)^2/(6n) a derivation, and does the same n force the phases?
//!
//! Part 1: exact algebra. With the circulant identity Q = 1/3 + 2|c|^2/(3a^2),
//! the rule Q(n) = (n+1)^2/(6n) is equivalent to |c|^2/a^2 = (n^2+1)/(4n).
//! In the same parametrisation the sqrt-masses are x_k = a + 2|c| cos(delta +
//! 2 pi k/3), so Q depends only on |c|/a while delta = arg c is an independent
//! direction: no function of Q can fix delta.
//!
//! Part 2: solve the rule families exactly over the rationals and report the
//! rank and nullity. A family with nullity > 0 is not a derivation but a fit
//! with free parameters; a nullity-0 fit costs one parameter per value.
//!
//! Part 3: the look-elsewhere null: how often does a random small-rational
//! triple admit a rule of the same family?


type F = (i128, i128); // reduced fraction, positive denominator

fn gcd_i(mut a: i128, mut b: i128) -> i128 {
    a = a.abs(); b = b.abs();
    while b != 0 { let t = a % b; a = b; b = t; }
    if a == 0 { 1 } else { a }
}

fn f(n: i128, d: i128) -> F {
    let g = gcd_i(n, d);
    let s = if d < 0 { -1 } else { 1 };
    (s * n / g, s * d / g)
}

fn fadd(a: F, b: F) -> F { f(a.0 * b.1 + b.0 * a.1, a.1 * b.1) }
fn fsub(a: F, b: F) -> F { f(a.0 * b.1 - b.0 * a.1, a.1 * b.1) }
fn fmul(a: F, b: F) -> F { f(a.0 * b.0, a.1 * b.1) }
fn fdiv(a: F, b: F) -> F { f(a.0 * b.1, a.1 * b.0) }
fn fzero(a: F) -> bool { a.0 == 0 }

/// Reduced row echelon form; returns (rank, pivot columns).
fn rref(a: &mut Vec<Vec<F>>, cols: usize) -> (usize, Vec<usize>) {
    let rows = a.len();
    let mut pivots = Vec::new();
    let mut r = 0usize;
    for c in 0..cols {
        let mut p = None;
        for i in r..rows { if !fzero(a[i][c]) { p = Some(i); break; } }
        if let Some(i) = p {
            a.swap(r, i);
            let inv = a[r][c];
            for j in c..cols { a[r][j] = fdiv(a[r][j], inv); }
            for i2 in 0..rows {
                if i2 != r && !fzero(a[i2][c]) {
                    let factor = a[i2][c];
                    for j in c..cols { a[i2][j] = fsub(a[i2][j], fmul(factor, a[r][j])); }
                }
            }
            pivots.push(c);
            r += 1;
        }
    }
    (r, pivots)
}

/// Null space of the homogeneous system (rows x cols).
fn null_space(rows: &[Vec<F>], cols: usize) -> (usize, Vec<Vec<F>>) {
    let mut a: Vec<Vec<F>> = rows.to_vec();
    let (rank, pivots) = rref(&mut a, cols);
    let mut basis = Vec::new();
    for free in 0..cols {
        if pivots.contains(&free) { continue; }
        let mut v = vec![f(0, 1); cols];
        v[free] = f(1, 1);
        for (r, &pc) in pivots.iter().enumerate() { v[pc] = fsub(f(0, 1), a[r][free]); }
        basis.push(v);
    }
    (rank, basis)
}

fn eval_rule(c: &[F], n: i128) -> F {
    // (c0 n^2 + c1 n + c2) / (c3 n + c4)
    let num = fadd(fadd(fmul(c[0], f(n * n, 1)), fmul(c[1], f(n, 1))), c[2]);
    let den = fadd(fmul(c[3], f(n, 1)), c[4]);
    fdiv(num, den)
}

fn eval_bilinear(c: &[F], n: i128) -> F {
    let num = fadd(fmul(c[0], f(n, 1)), c[1]);
    let den = fadd(fmul(c[2], f(n, 1)), c[3]);
    fdiv(num, den)
}

fn main() {
    // ---- Part 1: exact algebra and the modulus/phase split.
    println!("# Part 1: Q(n) = (n+1)^2/(6n) and the implied |c|^2/a^2");
    for n in 1..=3i128 {
        let qn = f((n + 1) * (n + 1), 6 * n);
        let implied = fdiv(fsub(fmul(f(3, 1), qn), f(1, 1)), f(2, 1)); // (3Q-1)/2
        let closed = f(n * n + 1, 4 * n);
        println!("#   n={n}: Q={}/{} ; |c|^2/a^2 = {}/{} ; (n^2+1)/(4n) = {}/{} ; equal {}",
            qn.0, qn.1, implied.0, implied.1, closed.0, closed.1, implied == closed);
    }
    println!("#   circulant check (sqrt-masses x_k = a + 2|c| cos(delta + 2 pi k/3)):");
    for n in 1..=3i128 {
        let r = ((n * n + 1) as f64 / (4 * n) as f64).sqrt();
        let q_target = ((n + 1) * (n + 1)) as f64 / (6 * n) as f64;
        let (mut worst_q, mut worst_d) = (0.0_f64, 0.0_f64);
        let mut valid = 0usize;
        for step in 0..2000 {
            let delta = 0.001 + 0.60 * step as f64 / 2000.0;
            let x: Vec<f64> = (0..3).map(|k| 1.0 + 2.0 * r * (delta + 2.0 * std::f64::consts::PI * k as f64 / 3.0).cos()).collect();
            if x.iter().any(|v| *v <= 1e-3) { continue; }
            valid += 1;
            let s: f64 = x.iter().sum();
            let q: f64 = x.iter().map(|v| v * v).sum::<f64>() / (s * s);
            let (mut re, mut im) = (0.0, 0.0);
            for (k, v) in x.iter().enumerate() {
                let th = -2.0 * std::f64::consts::PI * k as f64 / 3.0;
                re += v * th.cos();
                im += v * th.sin();
            }
            worst_q = worst_q.max((q - q_target).abs());
            worst_d = worst_d.max((im.atan2(re).abs() - delta).abs());
        }
        println!("#     n={n}: {valid} physical phases; max |Q - Q(n)| = {:.2e}, max |delta_recovered - delta| = {:.2e}",
            worst_q, worst_d);
    }

    // ---- Part 2a: the Q rule family (a n^2 + b n + c)/(d n + e).
    let q_target = [f(2, 3), f(3, 4), f(8, 9)];
    let mut rows = Vec::new();
    for (i, qt) in q_target.iter().enumerate() {
        let n = i as i128 + 1;
        rows.push(vec![f(n * n, 1), f(n, 1), f(1, 1), fsub(f(0, 1), fmul(*qt, f(n, 1))), fsub(f(0, 1), *qt)]);
    }
    let (rank, basis) = null_space(&rows, 5);
    println!("# Part 2a: Q rules (a n^2 + b n + c)/(d n + e): rank {rank} of 5, nullity {}", 5 - rank);
    println!("#   one null direction is the common scaling of a rule, so distinct fitting rules form a");
    println!("#   one-parameter family: the data do not select (n+1)^2/(6n) among them");
    for c in basis.iter() {
        let vals: Vec<String> = (1..=3).map(|n| { let v = eval_rule(c, n); format!("{}/{}", v.0, v.1) }).collect();
        println!("#   basis rule {:?} -> {:?}", c, vals);
    }
    // the two known members must be in the span: verify by direct evaluation
    let r1 = [f(1, 1), f(2, 1), f(1, 1), f(6, 1), f(0, 1)];
    let r2 = [f(0, 1), f(-1, 1), f(11, 1), f(-3, 1), f(18, 1)];
    for (name, c) in [("(n+1)^2/(6n)", r1), ("(11-n)/(18-3n)", r2)] {
        let vals: Vec<String> = (1..=3).map(|n| { let v = eval_rule(&c, n); format!("{}/{}", v.0, v.1) }).collect();
        println!("#   {name} -> {:?} (matches targets: {})", vals,
            (1..=3).all(|n| eval_rule(&c, n) == q_target[(n - 1) as usize]));
    }

    // ---- Part 2b: phase rules.
    let d_target = [f(2, 9), f(1, 10), f(2, 39)];
    let mut brows = Vec::new();
    for (i, dt) in d_target.iter().enumerate() {
        let n = i as i128 + 1;
        brows.push(vec![f(n, 1), f(1, 1), fsub(f(0, 1), fmul(*dt, f(n, 1))), fsub(f(0, 1), *dt)]);
    }
    let (brank, bbasis) = null_space(&brows, 4);
    println!("# Part 2b: phase rules (p n + q)/(r n + s): rank {brank} of 4, nullity {}", 4 - brank);
    println!("#   the single null direction is the common scaling, so the bilinear rule is unique up to scale");
    println!("#   (the basis vector scaled by 42 is (46-8n)/(129n+42), the interpolant found previously)");
    for c in bbasis.iter() {
        let vals: Vec<String> = (1..=3).map(|n| { let v = eval_bilinear(c, n); format!("{}/{}", v.0, v.1) }).collect();
        println!("#   basis rule {:?} -> {:?}", c, vals);
    }
    // 2/(a n + b): two unknowns, three equations -> inconsistent
    let mut two = Vec::new();
    for (i, dt) in d_target.iter().enumerate() {
        let n = i as i128 + 1;
        // 2/(a n + b) = dt  <=>  dt*(a n + b) = 2
        two.push(vec![fmul(*dt, f(n, 1)), *dt, f(2, 1)]);
    }
    let mut aug = two.clone();
    let (trank, tpiv) = rref(&mut aug, 3);
    let inconsistent = tpiv.contains(&2);
    println!("#   2/(a n + b): rank {trank} of 2 unknowns, augmented pivot in the constant column: {inconsistent} -> no fit");
    // 2/(a n^2 + b n + c): three unknowns, unique solution
    let mut three = Vec::new();
    for (i, dt) in d_target.iter().enumerate() {
        let n = i as i128 + 1;
        three.push(vec![fmul(*dt, f(n * n, 1)), fmul(*dt, f(n, 1)), *dt, f(2, 1)]);
    }
    let mut aug3 = three.clone();
    let (thrank, _) = rref(&mut aug3, 4);
    println!("#   2/(a n^2 + b n + c): rank {thrank} of 3 unknowns + constant; solution (a,b,c) = ({}, {}, {})",
        aug3[0][3].0 / aug3[0][3].1, aug3[1][3].0 / aug3[1][3].1, aug3[2][3].0 / aug3[2][3].1);

    // ---- Part 3: look-elsewhere null over random small-rational triples.
    let mut state = 0x9E3779B97F4A7C15_u64;
    let trials = 20000usize;
    let mut integral = 0usize;
    for _ in 0..trials {
        let mut t = [f(0, 1); 3];
        for i in 0..3 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let num = 1 + (state >> 11) % 3;
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let den = 5 + (state >> 11) % 36;
            t[i] = f(num as i128, den as i128);
        }
        let mut rows3 = Vec::new();
        for (i, ti) in t.iter().enumerate() {
            let n = i as i128 + 1;
            rows3.push(vec![fmul(*ti, f(n * n, 1)), fmul(*ti, f(n, 1)), *ti, f(2, 1)]);
        }
        let mut a = rows3;
        let (r, piv) = rref(&mut a, 4);
        if r == 3 && !piv.contains(&3) {
            let sol = [a[0][3], a[1][3], a[2][3]];
            if sol.iter().all(|v| v.1 == 1 && v.0.abs() <= 12) { integral += 1; }
        }
    }
    println!("# Part 3: {trials} random small-rational triples: rational quadratic rule exists for all");
    println!("#   (rank 3 of 3 unknowns whenever the system is nonsingular); integral rule: {integral} ({:.2}%)",
        100.0 * integral as f64 / trials as f64);
    println!("# Verdict: Q(n) compresses three values into one parameter, but the closed form is not");
    println!("#   selected: a one-parameter family of quadratic-over-linear rules fits exactly.");
    println!("#   The phase triple is matched by a unique bilinear rule with 3 effective parameters,");
    println!("#   or by the unique 2/(4n^2-n+6) with 3 parameters - one per value, no compression.");
    println!("#   And Q cannot force the phases at all: delta = arg c is independent of |c|/a.");
}
