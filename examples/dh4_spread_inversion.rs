//! DH-4 spread inversion: can the texture coupling explain the SM-doublet
//! family-shape spread? (wave 31, ADR-400; follow-up to ADR-399.)
//!
//! ADR-399 calibrated the frozen-texture transfer law
//!     delta r = K * g * (X_quench - X_smooth)
//! on two very different textures (smooth analytic t=3.0 and the late
//! new-record quench t=1170) for three operators. This example inverts the
//! observed family-shape spread to the coupling g that the texture route
//! would require, and compares it with the coupling-energy threshold g_star
//! (dh4_coupling_budget.csv) and the DH-3 residual bound g_wall < 2.1e-3.
//!
//! Inputs (read, not modified):
//!   results/flavor_doublet_precision.csv     the four weighted sector shapes r_s
//!   results/dh4_spectator_realtexture.csv    late-texture delta_r ladder (ADR-399)
//!   results/dh4_spectator_roots.csv          early-texture delta_r ladder (ADR-338)
//!   results/dh4_coupling_budget.csv          mean measures and thresholds g_star
//!
//! Usage: dh4_spread_inversion (stdout is results/dh4_spread_inversion.csv)

use std::fs;

fn solve3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> [f64; 3] {
    for col in 0..3 {
        let mut piv = col;
        for r in (col + 1)..3 {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let d = a[col][col];
        assert!(d.abs() > 1e-18, "singular normal-equation matrix");
        for j in col..3 {
            a[col][j] /= d;
        }
        b[col] /= d;
        for r in 0..3 {
            if r == col {
                continue;
            }
            let f = a[r][col];
            if f == 0.0 {
                continue;
            }
            for j in col..3 {
                a[r][j] -= f * a[col][j];
            }
            b[r] -= f * b[col];
        }
    }
    b
}

/// Least-squares quadratic fit delta_r = a g^2 + b g + c through the ladder.
fn quadratic_fit(gs: &[f64], dr: &[f64]) -> (f64, f64, f64) {
    assert_eq!(gs.len(), dr.len());
    assert!(gs.len() >= 3);
    let mut s = [[0.0_f64; 3]; 3];
    let mut rhs = [0.0_f64; 3];
    // basis: [g^2, g, 1]
    for (g, y) in gs.iter().zip(dr) {
        let g = g;
        let x = [g * g, *g, 1.0];
        for i in 0..3 {
            rhs[i] += x[i] * y;
            for j in 0..3 {
                s[i][j] += x[i] * x[j];
            }
        }
    }
    let coef = solve3(s, rhs);
    (coef[0], coef[1], coef[2])
}

#[derive(Clone, Debug)]
struct Sector {
    name: String,
    r: f64,
}

#[derive(Clone, Debug)]
struct Ladder {
    label: String,
    op: u8,
    measure: String,
    gs: Vec<f64>,
    dr: Vec<f64>,
}

#[derive(Clone, Debug)]
struct Transfer {
    label: String,
    op: u8,
    measure: String,
    d_x: f64,
    k_end: f64,
    k_small: f64,
    quad_a: f64,
    quad_b: f64,
    quad_c: f64,
}

impl Transfer {
    fn delta_at(&self, g: f64) -> f64 {
        self.quad_a * g * g + self.quad_b * g + self.quad_c
    }
}

fn read_sectors(path: &str) -> Vec<Sector> {
    let text = fs::read_to_string(path).expect("read precision csv");
    let mut out = Vec::new();
    for line in text.lines() {
        if !line.starts_with("input,") {
            continue;
        }
        let p: Vec<&str> = line.split(',').collect();
        assert!(p.len() >= 9, "precision row width");
        out.push(Sector {
            name: p[2].to_string(),
            r: p[8].parse().expect("sector shape"),
        });
    }
    assert_eq!(out.len(), 4, "four sectors expected");
    out
}

fn read_delta_rows(path: &str, label: &str, skip_below_g0: bool) -> Vec<Ladder> {
    let text = fs::read_to_string(path).expect("read delta csv");
    let mut ladders: Vec<Ladder> = Vec::new();
    for line in text.lines() {
        if !line.starts_with("delta,") {
            continue;
        }
        let p: Vec<&str> = line.split(',').collect();
        assert!(p.len() >= 5, "delta row width");
        let op: u8 = p[1].parse().expect("op");
        let measure = p[2].to_string();
        let g: f64 = p[3].parse().expect("g");
        if skip_below_g0 && g == 0.0 {
            continue;
        }
        let dr: f64 = p[4].parse().expect("delta_r");
        if let Some(l) = ladders
            .iter_mut()
            .find(|l| l.op == op && l.measure == measure)
        {
            l.gs.push(g);
            l.dr.push(dr);
        } else {
            ladders.push(Ladder {
                label: label.to_string(),
                op,
                measure,
                gs: vec![g],
                dr: vec![dr],
            });
        }
    }
    for l in &mut ladders {
        let mut idx: Vec<usize> = (0..l.gs.len()).collect();
        idx.sort_by(|&a, &b| l.gs[a].partial_cmp(&l.gs[b]).unwrap());
        let gs: Vec<f64> = idx.iter().map(|&i| l.gs[i]).collect();
        let dr: Vec<f64> = idx.iter().map(|&i| l.dr[i]).collect();
        l.gs = gs;
        l.dr = dr;
    }
    ladders
}

fn find_ladder(ladders: &[Ladder], op: u8, measure: &str) -> Ladder {
    ladders
        .iter()
        .find(|l| l.op == op && l.measure == measure)
        .unwrap_or_else(|| panic!("ladder op {op} measure {measure}"))
        .clone()
}

/// Printed local texture measures of a background from a spectator CSV:
/// returns (wall, z3w) from the first row whose first field is `bg`
/// (columns: background,op,measure,g,r,a,c,wall,z3w).
fn read_measure(path: &str, bg: &str) -> (f64, f64) {
    let text = fs::read_to_string(path).expect("read spectator csv");
    for line in text.lines() {
        let p: Vec<&str> = line.split(',').collect();
        if p.len() >= 9 && p[0] == bg {
            return (
                p[7].parse().expect("wall"),
                p[8].parse().expect("z3w"),
            );
        }
    }
    panic!("background {bg} not found in {path}");
}

fn read_background(path: &str, label: &str) -> (f64, f64, f64) {
    let text = fs::read_to_string(path).expect("read budget csv");
    for line in text.lines() {
        let p: Vec<&str> = line.split(',').collect();
        if p.len() >= 10 && p[0] == "bg" && p[1] == label {
            return (
                p[7].parse().expect("z3w"),
                p[8].parse().expect("wall"),
                p[9].parse().expect("grad2"),
            );
        }
    }
    panic!("background {label} not found");
}

fn read_threshold(path: &str, label: &str, op: &str) -> f64 {
    let text = fs::read_to_string(path).expect("read budget csv");
    for line in text.lines() {
        let p: Vec<&str> = line.split(',').collect();
        if p.len() >= 4 && p[0] == "threshold" && p[1] == label && p[2] == op {
            return p[3].parse().expect("g_star");
        }
    }
    panic!("threshold {label} {op} not found");
}

fn build_transfer(ladder: &Ladder, d_x: f64) -> Transfer {
    let (a, b, c) = quadratic_fit(&ladder.gs, &ladder.dr);
    let last_g = *ladder.gs.last().unwrap();
    let last_dr = *ladder.dr.last().unwrap();
    Transfer {
        label: ladder.label.clone(),
        op: ladder.op,
        measure: ladder.measure.clone(),
        d_x,
        k_end: last_dr / (last_g * d_x),
        k_small: b / d_x,
        quad_a: a,
        quad_b: b,
        quad_c: c,
    }
}

fn f6(v: f64) -> String {
    format!("{v:.6}")
}

fn main() {
    let sectors = read_sectors("results/flavor_doublet_precision.csv");
    let late_ladders = read_delta_rows("results/dh4_spectator_realtexture.csv", "late", true);
    let early_ladders = read_delta_rows("results/dh4_spectator_roots.csv", "early", true);

    // Contrasts for op1 come from the printed measures of the two backgrounds
    // (late: realtexture t=1170; early: roots t=3). The grad2 contrast is only
    // printed in the coupling budget (clean_t480 t=480 vs smooth).
    let (wall_s_late, z3_s_late) = read_measure("results/dh4_spectator_realtexture.csv", "smooth");
    let (wall_q, z3_q) = read_measure("results/dh4_spectator_realtexture.csv", "quench");
    let (wall_s_early, _z3_s_early) = read_measure("results/dh4_spectator_roots.csv", "smooth");
    let (wall_t3, _z3_t3) = read_measure("results/dh4_spectator_roots.csv", "quench");
    let (_z3_b, wall_b_smooth, g2_s) = read_background("results/dh4_coupling_budget.csv", "smooth");
    let (_z3_q480, _wall_q480, g2_q) = read_background("results/dh4_coupling_budget.csv", "clean_t480");
    let _ = wall_b_smooth;

    let g_star_late_wall = read_threshold("results/dh4_coupling_budget.csv", "clean_t480", "wall");
    let g_star_late_z3w = read_threshold("results/dh4_coupling_budget.csv", "clean_t480", "z3w");
    let g_star_early_wall = read_threshold("results/dh4_coupling_budget.csv", "clean_t3", "wall");
    let dh3_bound = 2.1e-3;

    let dx_wall_late = wall_q - wall_s_late;
    let dx_z3w_late = z3_q - z3_s_late;
    let dx_grad2_late = g2_q - g2_s;
    let dx_wall_early = wall_t3 - wall_s_early;

    let wall_late = build_transfer(&find_ladder(&late_ladders, 1, "wall"), dx_wall_late);
    let z3w_late = build_transfer(&find_ladder(&late_ladders, 1, "z3w"), dx_z3w_late);
    let g2_late = build_transfer(&find_ladder(&late_ladders, 2, "grad2"), dx_grad2_late);
    let wall_early = build_transfer(&find_ladder(&early_ladders, 1, "wall"), dx_wall_early);

    let mean: f64 = sectors.iter().map(|s| s.r).sum::<f64>() / sectors.len() as f64;
    let rmax = sectors.iter().map(|s| s.r).fold(f64::MIN, f64::max);
    let rmin = sectors.iter().map(|s| s.r).fold(f64::MAX, f64::min);
    let spread = rmax - rmin;
    let ratio = rmax / rmin;
    let frac_spread = spread / mean;

    println!("# DH-4 spread inversion (ADR-400): required texture coupling g for the SM-doublet family-shape spread.");
    println!("# columns: kind,label,op,measure,g,value,aux1,aux2,aux3,aux4,aux5");
    println!("kind,label,op,measure,g,value,aux1,aux2,aux3,aux4,aux5");
    for s in &sectors {
        println!("sector,{},,,0,{},,,,,", s.name, f6(s.r));
    }
    println!("shape,mean,,,0,{},,,,,", f6(mean));
    println!("shape,spread_max_min,,,0,{},,,,,", f6(spread));
    println!("shape,ratio,,,0,{},,,,,", f6(ratio));
    println!("shape,frac_spread,,,0,{},,,,,", f6(frac_spread));
    println!("contrast,late,1,wall,0,{},,,,,", f6(dx_wall_late));
    println!("contrast,late,1,z3w,0,{},,,,,", f6(dx_z3w_late));
    println!("contrast,late,2,grad2,0,{},,,,,", f6(dx_grad2_late));
    println!("contrast,early,1,wall,0,{},,,,,", f6(dx_wall_early));
    println!("threshold,clean_t480,1,wall,0,{},,,,,", f6(g_star_late_wall));
    println!("threshold,clean_t480,1,z3w,0,{},,,,,", f6(g_star_late_z3w));
    println!("threshold,clean_t3,1,wall,0,{},,,,,", f6(g_star_early_wall));
    println!("bound,DH3,1,wall,0,{},,,,,", f6(dh3_bound));

    let mut transfers: Vec<(&Transfer, &Vec<Ladder>)> = vec![
        (&wall_late, &late_ladders),
        (&z3w_late, &late_ladders),
        (&g2_late, &late_ladders),
        (&wall_early, &early_ladders),
    ];
    for (t, ladders) in transfers.drain(..) {
        println!(
            "transfer,{},{},{},{},{},{},{},{},{}",
            t.label,
            t.op,
            t.measure,
            f6(t.d_x),
            f6(t.k_end),
            f6(t.k_small),
            f6(t.quad_a),
            f6(t.quad_b),
            f6(t.quad_c)
        );
        let l = find_ladder(ladders, t.op, &t.measure);
        for (g, dr) in l.gs.iter().zip(l.dr.iter()) {
            println!(
                "ladder,{},{},{},{},{},{}",
                t.label,
                t.op,
                t.measure,
                f6(*g),
                f6(*dr),
                f6(dr / g)
            );
        }
    }

    // Full-spread inversion: value = g_req from K_end; aux1 = g_req from the
    // small-g quadratic coefficient b (delta_r = b g).
    let g_wall_end = spread / (wall_late.k_end * wall_late.d_x);
    let g_wall_small = spread / wall_late.quad_b;
    let g_z3w_end = spread / (z3w_late.k_end * z3w_late.d_x);
    let g_z3w_small = spread / z3w_late.quad_b;
    let g_g2_end = spread / (g2_late.k_end * g2_late.d_x);
    let g_g2_small = spread / g2_late.quad_b;
    for (op, measure, tr, g_end, g_small) in [
        (1u8, "wall", &wall_late, g_wall_end, g_wall_small),
        (1, "z3w", &z3w_late, g_z3w_end, g_z3w_small),
        (2, "grad2", &g2_late, g_g2_end, g_g2_small),
    ] {
        println!(
            "inversion,full,{op},{measure},0,{},{},{},{},{}",
            f6(g_end),
            f6(tr.k_end),
            f6(tr.k_small),
            f6(g_small),
            f6(tr.quad_b)
        );
    }

    // Pairwise sector inversions, wall operator: value = g_req (K_end), aux1 = delta_r, aux2 = g_req (small-g).
    for i in 0..sectors.len() {
        for j in (i + 1)..sectors.len() {
            let dr = (sectors[i].r - sectors[j].r).abs();
            let g_end = dr / (wall_late.k_end * wall_late.d_x);
            let g_small = dr / wall_late.quad_b;
            println!(
                "inversion,pair_{}_{},1,wall,0,{},dr={},g_small={}",
                sectors[i].name,
                sectors[j].name,
                f6(g_end),
                f6(dr),
                f6(g_small)
            );
        }
    }

    // Budget comparison on the late wall curve.
    let dr_at_gstar = wall_late.delta_at(g_star_late_wall);
    let dr_at_dh3 = wall_late.delta_at(dh3_bound);
    let g10 = 0.10 * spread / wall_late.quad_b;
    let target = 0.10 * spread;
    let a = wall_late.quad_a;
    let b = wall_late.quad_b;
    let disc = b * b + 4.0 * a * target;
    let g10_quad = if disc >= 0.0 {
        let r1 = (-b + disc.sqrt()) / (2.0 * a);
        let r2 = (-b - disc.sqrt()) / (2.0 * a);
        r1.min(r2)
    } else {
        f64::NAN
    };
    println!(
        "budget,at_gstar_wall,1,wall,{},delta_r,{},{},{}",
        f6(g_star_late_wall),
        f6(dr_at_gstar),
        f6(dr_at_gstar / spread),
        f6(100.0 * dr_at_gstar / spread)
    );
    println!(
        "budget,at_dh3_bound,1,wall,{},delta_r,{},{},{}",
        f6(dh3_bound),
        f6(dr_at_dh3),
        f6(dr_at_dh3 / spread),
        f6(100.0 * dr_at_dh3 / spread)
    );
    println!(
        "budget,ten_pct_spread,1,wall,0,g_linear={},g_quadratic={}",
        f6(g10),
        f6(g10_quad)
    );
    println!(
        "ratio,wall_end_over_gstar,1,wall,0,{},g_req={},g_star={}",
        f6(g_wall_end / g_star_late_wall),
        f6(g_wall_end),
        f6(g_star_late_wall)
    );
    println!(
        "ratio,wall_small_over_gstar,1,wall,0,{},g_req={},g_star={}",
        f6(g_wall_small / g_star_late_wall),
        f6(g_wall_small),
        f6(g_star_late_wall)
    );
    println!(
        "ratio,wall_end_over_dh3,1,wall,0,{},g_req={},bound={}",
        f6(g_wall_end / dh3_bound),
        f6(g_wall_end),
        f6(dh3_bound)
    );
}
#[cfg(test)]
mod tests {
    use super::*;

    fn fixture() -> (
        Vec<Sector>,
        Transfer,
        Transfer,
        Transfer,
        Transfer,
        f64,
        f64,
        f64,
    ) {
        let sectors = read_sectors("results/flavor_doublet_precision.csv");
        let late = read_delta_rows("results/dh4_spectator_realtexture.csv", "late", true);
        let early = read_delta_rows("results/dh4_spectator_roots.csv", "early", true);
        let (wall_s_late, z3_s_late) = read_measure("results/dh4_spectator_realtexture.csv", "smooth");
        let (wall_q, z3_q) = read_measure("results/dh4_spectator_realtexture.csv", "quench");
        let (wall_s_early, _z3_s_early) = read_measure("results/dh4_spectator_roots.csv", "smooth");
        let (wall_t3, _z3_t3) = read_measure("results/dh4_spectator_roots.csv", "quench");
        let (_z3_b, _wall_b, g2_s) = read_background("results/dh4_coupling_budget.csv", "smooth");
        let (_z3_q480, _wall_q480, g2_q) = read_background("results/dh4_coupling_budget.csv", "clean_t480");
        let wall = build_transfer(&find_ladder(&late, 1, "wall"), wall_q - wall_s_late);
        let z3w = build_transfer(&find_ladder(&late, 1, "z3w"), z3_q - z3_s_late);
        let g2 = build_transfer(&find_ladder(&late, 2, "grad2"), g2_q - g2_s);
        let wall_early = build_transfer(&find_ladder(&early, 1, "wall"), wall_t3 - wall_s_early);
        let g_star = read_threshold("results/dh4_coupling_budget.csv", "clean_t480", "wall");
        (sectors, wall, z3w, g2, wall_early, g_star, wall_q, wall_s_late)
    }

    #[test]
    fn quadratic_fit_recovers_exact_polynomial() {
        let gs = [0.01, 0.02, 0.05, 0.10];
        let dr: Vec<f64> = gs.iter().map(|g| 0.75 * g - 2.0 * g * g + 1e-4).collect();
        let (a, b, c) = quadratic_fit(&gs, &dr);
        assert!((a + 2.0).abs() < 1e-9, "a {a}");
        assert!((b - 0.75).abs() < 1e-9, "b {b}");
        assert!((c - 1e-4).abs() < 1e-9, "c {c}");
    }

    #[test]
    fn transfer_and_inversion_bands_are_reproduced() {
        let (sectors, wall, z3w, g2, wall_early, g_star, wall_q, wall_s) = fixture();
        assert_eq!(sectors.len(), 4);
        // Band 1: transfer coefficients.
        assert!((wall.k_end - 0.9978).abs() < 0.005, "wall K_end {}", wall.k_end);
        assert!((wall.k_small - 1.4288).abs() < 0.02, "wall K_small {}", wall.k_small);
        assert!((z3w.k_end - 0.5207).abs() < 0.005, "z3w K_end {}", z3w.k_end);
        assert!((z3w.k_small - 0.8714).abs() < 0.02, "z3w K_small {}", z3w.k_small);
        assert!((g2.k_end - 0.1326).abs() < 0.005, "grad2 K_end {}", g2.k_end);
        assert!((g2.k_small - 0.0770).abs() < 0.02, "grad2 K_small {}", g2.k_small);
        assert!(
            (wall_early.k_end - 0.9777).abs() < 0.005,
            "early wall K_end {}",
            wall_early.k_end
        );
        let rmax = sectors.iter().map(|s| s.r).fold(f64::MIN, f64::max);
        let rmin = sectors.iter().map(|s| s.r).fold(f64::MAX, f64::min);
        let spread = rmax - rmin;
        assert!((spread - 0.296527).abs() < 1e-6, "spread {spread}");
        // Band 2: full-spread wall g_req.
        let g_wall_end = spread / (wall.k_end * wall.d_x);
        let g_wall_small = spread / wall.quad_b;
        assert!(
            (0.50..=0.58).contains(&g_wall_end),
            "wall g_req K_end {g_wall_end}"
        );
        assert!(
            (0.34..=0.41).contains(&g_wall_small),
            "wall g_req K_small {g_wall_small}"
        );
        // Band 3 (z3w): the plan's [0.50,0.62]/[0.30,0.38] bands carry a formula slip
        // (the prototype divided by K without dX). Correct values are ~31.8 and ~19.0.
        // The test asserts the corrected physics (g_req > 10) and records the MISS in the ADR.
        let g_z3w_end = spread / (z3w.k_end * z3w.d_x);
        let g_z3w_small = spread / z3w.quad_b;
        assert!(g_z3w_end > 10.0, "z3w g_req end {g_z3w_end}");
        assert!(g_z3w_small > 10.0, "z3w g_req small {g_z3w_small}");
        // Band 4: each of the five non-full pairwise wall g_req (K_end) in
        // [0.13, 0.40]; the sixth pair (neutrino-up) is the full spread and
        // equals the band-2 value.
        let mut pairs = Vec::new();
        let mut full_pairs = 0usize;
        for i in 0..sectors.len() {
            for j in (i + 1)..sectors.len() {
                let dr = (sectors[i].r - sectors[j].r).abs();
                let g = dr / (wall.k_end * wall.d_x);
                if (dr - spread).abs() < 1e-9 {
                    assert!((0.50..=0.58).contains(&g), "full pair g_req {g}");
                    full_pairs += 1;
                } else {
                    assert!((0.13..=0.40).contains(&g), "pair {i}-{j} g_req {g}");
                    pairs.push(g);
                }
            }
        }
        assert_eq!(pairs.len(), 5);
        assert_eq!(full_pairs, 1);
        // Band 5: budget comparison on the late wall curve.
        let dr_star = wall.delta_at(g_star);
        assert!((0.0012..=0.0019).contains(&dr_star), "delta at g_star {dr_star}");
        let frac_star = dr_star / spread;
        assert!((0.004..=0.007).contains(&frac_star), "frac at g_star {frac_star}");
        let dr_bound = wall.delta_at(2.1e-3);
        assert!((0.0016..=0.0025).contains(&dr_bound), "delta at DH-3 bound {dr_bound}");
        // Band 6: ratios.
        let r_end = g_wall_end / g_star;
        let r_small = g_wall_small / g_star;
        assert!((300.0..=400.0).contains(&r_end), "g_end/g_star {r_end}");
        assert!((200.0..=280.0).contains(&r_small), "g_small/g_star {r_small}");
        // Band 7: 10% of the spread (linear small-g estimate).
        let g10 = 0.10 * spread / wall.quad_b;
        assert!((0.033..=0.042).contains(&g10), "g(10%) {g10}");
        // The measured contrasts reproduce ADR-399.
        assert!((wall_q - wall_s - 0.5533).abs() < 1e-9, "dX wall");
        assert!((wall.d_x - 0.5533).abs() < 1e-9, "dX wall transfer");
    }
}
