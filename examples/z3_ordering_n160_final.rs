//! Final scoring of the completed N=160 FN+Z3 stationarity run (wave 34,
//! ADR-403; follow-up to ADR-399/401/402).
//!
//! Reads results/z3_ordering_n160_stat_series.csv (n160q_stat, chunks 1-90,
//! t=0.5..45.0) and results/z3_ordering_n160_series.csv (the registered
//! chunks 1-60), and scores the bands pre-registered in wave 30/31:
//!   (1) chunks 1..60 reproduce the registered series to 1e-9 relative E;
//!   (2) t=35 (chunk 70): E in [1560,1680], Z3 in [0.67,0.71],
//!       force_rms in [0.0019,0.0021], max_bond in [0.40,0.55];
//!   (3) t=40 (chunk 80): E in [1250,1500], Z3 in [0.71,0.78],
//!       max_bond in [0.45,0.75];
//!   (4) t=45 (chunk 90): E in [900,1350], Z3 in [0.73,0.86],
//!       max_bond in [0.50,1.10], H_native in [0.85,0.99];
//!   (5) stationarity: plateau = 3 consecutive chunks with
//!       |chunk_drift| < 1e-3 AND force_rms < 1e-4; registered NO;
//!   (6) non-stationarity at t=40..45: |chunk_drift| >= 5e-3 and
//!       force_rms >= 5e-4;
//!   (7) resolution: max_bond crosses 0.5 in [33,40] and > 0.5 at t=45.
//!
//! Usage: z3_ordering_n160_final (stdout is results/z3_ordering_n160_final_summary.csv)

use std::fs;

#[derive(Clone, Debug)]
struct Row {
    chunk: usize,
    t: f64,
    e: f64,
    e2: f64,
    e4: f64,
    v: f64,
    h: f64,
    z3: f64,
    force: f64,
    max_bond: f64,
    min_pre_norm: f64,
    drift: f64,
    elapsed: f64,
}

fn parse_stat(path: &str) -> Vec<Row> {
    let text = fs::read_to_string(path).expect("read stat series");
    let mut rows = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("chunk,") {
            continue;
        }
        let p: Vec<&str> = line.split(',').collect();
        assert_eq!(p.len(), 13, "stat row width {}", p.len());
        rows.push(Row {
            chunk: p[0].parse().expect("chunk"),
            t: p[1].parse().expect("t"),
            e: p[2].parse().expect("E"),
            e2: p[3].parse().expect("E2"),
            e4: p[4].parse().expect("E4"),
            v: p[5].parse().expect("V"),
            h: p[6].parse().expect("H"),
            z3: p[7].parse().expect("Z3"),
            force: p[8].parse().expect("force"),
            max_bond: p[9].parse().expect("max_bond"),
            min_pre_norm: p[10].parse().expect("min_pre_norm"),
            drift: p[11].parse().expect("drift"),
            elapsed: p[12].parse().expect("elapsed"),
        });
    }
    rows
}

/// Registered series columns: chunk,t,E,H,Z3,force_rms,max_bond,min_pre_norm,chunk_drift.
fn parse_registered(path: &str) -> Vec<(usize, f64, f64)> {
    let text = fs::read_to_string(path).expect("read registered series");
    let mut rows = Vec::new();
    for line in text.lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("chunk,") {
            continue;
        }
        let p: Vec<&str> = line.split(',').collect();
        assert!(p.len() >= 5, "registered row width {}", p.len());
        rows.push((
            p[0].parse().expect("reg chunk"),
            p[2].parse().expect("reg E"),
            p[4].parse().expect("reg Z3"),
        ));
    }
    rows
}

fn verdict(value: f64, low: f64, high: f64) -> &'static str {
    if value >= low && value <= high {
        "HIT"
    } else if value < low {
        "MISS_LOW"
    } else {
        "MISS_HIGH"
    }
}

fn row_at(rows: &[Row], chunk: usize) -> &Row {
    rows.iter().find(|r| r.chunk == chunk).unwrap_or_else(|| panic!("chunk {chunk}"))
}

fn max_plateau_run(rows: &[Row]) -> usize {
    let mut cur = 0usize;
    let mut best = 0usize;
    for r in rows {
        if r.drift.abs() < 1e-3 && r.force < 1e-4 {
            cur += 1;
            best = best.max(cur);
        } else {
            cur = 0;
        }
    }
    best
}

fn first_bond_crossing(rows: &[Row]) -> Option<(usize, f64)> {
    rows.iter()
        .find(|r| r.max_bond > 0.5)
        .map(|r| (r.chunk, r.t))
}

fn main() {
    let rows = parse_stat("results/z3_ordering_n160_stat_series.csv");
    let reg = parse_registered("results/z3_ordering_n160_series.csv");
    assert_eq!(rows.len(), 90, "stat rows");
    assert_eq!(reg.len(), 60, "registered rows");
    println!("# Final scoring of the completed N=160 FN+Z3 stationarity run (ADR-403).");
    println!("# series: n160q_stat chunks 1-90, t=0.5..45.0 (examples/hopfion_n160_long.rs, CHUNKS 90).");
    println!("# columns: kind,label,value,low,high,verdict,aux1,aux2");
    println!("kind,label,value,low,high,verdict,aux1,aux2");
    for r in &rows {
        assert!((r.t - 0.5 * r.chunk as f64).abs() < 1e-9, "t grid chunk {}", r.chunk);
    }
    // Band 1: reproduction of chunks 1..60.
    let mut mismatches = 0usize;
    let mut max_rel = 0.0_f64;
    for (chunk, e_reg, z_reg) in &reg {
        let r = row_at(&rows, *chunk);
        let rel = (r.e - e_reg).abs() / e_reg.abs();
        max_rel = max_rel.max(rel);
        if rel > 1e-9 || (r.z3 - z_reg).abs() > 1e-9 {
            mismatches += 1;
        }
    }
    println!(
        "reproduction,chunks_1_60,{},{},{},{}",
        mismatches, 0, 0, if mismatches == 0 { "HIT" } else { "MISS" }
    );
    println!("reproduction,max_rel_E,{max_rel:.3e},0,1e-9,{}", if max_rel <= 1e-9 { "HIT" } else { "MISS" });
    // Band 2: t=35.
    let r35 = row_at(&rows, 70);
    for (label, val, low, high) in [
        ("t35_E", r35.e, 1560.0, 1680.0),
        ("t35_Z3", r35.z3, 0.67, 0.71),
        ("t35_force", r35.force, 0.0019, 0.0021),
        ("t35_max_bond", r35.max_bond, 0.40, 0.55),
    ] {
        println!("band,{label},{val:.6},{low},{high},{}", verdict(val, low, high));
    }
    // Band 3: t=40.
    let r40 = row_at(&rows, 80);
    for (label, val, low, high) in [
        ("t40_E", r40.e, 1250.0, 1500.0),
        ("t40_Z3", r40.z3, 0.71, 0.78),
        ("t40_max_bond", r40.max_bond, 0.45, 0.75),
    ] {
        println!("band,{label},{val:.6},{low},{high},{}", verdict(val, low, high));
    }
    // Band 4: t=45.
    let r45 = row_at(&rows, 90);
    for (label, val, low, high) in [
        ("t45_E", r45.e, 900.0, 1350.0),
        ("t45_Z3", r45.z3, 0.73, 0.86),
        ("t45_max_bond", r45.max_bond, 0.50, 1.10),
        ("t45_H_native", r45.h, 0.85, 0.99),
    ] {
        println!("band,{label},{val:.6},{low},{high},{}", verdict(val, low, high));
    }
    // Band 5: stationarity.
    let plateau = max_plateau_run(&rows);
    println!(
        "stationarity,max_plateau_run,{plateau},0,0,{}",
        if plateau == 0 { "HIT_NO_PLATEAU" } else { "MISS" }
    );
    // Band 6: non-stationarity at t=40..45.
    let mut nonstat = true;
    let mut min_force = f64::INFINITY;
    let mut min_drift = f64::INFINITY;
    for r in rows.iter().filter(|r| r.t >= 40.0 && r.t <= 45.0) {
        if r.drift.abs() < 5e-3 || r.force < 5e-4 {
            nonstat = false;
        }
        min_force = min_force.min(r.force);
        min_drift = min_drift.min(r.drift.abs());
    }
    println!(
        "nonstationarity,t40_45,{:.6},{:.6},{},{}",
        min_force,
        min_drift,
        5e-4,
        if nonstat { "HIT" } else { "MISS" }
    );
    // Band 7: resolution crossing.
    match first_bond_crossing(&rows) {
        Some((chunk, t)) => {
            println!(
                "resolution,max_bond_crossing,{t:.1},33,40,{}",
                verdict(t, 33.0, 40.0)
            );
            println!("resolution,crossing_chunk,{chunk},0,0,INFO");
            println!(
                "resolution,t45_bond_gt_half,{:.6},0.5,10,{}",
                r45.max_bond,
                if r45.max_bond > 0.5 { "HIT" } else { "MISS" }
            );
        }
        None => println!("resolution,max_bond_crossing,NaN,33,40,MISS"),
    }
    // Topology and end state.
    let min_pre = rows.iter().map(|r| r.min_pre_norm).fold(f64::INFINITY, f64::min);
    println!("topology,min_pre_norm,{min_pre:.6},0.1,2,{}", if min_pre > 0.1 { "HIT" } else { "MISS" });
    println!(
        "final,chunk90_t45,{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
        r45.e, r45.h, r45.z3, r45.force, r45.max_bond, r45.drift
    );
    println!("final,chunk90_E2E4V,{:.6},{:.6},{:.6}", r45.e2, r45.e4, r45.v);
    println!("final,chunk60_t30,{:.6},{:.6},{:.6},{:.6}", row_at(&rows, 60).e, row_at(&rows, 60).z3, row_at(&rows, 60).force, row_at(&rows, 60).max_bond);
    println!("final,chunk70_t35,{:.6},{:.6},{:.6},{:.6}", r35.e, r35.z3, r35.force, r35.max_bond);
    println!("final,chunk80_t40,{:.6},{:.6},{:.6},{:.6}", r40.e, r40.z3, r40.force, r40.max_bond);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn finish() -> (Vec<Row>, Vec<(usize, f64, f64)>) {
        (
            parse_stat("results/z3_ordering_n160_stat_series.csv"),
            parse_registered("results/z3_ordering_n160_series.csv"),
        )
    }

    #[test]
    fn series_is_complete_and_reproduces_the_registered_chunks() {
        let (rows, reg) = finish();
        assert_eq!(rows.len(), 90, "stat rows {}", rows.len());
        assert_eq!(reg.len(), 60, "registered rows {}", reg.len());
        assert_eq!(rows[0].chunk, 1);
        assert_eq!(rows[89].chunk, 90);
        assert!((rows[89].t - 45.0).abs() < 1e-9);
        for (chunk, e_reg, z_reg) in &reg {
            let r = row_at(&rows, *chunk);
            let rel = (r.e - e_reg).abs() / e_reg.abs();
            assert!(rel <= 1e-9, "chunk {chunk} E rel {rel}");
            assert!((r.z3 - z_reg).abs() <= 1e-9, "chunk {chunk} Z3 diff");
        }
    }

    #[test]
    fn registered_bands_are_scored() {
        let (rows, _reg) = finish();
        // Band 2: t=35.
        let r35 = row_at(&rows, 70);
        assert_eq!(verdict(r35.e, 1560.0, 1680.0), "HIT", "t35 E {}", r35.e);
        assert_eq!(verdict(r35.z3, 0.67, 0.71), "HIT", "t35 Z3 {}", r35.z3);
        assert_eq!(verdict(r35.force, 0.0019, 0.0021), "HIT", "t35 force {}", r35.force);
        assert_eq!(verdict(r35.max_bond, 0.40, 0.55), "HIT", "t35 bond {}", r35.max_bond);
        // Band 3: t=40.
        let r40 = row_at(&rows, 80);
        assert_eq!(verdict(r40.e, 1250.0, 1500.0), "HIT", "t40 E {}", r40.e);
        assert_eq!(verdict(r40.z3, 0.71, 0.78), "HIT", "t40 Z3 {}", r40.z3);
        assert_eq!(verdict(r40.max_bond, 0.45, 0.75), "MISS_HIGH", "t40 bond {}", r40.max_bond);
        // Band 4: t=45.
        let r45 = row_at(&rows, 90);
        assert_eq!(verdict(r45.e, 900.0, 1350.0), "HIT", "t45 E {}", r45.e);
        assert_eq!(verdict(r45.z3, 0.73, 0.86), "HIT", "t45 Z3 {}", r45.z3);
        assert_eq!(verdict(r45.max_bond, 0.50, 1.10), "MISS_HIGH", "t45 bond {}", r45.max_bond);
        assert_eq!(verdict(r45.h, 0.85, 0.99), "MISS_LOW", "t45 H {}", r45.h);
        // Band 5: no plateau.
        assert_eq!(max_plateau_run(&rows), 0, "plateau run");
        // Band 6: non-stationary at t=40..45.
        for r in rows.iter().filter(|r| r.t >= 40.0 && r.t <= 45.0) {
            assert!(r.drift.abs() >= 5e-3, "chunk {} drift {}", r.chunk, r.drift);
            assert!(r.force >= 5e-4, "chunk {} force {}", r.chunk, r.force);
        }
        // Band 7: resolution crossing.
        let (chunk, t) = first_bond_crossing(&rows).expect("crossing");
        assert_eq!(chunk, 69, "crossing chunk");
        assert!((t - 34.5).abs() < 1e-9, "crossing t {t}");
        assert!((33.0..=40.0).contains(&t), "crossing in [33,40]");
        assert!(r45.max_bond > 0.5, "t45 bond {}", r45.max_bond);
        // Topology preserved.
        for r in &rows {
            assert!(r.min_pre_norm > 0.1, "chunk {} min_pre_norm {}", r.chunk, r.min_pre_norm);
        }
    }
}
