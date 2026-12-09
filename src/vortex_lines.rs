//! Vortex-line extraction from a phase field, for the preimage-linking estimator
//! (`paper/z3_preimage_linking_spec.md`).
//!
//! The field is `psi = 3 phi` on an `n^3` periodic grid. A plaquette whose
//! wrapped phase sum is non-zero carries a dual segment; the dual edges of a
//! cubic lattice correspond one-to-one with plaquettes, so every segment is
//! identified once and chaining is a walk on the dual graph.
//!
//! The synthetic control is a straight vortex `psi = atan2(y - cy, x - cx)`,
//! which wraps the periodic `z` direction and must chain into exactly one loop
//! of `n` segments. If that fails, nothing measured on a simulation field is
//! trustworthy.

use std::f64::consts::PI;

/// A segment on the dual lattice, from one cube centre to a neighbour.
#[derive(Clone, Copy, Debug)]
pub struct Segment {
    pub from: [usize; 3],
    pub to: [usize; 3],
    pub sign: i8,
}

/// Plaquette phase sum, wrapped into `(-pi, pi]`.
fn wrap(x: f64) -> f64 {
    let mut v = x;
    while v > PI { v -= 2.0 * PI; }
    while v <= -PI { v += 2.0 * PI; }
    v
}

#[inline]
fn idx(n: usize, p: [usize; 3]) -> usize { (p[0] * n + p[1]) * n + p[2] }

/// The four vertices of the plaquette perpendicular to `axis` at site `p`,
/// in cyclic order.
fn plaquette(n: usize, axis: usize, p: [usize; 3]) -> [[usize; 3]; 4] {
    let (x, y, z) = (p[0], p[1], p[2]);
    let (x1, y1, z1) = ((x + 1) % n, (y + 1) % n, (z + 1) % n);
    match axis {
        0 => [[x, y, z], [x, y1, z], [x, y1, z1], [x, y, z1]],
        1 => [[x, y, z], [x, y, z1], [x1, y, z1], [x1, y, z]],
        _ => [[x, y, z], [x1, y, z], [x1, y1, z], [x, y1, z]],
    }
}

/// All non-zero dual segments of the phase field.
pub fn defect_segments(n: usize, psi: &[f64]) -> Vec<Segment> {
    assert_eq!(psi.len(), n * n * n, "psi must be n^3");
    let mut out = Vec::new();
    for axis in 0..3 {
        for x in 0..n {
            for y in 0..n {
                for z in 0..n {
                    let p = [x, y, z];
                    let q = plaquette(n, axis, p);
                    let mut sum = 0.0;
                    for k in 0..4 {
                        let a = psi[idx(n, q[k])];
                        let b = psi[idx(n, q[(k + 1) % 4])];
                        sum += wrap(b - a);
                    }
                    let w = sum / (2.0 * PI);
                    if w.abs() > 0.5 {
                        let mut to = p;
                        to[axis] = (to[axis] + 1) % n;
                        out.push(Segment { from: p, to, sign: if w > 0.0 { 1 } else { -1 } });
                    }
                }
            }
        }
    }
    out
}

/// Chain segments into closed loops of cube centres.
///
/// Returns `(loops, discarded)`: each loop is a list of positions in order, and
/// `discarded` counts segments left in open chains (a field whose defects do not
/// close is inconsistent, and the discarded fraction is reported rather than
/// hidden).
pub fn chain_loops(n: usize, segments: &[Segment]) -> (Vec<Vec<[f64; 3]>>, usize) {
    let mut used = vec![false; segments.len()];
    // Outgoing segments per node: (segment index, axis, sign).
    let mut out_at: std::collections::HashMap<[usize; 3], Vec<(usize, usize, i8)>> =
        std::collections::HashMap::new();
    for (i, s) in segments.iter().enumerate() {
        let axis = (0..3).find(|&a| (s.from[a] + 1) % n == s.to[a]).unwrap_or(0);
        out_at.entry(s.from).or_default().push((i, axis, s.sign));
    }
    let mut loops = Vec::new();
    let mut discarded = 0usize;
    for start in 0..segments.len() {
        if used[start] {
            continue;
        }
        let mut chain: Vec<[usize; 3]> = Vec::new();
        let mut signs: Vec<i8> = Vec::new();
        let mut cur = start;
        let mut node = segments[start].from;
        let mut closed = false;
        for _ in 0..segments.len() + 1 {
            used[cur] = true;
            chain.push(node);
            signs.push(segments[cur].sign);
            node = segments[cur].to;
            if node == segments[start].from {
                closed = true;
                break;
            }
            let mut next = None;
            if let Some(list) = out_at.get(&node) {
                for &(cand, _, _) in list.iter() {
                    if !used[cand] {
                        next = Some(cand);
                        break;
                    }
                }
            }
            match next {
                Some(c) => cur = c,
                None => break,
            }
        }
        if closed && chain.len() >= 3 {
            let poly: Vec<[f64; 3]> = chain
                .iter()
                .map(|p| [p[0] as f64, p[1] as f64, p[2] as f64])
                .collect();
            loops.push(poly);
        } else {
            // Every segment of this walk is an open chain: count it once.
            discarded += chain.len();
        }
    }
    (loops, discarded)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linking::linking_number;

    /// Phase of a vortex (`s = +1`) or antivortex (`s = -1`) line along `z`.
    fn line(n: usize, cx: f64, cy: f64, s: f64) -> Vec<f64> {
        let mut psi = vec![0.0; n * n * n];
        for x in 0..n {
            for y in 0..n {
                for z in 0..n {
                    psi[idx(n, [x, y, z])] = s * (y as f64 - cy).atan2(x as f64 - cx);
                }
            }
        }
        psi
    }

    fn pair(n: usize, c1: (f64, f64), c2: (f64, f64)) -> Vec<f64> {
        let a = line(n, c1.0, c1.1, 1.0);
        let b = line(n, c2.0, c2.1, -1.0);
        a.iter().zip(b.iter()).map(|(u, v)| u + v).collect()
    }

    fn total_winding(n: usize, psi: &[f64]) -> f64 {
        defect_segments(n, psi).iter().map(|s| s.sign as f64).sum()
    }

    #[test]
    fn a_constant_phase_has_no_defects() {
        let n = 8;
        let psi = vec![0.3; n * n * n];
        assert!(defect_segments(n, &psi).is_empty());
    }

    #[test]
    fn a_single_line_cannot_exist_on_a_torus() {
        // A single vortex line has total winding 2 pi in every slice, which is
        // impossible on a torus: the field must contain compensating defects.
        let n = 12;
        let psi = line(n, 5.5, 5.5, 1.0);
        let (loops, _) = chain_loops(n, &defect_segments(n, &psi));
        assert!(loops.len() > 1, "a single line closed into {} loop(s)", loops.len());
        // On a closed surface the signed winding is identically zero, so the
        // compensating defects are not optional: they are a topological
        // requirement, and their absence would mean the extractor is wrong.
        assert!(total_winding(n, &psi).abs() < 1e-9, "net winding must vanish");
    }

    #[test]
    fn a_vortex_pair_closes_into_two_loops() {
        let n = 16;
        let psi = pair(n, (4.5, 4.5), (11.5, 11.5));
        let segs = defect_segments(n, &psi);
        let (loops, discarded) = chain_loops(n, &segs);
        assert_eq!(loops.len(), 2, "loops {} from {} segments", loops.len(), segs.len());
        for l in &loops {
            assert_eq!(l.len(), n, "loop length {} vs n", l.len());
        }
        assert_eq!(discarded, 0, "open chains discarded");
        assert!(total_winding(n, &psi).abs() < 1e-9, "net winding must vanish");
    }

    #[test]
    fn extracted_loops_have_zero_self_linking() {
        let n = 16;
        let psi = pair(n, (4.5, 4.5), (11.5, 11.5));
        let (loops, _) = chain_loops(n, &defect_segments(n, &psi));
        for l in &loops {
            let lk = linking_number(l, l);
            assert!(lk.abs() < 1e-6, "self linking {lk}");
        }
    }
}