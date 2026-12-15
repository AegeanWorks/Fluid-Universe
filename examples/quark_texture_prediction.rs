//! Mixing bounds from two nearest-neighbor Hermitian mass textures.
//! The masses are inputs; the CKM reference values are only read for comparison.

use fluid_universe::mass_convention::{down_masses_mz, up_masses_mz};

#[path = "quark_texture_prediction/stress_box.rs"]
mod stress_box;

#[derive(Debug)]
struct Texture {
    a: f64,
    b: f64,
    c: f64,
}

impl Texture {
    // Trace, sum of principal minors and determinant reconstruct
    // [0,a,0; a,0,b; 0,b,c]. Phases on a and b can be rephased away.
    fn from_spectrum([x, y, z]: [f64; 3]) -> Option<Self> {
        let c = x + y + z;
        let a2 = -x * y * z / c;
        let b2 = -(x * y + y * z + z * x) - a2;
        (c.is_finite() && a2.is_finite() && b2.is_finite() && a2 > 0.0 && b2 > 0.0)
            .then(|| Self { a: a2.sqrt(), b: b2.sqrt(), c })
    }

    fn vectors(&self, spectrum: [f64; 3]) -> [[f64; 3]; 3] {
        spectrum.map(|lambda| {
            let v = [self.a / lambda, 1.0, self.b / (lambda - self.c)];
            let norm = v[0].hypot(v[1]).hypot(v[2]);
            v.map(|x| x / norm)
        })
    }
}

// Fix the sign of the heaviest eigenvalue; a common minus sign leaves
// the mass singular values and mixing unchanged.
fn branches([x, y, z]: [f64; 3]) -> impl Iterator<Item = ([f64; 3], Texture)> {
    [[x, y, z], [-x, y, z], [x, -y, z], [-x, -y, z]]
        .into_iter()
        .filter_map(|s| Texture::from_spectrum(s).map(|t| (s, t)))
}

fn tagged([x, y, _]: [f64; 3]) -> &'static str {
    match (x.is_sign_positive(), y.is_sign_positive()) {
        (true, true) => "+++",
        (false, true) => "-++",
        (true, false) => "+-+",
        (false, false) => "--+",
    }
}

fn coefficients(u: [f64; 3], d: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| u[i] * d[i])
}

// With two free relative phases, three complex contributions can be
// aligned for the maximum, or arranged towards the origin for the minimum.
fn phase_bounds(terms: [f64; 3]) -> (f64, f64) {
    let lengths = terms.map(f64::abs);
    let sum = lengths.into_iter().sum::<f64>();
    let largest = lengths.into_iter().fold(0.0, f64::max);
    ((2.0 * largest - sum).max(0.0), sum)
}

fn sensitivity() {
    // Relative shifts on a 0.25 percentage point grid. These are stress
    // inputs, not estimates of experimental uncertainty.
    const TICKS: i32 = 200;
    const UNIT: f64 = 0.0025;
    const TARGET: f64 = 0.0422;
    let up = up_masses_mz();
    let down = down_masses_mz();
    let mut minima = [(f64::INFINITY, 0, 0); TICKS as usize + 1];
    let mut hits = [0_usize; TICKS as usize + 1];
    for i in -TICKS..=TICKS {
        for j in -TICKS..=TICKS {
            let radius = i.unsigned_abs().max(j.unsigned_abs()) as usize;
            for (us, u) in branches([up[0], up[1] * (1.0 + f64::from(i) * UNIT), up[2]]) {
                for (ds, d) in branches([down[0], down[1] * (1.0 + f64::from(j) * UNIT), down[2]]) {
                    let (lo, hi) = phase_bounds(coefficients(u.vectors(us)[1], d.vectors(ds)[2]));
                    if lo < minima[radius].0 {
                        minima[radius] = (lo, i, j);
                    }
                    hits[radius] += usize::from((lo..=hi).contains(&TARGET));
                }
            }
        }
    }
    println!("max_relative_shift,min_v_cb,relative_charm_shift_at_min,relative_strange_shift_at_min,branch_pairs_containing_reference");
    let mut best = minima[0];
    let mut cumulative = 0;
    for radius in 0..=TICKS as usize {
        if minima[radius].0 < best.0 { best = minima[radius]; }
        cumulative += hits[radius];
        println!("{:.4},{:.10},{:.4},{:.4},{cumulative}", radius as f64 * UNIT,
            best.0, f64::from(best.1) * UNIT, f64::from(best.2) * UNIT);
    }
}

fn joint() {
    // Selected in the prior bounded mass scan, not fit here.
    // Phase grid counts joint matches at declared absolute windows.
    let up = up_masses_mz();
    let down = down_masses_mz();
    let target = [0.2243, 0.0422, 0.00394];
    let windows = [0.005, 0.001, 0.001];
    const GRID: usize = 2048;
    let phases: Vec<_> = (0..GRID).map(|i|
        (std::f64::consts::TAU * i as f64 / GRID as f64).sin_cos()
    ).collect();
    println!("charm_shift,strange_shift,grid,criterion,phase_1,phase_2,v_us,v_cb,v_ub,vcb_error,joint_normalized_error,window_hits");
    for (charm, strange) in [(0.0, 0.0), (0.2875, -0.2875), (0.30, -0.30)] {
        let (us, u) = branches([up[0], up[1] * (1.0 + charm), up[2]]).next().unwrap();
        let (ds, d) = branches([down[0], down[1] * (1.0 + strange), down[2]]).next().unwrap();
        let uv = u.vectors(us);
        let dv = d.vectors(ds);
        let coeff = [(0, 1), (1, 2), (0, 2)].map(|(i, j)| coefficients(uv[i], dv[j]));
        let mut best_vcb = (f64::INFINITY, 0, 0, [0.0; 3], 0.0_f64);
        let mut best_joint = best_vcb;
        let mut hits = 0usize;
        for (i, (s1, c1)) in phases.iter().copied().enumerate() {
            for (j, (s2, c2)) in phases.iter().copied().enumerate() {
                let value = coeff.map(|[a,b,c]| (a+b*c1+c*c2).hypot(b*s1+c*s2));
                let score = (0..3).map(|k| ((value[k]-target[k])/windows[k]).powi(2)).sum::<f64>().sqrt();
                let error = (value[1] - target[1]).abs();
                hits += usize::from((0..3).all(|k| (value[k] - target[k]).abs() <= windows[k]));
                if error < best_vcb.0 {
                    best_vcb = (error, i, j, value, score);
                }
                if score < best_joint.0 {
                    best_joint = (score, i, j, value, error);
                }
            }
        }
        for (name, best, swap) in [("closest_vcb", best_vcb, false), ("closest_joint", best_joint, true)] {
            let (err, score) = if swap { (best.4, best.0) } else { (best.0, best.4) };
            println!("{charm:.4},{strange:.4},{GRID},{name},{:.10},{:.10},{:.10},{:.10},{:.10},{err:.10},{score:.10},{hits}",
                std::f64::consts::TAU * best.1 as f64 / GRID as f64,
                std::f64::consts::TAU * best.2 as f64 / GRID as f64,
                best.3[0], best.3[1], best.3[2]);
        }
    }
}

// For arbitrary complex phases z_i of unit modulus:
// Vub = alpha Vcb + sum_i (ub_i - alpha cb_i) z_i.
// The triangle inequality gives a bound, for any real alpha, on the
// entire continuous phase domain whenever |Vcb| <= its upper window.
fn conditional_ub_bound(ub: [f64; 3], cb: [f64; 3], cap: f64) -> (usize, f64, f64) {
    (0..3).map(|i| {
        let alpha = ub[i] / cb[i];
        let bound = alpha.abs() * cap + (0..3).map(|j| (ub[j] - alpha * cb[j]).abs()).sum::<f64>();
        (i, alpha, bound)
    }).min_by(|a, b| a.2.total_cmp(&b.2)).unwrap()
}

fn analytic_bound() {
    let up = up_masses_mz();
    let down = down_masses_mz();
    const CAP: f64 = 0.0432;
    const UB_LOWER: f64 = 0.00294;
    println!("charm_shift,strange_shift,vcb_cap,ub_window_lower,cancelled_term,alpha,ub_upper,excludes_joint_window");
    for (charm, strange) in [(0.0, 0.0), (0.2875, -0.2875), (0.30, -0.30)] {
        let (us, u) = branches([up[0], up[1] * (1.0 + charm), up[2]]).next().unwrap();
        let (ds, d) = branches([down[0], down[1] * (1.0 + strange), down[2]]).next().unwrap();
        let u = u.vectors(us);
        let d = d.vectors(ds);
        let ub = coefficients(u[0], d[2]);
        let cb = coefficients(u[1], d[2]);
        let (term, alpha, bound) = conditional_ub_bound(ub, cb, CAP);
        println!("{charm:.4},{strange:.4},{CAP:.4},{UB_LOWER:.5},{term},{alpha:.12},{bound:.12},{}", bound < UB_LOWER);
    }
}

fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.as_slice() == ["stress-box"] {
        stress_box::run();
        return;
    }
    if args.as_slice() == ["analytic-bound"] {
        analytic_bound();
        return;
    }
    if args.as_slice() == ["joint"] {
        joint();
        return;
    }
    if args.as_slice() == ["sensitivity"] {
        sensitivity();
        return;
    }
    if !args.is_empty() {
        eprintln!("usage: quark_texture_prediction [sensitivity|joint|analytic-bound|stress-box]");
        std::process::exit(2);
    }
    println!("up_signs,down_signs,entry,reference,min_over_phases,max_over_phases,zero_relative_phases,reference_in_interval");
    for (us, up) in branches(up_masses_mz()) {
        for (ds, down) in branches(down_masses_mz()) {
            let u = up.vectors(us);
            let d = down.vectors(ds);
            for (name, i, j, reference) in [
                ("V_us", 0, 1, 0.2243),
                ("V_cb", 1, 2, 0.0422),
                ("V_ub", 0, 2, 0.00394),
            ] {
                let terms = coefficients(u[i], d[j]);
                let (lo, hi) = phase_bounds(terms);
                let fixed = terms.into_iter().sum::<f64>().abs();
                let inside = (lo..=hi).contains(&reference);
                println!("{},{},{name},{reference:.8},{lo:.10},{hi:.10},{fixed:.10},{inside}", tagged(us), tagged(ds));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conditional_bound_covers_independent_phase_grid() {
        let up = up_masses_mz();
        let down = down_masses_mz();
        let (us, u) = branches([up[0], up[1]*1.2875, up[2]]).next().unwrap();
        let (ds, d) = branches([down[0], down[1]*0.7125, down[2]]).next().unwrap();
        let ub = coefficients(u.vectors(us)[0], d.vectors(ds)[2]);
        let cb = coefficients(u.vectors(us)[1], d.vectors(ds)[2]);
        let (_, _, bound) = conditional_ub_bound(ub, cb, 0.0432);
        assert!(bound < 0.00211);
        let mut witnesses = 0;
        for i in 0..256 {
            for j in 0..256 {
                let (s1,c1) = (std::f64::consts::TAU * i as f64 / 256.0).sin_cos();
                let (s2,c2) = (std::f64::consts::TAU * j as f64 / 256.0).sin_cos();
                let amp = |[a,b,c]: [f64; 3]| (a+b*c1+c*c2).hypot(b*s1+c*s2);
                if amp(cb) <= 0.0432 {
                    witnesses += 1;
                    assert!(amp(ub) <= bound + 1e-14);
                }
            }
        }
        assert!(witnesses > 0);
    }

    #[test]
    fn reconstructed_spectra_and_orthogonality() {
        for masses in [up_masses_mz(), down_masses_mz()] {
            let branches: Vec<_> = branches(masses).collect();
            assert_eq!(branches.len(), 1);
            let (s, t) = &branches[0];
            assert_eq!(tagged(*s), "+-+");
            let vectors = t.vectors(*s);
            for (v, lambda) in vectors.into_iter().zip(*s) {
                let hv = [t.a * v[1], t.a * v[0] + t.b * v[2], t.b * v[1] + t.c * v[2]];
                for (h, x) in hv.into_iter().zip(v) {
                    assert!((h - lambda * x).abs() < 1e-11);
                }
            }
            for (i, u) in vectors.iter().enumerate() {
                for (j, v) in vectors.iter().enumerate() {
                    let dot: f64 = u.iter().zip(v).map(|(a,b)| a*b).sum();
                    assert!((dot - f64::from(i == j)).abs() < 1e-11);
                }
            }
        }
    }

    #[test]
    fn phase_limits_agree_with_independent_grid() {
        let (us, u) = branches(up_masses_mz()).next().unwrap();
        let (ds, d) = branches(down_masses_mz()).next().unwrap();
        let u = u.vectors(us);
        let d = d.vectors(ds);
        const N: usize = 256;
        let phases = std::array::from_fn::<_, N, _>(|i| (std::f64::consts::TAU*i as f64/N as f64).sin_cos());
        for (i, j) in [(0,1), (1,2), (0,2)] {
            let [a,b,c] = coefficients(u[i], d[j]);
            let (bound_lo, bound_hi) = phase_bounds([a,b,c]);
            let mut scan_lo = f64::INFINITY;
            let mut scan_hi = 0.0_f64;
            for (s1,c1) in phases {
                for (s2,c2) in phases {
                    let amp = (a+b*c1+c*c2).hypot(b*s1+c*s2);
                    scan_lo = scan_lo.min(amp);
                    scan_hi = scan_hi.max(amp);
                }
            }
            assert!((scan_lo-bound_lo).abs() < 1e-6);
            assert!((scan_hi-bound_hi).abs() < 1e-12);
        }
    }
}
