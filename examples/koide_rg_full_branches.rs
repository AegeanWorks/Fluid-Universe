#[path = "../src/rg_crosscheck.rs"]
mod rg_crosscheck;
#[path = "koide_rg_branches.rs"]
mod local;

struct Branch {
    signs: [f64; 3],
    start: f64,
    end: f64,
    rate_min: f64,
    rate_max: f64,
    minimum_trace_fraction: f64,
}

fn branches(samples: &[[f64; 3]]) -> Vec<Branch> {
    (0..4).map(|mask| {
        let signs = std::array::from_fn(|i| if mask & (1 << i) == 0 { 1.0 } else { -1.0 });
        let first = samples.first().expect("trajectory has an initial point");
        let last = samples.last().expect("trajectory has a final point");
        let mut result = Branch { signs, start: local::ratio(*first, signs), end: local::ratio(*last, signs),
            rate_min: f64::INFINITY, rate_max: f64::NEG_INFINITY, minimum_trace_fraction: 1.0 };
        for y in samples {
            let rate = local::analytic_rate(*y, signs);
            let roots: [f64; 3] = std::array::from_fn(|i| signs[i] * y[i].sqrt());
            let trace = roots.iter().sum::<f64>().abs();
            let absolute = roots.iter().map(|x| x.abs()).sum::<f64>();
            result.minimum_trace_fraction = result.minimum_trace_fraction.min(trace / absolute);
            result.rate_min = result.rate_min.min(rate);
            result.rate_max = result.rate_max.max(rate);
        }
        result
    }).collect()
}

fn main() {
    let coarse = branches(&rg_crosscheck::sample_leptons(800));
    let fine = branches(&rg_crosscheck::sample_leptons(1600));
    let original = rg_crosscheck::trajectory(1600);
    let q_drift = original[1].0 - original[0].0;
    assert!((q_drift - 3.119505226135e-6).abs() < 1e-11);
    for (a, b) in coarse.iter().zip(&fine) {
        let drift = b.end - b.start;
        let refinement = (drift - (a.end - a.start)).abs();
        assert!(refinement < 1e-11 && b.minimum_trace_fraction > 0.1);
        println!("signs={:?} start={:.12} end={:.12} drift={:.12e} rate=[{:.12e},{:.12e}] trace_fraction_min={:.9} refinement={:.3e}",
            b.signs, b.start, b.end, drift, b.rate_min, b.rate_max, b.minimum_trace_fraction, refinement);
    }
    assert!((fine[0].end - fine[0].start - 3.302998227150411e-6).abs() < 1e-11);
    println!("points=1601 q_drift={q_drift:.12e}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sampled_path_retains_audited_endpoints() {
        let samples = rg_crosscheck::sample_leptons(800);
        assert_eq!(samples.len(), 801);
        let q = |y: [f64; 3]| y.iter().sum::<f64>() / y.iter().map(|x| x.sqrt()).sum::<f64>().powi(2);
        let original = rg_crosscheck::trajectory(800);
        assert!((q(samples[0]) - original[0].0).abs() < 1e-14);
        assert!((q(samples[800]) - original[1].0).abs() < 1e-14);
        assert!((original[1].1 - original[0].1 - 3.302998227150411e-6).abs() < 1e-11);
    }

    #[test]
    fn full_path_preserves_branch_rate_signs_on_the_sampled_grid() {
        let coarse = branches(&rg_crosscheck::sample_leptons(800));
        let fine = branches(&rg_crosscheck::sample_leptons(1600));
        for (a, b) in coarse.iter().zip(&fine) {
            assert!(((a.end - a.start) - (b.end - b.start)).abs() < 1e-11);
            assert!(b.minimum_trace_fraction > 0.1);
        }
        assert!(fine[0].rate_min > 0.0 && fine[1].rate_min > 0.0);
        assert!(fine[2].rate_max < 0.0 && fine[3].rate_max < 0.0);
    }
}
