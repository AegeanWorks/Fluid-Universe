//! Fixed 128³ FN+Z3 experiment at half the onset flow step.
//! Use separate processes and checkpoint files to reproduce both segments.
use fluid_universe::{
    simulation::{Field3, analytic_field, energy_terms, force_field, hopf_charge_spectral,
        normalize_field, z3_order},
    topology_guard::{MARGIN_TOLERANCE, homotopy_hemisphere_margin, homotopy_mean_margin},
};
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

const N: usize = 128;
const LENGTH: f64 = 10.0;
const MU: f64 = 20.0;
const DT: f64 = 1.0 / 16384.0;
const SEGMENT_STEPS: usize = 128;

fn index(n: usize, x: usize, y: usize, z: usize) -> usize {
    (x * n + y) * n + z
}

fn interior(site: usize, n: usize) -> bool {
    [site / (n * n), (site / n) % n, site % n]
        .iter()
        .all(|&v| v > 0 && v < n - 1)
}

fn tangent(v: [f64; 3], g: [f64; 3]) -> [f64; 3] {
    let radial: f64 = v.iter().zip(g).map(|(x, y)| x * y).sum();
    std::array::from_fn(|i| g[i] - radial * v[i])
}

fn integrated_weight_and_bond(field: &Field3) -> (f64, f64) {
    let n = field.n;
    let mut weight = 0.0;
    let mut bond = 0.0_f64;
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                let v = field.data[index(n, x, y, z)];
                weight += v[0] * v[0] + v[1] * v[1];
                for neighbor in [
                    index(n, (x + 1) % n, y, z),
                    index(n, x, (y + 1) % n, z),
                    index(n, x, y, (z + 1) % n),
                ] {
                    for (a, b) in v.iter().zip(field.data[neighbor]) {
                        bond = bond.max((a - b).abs());
                    }
                }
            }
        }
    }
    (weight * field.dx.powi(3), bond)
}

fn margin(a: &Field3, b: &Field3) -> f64 {
    let anchor = homotopy_hemisphere_margin(a, b).expect("valid sampled fields");
    if anchor > MARGIN_TOLERANCE {
        anchor
    } else {
        homotopy_mean_margin(a, b).expect("valid sampled fields")
    }
}

#[derive(Clone)]
struct State {
    field: Field3,
    step: usize,
    energy: f64,
    previous_energy: f64,
    min_margin: f64,
    inconclusive: usize,
}

// This is an integrity check for a task-local checkpoint, not authentication.
fn update_hash(hash: &mut u64, bytes: &[u8]) {
    for b in bytes {
        *hash = (*hash ^ u64::from(*b)).wrapping_mul(0x100000001b3);
    }
}

fn write_checkpoint(path: &Path, state: &State) -> io::Result<()> {
    let file = std::fs::OpenOptions::new().write(true).create_new(true).open(path)?;
    let mut out = BufWriter::new(file);
    let mut hash = 0xcbf29ce484222325;
    let mut put = |bytes: &[u8]| -> io::Result<()> {
        update_hash(&mut hash, bytes);
        out.write_all(bytes)
    };
    put(b"FUHOPF01")?;
    for v in [state.field.n as u64, state.step as u64, state.inconclusive as u64] {
        put(&v.to_le_bytes())?;
    }
    for v in [state.field.dx, DT, MU, state.energy, state.previous_energy, state.min_margin] {
        put(&v.to_le_bytes())?;
    }
    for v in &state.field.data {
        for x in v { put(&x.to_le_bytes())?; }
    }
    out.write_all(&hash.to_le_bytes())?;
    out.flush()
}

fn read_checkpoint(path: &Path, expected_n: usize, expected_step: usize) -> io::Result<State> {
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "invalid checkpoint");
    let expected_size = 8 + 3 * 8 + 6 * 8 + expected_n.pow(3) * 3 * 8 + 8;
    let file = std::fs::File::open(path)?;
    if file.metadata()?.len() != expected_size as u64 { return Err(invalid()); }
    let mut input = BufReader::new(file);
    let mut hash = 0xcbf29ce484222325;
    let mut get = || -> io::Result<[u8; 8]> {
        let mut bytes = [0; 8];
        input.read_exact(&mut bytes)?;
        update_hash(&mut hash, &bytes);
        Ok(bytes)
    };
    if &get()? != b"FUHOPF01" { return Err(invalid()); }
    let n = u64::from_le_bytes(get()?) as usize;
    let step = u64::from_le_bytes(get()?) as usize;
    let inconclusive = u64::from_le_bytes(get()?) as usize;
    let dx = f64::from_le_bytes(get()?);
    let dt = f64::from_le_bytes(get()?);
    let mu = f64::from_le_bytes(get()?);
    let energy = f64::from_le_bytes(get()?);
    let previous_energy = f64::from_le_bytes(get()?);
    let min_margin = f64::from_le_bytes(get()?);
    if n != expected_n || step != expected_step || inconclusive > step
        || dx != LENGTH / n as f64 || dt != DT || mu != MU
        || ![energy, previous_energy, min_margin].iter().all(|v| v.is_finite())
    { return Err(invalid()); }
    let mut data = Vec::with_capacity(n.pow(3));
    for _ in 0..n.pow(3) {
        let v = [f64::from_le_bytes(get()?), f64::from_le_bytes(get()?), f64::from_le_bytes(get()?)];
        let norm = v[0].hypot(v[1]).hypot(v[2]);
        if !norm.is_finite() || (norm - 1.0).abs() > 1e-10 { return Err(invalid()); }
        data.push(v);
    }
    let mut checksum = [0; 8];
    input.read_exact(&mut checksum)?;
    if hash != u64::from_le_bytes(checksum) { return Err(invalid()); }
    let state = State { field: Field3 { n, dx, data }, step, energy, previous_energy, min_margin, inconclusive };
    let actual = energy_terms(&state.field, MU, 1.0, 1.0).total;
    if actual.to_bits() != state.energy.to_bits() { return Err(invalid()); }
    Ok(state)
}

fn snapshot(state: &mut State) {
    let field = &state.field;
    let force = force_field(field, MU, 1.0, 1.0);
    let cell = field.dx.powi(3);
    let h = hopf_charge_spectral(field);
    let z3 = z3_order(field);
    let (weight, bond) = integrated_weight_and_bond(field);
    let drift = (state.energy - state.previous_energy).abs() / state.previous_energy.abs();
    let rms = (field.data.iter().copied().zip(&force).enumerate()
        .filter(|(site, _)| interior(*site, field.n))
        .flat_map(|(_, (v, &g))| tangent(v, g))
        .map(|g| (g / cell).powi(2))
        .sum::<f64>() / (3 * (field.n - 2).pow(3)) as f64).sqrt();
    assert!([h, z3, weight, bond, drift, rms, state.min_margin].iter().all(|v| v.is_finite()));
    println!("{},{:.12},{:.9},{:.9},{h:.9},{z3:.9},{weight:.9},{rms:.9},{bond:.9},{:.9},{}",
        state.step, state.step as f64 * DT, state.energy, drift, state.min_margin, state.inconclusive);
    state.previous_energy = state.energy;
}

fn advance(state: &mut State, count: usize) {
    let n = state.field.n;
    let cell = state.field.dx.powi(3);
    let mut next = state.field.clone();
    for _ in 0..count {
        let force = force_field(&state.field, MU, 1.0, 1.0);
        next.data.copy_from_slice(&state.field.data);
        for (site, (v, g)) in next.data.iter_mut().zip(force).enumerate() {
            if interior(site, n) {
                let t = tangent(*v, g);
                for i in 0..3 { v[i] -= DT / cell * t[i]; }
            }
        }
        normalize_field(&mut next);
        let energy = energy_terms(&next, MU, 1.0, 1.0).total;
        assert!(energy.is_finite() && energy <= state.energy + 1e-10, "energy increased at step {}", state.step + 1);
        let m = margin(&state.field, &next);
        state.min_margin = state.min_margin.min(m);
        state.inconclusive += usize::from(m <= MARGIN_TOLERANCE);
        state.energy = energy;
        state.step += 1;
        std::mem::swap(&mut state.field, &mut next);
        if state.step % 32 == 0 { snapshot(state); }
    }
}

fn main() -> io::Result<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 2 || !["start", "continue"].contains(&args[0].as_str()) {
        eprintln!("usage: hopfion_checkpoint_flow <start|continue> <checkpoint>");
        std::process::exit(2);
    }
    let path = Path::new(&args[1]);
    println!("step,flow_time,energy,checkpoint_drift,hopf_spectral,z3,transverse_integral,volume_force_rms,max_component_bond,min_margin,inconclusive_steps");
    if args[0] == "start" {
        let field = analytic_field(N, LENGTH, false);
        let energy = energy_terms(&field, MU, 1.0, 1.0).total;
        let min_margin = margin(&field, &field);
        let mut state = State { field, step: 0, energy, previous_energy: energy, min_margin, inconclusive: 0 };
        snapshot(&mut state);
        advance(&mut state, SEGMENT_STEPS);
        write_checkpoint(path, &state)?;
    } else {
        let mut state = read_checkpoint(path, N, SEGMENT_STEPS)?;
        advance(&mut state, SEGMENT_STEPS);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn restarted_flow_matches_uninterrupted_flow() {
        let field = analytic_field(4, LENGTH, false);
        let energy = energy_terms(&field, MU, 1.0, 1.0).total;
        let min_margin = margin(&field, &field);
        let initial = State { field, step: 0, energy, previous_energy: energy, min_margin, inconclusive: 0 };
        let mut continuous = initial.clone();
        advance(&mut continuous, 64);

        let mut segmented = initial;
        advance(&mut segmented, 32);
        let path = std::env::temp_dir().join(format!("fu-restart-test-{}", std::process::id()));
        write_checkpoint(&path, &segmented).unwrap();
        let mut restarted = read_checkpoint(&path, 4, 32).unwrap();
        std::fs::remove_file(path).unwrap();
        advance(&mut restarted, 32);
        assert_eq!(continuous.field.data, restarted.field.data);
        assert_eq!(continuous.energy.to_bits(), restarted.energy.to_bits());
        assert_eq!(continuous.previous_energy.to_bits(), restarted.previous_energy.to_bits());
        assert_eq!(continuous.min_margin.to_bits(), restarted.min_margin.to_bits());
        assert_eq!(continuous.inconclusive, restarted.inconclusive);
    }

    #[test]
    fn checkpoint_roundtrip_and_corruption() {
        let field = analytic_field(4, LENGTH, false);
        let energy = energy_terms(&field, MU, 1.0, 1.0).total;
        let state = State { field, step: 7, energy, previous_energy: 100.0, min_margin: 0.2, inconclusive: 2 };
        let path = std::env::temp_dir().join(format!("fu-checkpoint-test-{}", std::process::id()));
        write_checkpoint(&path, &state).unwrap();
        let restored = read_checkpoint(&path, 4, 7).unwrap();
        assert_eq!(restored.energy.to_bits(), state.energy.to_bits());
        assert_eq!(restored.field.data, state.field.data);
        assert_eq!(restored.inconclusive, 2);
        assert!(read_checkpoint(&path, 4, 8).is_err());
        let mut bytes = std::fs::read(&path).unwrap();
        bytes[56] ^= 1;
        std::fs::write(&path, bytes).unwrap();
        assert!(read_checkpoint(&path, 4, 7).is_err());
        std::fs::remove_file(path).unwrap();
    }
}
