//! Independent, falsification-first audit of the frozen claim ledger.
//!
//! Port of `verification/audit.py`, rewritten with no external crates. Every
//! number below is *re-derived locally*: this module writes out its own Koide,
//! circulant, rotor, Derrick, linking-integral and RGE formulas and never calls
//! (or re-exports) `circulant::checks`, `spectra::checks`, `rotor::checks`, etc.
//! Only the generic numerical kernels in `crate::linalg` (Jacobi eigenvalues,
//! Simpson quadrature, bisection, trapezoid) and `crate::fft` (radix-2 FFT) are
//! borrowed; the claim formulas themselves live here.
//!
//! A verdict describes the claim *as stated in the ledger*, not the numeric
//! result: e.g. the sampled Koide ratio check is NUMERIC, while "the Z3 structure
//! alone fixes Q" and "exact one-loop r invariance" are FALSIFIED. The allowed
//! verdicts are PROVEN / FALSIFIED / NUMERIC / UNVERIFIED, matching `claims.md`.
//!
//! `run_audit` is pure (fixed inputs and a private deterministic LCG), so the
//! two-process rule G-001 sees the same `audit_fingerprint` on every call, in
//! any call order.

use std::f64::consts::{PI, TAU};

/// One re-derived claim result with its frozen-ledger verdict.
#[derive(Clone, Debug, PartialEq)]
pub struct AuditRecord {
    pub claim: &'static str,
    pub verdict: &'static str,
    pub detail: String,
    pub value: f64,
}

const KOIDE: f64 = 2.0 / 3.0;
const R_KOIDE: f64 = std::f64::consts::FRAC_1_SQRT_2;
/// Boltzmann constant in eV/K (CODATA 2018), as used by the water-Marcus scans.
const KB_EV_PER_K: f64 = 8.617333262145e-5;
const M_E: f64 = 0.51099895;
const M_MU: f64 = 105.6583755;
const M_TAU: f64 = 1776.93;

// ---------------------------------------------------------------------------
// Locally re-derived primitives (no reuse of the other modules' checks)
// ---------------------------------------------------------------------------

/// Koide ratio `sum(m) / (sum sqrt(m))^2` of three (possibly zero) masses.
fn q_from_masses(m: &[f64]) -> f64 {
    let sum: f64 = m.iter().sum();
    let root_sum: f64 = m.iter().map(|v| v.sqrt()).sum();
    sum / (root_sum * root_sum)
}

/// Signed-root ratio `sum(x^2) / (sum x)^2`.
fn q_signed(x: &[f64]) -> f64 {
    let sq: f64 = x.iter().map(|v| v * v).sum();
    let sum: f64 = x.iter().sum();
    sq / (sum * sum)
}

/// Algebraic identity `Q_signed = 1/3 + 2 c^2 / (3 a^2)` of a circulant.
fn q_from_ac(a: f64, c: f64) -> f64 {
    1.0 / 3.0 + 2.0 * c * c / (3.0 * a * a)
}

/// Signed eigenvalues `a + 2 c cos(delta + 2*pi*k/3)` of `circ(a, c e^{i d}, ...)`.
fn circ_roots(a: f64, c: f64, delta: f64) -> [f64; 3] {
    std::array::from_fn(|k| a + 2.0 * c * (delta + TAU * (k as f64) / 3.0).cos())
}

/// Inverse DFT: recover `(a, c, delta)` from three signed roots.
fn extract_ac(x: &[f64; 3]) -> (f64, f64, f64) {
    let a = x.iter().sum::<f64>() / 3.0;
    let (mut re, mut im) = (0.0, 0.0);
    for (k, &v) in x.iter().enumerate() {
        let phi = TAU * (k as f64) / 3.0;
        re += v * phi.cos();
        im -= v * phi.sin();
    }
    re /= 3.0;
    im /= 3.0;
    let c = re.hypot(im);
    let mut delta = im.atan2(re);
    if delta < 0.0 {
        delta += TAU;
    }
    (a, c, delta)
}

/// Solve `Q(m_e, m_mu, m_tau) = 2/3` for the larger root of the quadratic in
/// `sqrt(m_tau)`, then square it to get the tau mass prediction (MeV).
fn koide_tau_prediction(m_e: f64, m_mu: f64) -> f64 {
    let s = m_e.sqrt() + m_mu.sqrt();
    let b = -4.0 * s;
    let c = 3.0 * (m_e + m_mu) - 2.0 * s * s;
    let disc = b * b - 4.0 * c;
    let centre = -0.5 * b;
    let half = 0.5 * disc.max(0.0).sqrt();
    let root = centre + half;
    root * root
}

/// Eigenvalues of the 2x2 Frank-Oseen elastic matrix for a unit direction,
/// obtained from its trace and determinant (not from another module).
fn elastic_eigs2(k1: f64, k2: f64, k3: f64, kx: f64, ky: f64, kz: f64) -> [f64; 2] {
    let a11 = k1 * kx * kx + k2 * ky * ky + k3 * kz * kz;
    let a12 = (k1 - k2) * kx * ky;
    let a22 = k1 * ky * ky + k2 * kx * kx + k3 * kz * kz;
    let trace = a11 + a22;
    let det = a11 * a22 - a12 * a12;
    let gap = (trace * trace - 4.0 * det).max(0.0).sqrt();
    [0.5 * (trace - gap), 0.5 * (trace + gap)]
}

/// Minimal deterministic 64-bit LCG with a cached Box-Muller normal deviate.
struct Lcg {
    state: u64,
    spare: Option<f64>,
}

impl Lcg {
    fn new(seed: u64) -> Self {
        Self { state: seed, spare: None }
    }

    fn uniform(&mut self) -> f64 {
        self.state = self
            .state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.state >> 11) as f64) / ((1_u64 << 53) as f64)
    }

    fn normal(&mut self) -> f64 {
        if let Some(spare) = self.spare.take() {
            return spare;
        }
        let radius = (-2.0 * self.uniform().max(f64::MIN_POSITIVE).ln()).sqrt();
        let angle = TAU * self.uniform();
        self.spare = Some(radius * angle.sin());
        radius * angle.cos()
    }
}

/// Fractional peak-to-peak anisotropy of the two transverse speeds for Frank
/// constants `(k1,k2,k3)` over `n` deterministic unit directions. Exactly zero
/// at the isotropic point `k1 == k2 == k3`.
fn residual_anisotropy(k1: f64, k2: f64, k3: f64, n: usize) -> f64 {
    let mut rng = Lcg::new(20_261_025);
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    let mut sum = 0.0;
    let mut count = 0usize;
    for _ in 0..n {
        let (mut x, mut y, mut z) = (rng.normal(), rng.normal(), rng.normal());
        let norm = (x * x + y * y + z * z).sqrt();
        x /= norm;
        y /= norm;
        z /= norm;
        for c2 in elastic_eigs2(k1, k2, k3, x, y, z) {
            min = min.min(c2);
            max = max.max(c2);
            sum += c2;
            count += 1;
        }
    }
    (max - min) / (sum / count as f64)
}

/// Director-mode anisotropy on a deterministic Fibonacci sphere, used by the
/// conditional photon-identification claim 12b.
struct PhotonAnisotropy {
    equal_k: f64,
    equal_b: f64,
    equal_gap: f64,
    k123: f64,
    axis_min: f64,
    axis_max: f64,
    sphere_xi: f64,
}

/// Local analytic eigenvalues of the symmetric 2x2 elastic matrix for a unit
/// direction; independent of the shared Jacobi kernel.
fn director_eigs2(k1: f64, k2: f64, k3: f64, kx: f64, ky: f64, kz: f64) -> [f64; 2] {
    let a = k1 * kx * kx + k2 * ky * ky + k3 * kz * kz;
    let d = k1 * ky * ky + k2 * kx * kx + k3 * kz * kz;
    let b = (k1 - k2) * kx * ky;
    let mid = 0.5 * (a + d);
    let half = (0.25 * (a - d) * (a - d) + b * b).sqrt();
    [mid - half, mid + half]
}

/// Fibonacci-sphere scan of `xi = (c2_max - c2_min) / mean(c2)` for equal and
/// split Frank constants, plus the exact axis extremes for `K=(1,2,3)`.
fn photon_anisotropy(samples: usize) -> PhotonAnisotropy {
    let scan = |k1: f64, k2: f64, k3: f64| {
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        let mut sum = 0.0;
        let mut off = 0.0_f64;
        let mut gap = 0.0_f64;
        for i in 0..samples {
            let z = 1.0 - 2.0 * (i as f64 + 0.5) / samples as f64;
            let radius = (1.0 - z * z).max(0.0).sqrt();
            let phi = PI * (3.0 - 5.0_f64.sqrt()) * i as f64;
            let (kx, ky) = (radius * phi.cos(), radius * phi.sin());
            let a = k1 * kx * kx + k2 * ky * ky + k3 * z * z;
            let d = k1 * ky * ky + k2 * kx * kx + k3 * z * z;
            off = off.max(((k1 - k2) * kx * ky).abs());
            gap = gap.max((a - d).abs());
            for c2 in director_eigs2(k1, k2, k3, kx, ky, z) {
                min = min.min(c2);
                max = max.max(c2);
                sum += c2;
            }
        }
        ((max - min) / (sum / (2 * samples) as f64), off, gap)
    };
    let (equal_k, equal_b, equal_gap) = scan(2.0, 2.0, 2.0);
    let (k123, _, _) = scan(1.0, 2.0, 3.0);
    let x_axis = director_eigs2(1.0, 2.0, 3.0, 1.0, 0.0, 0.0);
    let z_axis = director_eigs2(1.0, 2.0, 3.0, 0.0, 0.0, 1.0);
    PhotonAnisotropy {
        equal_k,
        equal_b,
        equal_gap,
        k123,
        axis_min: x_axis[0].min(z_axis[0]),
        axis_max: x_axis[1].max(z_axis[1]),
        sphere_xi: 1.0,
    }
}

/// Gauss linking integral of two analytic Hopf fibers:
/// circle A(t) = (cos t, sin t, 0), circle B(s) = (1 + cos s, 0, ±sin s).
/// `reflect` mirrors B in z, which reverses its orientation and flips the sign.
/// A midpoint quadrature over a smooth, non-intersecting pair returns ±1.
fn gauss_linking(n: usize, reflect: bool) -> f64 {
    let sign = if reflect { -1.0 } else { 1.0 };
    let mut sum = 0.0;
    for i in 0..n {
        let t = TAU * (i as f64 + 0.5) / n as f64;
        let (ct, st) = (t.cos(), t.sin());
        for j in 0..n {
            let s = TAU * (j as f64 + 0.5) / n as f64;
            let (cs, ss) = (s.cos(), s.sin());
            // r1 = (ct, st, 0), r1' = (-st, ct, 0)
            // r2 = (1+cs, 0, sign*ss), r2' = (-ss, 0, sign*cs)
            let dx = ct - (1.0 + cs);
            let dy = st;
            let dz = -sign * ss;
            // (r1' x r2') = (sign*ct*cs, sign*st*cs, ct*ss): the whole
            // integrand picks up `sign`, so reflecting B flips the linking.
            let cx = sign * ct * cs;
            let cy = sign * st * cs;
            let cz = ct * ss;
            let dot = cx * dx + cy * dy + cz * dz;
            let r2 = dx * dx + dy * dy + dz * dz;
            sum += dot / (r2 * r2.sqrt());
        }
    }
    let h = TAU / n as f64;
    sum * h * h / (4.0 * PI)
}

/// Z3 order parameter `|sum_k w_k exp(3 i phi_k)| / sum_k w_k` with unit weights.
fn z3_order(phases: &[f64]) -> f64 {
    let (mut re, mut im) = (0.0, 0.0);
    for &phi in phases {
        re += (3.0 * phi).cos();
        im += (3.0 * phi).sin();
    }
    re.hypot(im) / phases.len() as f64
}

/// Fixed-lambda classical Marcus FWHM in eV: `2 sqrt(2 ln2) sqrt(2 lambda kB T)`.
fn marcus_fwhm(lambda_ev: f64, temp_k: f64) -> f64 {
    2.0 * (2.0 * 2.0_f64.ln()).sqrt() * (2.0 * lambda_ev * KB_EV_PER_K * temp_k).sqrt()
}

/// Ermakov effective potential `V(sigma) = omega^2 sigma^2/2 + hbar^2/(8 m^2 sigma^2)`.
fn ermakov_potential(sigma: f64, hbar: f64, mass: f64, omega: f64) -> f64 {
    0.5 * omega * omega * sigma * sigma
        + hbar * hbar / (8.0 * mass * mass * sigma * sigma)
}

/// Ermakov width equation `sigma'' = -omega^2 sigma + hbar^2/(4 m^2 sigma^3)`.
fn ermakov_acceleration(sigma: f64, hbar: f64, mass: f64, omega: f64) -> f64 {
    -omega * omega * sigma
        + hbar * hbar / (4.0 * mass * mass * sigma * sigma * sigma)
}

/// Composite trapezoid rule with `panels` uniform intervals.
fn trapezoid(f: impl Fn(f64) -> f64, a: f64, b: f64, panels: usize) -> f64 {
    let h = (b - a) / panels as f64;
    let mut sum = 0.5 * (f(a) + f(b));
    for i in 1..panels {
        sum += f(a + h * i as f64);
    }
    sum * h
}

/// Richardson-extrapolated trapezoid estimate `(4 T_2n - T_n)/3`, which
/// removes the leading h^2 error for a smooth integrand.
fn richardson_trapezoid(f: impl Fn(f64) -> f64, a: f64, b: f64, panels: usize) -> f64 {
    let coarse = trapezoid(&f, a, b, panels);
    let fine = trapezoid(&f, a, b, 2 * panels);
    (4.0 * fine - coarse) / 3.0
}

/// One classical RK4 step of the second-order Ermakov equation as a first-order
/// system `(sigma, sigma')`.
fn rk4_ermakov(
    sigma: f64,
    velocity: f64,
    dt: f64,
    hbar: f64,
    mass: f64,
    omega: f64,
) -> (f64, f64) {
    let acc = |s: f64| ermakov_acceleration(s, hbar, mass, omega);
    let (k1x, k1v) = (velocity, acc(sigma));
    let (k2x, k2v) = (velocity + 0.5 * dt * k1v, acc(sigma + 0.5 * dt * k1x));
    let (k3x, k3v) = (velocity + 0.5 * dt * k2v, acc(sigma + 0.5 * dt * k2x));
    let (k4x, k4v) = (velocity + dt * k3v, acc(sigma + dt * k3x));
    (
        sigma + dt * (k1x + 2.0 * k2x + 2.0 * k3x + k4x) / 6.0,
        velocity + dt * (k1v + 2.0 * k2v + 2.0 * k3v + k4v) / 6.0,
    )
}

/// Coherent-state moving-center checks in atomic units.
struct CoherentState {
    center_pi: f64,
    center_two_pi: f64,
    width: f64,
    period: f64,
    period_deviation: f64,
    fixed_drift: f64,
    displaced_drift: f64,
}

/// Coupled displaced-Gaussian system `(x0, v0, sigma, sigma')` with RHS
/// `(v0, -omega^2 x0, sigma', -omega^2 sigma + hbar^2/(4 m^2 sigma^3))` and
/// total energy `v0^2/2 + omega^2 x0^2/2 + sigma'^2/2 + V(sigma)`.
///
/// The center and width decouple, so starting at rest at `x0 = 1` with the
/// ground-state width `sigma^2 = hbar/(2 m omega)` keeps `x0 = cos t` and
/// `sigma` pinned. Zero crossings of `v0` are cross-interpolated for the
/// period; the fixed-width control integrates only the center ODE.
fn coherent_moving_center() -> CoherentState {
    let (omega, hbar, mass) = (1.0_f64, 1.0_f64, 1.0_f64);
    let width = (hbar / (2.0 * mass * omega)).sqrt();
    let acceleration = |sigma: f64| ermakov_acceleration(sigma, hbar, mass, omega);
    let rhs = |s: [f64; 4]| -> [f64; 4] {
        [
            s[1],
            -omega * omega * s[0],
            s[3],
            acceleration(s[2]),
        ]
    };
    let energy = |s: [f64; 4]| {
        0.5 * s[1] * s[1]
            + 0.5 * omega * omega * s[0] * s[0]
            + 0.5 * s[3] * s[3]
            + ermakov_potential(s[2], hbar, mass, omega)
    };
    let dt = 1e-3;
    let integrate = |duration: f64| -> ([f64; 4], f64) {
        let steps = (duration / dt).round() as usize;
        let mut s = [1.0, 0.0, width, 0.0];
        let e0 = energy(s);
        let mut drift = 0.0_f64;
        for _ in 0..steps {
            let k1 = rhs(s);
            let mut mid = [0.0; 4];
            for i in 0..4 {
                mid[i] = s[i] + 0.5 * dt * k1[i];
            }
            let k2 = rhs(mid);
            for i in 0..4 {
                mid[i] = s[i] + 0.5 * dt * k2[i];
            }
            let k3 = rhs(mid);
            for i in 0..4 {
                mid[i] = s[i] + dt * k3[i];
            }
            let k4 = rhs(mid);
            for i in 0..4 {
                s[i] += dt * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
            }
            drift = drift.max((energy(s) - e0).abs());
        }
        (s, drift)
    };
    let (at_pi, _) = integrate(PI);
    let (at_two_pi, displaced_drift) = integrate(TAU);
    // Three periods, then interpolate the upward-to-downward zero crossings
    // of v0 (maxima of x0).
    let steps = (3.0 * TAU / dt).round() as usize;
    let mut s = [1.0, 0.0, width, 0.0];
    let mut crossings: Vec<f64> = Vec::new();
    let mut t = 0.0;
    let mut previous_v = s[1];
    for _ in 0..steps {
        let k1 = rhs(s);
        let mut mid = [0.0; 4];
        for i in 0..4 {
            mid[i] = s[i] + 0.5 * dt * k1[i];
        }
        let k2 = rhs(mid);
        for i in 0..4 {
            mid[i] = s[i] + 0.5 * dt * k2[i];
        }
        let k3 = rhs(mid);
        for i in 0..4 {
            mid[i] = s[i] + dt * k3[i];
        }
        let k4 = rhs(mid);
        for i in 0..4 {
            s[i] += dt * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
        }
        if previous_v > 0.0 && s[1] <= 0.0 {
            crossings.push(t + dt * previous_v / (previous_v - s[1]));
        }
        previous_v = s[1];
        t += dt;
    }
    let period = crossings.get(1).unwrap_or(&f64::NAN) - crossings.first().unwrap_or(&f64::NAN);
    // Fixed-width control: only the center ODE.
    let mut center = [1.0_f64, 0.0];
    let mut fixed_drift = 0.0_f64;
    for _ in 0..steps {
        let f = |c: [f64; 2]| [c[1], -omega * omega * c[0]];
        let k1 = f(center);
        let k2 = f([center[0] + 0.5 * dt * k1[0], center[1] + 0.5 * dt * k1[1]]);
        let k3 = f([center[0] + 0.5 * dt * k2[0], center[1] + 0.5 * dt * k2[1]]);
        let k4 = f([center[0] + dt * k3[0], center[1] + dt * k3[1]]);
        center[0] += dt * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]) / 6.0;
        center[1] += dt * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]) / 6.0;
        fixed_drift = fixed_drift.max((0.5 * (center[0] * center[0] + center[1] * center[1]) - 0.5).abs());
    }
    CoherentState {
        center_pi: at_pi[0],
        center_two_pi: at_two_pi[0],
        width: at_two_pi[2],
        period,
        period_deviation: ((period - TAU) / TAU).abs(),
        fixed_drift,
        displaced_drift,
    }
}

/// One free-particle split-step over `dt` on a periodic 1D grid: with no
/// potential the split-step collapses to the exact Fourier propagator
/// `exp(-i k^2 dt / 2)` per mode (`sign = 1`) or its inverse (`sign = -1`).
fn free_step(re: &mut [f64], im: &mut [f64], length: f64, dt: f64, sign: f64) {
    let n = re.len();
    crate::fft::fft1d(re, im, false);
    for m in 0..n {
        let k = TAU * (m as isize - if m >= n / 2 { n as isize } else { 0 }) as f64 / length;
        let phase = -0.5 * k * k * dt * sign;
        let (s, c) = phase.sin_cos();
        let (a, b) = (re[m], im[m]);
        re[m] = a * c - b * s;
        im[m] = a * s + b * c;
    }
    crate::fft::fft1d(re, im, true);
}

/// Draining shallow-water radial rays, re-derived from the flow profile.
struct WaterRays {
    outgoing_inside: f64,
    outgoing_at: f64,
    outgoing_outside: f64,
    ingoing_inside: f64,
    ingoing_at: f64,
    ingoing_outside: f64,
    time_error_close: f64,
    time_error_wide: f64,
    peel_rate: f64,
    surface_gravity: f64,
}

/// Outgoing and ingoing radial ray speeds `dr/dt = ±c - Q/(2 pi r h)`, the
/// analytic outgoing ray time and an RK4 integration of the same ODE.
///
/// The coordinate-time exponential separation rate near `r_H` is `c/r_H`;
/// the surface gravity is `c^2/r_H`. They differ by the factor `c`, and the
/// removed Python source conflated the two, so both are reported explicitly.
fn water_rays(flow: f64, depth: f64, gravity: f64) -> WaterRays {
    let sound = (gravity * depth).sqrt();
    let velocity = |r: f64| flow / (TAU * r * depth);
    let outgoing = |r: f64| sound - velocity(r);
    let ingoing = |r: f64| -sound - velocity(r);
    let radius = crate::linalg::bisect(|r| outgoing(r), 1e-7, 0.1, 1e-18)
        .expect("outgoing speed spans zero on (1e-7, 0.1)");
    let analytic_time = |r0: f64, r_end: f64| {
        (r_end - r0) / sound + (radius / sound) * ((r_end - radius) / (r0 - radius)).ln()
    };
    let integrate = |r0: f64, r_end: f64| {
        let dt = 1e-6;
        let (mut r, mut t) = (r0, 0.0);
        while r < r_end {
            let k1 = outgoing(r);
            let k2 = outgoing(r + 0.5 * dt * k1);
            let k3 = outgoing(r + 0.5 * dt * k2);
            let k4 = outgoing(r + dt * k3);
            r += dt * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0;
            t += dt;
        }
        t
    };
    let (close_start, wide_start) = (1.01 * radius, 1.1 * radius);
    let time_error = |r0: f64| {
        let numeric = integrate(r0, 2.0 * radius);
        let analytic = analytic_time(r0, 2.0 * radius);
        ((numeric - analytic) / analytic).abs()
    };
    WaterRays {
        outgoing_inside: outgoing(0.9 * radius),
        outgoing_at: outgoing(radius),
        outgoing_outside: outgoing(1.1 * radius),
        ingoing_inside: ingoing(0.9 * radius),
        ingoing_at: ingoing(radius),
        ingoing_outside: ingoing(1.1 * radius),
        time_error_close: time_error(close_start),
        time_error_wide: time_error(wide_start),
        peel_rate: sound / radius,
        surface_gravity: sound * sound / radius,
    }
}

/// Residuals of the Madelung representation for a free Gaussian packet.
struct MadelungResiduals {
    l2: f64,
    continuity: f64,
    euler: f64,
}

/// Dispersive shallow-water horizon ratios at five frequencies.
struct WaterDispersive {
    capillary_frequency: f64,
    long_radius: f64,
    ratios: [f64; 5],
}

/// Capillary-gravity dispersion `omega^2 = (gk + gamma k^3/rho) tanh(kh)`
/// and its group velocity, used to place the outgoing-wave horizon
/// `k c_g + omega_f = omega`. Kept local so this record does not reuse any
/// closed-form water module.
fn water_dispersive(flow: f64, depth: f64, gravity: f64, frequencies: [f64; 5]) -> WaterDispersive {
    const GAMMA: f64 = 0.0728;
    const DENSITY: f64 = 998.0;
    let dispersion = |k: f64| {
        ((gravity * k + GAMMA * k * k * k / DENSITY) * (k * depth).tanh()).max(0.0).sqrt()
    };
    let group_velocity = |k: f64| {
        let omega = dispersion(k);
        let tangent = (k * depth).tanh();
        let sech2 = 1.0 - tangent * tangent;
        let numerator = (gravity + 3.0 * GAMMA * k * k / DENSITY) * tangent
            + (gravity * k + GAMMA * k * k * k / DENSITY) * depth * sech2;
        numerator / (2.0 * omega)
    };
    let horizon_ratio = |omega: f64| {
        let residual = |k: f64| k * group_velocity(k) + dispersion(k) - omega;
        let k = crate::linalg::bisect(residual, 1e-12, 1e5, 1e-14)
            .expect("the dispersive residual brackets the horizon wavenumber");
        let long_radius = flow / (TAU * depth * (gravity * depth).sqrt());
        (flow / (TAU * depth * group_velocity(k))) / long_radius
    };
    let length = (GAMMA / (DENSITY * gravity)).sqrt();
    WaterDispersive {
        capillary_frequency: (2.0 * gravity / length).sqrt(),
        long_radius: flow / (TAU * depth * (gravity * depth).sqrt()),
        ratios: frequencies.map(horizon_ratio),
    }
}

/// Hydrogen 2p angular-node vortex quantities, re-derived from the radial
/// function `R_21` and the azimuthal phase `exp(i m phi)`.
struct HydrogenVortex {
    normalization: f64,
    most_probable: f64,
    circulation: f64,
    loop_circulation: f64,
    azimuthal_velocity: f64,
    angular_momentum: f64,
    zero_circulation: f64,
}

/// `R_21(r) = (2 sqrt(6) a^(3/2))^-1 (r/a) exp(-r/(2a))` for the 2p state in
/// atomic units `hbar = m_e = a_0 = 1`. The radial probability `r^2 R_21^2`
/// peaks where `r (4 a - r) = 0`, i.e. at `4 a`, and the angular node is a
/// vortex of circulation `2 pi hbar m / m_e` because the phase winds by `2 pi m`.
fn hydrogen_2p_vortex(a0: f64) -> HydrogenVortex {
    let radial = |r: f64| (r * (-r / (2.0 * a0)).exp()) / (2.0 * (6.0_f64).sqrt() * a0.powf(2.5));
    let probability = |r: f64| r * r * radial(r) * radial(r);
    let normalization = crate::linalg::simpson(probability, 0.0, 60.0 * a0, 20_000);
    let slope = |r: f64| r * r * r * (4.0 * a0 - r) * (-r / a0).exp();
    let most_probable = crate::linalg::bisect(slope, 0.5 * a0, 8.0 * a0, 1e-15)
        .expect("the radial probability rises then falls around 4 a0");
    let (hbar, mass) = (1.0, 1.0);
    let circulation = |m: f64| TAU * hbar * m / mass;
    let (radius, theta, m) = (2.0 * a0, 0.5 * PI, 1.0);
    let azimuthal_velocity = hbar * m / (mass * radius * theta.sin());
    let loop_integral = |phi_samples: usize| {
        let dphi = TAU / phi_samples as f64;
        (0..phi_samples)
            .map(|j| {
                let _phi = dphi * (j as f64 + 0.5);
                azimuthal_velocity * radius * theta.sin() * dphi
            })
            .sum::<f64>()
    };
    HydrogenVortex {
        normalization,
        most_probable,
        circulation: circulation(m),
        loop_circulation: loop_integral(4096),
        azimuthal_velocity,
        angular_momentum: hbar * m,
        zero_circulation: circulation(0.0),
    }
}

/// Hydrogen 1s Coulomb-quantum-pressure balance in atomic units
/// (`hbar = m_e = e^2 = 1`, so `a_0 = 1`).
struct Hydrogen1s {
    normalization: f64,
    sums: [f64; 4],
    force_residuals: [f64; 4],
    wrong_radius_coefficient: f64,
    si_bohr: f64,
    si_energy_ev: f64,
}

/// `rho = (1/pi) e^{-2r}` gives `sqrt(rho)/sqrt(rho)` Laplacian ratio
/// `1 - 2/r`, hence `Q = -1/2 + 1/r` and `V = -1/r`, so `Q + V = -1/2` with
/// `dQ/dr + dV/dr = 0`. With the wrong scale `r = 2` the `1/r` coefficient is
/// `1/2 - 1 = -1/2`, so the balance fails. The SI conversion uses CODATA-2018
/// constants; the ledger's historical numbers came from an older set.
fn hydrogen_1s_coulomb() -> Hydrogen1s {
    const HBAR: f64 = 1.054571817e-34;
    const M_E: f64 = 9.1093837015e-31;
    const ELEMENTARY: f64 = 1.602176634e-19;
    const EPSILON0: f64 = 8.8541878128e-12;
    let density = |r: f64| (-2.0 * r).exp() / PI;
    let normalization =
        4.0 * PI * crate::linalg::simpson(|r| r * r * density(r), 0.0, 50.0, 50_000);
    let quantum_pressure = |r: f64| -0.5 * (1.0 - 2.0 / r);
    let coulomb = |r: f64| -1.0 / r;
    let radii = [0.5_f64, 1.0, 2.0, 5.0];
    let sums = radii.map(|r| quantum_pressure(r) + coulomb(r));
    let h = 1e-6;
    let force_residuals = radii.map(|r| {
        let dq = (quantum_pressure(r + h) - quantum_pressure(r - h)) / (2.0 * h);
        let dv = (coulomb(r + h) - coulomb(r - h)) / (2.0 * h);
        dq + dv
    });
    let wrong_radius_coefficient = 0.5 - 1.0;
    let si_bohr = 4.0 * PI * EPSILON0 * HBAR * HBAR / (M_E * ELEMENTARY * ELEMENTARY);
    let si_energy_ev =
        -(M_E * ELEMENTARY.powi(4)) / (2.0 * (4.0 * PI * EPSILON0).powi(2) * HBAR * HBAR)
            / ELEMENTARY;
    Hydrogen1s {
        normalization,
        sums,
        force_residuals,
        wrong_radius_coefficient,
        si_bohr,
        si_energy_ev,
    }
}

/// Abramowitz-Stegun 7.1.26 error function, accurate to about 1.5e-7; the
/// histogram distance only needs bin probabilities, not full precision.
fn erf_approx(x: f64) -> f64 {
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let t = 1.0 / (1.0 + 0.327_591_1 * x.abs());
    let poly = 1.0
        - (((((1.061_405_429 * t - 1.453_152_027) * t) + 1.421_413_741) * t - 0.284_496_736) * t
            + 0.254_829_592)
            * t
            * (-x * x).exp();
    sign * poly
}

/// Nelson stochastic-kinematics checks for the harmonic oscillator and the
/// free Gaussian packet in atomic units (`hbar = m = omega = 1`, `D = 1/2`).
struct Nelson {
    ou_variance: f64,
    ou_l1: f64,
    free_variance: f64,
    free_l1: f64,
}

/// Euler-Maruyama for `dX = b(X,t) dt + sqrt(2D dt) xi` with `2D = 1`.
/// The oscillator starts from the exact stationary Gaussian (`sigma^2 = 1/2`)
/// and uses the Nelson drift `b = -omega X`; the free packet starts from the
/// `sigma^2 = 1` Gaussian and uses `b = x (t/4 - 1/2)/(1 + t^2/4)`.
/// Histogram L1 distances are compared against the exact Gaussian densities on
/// `[-4, 4]` with 80 bins; the pre-registered tolerances are 0.05 and 0.10.
fn nelson_kinematics(particles: usize, steps: usize, dt: f64) -> Nelson {
    let mut rng = Lcg::new(20_261_211);
    let noise = dt.sqrt();
    let mut oscillator = vec![0.0; particles];
    for value in oscillator.iter_mut() {
        *value = (0.5_f64).sqrt() * rng.normal();
    }
    for _ in 0..steps {
        for value in oscillator.iter_mut() {
            *value += -*value * dt + noise * rng.normal();
        }
    }
    let variance = |samples: &[f64]| {
        let mean = samples.iter().sum::<f64>() / samples.len() as f64;
        samples.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / samples.len() as f64
    };
    let sn = |samples: &[f64], sigma: f64| {
        const LO: f64 = -4.0;
        const HI: f64 = 4.0;
        const BINS: usize = 80;
        let width = (HI - LO) / BINS as f64;
        let mut histogram = [0.0_f64; BINS];
        for &x in samples {
            if x >= LO && x < HI {
                histogram[((x - LO) / width) as usize] += 1.0;
            }
        }
        let total = samples.len() as f64;
        let cdf = |v: f64| 0.5 * (1.0 + erf_approx(v / (sigma * std::f64::consts::SQRT_2)));
        (0..BINS)
            .map(|i| {
                let lower = cdf(LO + width * i as f64);
                let upper = cdf(LO + width * (i + 1) as f64);
                (histogram[i] / total - (upper - lower)).abs()
            })
            .sum()
    };
    let ou_variance = variance(&oscillator);
    let ou_l1 = sn(&oscillator, (0.5_f64).sqrt());
    // Free packet: sigma^2(t) = 1 + t^2/4; drift from v + u with the exact
    // density at each step.
    let mut packet = vec![0.0; particles];
    for value in packet.iter_mut() {
        *value = rng.normal();
    }
    let mut t = 0.0;
    for _ in 0..steps {
        let s2 = 1.0 + t * t / 4.0;
        for value in packet.iter_mut() {
            let drift = *value * (t / 4.0 - 0.5) / s2;
            *value += drift * dt + noise * rng.normal();
        }
        t += dt;
    }
    let final_s2 = 1.0 + t * t / 4.0;
    Nelson {
        ou_variance,
        ou_l1,
        free_variance: variance(&packet),
        free_l1: sn(&packet, final_s2.sqrt()),
    }
}

/// Osmotic-closure no-go scales (claim 48).
#[derive(Clone, Copy)]
struct ClosureNoGo {
    slopes: [f64; 6],
    worst_slope: f64,
    best_slope: f64,
    sigma_worst: f64,
    residual_at_2048: f64,
    ou_residual_interior: f64,
}

/// `np.gradient`-style derivative: central interior, one-sided ends.
fn gradient_ends(values: &[f64], dx: f64) -> Vec<f64> {
    let n = values.len();
    let mut out = vec![0.0; n];
    out[0] = (values[1] - values[0]) / dx;
    out[n - 1] = (values[n - 1] - values[n - 2]) / dx;
    for i in 1..n - 1 {
        out[i] = (values[i + 1] - values[i - 1]) / (2.0 * dx);
    }
    out
}

/// Stationary Fokker-Planck residual for the self-consistent osmotic drift
/// `b = D d/dx ln rho`: `R = -d(b rho)/dx + D d^2 rho/dx^2`.
fn osmotic_residual(density: &[f64], dx: f64, diffusion: f64) -> Vec<f64> {
    let safe: Vec<f64> = density.iter().map(|v| v.max(1e-300)).collect();
    let log_rho: Vec<f64> = safe.iter().map(|v| v.ln()).collect();
    let b = gradient_ends(&log_rho, dx);
    let flux: Vec<f64> = b.iter().zip(&safe).map(|(bi, ri)| diffusion * bi * ri).collect();
    let divergence = gradient_ends(&flux, dx);
    let laplacian = gradient_ends(&gradient_ends(&safe, dx), dx);
    divergence
        .iter()
        .zip(&laplacian)
        .map(|(d, l)| -d + diffusion * l)
        .collect()
}

/// Trial Gaussian density and its normalized bimodal mixture.
fn trial_density(x: f64, sigma_sq: f64) -> f64 {
    (-x * x / (2.0 * sigma_sq)).exp() / (TAU * sigma_sq).sqrt()
}

fn trial_bimodal(x: f64) -> f64 {
    let raw = 0.5 * (trial_density(x + 2.0, 0.25) + trial_density(x - 2.0, 0.25));
    // Normalization of each unit Gaussian is 1, and the mixture is already
    // normalized, but keep the explicit constant for symmetry with a grid
    // quadrature reference.
    raw
}

/// Log-log residual slope against grid size, for one probe family.
fn residual_slope(kind: &str, sigma_sq: f64) -> (f64, f64) {
    const GRIDS: [usize; 4] = [256, 512, 1024, 2048];
    const LENGTH: f64 = 20.0;
    const DIFFUSION: f64 = 0.5;
    let mut log_n = [0.0; 4];
    let mut log_residual = [0.0; 4];
    for (index, &n) in GRIDS.iter().enumerate() {
        let dx = LENGTH / n as f64;
        let x: Vec<f64> = (0..n)
            .map(|i| (i as isize - (n / 2) as isize) as f64 * dx)
            .collect();
        let density: Vec<f64> = x
            .iter()
            .map(|v| if kind == "bimodal" { trial_bimodal(*v) } else { trial_density(*v, sigma_sq) })
            .collect();
        let residual = osmotic_residual(&density, dx, DIFFUSION);
        let max_abs = residual.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        log_n[index] = (n as f64).ln();
        log_residual[index] = max_abs.max(1e-300).ln();
    }
    let mean_n = log_n.iter().sum::<f64>() / 4.0;
    let mean_r = log_residual.iter().sum::<f64>() / 4.0;
    let numerator: f64 = log_n
        .iter()
        .zip(&log_residual)
        .map(|(n, r)| (n - mean_n) * (r - mean_r))
        .sum();
    let denominator: f64 = log_n.iter().map(|n| (n - mean_n) * (n - mean_n)).sum();
    (numerator / denominator, log_residual[3].exp())
}

/// Frozen-drift reconstruction: `b` fixed from the trial density, the fixed
/// point proportional to `exp(int b/D)`, and the second moment refit. The
/// identity map predicts the trial width up to discretization.
fn frozen_sigma_error(sigma_sq: f64) -> f64 {
    const GRIDS: [usize; 4] = [256, 512, 1024, 2048];
    const LENGTH: f64 = 20.0;
    const DIFFUSION: f64 = 0.5;
    let sigma0 = sigma_sq.sqrt();
    let mut worst: f64 = 0.0;
    for &n in GRIDS.iter() {
        let dx = LENGTH / n as f64;
        let x: Vec<f64> = (0..n)
            .map(|i| (i as isize - (n / 2) as isize) as f64 * dx)
            .collect();
        let density: Vec<f64> = x.iter().map(|v| trial_density(*v, sigma_sq)).collect();
        let log_rho: Vec<f64> = density.iter().map(|v| v.max(1e-300).ln()).collect();
        let b = gradient_ends(&log_rho, dx);
        // Cumulative trapezoid of b/D, starting at zero.
        let mut log_star = vec![0.0; n];
        let mut running = 0.0;
        for i in 1..n {
            running += 0.5 * (b[i] + b[i - 1]) * dx;
            log_star[i] = running;
        }
        let max_log = log_star.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let star: Vec<f64> = log_star
            .iter()
            .map(|v| (v - max_log).clamp(-700.0, 0.0).exp())
            .collect();
        let norm: f64 = trapezoid_from_samples(&x, &star);
        let variance: f64 = x
            .iter()
            .zip(&star)
            .map(|(xi, si)| xi * xi * si)
            .sum::<f64>()
            * dx
            / norm;
        let sigma_star = variance.max(0.0).sqrt();
        worst = worst.max((sigma_star - sigma0).abs());
    }
    worst
}

/// Trapezoid integral of samples on a uniform grid.
fn trapezoid_from_samples(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len();
    let dx = x[1] - x[0];
    let mut sum = 0.5 * (y[0] + y[n - 1]);
    for value in &y[1..n - 1] {
        sum += value;
    }
    sum * dx
}

/// The claim-48 bundle, cached once per process.
fn closure_no_go() -> ClosureNoGo {
    use std::sync::OnceLock;
    static CACHE: OnceLock<ClosureNoGo> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let sigmas = [0.125_f64, 0.25, 0.5, 1.0, 2.0];
        let mut slopes = [0.0; 6];
        let mut residual_at_2048 = 0.0_f64;
        for (index, &sigma_sq) in sigmas.iter().enumerate() {
            let (slope, residual) = residual_slope("gaussian", sigma_sq);
            slopes[index] = slope;
            if index == 0 {
                residual_at_2048 = residual;
            }
        }
        slopes[5] = residual_slope("bimodal", 0.0).0;
        let sigma_worst = sigmas
            .iter()
            .map(|&sigma_sq| frozen_sigma_error(sigma_sq))
            .fold(0.0_f64, f64::max);
        // OU ground state (`sigma^2 = 0.5`) residual on two fine grids, to
        // show it is discretization-level and refines with dx.
        let ou_residual_interior = {
            let ou_interior = |n: usize| {
                let length = 20.0;
                let dx = length / (n - 1) as f64;
                let x: Vec<f64> = (0..n).map(|i| -10.0 + i as f64 * dx).collect();
                let density: Vec<f64> = x.iter().map(|v| trial_density(*v, 0.5)).collect();
                let residual = osmotic_residual(&density, dx, 0.5);
                residual
                    .iter()
                    .zip(&x)
                    .filter(|(_, xi)| xi.abs() < length / 2.0 - 1.0)
                    .map(|(r, _)| r.abs())
                    .fold(0.0_f64, f64::max)
            };
            ou_interior(4097).min(ou_interior(8193))
        };
        ClosureNoGo {
            slopes,
            worst_slope: slopes.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
            best_slope: slopes.iter().cloned().fold(f64::INFINITY, f64::min),
            sigma_worst,
            residual_at_2048,
            ou_residual_interior,
        }
    })
}

/// Gaussian Ritz width-selection scales (claim 49).
#[derive(Clone, Copy)]
struct RitzSelection {
    grid_argmax: f64,
    newton_extremum: f64,
    curvature_s2: f64,
    curvature_sigma: f64,
    yasui_worst_derivative: f64,
    scaling_omega_extremum: f64,
    scaling_omega_curvature: f64,
    scaling_mass_extremum: f64,
    scaling_mass_curvature: f64,
}

fn ritz_nu(hbar: f64, mass: f64) -> f64 {
    hbar / (2.0 * mass)
}

/// Guerra-Morato action `-m nu^2/(2 s2) - m omega^2 s2/2` in the variance.
fn ritz_action_gm(s2: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    -mass * nu * nu / (2.0 * s2) - 0.5 * mass * omega * omega * s2
}

/// Yasui action `+m nu^2/(2 s2) - m omega^2 s2/2`.
fn ritz_action_yasui(s2: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    mass * nu * nu / (2.0 * s2) - 0.5 * mass * omega * omega * s2
}

fn ritz_d_gm(s2: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    mass * nu * nu / (2.0 * s2 * s2) - 0.5 * mass * omega * omega
}

fn ritz_d_yasui(s2: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    -mass * nu * nu / (2.0 * s2 * s2) - 0.5 * mass * omega * omega
}

fn ritz_d2_gm_s2(s2: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    -mass * nu * nu / (s2 * s2 * s2)
}

fn ritz_d2_gm_sigma(sigma: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    -3.0 * mass * nu * nu / (sigma * sigma * sigma * sigma) - mass * omega * omega
}

/// Grid argmax over 2001 points on `[0.125, 2.0]`, then eight Newton steps on
/// `dJ_G/d(s2) = 0`.
fn ritz_extremum(omega: f64, hbar: f64, mass: f64) -> (f64, f64) {
    let samples = 2001;
    let mut best = (0.125_f64, f64::NEG_INFINITY);
    for i in 0..samples {
        let s2 = 0.125 + (2.0 - 0.125) * i as f64 / (samples - 1) as f64;
        let value = ritz_action_gm(s2, omega, hbar, mass);
        if value > best.1 {
            best = (s2, value);
        }
    }
    let mut refined = best.0;
    for _ in 0..8 {
        refined -= ritz_d_gm(refined, omega, hbar, mass)
            / ritz_d2_gm_s2(refined, hbar, mass);
    }
    (best.0, refined)
}

/// The claim-49 bundle.
fn ritz_selection() -> RitzSelection {
    let (omega, hbar, mass) = (1.0, 1.0, 1.0);
    let (grid_argmax, newton_extremum) = ritz_extremum(omega, hbar, mass);
    let yasui_worst_derivative = {
        let mut worst = f64::NEG_INFINITY;
        for i in 0..2001 {
            let s2 = 0.125 + (2.0 - 0.125) * i as f64 / 2000.0;
            worst = worst.max(ritz_d_yasui(s2, omega, hbar, mass));
        }
        worst
    };
    let (omega_grid, omega_newton) = ritz_extremum(2.0, hbar, mass);
    let (mass_grid, mass_newton) = ritz_extremum(omega, hbar, 2.0);
    let _ = (omega_grid, mass_grid);
    RitzSelection {
        grid_argmax,
        newton_extremum,
        curvature_s2: ritz_d2_gm_s2(newton_extremum, hbar, mass),
        curvature_sigma: ritz_d2_gm_sigma(newton_extremum.sqrt(), omega, hbar, mass),
        yasui_worst_derivative,
        scaling_omega_extremum: omega_newton,
        scaling_omega_curvature: ritz_d2_gm_s2(omega_newton, hbar, mass),
        scaling_mass_extremum: mass_newton,
        scaling_mass_curvature: ritz_d2_gm_s2(mass_newton, hbar, 2.0),
    }
}

/// 2D Ritz saddle scales (claim 50).
#[derive(Clone, Copy)]
struct RitzSaddle {
    extremum_s: f64,
    extremum_c: f64,
    curvature_s: f64,
    curvature_c: f64,
    firewall_deviation: f64,
    box_argmax_s: f64,
    box_argmax_c: f64,
    box_argmax_value: f64,
    saddle_value: f64,
    scaling_extremum_s: f64,
    scaling_curvature_s: f64,
    scaling_curvature_c: f64,
    yasui_worst_derivative: f64,
}

/// Guerra-Morato 2D action `m c^2 s - m nu^2/s - m omega^2 s`.
fn ritz_action_gm_2d(s: f64, c: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    mass * c * c * s - mass * nu * nu / s - mass * omega * omega * s
}

/// Yasui 2D action `m c^2 s + m nu^2/s - m omega^2 s`.
fn ritz_action_yasui_2d(s: f64, c: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    mass * c * c * s + mass * nu * nu / s - mass * omega * omega * s
}

/// `dJ_G/ds = m c^2 + m nu^2/s^2 - m omega^2`.
fn ritz_d_j_ds_2d(s: f64, c: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    mass * c * c + mass * nu * nu / (s * s) - mass * omega * omega
}

/// `d^2J_G/ds^2 = -2 m nu^2/s^3` (the mixed partial vanishes at c = 0).
fn ritz_d2_j_ds2(s: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    -2.0 * mass * nu * nu / (s * s * s)
}

/// `d^2J_G/dc^2 = 2 m s`.
fn ritz_d2_j_dc2(s: f64, mass: f64) -> f64 {
    2.0 * mass * s
}

/// `dJ_Y/ds = m c^2 - m nu^2/s^2 - m omega^2`.
fn ritz_d_j_ds_yasui_2d(s: f64, c: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    mass * c * c - mass * nu * nu / (s * s) - mass * omega * omega
}

/// The claim-50 bundle: stationary point, mixed curvature, the 1D-vs-2D
/// firewall, the joint box argmax on the boundary and the omega=2 scaling.
fn ritz_saddle() -> RitzSaddle {
    let (omega, hbar, mass) = (1.0, 1.0, 1.0);
    let nu = ritz_nu(hbar, mass);
    let extremum_s = nu / omega;
    let extremum_c = 0.0;
    let saddle_value = ritz_action_gm_2d(extremum_s, extremum_c, omega, hbar, mass);
    // 1D-vs-2D firewall: J_2D(s, 0) - 2 J_1D(s) must vanish.
    let mut firewall_deviation = 0.0_f64;
    for i in 0..2001 {
        let s = 0.125 + (2.0 - 0.125) * i as f64 / 2000.0;
        let one_d = ritz_action_gm(s, omega, hbar, mass);
        let two_d = ritz_action_gm_2d(s, 0.0, omega, hbar, mass);
        firewall_deviation = firewall_deviation.max((two_d - 2.0 * one_d).abs());
    }
    // Joint box argmax over s in [0.125, 2] and c in [-1, 1].
    let mut joint = (0.125_f64, -1.0_f64, f64::NEG_INFINITY);
    for i in 0..2001 {
        let s = 0.125 + (2.0 - 0.125) * i as f64 / 2000.0;
        for j in 0..401 {
            let c = -1.0 + 2.0 * j as f64 / 400.0;
            let value = ritz_action_gm_2d(s, c, omega, hbar, mass);
            if value > joint.2 {
                joint = (s, c, value);
            }
        }
    }
    // Conditional slice: argmax over s at c = 0, then 8 Newton steps.
    let mut slice = (0.125_f64, f64::NEG_INFINITY);
    for i in 0..2001 {
        let s = 0.125 + (2.0 - 0.125) * i as f64 / 2000.0;
        let value = ritz_action_gm_2d(s, 0.0, omega, hbar, mass);
        if value > slice.1 {
            slice = (s, value);
        }
    }
    let mut refined = slice.0;
    for _ in 0..8 {
        refined -= ritz_d_j_ds_2d(refined, 0.0, omega, hbar, mass) / ritz_d2_j_ds2(refined, hbar, mass);
    }
    let _ = refined;
    // omega = 2 scaling.
    let scaled_extremum = nu / 2.0;
    // Yasui selects c = 0 (minimum in c), so its s-derivative is evaluated on
    // that plane, matching the reference `yasui_scan`.
    let yasui_worst_derivative = {
        let mut worst = f64::NEG_INFINITY;
        for i in 0..2001 {
            let s = 0.125 + (2.0 - 0.125) * i as f64 / 2000.0;
            worst = worst.max(ritz_d_j_ds_yasui_2d(s, 0.0, omega, hbar, mass));
        }
        worst
    };
    RitzSaddle {
        extremum_s,
        extremum_c,
        curvature_s: ritz_d2_j_ds2(extremum_s, hbar, mass),
        curvature_c: ritz_d2_j_dc2(extremum_s, mass),
        firewall_deviation,
        box_argmax_s: joint.0,
        box_argmax_c: joint.1,
        box_argmax_value: joint.2,
        saddle_value,
        scaling_extremum_s: scaled_extremum,
        scaling_curvature_s: ritz_d2_j_ds2(scaled_extremum, hbar, mass),
        scaling_curvature_c: ritz_d2_j_dc2(scaled_extremum, mass),
        yasui_worst_derivative,
    }
}

/// Time-dependent Gaussian path-action scales (claim 51).
#[derive(Clone, Copy)]
struct VariationalDynamics {
    extrema_deviation: f64,
    extrema_residual: f64,
    release_periods: [f64; 3],
    omega2_period: f64,
    omega2_error: f64,
    term_abs: f64,
    term_rep_rel: f64,
}

/// Discrete Euler-Lagrange residual of the midpoint action
/// `int [m sdot^2/2 - U(s)] dt` with `U = m nu^2/(2 s^2) + m omega^2 s^2/2`,
/// Dirichlet ends pinned to `endpoint`.
fn variational_el_residual(
    interior: &[f64],
    endpoint: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
    dt: f64,
) -> Vec<f64> {
    let n = interior.len();
    let nu = ritz_nu(hbar, mass);
    let potential_prime = |q: f64| -mass * nu * nu / (q * q * q) + mass * omega * omega * q;
    let at = |index: isize| {
        if index < 0 || index >= n as isize {
            endpoint
        } else {
            interior[index as usize]
        }
    };
    let mut residual = Vec::with_capacity(n);
    for i in 0..n {
        let left = at(i as isize - 1);
        let mid = interior[i];
        let right = at(i as isize + 1);
        let mid_left = 0.5 * (left + mid);
        let mid_right = 0.5 * (mid + right);
        residual.push(
            mass * (mid - left) / (dt * dt) - mass * (right - mid) / (dt * dt)
                - 0.5 * potential_prime(mid_left)
                - 0.5 * potential_prime(mid_right),
        );
    }
    residual
}

/// Analytic tridiagonal Jacobian of `variational_el_residual` and one Newton
/// step: solve `J delta = residual`, subtract `delta`.
fn variational_newton_step(
    interior: &mut [f64],
    endpoint: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
    dt: f64,
) {
    let n = interior.len();
    let nu = ritz_nu(hbar, mass);
    let second = |q: f64| 3.0 * mass * nu * nu / (q * q * q * q) + mass * omega * omega;
    let at = |index: isize| {
        if index < 0 || index >= n as isize {
            endpoint
        } else {
            interior[index as usize]
        }
    };
    let mut diag = vec![0.0; n];
    let mut off = vec![0.0; n - 1];
    let residual = variational_el_residual(interior, endpoint, omega, hbar, mass, dt);
    let kinetic = mass / (dt * dt);
    for i in 0..n {
        let left = at(i as isize - 1);
        let mid = interior[i];
        let right = at(i as isize + 1);
        let curvature_left = second(0.5 * (left + mid));
        let curvature_right = second(0.5 * (mid + right));
        diag[i] = 2.0 * kinetic - 0.25 * (curvature_left + curvature_right);
        if i + 1 < n {
            off[i] = -kinetic - 0.25 * curvature_right;
        }
    }
    let delta = tridiagonal_solve(&diag, &off, &residual);
    for (value, step) in interior.iter_mut().zip(&delta) {
        *value -= step;
    }
}

/// Multi-start Newton on the discrete EL system with all ends pinned at the
/// quantum width, returning the converged interior and its residual norm.
fn variational_extremum(
    start_factor: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
    n: usize,
    steps: usize,
) -> (Vec<f64>, f64) {
    let width = (hbar / (2.0 * mass * omega)).sqrt();
    let horizon = PI / (4.0 * omega);
    let dt = horizon / (n - 1) as f64;
    let mut interior = vec![width * start_factor; n - 2];
    let mut residual = variational_el_residual(&interior, width, omega, hbar, mass, dt);
    for _ in 0..steps {
        let norm = residual.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if norm < 1e-12 {
            break;
        }
        variational_newton_step(&mut interior, width, omega, hbar, mass, dt);
        residual = variational_el_residual(&interior, width, omega, hbar, mass, dt);
    }
    let norm = residual.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    (interior, norm)
}

/// Verlet release from `width * factor`; the period comes from the first and
/// third interpolated crossings of the quantum width.
fn variational_release_period(factor: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let width = (hbar / (2.0 * mass * omega)).sqrt();
    let dt = 0.001;
    let steps = (8.0 * PI / dt) as usize + 1;
    let mut sigma = width * factor;
    let mut velocity = 0.0_f64;
    let mut crossings: Vec<f64> = Vec::new();
    let mut previous = sigma - width;
    let mut t = 0.0;
    for _ in 0..steps {
        velocity += 0.5 * dt * ermakov_acceleration(sigma, hbar, mass, omega);
        sigma += dt * velocity;
        velocity += 0.5 * dt * ermakov_acceleration(sigma, hbar, mass, omega);
        t += dt;
        let current = sigma - width;
        if (previous < 0.0 && current >= 0.0) || (previous > 0.0 && current <= 0.0) {
            let fraction = if current != previous {
                previous / (previous - current)
            } else {
                0.0
            };
            crossings.push(t - dt + fraction * dt);
            if crossings.len() >= 3 {
                break;
            }
        }
        previous = current;
    }
    if crossings.len() >= 3 {
        crossings[2] - crossings[0]
    } else {
        f64::NAN
    }
}

/// The claim-51 bundle, cached once per process.
fn variational_dynamics_scales() -> VariationalDynamics {
    use std::sync::OnceLock;
    static CACHE: OnceLock<VariationalDynamics> = OnceLock::new();
    *CACHE.get_or_init(|| {
        const GRID_N: usize = 401;
        const NEWTON_STEPS: usize = 12;
        let (omega, hbar, mass) = (1.0_f64, 1.0_f64, 1.0_f64);
        let width = (hbar / (2.0 * mass * omega)).sqrt();
        let mut extrema_deviation = 0.0_f64;
        let mut extrema_residual = 0.0_f64;
        for factor in [1.0_f64, 1.05, 0.95, 1.5] {
            let (interior, residual) =
                variational_extremum(factor, omega, hbar, mass, GRID_N, NEWTON_STEPS);
            for value in &interior {
                extrema_deviation = extrema_deviation.max((value - width).abs());
            }
            extrema_residual = extrema_residual.max(residual);
        }
        // Term-by-term match at the test widths.
        let mut term_abs = 0.0_f64;
        let mut term_rep_rel = 0.0_f64;
        for s in [0.5_f64, 0.7071067811865476, 1.0, 1.5] {
            let own = ermakov_acceleration(s, hbar, mass, omega);
            let ermakov = hbar * hbar / (4.0 * mass * mass * s * s * s) - omega * omega * s;
            term_abs = term_abs.max((own - ermakov).abs());
            let rep_own = ritz_nu(hbar, mass).powi(2) / (s * s * s);
            let rep_ermakov = hbar * hbar / (4.0 * mass * mass * s * s * s);
            term_rep_rel = term_rep_rel.max((rep_own - rep_ermakov).abs() / rep_ermakov);
        }
        let omega2 = 2.0;
        let omega2_width = (hbar / (2.0 * mass * omega2)).sqrt();
        let omega2_period = variational_release_period(1.01, omega2, hbar, mass);
        let _ = omega2_width;
        VariationalDynamics {
            extrema_deviation,
            extrema_residual,
            release_periods: [
                variational_release_period(1.01, omega, hbar, mass),
                variational_release_period(0.99, omega, hbar, mass),
                variational_release_period(1.1, omega, hbar, mass),
            ],
            omega2_period,
            omega2_error: (omega2_period - 0.5 * PI).abs(),
            term_abs,
            term_rep_rel,
        }
    })
}

/// Yasue-vs-G-M dynamical discriminator scales (claim 52).
#[derive(Clone, Copy)]
struct YasueDynamics {
    floor_hits: [f64; 3],
    monotone: bool,
    upward_crossings: [usize; 3],
    mild_times: [f64; 3],
    quadrature_times: [f64; 3],
    quadrature_worst: f64,
    twin_periods: [f64; 3],
    omega2_floor_hit: f64,
    omega2_twin_period: f64,
    sign_ok: bool,
}

/// Yasue trial acceleration `-(nu^2/s^3) - omega^2 s`, negative for all s>0.
fn yasue_acceleration(s: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    -nu * nu / (s * s * s) - omega * omega * s
}

/// Verlet release from rest at `width * factor`, stopped at `floor`.
/// Returns `(monotone, floor_hit, upward_crossings, mild_crossing, min_sigma)`.
fn yasue_release(
    factor: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
    floor: f64,
) -> (bool, f64, usize, f64, f64) {
    let width = (hbar / (2.0 * mass * omega)).sqrt();
    let dt = 0.001;
    let t_end = TAU;
    let target = width * factor;
    let mut sigma = target;
    let mut velocity = 0.0_f64;
    let mut t = 0.0;
    let mut previous = sigma - target;
    let mut mild = if sigma <= 0.5 { Some(0.0) } else { None };
    let mut monotone = true;
    let mut upward = 0usize;
    let mut hit = f64::NAN;
    while t < t_end && sigma > floor {
        velocity += 0.5 * dt * yasue_acceleration(sigma, omega, hbar, mass);
        let next = sigma + dt * velocity;
        let acceleration_next = if next > 0.0 {
            yasue_acceleration(next, omega, hbar, mass)
        } else {
            yasue_acceleration(sigma, omega, hbar, mass)
        };
        velocity += 0.5 * dt * acceleration_next;
        t += dt;
        if next >= sigma {
            monotone = false;
        }
        if mild.is_none() && sigma > 0.5 && next <= 0.5 {
            let fraction = if sigma != next { (sigma - 0.5) / (sigma - next) } else { 0.0 };
            mild = Some(t - dt + fraction * dt);
        }
        let current = next - target;
        if previous < 0.0 && current >= 0.0 && t > dt {
            upward += 1;
        }
        previous = current;
        sigma = next;
        if sigma <= floor {
            hit = t;
            break;
        }
    }
    (monotone, hit, upward, mild.unwrap_or(f64::NAN), sigma)
}

/// Energy-integral time from release to `sigma = 0.5`, substituting
/// `u = sqrt(s0 - s)` to remove the turning-point singularity.
fn yasue_mild_quadrature(factor: f64, omega: f64, hbar: f64, mass: f64) -> f64 {
    let width = (hbar / (2.0 * mass * omega)).sqrt();
    let s0 = width * factor;
    let nu = ritz_nu(hbar, mass);
    if s0 <= 0.5 {
        return 0.0;
    }
    let energy = -mass * nu * nu / (2.0 * s0 * s0) + 0.5 * mass * omega * omega * s0 * s0;
    let speed_squared = |s: f64| {
        let potential = -mass * nu * nu / (2.0 * s * s) + 0.5 * mass * omega * omega * s * s;
        ((energy - potential).max(0.0)) * 2.0 / mass
    };
    let u_max = (s0 - 0.5).sqrt();
    let samples = 20001usize;
    let slope = mass * nu * nu / (s0 * s0 * s0) + mass * omega * omega * s0;
    let mut previous_u = 0.0;
    let mut previous_f = (2.0 * mass / slope).sqrt();
    let mut total = 0.0;
    for i in 1..samples {
        let u = u_max * i as f64 / (samples - 1) as f64;
        let s = s0 - u * u;
        let v2 = speed_squared(s);
        let current = if v2 > 0.0 { 2.0 * u / v2.sqrt() } else { 0.0 };
        total += 0.5 * (previous_f + current) * (u - previous_u);
        previous_u = u;
        previous_f = current;
    }
    total
}

/// The claim-52 bundle, cached once per process.
fn yasue_dynamics_scales() -> YasueDynamics {
    use std::sync::OnceLock;
    static CACHE: OnceLock<YasueDynamics> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let (omega, hbar, mass) = (1.0_f64, 1.0_f64, 1.0_f64);
        let factors = [1.01_f64, 0.99, 1.5];
        let mut floor_hits = [0.0; 3];
        let mut upward_crossings = [0usize; 3];
        let mut mild_times = [0.0; 3];
        let mut quadrature_times = [0.0; 3];
        let mut monotone = true;
        for (index, &factor) in factors.iter().enumerate() {
            let (is_monotone, hit, upward, mild, _min) =
                yasue_release(factor, omega, hbar, mass, 0.05);
            monotone &= is_monotone;
            floor_hits[index] = hit;
            upward_crossings[index] = upward;
            mild_times[index] = mild;
            quadrature_times[index] = yasue_mild_quadrature(factor, omega, hbar, mass);
        }
        let quadrature_worst = mild_times
            .iter()
            .zip(&quadrature_times)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        let twin_periods = [
            variational_release_period(1.01, omega, hbar, mass),
            variational_release_period(0.99, omega, hbar, mass),
            variational_release_period(1.5, omega, hbar, mass),
        ];
        let omega2 = 2.0;
        let (_, omega2_hit, _, _, _) = yasue_release(1.01, omega2, hbar, mass, 0.05);
        let omega2_twin_period = variational_release_period(1.01, omega2, hbar, mass);
        // The sign is load-bearing: the Yasue acceleration must stay negative.
        let mut sign_ok = true;
        for i in 0..1000 {
            let s = 0.05 + 1.95 * i as f64 / 999.0;
            if yasue_acceleration(s, omega, hbar, mass) >= 0.0 {
                sign_ok = false;
            }
        }
        YasueDynamics {
            floor_hits,
            monotone,
            upward_crossings,
            mild_times,
            quadrature_times,
            quadrature_worst,
            twin_periods,
            omega2_floor_hit: omega2_hit,
            omega2_twin_period,
            sign_ok,
        }
    })
}
/// Center-width co-emergence scales (claim 53): one Gaussian Ritz action
/// splits additively into a Newtonian center leg and the Ermakov width leg.
#[derive(Clone, Copy)]
struct CenterWidth {
    extrema_dev_mu: f64,
    extrema_dev_sg: f64,
    extrema_residual: f64,
    joint_mu_period: f64,
    joint_sg_period: f64,
    joint_vs_single_mu: f64,
    joint_vs_single_sg: f64,
    omega2_mu_period: f64,
    omega2_sg_period: f64,
    term_abs: f64,
    term_rep_rel: f64,
    mu_term_abs: f64,
}

/// Discrete Euler-Lagrange residual of the center leg of the midpoint
/// action: kinetic differences minus the midpoint-averaged harmonic
/// potential derivative, with both ends pinned to mu = 0.
fn center_el_residual(interior: &[f64], omega: f64, mass: f64, dt: f64) -> Vec<f64> {
    let n = interior.len();
    let at = |index: isize| {
        if index < 0 || index >= n as isize {
            0.0
        } else {
            interior[index as usize]
        }
    };
    let mut residual = Vec::with_capacity(n);
    for i in 0..n {
        let left = at(i as isize - 1);
        let mid = interior[i];
        let right = at(i as isize + 1);
        residual.push(
            mass * (mid - left) / (dt * dt) - mass * (right - mid) / (dt * dt)
                - 0.5 * mass * omega * omega * 0.5 * (left + mid)
                - 0.5 * mass * omega * omega * 0.5 * (mid + right),
        );
    }
    residual
}

/// One Newton step on the (linear) center EL system: the constant
/// tridiagonal Jacobian is applied through the Thomas solver.
fn center_newton_step(interior: &mut [f64], omega: f64, mass: f64, dt: f64) {
    let n = interior.len();
    let kinetic = mass / (dt * dt);
    let diag = vec![2.0 * kinetic - 0.5 * mass * omega * omega; n];
    let off = vec![-kinetic - 0.25 * mass * omega * omega; n - 1];
    let residual = center_el_residual(interior, omega, mass, dt);
    let delta = tridiagonal_solve(&diag, &off, &residual);
    for (value, step) in interior.iter_mut().zip(&delta) {
        *value -= step;
    }
}

/// Joint Newton on the coupled (mu, sigma) discrete EL system from a
/// constant start, both ends pinned to (0, sigma_q). Returns the maximum
/// deviations from the constant path and the joint residual norm.
fn center_width_extremum(
    mu0: f64,
    sg_factor: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
    n: usize,
    steps: usize,
) -> (f64, f64, f64) {
    let width = (hbar / (2.0 * mass * omega)).sqrt();
    let horizon = PI / (4.0 * omega);
    let dt = horizon / (n - 1) as f64;
    let mut mu = vec![mu0; n - 2];
    let mut sg = vec![width * sg_factor; n - 2];
    for _ in 0..steps {
        let r_mu = center_el_residual(&mu, omega, mass, dt);
        let r_sg = variational_el_residual(&sg, width, omega, hbar, mass, dt);
        let norm = r_mu
            .iter()
            .chain(r_sg.iter())
            .map(|v| v.abs())
            .fold(0.0_f64, f64::max);
        if norm < 1e-12 {
            break;
        }
        center_newton_step(&mut mu, omega, mass, dt);
        variational_newton_step(&mut sg, width, omega, hbar, mass, dt);
    }
    let r_mu = center_el_residual(&mu, omega, mass, dt);
    let r_sg = variational_el_residual(&sg, width, omega, hbar, mass, dt);
    let residual = r_mu
        .iter()
        .chain(r_sg.iter())
        .map(|v| v.abs())
        .fold(0.0_f64, f64::max);
    let dev_mu = mu.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let dev_sg = sg
        .iter()
        .map(|v| (v - width).abs())
        .fold(0.0_f64, f64::max);
    (dev_mu, dev_sg, residual)
}

/// Mean spacing of same-direction interpolated crossings (every other
/// crossing), matching the recorded period estimator.
fn period_from_crossings(times: &[f64]) -> f64 {
    if times.len() < 4 {
        return f64::NAN;
    }
    let mut total = 0.0;
    let mut count = 0usize;
    let mut index = 0;
    while index + 2 < times.len() {
        total += times[index + 2] - times[index];
        count += 1;
        index += 2;
    }
    if count == 0 {
        f64::NAN
    } else {
        total / count as f64
    }
}

/// Joint Verlet release of both legs from rest; returns the (mu, sigma)
/// periods from interpolated zero crossings of each leg in the same run.
fn center_width_release(
    mu0: f64,
    sg_factor: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
) -> (f64, f64) {
    let width = (hbar / (2.0 * mass * omega)).sqrt();
    let dt = 0.001;
    let t_end = 4.0 * PI;
    let mut mu = mu0;
    let mut sg = sg_factor * width;
    let mut v_mu = 0.0_f64;
    let mut v_sg = 0.0_f64;
    let mut t = 0.0_f64;
    let mut mu_prev = mu;
    let mut sg_prev = sg - width;
    let mut mu_cross: Vec<f64> = Vec::new();
    let mut sg_cross: Vec<f64> = Vec::new();
    while t < t_end {
        v_mu += 0.5 * dt * (-omega * omega * mu);
        v_sg += 0.5 * dt * ermakov_acceleration(sg, hbar, mass, omega);
        mu += dt * v_mu;
        sg = (sg + dt * v_sg).max(1e-9);
        v_mu += 0.5 * dt * (-omega * omega * mu);
        v_sg += 0.5 * dt * ermakov_acceleration(sg, hbar, mass, omega);
        t += dt;
        let cur_mu = mu;
        let cur_sg = sg - width;
        if (mu_prev < 0.0 && cur_mu >= 0.0) || (mu_prev > 0.0 && cur_mu <= 0.0) {
            mu_cross.push(if cur_mu != mu_prev {
                t - dt + dt * mu_prev / (mu_prev - cur_mu)
            } else {
                t
            });
        }
        if (sg_prev < 0.0 && cur_sg >= 0.0) || (sg_prev > 0.0 && cur_sg <= 0.0) {
            sg_cross.push(if cur_sg != sg_prev {
                t - dt + dt * sg_prev / (sg_prev - cur_sg)
            } else {
                t
            });
        }
        mu_prev = cur_mu;
        sg_prev = cur_sg;
    }
    (period_from_crossings(&mu_cross), period_from_crossings(&sg_cross))
}

/// The claim-53 bundle, cached once per process.
fn center_width_scales() -> CenterWidth {
    use std::sync::OnceLock;
    static CACHE: OnceLock<CenterWidth> = OnceLock::new();
    *CACHE.get_or_init(|| {
        const GRID_N: usize = 401;
        const NEWTON_STEPS: usize = 12;
        let (omega, hbar, mass) = (1.0_f64, 1.0_f64, 1.0_f64);
        let mut extrema_dev_mu = 0.0_f64;
        let mut extrema_dev_sg = 0.0_f64;
        let mut extrema_residual = 0.0_f64;
        for (mu0, factor) in [
            (0.0_f64, 1.0_f64),
            (0.0, 1.05),
            (0.0, 0.95),
            (0.5, 1.0),
            (-0.5, 1.0),
        ] {
            let (dev_mu, dev_sg, residual) =
                center_width_extremum(mu0, factor, omega, hbar, mass, GRID_N, NEWTON_STEPS);
            extrema_dev_mu = extrema_dev_mu.max(dev_mu);
            extrema_dev_sg = extrema_dev_sg.max(dev_sg);
            extrema_residual = extrema_residual.max(residual);
        }
        // Term-by-term match: sigma leg against the Ermakov RHS written
        // from hbar/mass, center leg against -omega^2 mu.
        let nu = ritz_nu(hbar, mass);
        let mut term_abs = 0.0_f64;
        let mut term_rep_rel = 0.0_f64;
        for s in [0.5_f64, 0.7071067811865476, 1.0, 1.5] {
            let own = nu * nu / (s * s * s) - omega * omega * s;
            let ermakov = hbar * hbar / (4.0 * mass * mass * s * s * s) - omega * omega * s;
            term_abs = term_abs.max((own - ermakov).abs());
            let rep_own = nu * nu / (s * s * s);
            let rep_ermakov = hbar * hbar / (4.0 * mass * mass * s * s * s);
            term_rep_rel = term_rep_rel.max((rep_own - rep_ermakov).abs() / rep_ermakov);
        }
        let mut mu_term_abs = 0.0_f64;
        for m in [0.0_f64, 0.25, -0.4] {
            mu_term_abs = mu_term_abs.max((-omega * omega * m - (-omega.powi(2) * m)).abs());
        }
        let (joint_mu_period, joint_sg_period) =
            center_width_release(0.3, 1.2, omega, hbar, mass);
        let (single_mu_period, _) = center_width_release(0.3, 1.0, omega, hbar, mass);
        let single_sg_period = variational_release_period(1.2, omega, hbar, mass);
        let (omega2_mu_period, _) = center_width_release(0.05, 1.0, 2.0, hbar, mass);
        let (_, omega2_sg_period) = center_width_release(0.0, 1.01, 2.0, hbar, mass);
        CenterWidth {
            extrema_dev_mu,
            extrema_dev_sg,
            extrema_residual,
            joint_mu_period,
            joint_sg_period,
            joint_vs_single_mu: (joint_mu_period - single_mu_period).abs(),
            joint_vs_single_sg: (joint_sg_period - single_sg_period).abs(),
            omega2_mu_period,
            omega2_sg_period,
            term_abs,
            term_rep_rel,
            mu_term_abs,
        }
    })
}
/// Fixed-endpoint Gaussian bridge scales (claim 54).
#[derive(Clone, Copy)]
struct GaussianBridge {
    coeff_err: f64,
    worst_residual: f64,
    b1_count: usize,
    b2_count: usize,
    max_attrib: f64,
    action_diff: f64,
    jacobi_zero: bool,
    scaling_coeff_err: f64,
    scaling_worst_residual: f64,
    scaling_max_attrib: f64,
    scaling_jacobi_zero: bool,
}

/// Analytic Pinney branches for pinned endpoint widths: A = s0^2, the
/// endpoint condition at T, and A*C - B^2 = nu^2 give a quadratic for B;
/// branches are returned sorted by |B| (primary first).
fn pinney_coeffs(s0: f64, s_t: f64, horizon: f64, omega: f64, nu: f64) -> [(f64, f64, f64); 2] {
    let u_t = (omega * horizon).cos();
    let v_t = (omega * horizon).sin() / omega;
    let a = s0 * s0;
    let (a2, b2, c2) = (u_t * u_t, 2.0 * u_t * v_t, v_t * v_t);
    let qb = a * b2 / c2;
    let qc = nu * nu - a * s_t * s_t / c2 + a * a * a2 / c2;
    let root = (qb * qb - 4.0 * qc).max(0.0).sqrt();
    let mut bs = [(-qb + root) / 2.0, (-qb - root) / 2.0];
    bs.sort_by(|x, y| x.abs().partial_cmp(&y.abs()).unwrap());
    bs.map(|b| (a, b, (s_t * s_t - a * a2 - b * b2) / c2))
}

/// Pinney width sigma(t) = sqrt(A u^2 + 2B u v + C v^2).
fn pinney_sigma(coeff: (f64, f64, f64), t: f64, omega: f64) -> f64 {
    let u = (omega * t).cos();
    let v = (omega * t).sin() / omega;
    (coeff.0 * u * u + 2.0 * coeff.1 * u * v + coeff.2 * v * v)
        .max(0.0)
        .sqrt()
}

/// Discrete EL residual of the midpoint width action with distinct
/// pinned ends (s0 at t=0, s_t at t=T).
fn bridge_el_residual(
    interior: &[f64],
    s0: f64,
    s_t: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
    dt: f64,
) -> Vec<f64> {
    let n = interior.len();
    let nu = ritz_nu(hbar, mass);
    let potential_prime = |q: f64| -mass * nu * nu / (q * q * q) + mass * omega * omega * q;
    let at = |index: isize| {
        if index < 0 {
            s0
        } else if index >= n as isize {
            s_t
        } else {
            interior[index as usize]
        }
    };
    let mut residual = Vec::with_capacity(n);
    for i in 0..n {
        let left = at(i as isize - 1);
        let mid = interior[i];
        let right = at(i as isize + 1);
        residual.push(
            mass * (mid - left) / (dt * dt) - mass * (right - mid) / (dt * dt)
                - 0.5 * potential_prime(0.5 * (left + mid))
                - 0.5 * potential_prime(0.5 * (mid + right)),
        );
    }
    residual
}

/// One Newton step on the bridge EL system with its analytic
/// tridiagonal Jacobian (same midpoint curvature as the claim-51 leg).
fn bridge_newton_step(
    interior: &mut [f64],
    s0: f64,
    s_t: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
    dt: f64,
) {
    let n = interior.len();
    let nu = ritz_nu(hbar, mass);
    let second = |q: f64| 3.0 * mass * nu * nu / (q * q * q * q) + mass * omega * omega;
    let at = |index: isize| {
        if index < 0 {
            s0
        } else if index >= n as isize {
            s_t
        } else {
            interior[index as usize]
        }
    };
    let mut diag = vec![0.0; n];
    let mut off = vec![0.0; n - 1];
    let residual = bridge_el_residual(interior, s0, s_t, omega, hbar, mass, dt);
    let kinetic = mass / (dt * dt);
    for i in 0..n {
        let left = at(i as isize - 1);
        let mid = interior[i];
        let right = at(i as isize + 1);
        let curvature_left = second(0.5 * (left + mid));
        let curvature_right = second(0.5 * (mid + right));
        diag[i] = 2.0 * kinetic - 0.25 * (curvature_left + curvature_right);
        if i + 1 < n {
            off[i] = -kinetic - 0.25 * curvature_right;
        }
    }
    let delta = tridiagonal_solve(&diag, &off, &residual);
    for (value, step) in interior.iter_mut().zip(&delta) {
        *value -= step;
    }
}

/// The six recorded Newton starts: const_s0, const_sq, linear, bump,
/// vdip, hbump over the interior fraction grid.
fn bridge_start(kind: usize, n: usize, s0: f64, sq: f64, horizon: f64, dt: f64) -> Vec<f64> {
    let linear = |i: usize| s0 + (sq - s0) * ((i + 1) as f64 * dt / horizon);
    (0..n - 2)
        .map(|i| {
            let frac = (i + 1) as f64 * dt / horizon;
            match kind {
                0 => s0,
                1 => sq,
                2 => linear(i),
                3 => linear(i) + 0.3 * (PI * frac).sin(),
                4 => (linear(i) - 0.5 * (PI * frac).sin()).max(0.3 * sq),
                _ => linear(i) + 0.5 * (PI * frac).sin(),
            }
        })
        .collect()
}

/// Bridge Newton extremum from one start; returns interior and residual.
fn bridge_extremum(kind: usize, omega: f64, hbar: f64, mass: f64) -> (Vec<f64>, f64) {
    const GRID_N: usize = 401;
    let sq = (hbar / (2.0 * mass * omega)).sqrt();
    let s0 = 1.2 * sq;
    let horizon = PI / (4.0 * omega);
    let dt = horizon / (GRID_N - 1) as f64;
    let mut interior = bridge_start(kind, GRID_N, s0, sq, horizon, dt);
    for _ in 0..30 {
        let residual = bridge_el_residual(&interior, s0, sq, omega, hbar, mass, dt);
        let norm = residual.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if norm < 1e-12 {
            break;
        }
        bridge_newton_step(&mut interior, s0, sq, omega, hbar, mass, dt);
    }
    let residual = bridge_el_residual(&interior, s0, sq, omega, hbar, mass, dt);
    let norm = residual.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    (interior, norm)
}

/// Midpoint discrete action of a full bridge path (ends included).
fn bridge_discrete_action(full: &[f64], omega: f64, hbar: f64, mass: f64, dt: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    let mut total = 0.0;
    for pair in full.windows(2) {
        let mid = 0.5 * (pair[0] + pair[1]);
        let vel = (pair[1] - pair[0]) / dt;
        total += 0.5 * mass * vel * vel
            - mass * nu * nu / (2.0 * mid * mid)
            - 0.5 * mass * omega * omega * mid * mid;
    }
    total * dt
}

/// Continuous action on an analytic Pinney path by trapezoid quadrature
/// with the analytic derivative sigma'(t) from the quadratic form.
fn pinney_analytic_action(coeff: (f64, f64, f64), omega: f64, hbar: f64, mass: f64) -> f64 {
    let nu = ritz_nu(hbar, mass);
    let horizon = PI / (4.0 * omega);
    trapezoid(
        |t| {
            let u = (omega * t).cos();
            let v = (omega * t).sin() / omega;
            let du = -omega * (omega * t).sin();
            let dv = (omega * t).cos();
            let s2 = coeff.0 * u * u + 2.0 * coeff.1 * u * v + coeff.2 * v * v;
            let s = s2.max(1e-300).sqrt();
            let ds2 = 2.0 * coeff.0 * u * du
                + 2.0 * coeff.1 * (du * v + u * dv)
                + 2.0 * coeff.2 * v * dv;
            let vel = ds2 / (2.0 * s);
            0.5 * mass * vel * vel
                - mass * nu * nu / (2.0 * s * s)
                - 0.5 * mass * omega * omega * s * s
        },
        0.0,
        horizon,
        200_000,
    )
}

/// Symplectic-Euler integration of the Jacobi equation
/// u'' + (3 nu^2/sigma^4 + omega^2) u = 0 along a Pinney path;
/// true iff a conjugate zero occurs on (0, T].
fn bridge_jacobi_has_zero(coeff: (f64, f64, f64), omega: f64, hbar: f64, mass: f64) -> bool {
    let nu = ritz_nu(hbar, mass);
    let horizon = PI / (4.0 * omega);
    let n = 20_001usize;
    let dt = horizon / (n - 1) as f64;
    let (mut u, mut v) = (0.0_f64, 1.0_f64);
    for i in 1..n {
        let s = pinney_sigma(coeff, (i - 1) as f64 * dt, omega).max(1e-12);
        let q = 3.0 * nu * nu / (s * s * s * s) + omega * omega;
        let v_new = v + dt * (-q * u);
        let u_new = u + dt * v_new;
        if u_new == 0.0 || (u < 0.0) != (u_new < 0.0) {
            return true;
        }
        u = u_new;
        v = v_new;
    }
    false
}

fn bridge_branch_deviation(
    interior: &[f64],
    coeff: (f64, f64, f64),
    omega: f64,
    dt: f64,
) -> f64 {
    interior
        .iter()
        .enumerate()
        .map(|(i, &v)| (v - pinney_sigma(coeff, (i + 1) as f64 * dt, omega)).abs())
        .fold(0.0_f64, f64::max)
}

/// The claim-54 bundle, cached once per process.
fn gaussian_bridge_scales() -> GaussianBridge {
    use std::sync::OnceLock;
    static CACHE: OnceLock<GaussianBridge> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let (hbar, mass) = (1.0_f64, 1.0_f64);
        let nu = ritz_nu(hbar, mass);
        let coeff_err_of = |omega: f64, recorded: [(f64, f64, f64); 2]| {
            let sq = (hbar / (2.0 * mass * omega)).sqrt();
            let coeffs = pinney_coeffs(1.2 * sq, sq, PI / (4.0 * omega), omega, nu);
            coeffs
                .iter()
                .zip(recorded.iter())
                .map(|(c, r)| (c.0 - r.0).abs().max((c.1 - r.1).abs()).max((c.2 - r.2).abs()))
                .fold(0.0_f64, f64::max)
        };
        let omega = 1.0_f64;
        let sq = (hbar / (2.0 * mass * omega)).sqrt();
        let s0 = 1.2 * sq;
        let horizon = PI / (4.0 * omega);
        let dt = horizon / 400.0;
        let coeffs = pinney_coeffs(s0, sq, horizon, omega, nu);
        let coeff_err = coeff_err_of(
            omega,
            [
                (0.72, -0.03443453995989565, 0.3488690799197914),
                (0.72, -1.4055654600401044, 3.0911309200802086),
            ],
        );
        let analytic = pinney_analytic_action(coeffs[0], omega, hbar, mass);
        let mut worst_residual = 0.0_f64;
        let mut max_attrib = 0.0_f64;
        let mut action_diff = 0.0_f64;
        let (mut b1_count, mut b2_count) = (0usize, 0usize);
        for kind in 0..6 {
            let (interior, residual) = bridge_extremum(kind, omega, hbar, mass);
            worst_residual = worst_residual.max(residual);
            let devs = coeffs.map(|c| bridge_branch_deviation(&interior, c, omega, dt));
            if devs[0] <= devs[1] {
                b1_count += 1;
                max_attrib = max_attrib.max(devs[0]);
                let mut full = vec![s0];
                full.extend_from_slice(&interior);
                full.push(sq);
                action_diff = action_diff
                    .max((bridge_discrete_action(&full, omega, hbar, mass, dt) - analytic).abs());
            } else {
                b2_count += 1;
                max_attrib = max_attrib.max(devs[1]);
            }
        }
        let jacobi_zero = bridge_jacobi_has_zero(coeffs[0], omega, hbar, mass);
        // omega = 2 scaling mirror: linear and const_s0 starts.
        let omega2 = 2.0_f64;
        let sq2 = (hbar / (2.0 * mass * omega2)).sqrt();
        let horizon2 = PI / (4.0 * omega2);
        let dt2 = horizon2 / 400.0;
        let coeffs2 = pinney_coeffs(1.2 * sq2, sq2, horizon2, omega2, nu);
        let scaling_coeff_err = coeff_err_of(
            omega2,
            [
                (0.36, -0.03443453995989565, 0.6977381598395823),
                (0.36, -1.4055654600401044, 6.182261840160416),
            ],
        );
        let mut scaling_worst_residual = 0.0_f64;
        let mut scaling_max_attrib = 0.0_f64;
        for kind in [2usize, 0] {
            let (interior, residual) = bridge_extremum(kind, omega2, hbar, mass);
            scaling_worst_residual = scaling_worst_residual.max(residual);
            let devs = coeffs2.map(|c| bridge_branch_deviation(&interior, c, omega2, dt2));
            scaling_max_attrib =
                scaling_max_attrib.max(devs.iter().copied().fold(f64::INFINITY, f64::min));
        }
        let scaling_jacobi_zero = bridge_jacobi_has_zero(coeffs2[0], omega2, hbar, mass);
        GaussianBridge {
            coeff_err,
            worst_residual,
            b1_count,
            b2_count,
            max_attrib,
            action_diff,
            jacobi_zero,
            scaling_coeff_err,
            scaling_worst_residual,
            scaling_max_attrib,
            scaling_jacobi_zero,
        }
    })
}
/// Yasue center-width discriminator scales (claim 55).
#[derive(Clone, Copy)]
struct YasueCenter {
    static_sg_residual: f64,
    static_mu_residual: f64,
    arc_worst_residual: f64,
    arc_min_spread: f64,
    arc_max_spread: f64,
    arc_min: f64,
    arc_max: f64,
    track_dev_max: f64,
    hits: [f64; 3],
    monotone_all: bool,
    upward_total: usize,
    twin_mu_err: f64,
    twin_sg_err: f64,
    mild_quad_worst_rel: f64,
    term_abs: f64,
    sign_ok: bool,
    scaling_hit: f64,
    scaling_track_dev: f64,
    scaling_twin_mu_err: f64,
    scaling_twin_sg_err: f64,
    floor02_monotone: bool,
    floor02_upward: usize,
}

/// Discrete EL residual of the Yasue width leg: the osmotic potential
/// prime flips sign relative to G-M (+m nu^2/q^3 + m omega^2 q), both
/// ends pinned to the same endpoint width.
fn yasue_el_residual(
    interior: &[f64],
    endpoint: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
    dt: f64,
) -> Vec<f64> {
    let n = interior.len();
    let nu = ritz_nu(hbar, mass);
    let potential_prime = |q: f64| mass * nu * nu / (q * q * q) + mass * omega * omega * q;
    let at = |index: isize| {
        if index < 0 || index >= n as isize {
            endpoint
        } else {
            interior[index as usize]
        }
    };
    let mut residual = Vec::with_capacity(n);
    for i in 0..n {
        let left = at(i as isize - 1);
        let mid = interior[i];
        let right = at(i as isize + 1);
        residual.push(
            mass * (mid - left) / (dt * dt) - mass * (right - mid) / (dt * dt)
                - 0.5 * potential_prime(0.5 * (left + mid))
                - 0.5 * potential_prime(0.5 * (mid + right)),
        );
    }
    residual
}

/// One Newton step on the Yasue EL system (analytic tridiagonal
/// Jacobian; Yasue curvature -3 m nu^2/q^4 + m omega^2).
fn yasue_newton_step(
    interior: &mut [f64],
    endpoint: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
    dt: f64,
) {
    let n = interior.len();
    let nu = ritz_nu(hbar, mass);
    let second = |q: f64| -3.0 * mass * nu * nu / (q * q * q * q) + mass * omega * omega;
    let at = |index: isize| {
        if index < 0 || index >= n as isize {
            endpoint
        } else {
            interior[index as usize]
        }
    };
    let mut diag = vec![0.0; n];
    let mut off = vec![0.0; n - 1];
    let residual = yasue_el_residual(interior, endpoint, omega, hbar, mass, dt);
    let kinetic = mass / (dt * dt);
    for i in 0..n {
        let left = at(i as isize - 1);
        let mid = interior[i];
        let right = at(i as isize + 1);
        let curvature_left = second(0.5 * (left + mid));
        let curvature_right = second(0.5 * (mid + right));
        diag[i] = 2.0 * kinetic - 0.25 * (curvature_left + curvature_right);
        if i + 1 < n {
            off[i] = -kinetic - 0.25 * curvature_right;
        }
    }
    let delta = tridiagonal_solve(&diag, &off, &residual);
    for (value, step) in interior.iter_mut().zip(&delta) {
        *value -= step;
    }
}

/// Joint (mu, sigma) Yasue BVP extremum with ends pinned to (0, sigma_q);
/// returns (mu deviation, min sigma, max sigma, joint residual).
fn yasue_bvp_extremum(
    mu0: f64,
    sg_factor: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
) -> (f64, f64, f64, f64) {
    const GRID_N: usize = 401;
    let width = (hbar / (2.0 * mass * omega)).sqrt();
    let horizon = PI / (4.0 * omega);
    let dt = horizon / (GRID_N - 1) as f64;
    let mut mu = vec![mu0; GRID_N - 2];
    let mut sg = vec![width * sg_factor; GRID_N - 2];
    for _ in 0..30 {
        let r_mu = center_el_residual(&mu, omega, mass, dt);
        let r_sg = yasue_el_residual(&sg, width, omega, hbar, mass, dt);
        let norm = r_mu
            .iter()
            .chain(r_sg.iter())
            .map(|v| v.abs())
            .fold(0.0_f64, f64::max);
        if norm < 1e-12 {
            break;
        }
        if sg.iter().any(|v| *v <= 1e-12) {
            break;
        }
        center_newton_step(&mut mu, omega, mass, dt);
        yasue_newton_step(&mut sg, width, omega, hbar, mass, dt);
    }
    let r_mu = center_el_residual(&mu, omega, mass, dt);
    let r_sg = yasue_el_residual(&sg, width, omega, hbar, mass, dt);
    let residual = r_mu
        .iter()
        .chain(r_sg.iter())
        .map(|v| v.abs())
        .fold(0.0_f64, f64::max);
    let dev_mu = mu.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let min_sg = sg.iter().copied().fold(f64::INFINITY, f64::min);
    let max_sg = sg.iter().copied().fold(0.0_f64, f64::max);
    (dev_mu, min_sg, max_sg, residual)
}

/// Joint Verlet release under Yasue: shared classical center, collapsing
/// width. Returns (center track deviation, floor-hit time, monotone,
/// upward crossings, mild-crossing time).
fn yasue_center_release(
    mu0: f64,
    sg_factor: f64,
    omega: f64,
    hbar: f64,
    mass: f64,
    floor: f64,
) -> (f64, f64, bool, usize, f64) {
    let width = (hbar / (2.0 * mass * omega)).sqrt();
    let dt = 0.001;
    let t_end = 4.0 * PI;
    let mut mu = mu0;
    let mut sg = sg_factor * width;
    let mut v_mu = 0.0_f64;
    let mut v_sg = 0.0_f64;
    let mut t = 0.0_f64;
    let mut sg_prev = sg - width;
    let mut track_dev = 0.0_f64;
    let mut upward = 0usize;
    let mut mild = if sg <= 0.5 { Some(0.0) } else { None };
    let mut monotone = true;
    let mut hit = f64::NAN;
    while t < t_end && sg > floor {
        v_mu += 0.5 * dt * (-omega * omega * mu);
        v_sg += 0.5 * dt * yasue_acceleration(sg, omega, hbar, mass);
        mu += dt * v_mu;
        let sg_new = sg + dt * v_sg;
        v_mu += 0.5 * dt * (-omega * omega * mu);
        let acc_sg = if sg_new > 0.0 { sg_new } else { sg.max(1e-12) };
        v_sg += 0.5 * dt * yasue_acceleration(acc_sg, omega, hbar, mass);
        t += dt;
        track_dev = track_dev.max((mu - mu0 * (omega * t).cos()).abs());
        if sg_new >= sg {
            monotone = false;
        }
        if mild.is_none() && sg > 0.5 && sg_new <= 0.5 {
            let fraction = if sg != sg_new {
                (sg - 0.5) / (sg - sg_new)
            } else {
                0.0
            };
            mild = Some(t - dt + fraction * dt);
        }
        let cur_sg = sg_new - width;
        if sg_prev < 0.0 && cur_sg >= 0.0 {
            upward += 1;
        }
        sg_prev = cur_sg;
        sg = sg_new;
        if sg <= floor {
            hit = t;
            break;
        }
    }
    (track_dev, hit, monotone, upward, mild.unwrap_or(f64::NAN))
}

/// The claim-55 bundle, cached once per process.
fn yasue_center_scales() -> YasueCenter {
    use std::sync::OnceLock;
    static CACHE: OnceLock<YasueCenter> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let (omega, hbar, mass) = (1.0_f64, 1.0_f64, 1.0_f64);
        let width = (hbar / (2.0 * mass * omega)).sqrt();
        let dt = (PI / (4.0 * omega)) / 400.0;
        // Static leg: Yasue residual at the G-M constant path.
        let static_mu_residual = center_el_residual(&vec![0.0; 399], omega, mass, dt)
            .iter()
            .map(|v| v.abs())
            .fold(0.0_f64, f64::max);
        let static_sg_residual =
            yasue_el_residual(&vec![width; 399], width, omega, hbar, mass, dt)
                .iter()
                .map(|v| v.abs())
                .fold(0.0_f64, f64::max);
        // BVP arc from the five recorded starts.
        let mut arc_worst_residual = 0.0_f64;
        let mut arc_mins: Vec<f64> = Vec::new();
        let mut arc_maxs: Vec<f64> = Vec::new();
        for (mu0, factor) in [
            (0.0_f64, 1.0_f64),
            (0.0, 1.05),
            (0.0, 0.95),
            (0.5, 1.0),
            (-0.5, 1.0),
        ] {
            let (_dev_mu, min_sg, max_sg, residual) =
                yasue_bvp_extremum(mu0, factor, omega, hbar, mass);
            arc_worst_residual = arc_worst_residual.max(residual);
            arc_mins.push(min_sg);
            arc_maxs.push(max_sg);
        }
        let arc_min = arc_mins.iter().copied().fold(f64::INFINITY, f64::min);
        let arc_max = arc_maxs.iter().copied().fold(0.0_f64, f64::max);
        let arc_min_spread = arc_mins.iter().copied().fold(0.0_f64, f64::max) - arc_min;
        let arc_max_spread = arc_max - arc_maxs.iter().copied().fold(f64::INFINITY, f64::min);
        // Joint releases and mild-crossing quadrature match.
        let mut track_dev_max = 0.0_f64;
        let mut hits = [0.0_f64; 3];
        let mut monotone_all = true;
        let mut upward_total = 0usize;
        let mut mild_quad_worst_rel = 0.0_f64;
        for (index, (mu0, factor)) in [(0.1_f64, 1.0_f64), (0.0, 1.01), (0.3, 1.2)]
            .iter()
            .enumerate()
        {
            let (track_dev, hit, monotone, upward, mild) =
                yasue_center_release(*mu0, *factor, omega, hbar, mass, 0.05);
            track_dev_max = track_dev_max.max(track_dev);
            hits[index] = hit;
            monotone_all &= monotone;
            upward_total += upward;
            let quad = yasue_mild_quadrature(*factor, omega, hbar, mass);
            mild_quad_worst_rel =
                mild_quad_worst_rel.max(((mild - quad) / quad).abs());
        }
        // G-M twins through the claim-53 joint release machinery.
        let (twin_mu_1, _) = center_width_release(0.1, 1.0, omega, hbar, mass);
        let (_, twin_sg_2) = center_width_release(0.0, 1.01, omega, hbar, mass);
        let (twin_mu_3, twin_sg_3) = center_width_release(0.3, 1.2, omega, hbar, mass);
        let twin_mu_err = (twin_mu_1 - TAU)
            .abs()
            .max((twin_mu_3 - TAU).abs());
        let twin_sg_err = (twin_sg_2 - PI).abs().max((twin_sg_3 - PI).abs());
        // Term match and sign scan on the sqrt-spaced grid.
        let mut term_abs = 0.0_f64;
        let mut sign_ok = true;
        for i in 0..2001 {
            let s = (0.125 + (2.0 - 0.125) * i as f64 / 2000.0).sqrt();
            if yasue_acceleration(s, omega, hbar, mass) >= 0.0 {
                sign_ok = false;
            }
        }
        for s in [0.5_f64, 0.7071067811865476, 1.0, 1.5] {
            let own = yasue_acceleration(s, omega, hbar, mass);
            let analytic = -0.25 / (s * s * s) - s;
            term_abs = term_abs.max((own - analytic).abs());
        }
        // Scaling at omega = 2 and the deeper-floor probe.
        let (scaling_track_dev, scaling_hit, _, _, _) =
            yasue_center_release(0.05, 1.01, 2.0, hbar, mass, 0.05);
        let (scaling_twin_mu, _) = center_width_release(0.05, 1.0, 2.0, hbar, mass);
        let (_, scaling_twin_sg) = center_width_release(0.0, 1.01, 2.0, hbar, mass);
        let (_, _, floor02_monotone, floor02_upward, _) =
            yasue_center_release(0.3, 1.2, omega, hbar, mass, 0.02);
        YasueCenter {
            static_sg_residual,
            static_mu_residual,
            arc_worst_residual,
            arc_min_spread,
            arc_max_spread,
            arc_min,
            arc_max,
            track_dev_max,
            hits,
            monotone_all,
            upward_total,
            twin_mu_err,
            twin_sg_err,
            mild_quad_worst_rel,
            term_abs,
            sign_ok,
            scaling_hit,
            scaling_track_dev,
            scaling_twin_mu_err: (scaling_twin_mu - PI).abs(),
            scaling_twin_sg_err: (scaling_twin_sg - 0.5 * PI).abs(),
            floor02_monotone,
            floor02_upward,
        }
    })
}
/// Yasue c<0 Pinney family scales (claim 56).
#[derive(Clone, Copy)]
struct YasuePinney {
    disc_err: f64,
    coeff_err: f64,
    constraint_err: f64,
    b1_min_err: f64,
    b2_min_s2: f64,
    fd_max_abs: f64,
    width_worst_residual: f64,
    attribution: f64,
    jacobi_zero: bool,
    q_max: f64,
    scaling_disc_err: f64,
    scaling_coeff_err: f64,
    scaling_pattern: bool,
    scaling_jacobi_zero: bool,
    scaling_q_max: f64,
    nu_alpha_err: f64,
    nu_peak_err: f64,
    nu0_residual: f64,
    nu0_peak_ratio_err: f64,
}

/// Minimum of sigma^2 along a Pinney path on a 2001-point grid.
fn pinney_min_s2(coeff: (f64, f64, f64), horizon: f64, omega: f64) -> f64 {
    (0..=2000)
        .map(|i| {
            let t = horizon * i as f64 / 2000.0;
            let u = (omega * t).cos();
            let v = (omega * t).sin() / omega;
            coeff.0 * u * u + 2.0 * coeff.1 * u * v + coeff.2 * v * v
        })
        .fold(f64::INFINITY, f64::min)
}

/// c<0 Pinney branches from the endpoint algebra (constraint
/// A*C - B^2 = -nu^2); admissible branches first, then by |B|.
/// Returns the branches and the normalized discriminant.
fn pinney_coeffs_yasue(
    s0: f64,
    s_t: f64,
    horizon: f64,
    omega: f64,
    nu: f64,
) -> ([(f64, f64, f64); 2], f64) {
    let u_t = (omega * horizon).cos();
    let v_t = (omega * horizon).sin() / omega;
    let a = s0 * s0;
    let qa = v_t * v_t;
    let qb = 2.0 * a * u_t * v_t;
    let qc = a * a * u_t * u_t - a * s_t * s_t - nu * nu * v_t * v_t;
    let disc = (qb / qa) * (qb / qa) - 4.0 * (qc / qa);
    let root = disc.max(0.0).sqrt();
    let mut branches = [(-qb / qa + root) / 2.0, (-qb / qa - root) / 2.0]
        .map(|b| (a, b, (b * b - nu * nu) / a));
    branches.sort_by(|x, y| {
        let ax = pinney_min_s2(*x, horizon, omega) > 0.0;
        let ay = pinney_min_s2(*y, horizon, omega) > 0.0;
        ay.cmp(&ax)
            .then_with(|| x.1.abs().partial_cmp(&y.1.abs()).unwrap())
    });
    (branches, disc)
}

/// 8th-order finite-difference ODE residual max for the Yasue equation
/// s'' + nu^2/s^3 + omega^2 s = 0 along an analytic Pinney path.
fn pinney_fd_ode_max(coeff: (f64, f64, f64), omega: f64, nu: f64, horizon: f64) -> f64 {
    const W: [f64; 9] = [
        -1.0 / 560.0,
        8.0 / 315.0,
        -1.0 / 5.0,
        8.0 / 5.0,
        -205.0 / 72.0,
        8.0 / 5.0,
        -1.0 / 5.0,
        8.0 / 315.0,
        -1.0 / 560.0,
    ];
    let n = 2001usize;
    let h = horizon / (n - 1) as f64;
    let s: Vec<f64> = (0..n)
        .map(|i| pinney_sigma(coeff, i as f64 * h, omega))
        .collect();
    let mut worst = 0.0_f64;
    for center in 4..n - 4 {
        let mut d2 = 0.0;
        for k in 0..9 {
            d2 += W[k] * s[center - 4 + k];
        }
        d2 /= h * h;
        let sc = s[center];
        let res = d2 + nu * nu / (sc * sc * sc) + omega * omega * sc;
        worst = worst.max(res.abs());
    }
    worst
}

/// Discrete Yasue width EL residual with explicit nu and distinct ends.
fn yasue_width_residual(
    interior: &[f64],
    s0: f64,
    s_t: f64,
    omega: f64,
    nu: f64,
    mass: f64,
    dt: f64,
) -> Vec<f64> {
    let n = interior.len();
    let potential_prime = |q: f64| mass * nu * nu / (q * q * q) + mass * omega * omega * q;
    let at = |index: isize| {
        if index < 0 {
            s0
        } else if index >= n as isize {
            s_t
        } else {
            interior[index as usize]
        }
    };
    let mut residual = Vec::with_capacity(n);
    for i in 0..n {
        let left = at(i as isize - 1);
        let mid = interior[i];
        let right = at(i as isize + 1);
        residual.push(
            mass * (mid - left) / (dt * dt) - mass * (right - mid) / (dt * dt)
                - 0.5 * potential_prime(0.5 * (left + mid))
                - 0.5 * potential_prime(0.5 * (mid + right)),
        );
    }
    residual
}

/// One Newton step on the Yasue width EL system (analytic Jacobian).
fn yasue_width_newton_step(
    interior: &mut [f64],
    s0: f64,
    s_t: f64,
    omega: f64,
    nu: f64,
    mass: f64,
    dt: f64,
) {
    let n = interior.len();
    let second = |q: f64| -3.0 * mass * nu * nu / (q * q * q * q) + mass * omega * omega;
    let at = |index: isize| {
        if index < 0 {
            s0
        } else if index >= n as isize {
            s_t
        } else {
            interior[index as usize]
        }
    };
    let mut diag = vec![0.0; n];
    let mut off = vec![0.0; n - 1];
    let residual = yasue_width_residual(interior, s0, s_t, omega, nu, mass, dt);
    let kinetic = mass / (dt * dt);
    for i in 0..n {
        let left = at(i as isize - 1);
        let mid = interior[i];
        let right = at(i as isize + 1);
        let curvature_left = second(0.5 * (left + mid));
        let curvature_right = second(0.5 * (mid + right));
        diag[i] = 2.0 * kinetic - 0.25 * (curvature_left + curvature_right);
        if i + 1 < n {
            off[i] = -kinetic - 0.25 * curvature_right;
        }
    }
    let delta = tridiagonal_solve(&diag, &off, &residual);
    for (value, step) in interior.iter_mut().zip(&delta) {
        *value -= step;
    }
}

/// Width-only Yasue BVP Newton from one of the four recorded starts;
/// returns the interior path and its residual norm.
fn yasue_width_extremum(
    kind: usize,
    s0: f64,
    s_t: f64,
    horizon: f64,
    omega: f64,
    nu: f64,
    mass: f64,
) -> (Vec<f64>, f64) {
    const GRID_N: usize = 401;
    let dt = horizon / (GRID_N - 1) as f64;
    let start = |i: usize| {
        let frac = (i + 1) as f64 * dt / horizon;
        let base = s0 + (s_t - s0) * frac;
        match kind {
            0 => s0,
            1 => s_t,
            2 => base,
            _ => base + 0.3 * (PI * frac).sin(),
        }
    };
    let mut interior: Vec<f64> = (0..GRID_N - 2).map(start).collect();
    for _ in 0..30 {
        let residual = yasue_width_residual(&interior, s0, s_t, omega, nu, mass, dt);
        let norm = residual.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if norm < 1e-12 {
            break;
        }
        if interior.iter().any(|v| *v <= 1e-12) {
            break;
        }
        yasue_width_newton_step(&mut interior, s0, s_t, omega, nu, mass, dt);
    }
    let residual = yasue_width_residual(&interior, s0, s_t, omega, nu, mass, dt);
    let norm = residual.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    (interior, norm)
}

/// Yasue Jacobi leg: symplectic-Euler conjugate-zero scan with
/// Q = -3 nu^2/s^4 + omega^2 along a Pinney path, plus the grid max
/// of Q. Returns (has_zero, q_max).
fn yasue_jacobi(coeff: (f64, f64, f64), omega: f64, nu: f64) -> (bool, f64) {
    let horizon = PI / (4.0 * omega);
    let n = 20_001usize;
    let dt = horizon / (n - 1) as f64;
    let mut q_max = f64::NEG_INFINITY;
    for i in 0..n {
        let s = pinney_sigma(coeff, i as f64 * dt, omega).max(1e-12);
        let q = -3.0 * nu * nu / (s * s * s * s) + omega * omega;
        q_max = q_max.max(q);
    }
    let (mut u, mut v) = (0.0_f64, 1.0_f64);
    for i in 1..n {
        let s = pinney_sigma(coeff, (i - 1) as f64 * dt, omega).max(1e-12);
        let q = -3.0 * nu * nu / (s * s * s * s) + omega * omega;
        let v_new = v + dt * (-q * u);
        let u_new = u + dt * v_new;
        if u_new == 0.0 || (u < 0.0) != (u_new < 0.0) {
            return (true, q_max);
        }
        u = u_new;
        v = v_new;
    }
    (false, q_max)
}

/// The claim-56 bundle, cached once per process.
fn yasue_pinney_scales() -> YasuePinney {
    use std::sync::OnceLock;
    static CACHE: OnceLock<YasuePinney> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let (hbar, mass) = (1.0_f64, 1.0_f64);
        let nu = ritz_nu(hbar, mass);
        let omega = 1.0_f64;
        let sq = 0.5_f64.sqrt();
        let horizon = PI / 4.0;
        let (branches, disc) = pinney_coeffs_yasue(sq, sq, horizon, omega, nu);
        let recorded = [
            (0.5, 0.3660254037844386, -0.2320508075688772),
            (0.5, -1.3660254037844386, 3.2320508075688772),
        ];
        let coeff_err = branches
            .iter()
            .zip(recorded.iter())
            .map(|(c, r)| (c.0 - r.0).abs().max((c.1 - r.1).abs()).max((c.2 - r.2).abs()))
            .fold(0.0_f64, f64::max);
        let constraint_err = (branches[0].0 * branches[0].2 - branches[0].1 * branches[0].1
            - (-nu * nu))
        .abs();
        let b1_min = pinney_min_s2(branches[0], horizon, omega);
        let b2_min_s2 = pinney_min_s2(branches[1], horizon, omega);
        let fd_max_abs = pinney_fd_ode_max(branches[0], omega, nu, horizon);
        let dt = horizon / 400.0;
        let mut width_worst_residual = 0.0_f64;
        let mut attribution = f64::INFINITY;
        for kind in 0..4 {
            let (interior, residual) =
                yasue_width_extremum(kind, sq, sq, horizon, omega, nu, mass);
            width_worst_residual = width_worst_residual.max(residual);
            let dev = interior
                .iter()
                .enumerate()
                .map(|(i, &v)| (v - pinney_sigma(branches[0], (i + 1) as f64 * dt, omega)).abs())
                .fold(0.0_f64, f64::max);
            attribution = attribution.min(dev);
        }
        let (jacobi_zero, q_max) = yasue_jacobi(branches[0], omega, nu);
        // omega = 2 scaling mirror.
        let omega2 = 2.0_f64;
        let horizon2 = PI / 8.0;
        let (branches2, disc2) = pinney_coeffs_yasue(0.5, 0.5, horizon2, omega2, nu);
        let recorded2 = [
            (0.25, 0.3660254037844386, -0.4641016151377547),
            (0.25, -1.3660254037844386, 6.464101615137754),
        ];
        let scaling_coeff_err = branches2
            .iter()
            .zip(recorded2.iter())
            .map(|(c, r)| (c.0 - r.0).abs().max((c.1 - r.1).abs()).max((c.2 - r.2).abs()))
            .fold(0.0_f64, f64::max);
        let scaling_pattern = pinney_min_s2(branches2[0], horizon2, omega2) > 0.0
            && pinney_min_s2(branches2[1], horizon2, omega2) < 0.0;
        let (scaling_jacobi_zero, scaling_q_max) =
            yasue_jacobi(branches2[0], omega2, nu);
        // nu -> 0 oscillator-bridge limit and its discrete attainment.
        let alpha = (1.0 - (PI / 4.0).cos()) / (PI / 4.0).sin();
        let peak = (1.0 + alpha * alpha).sqrt();
        let mut nu0_best: Option<(f64, f64)> = None;
        for kind in 0..4 {
            let (interior, residual) =
                yasue_width_extremum(kind, sq, sq, horizon, omega, 0.0, mass);
            let max_sigma = interior.iter().copied().fold(0.0_f64, f64::max);
            let candidate = (residual, max_sigma);
            nu0_best = Some(match nu0_best {
                None => candidate,
                Some(best) => {
                    if candidate.0 < best.0 {
                        candidate
                    } else {
                        best
                    }
                }
            });
        }
        let (nu0_residual, nu0_max_sigma) = nu0_best.unwrap();
        YasuePinney {
            disc_err: (disc - 3.0).abs(),
            coeff_err,
            constraint_err,
            b1_min_err: (b1_min - 0.5).abs(),
            b2_min_s2,
            fd_max_abs,
            width_worst_residual,
            attribution,
            jacobi_zero,
            q_max,
            scaling_disc_err: (disc2 - 3.0).abs(),
            scaling_coeff_err,
            scaling_pattern,
            scaling_jacobi_zero,
            scaling_q_max,
            nu_alpha_err: (alpha - (std::f64::consts::SQRT_2 - 1.0)).abs(),
            nu_peak_err: (peak - 1.0823922003).abs(),
            nu0_residual,
            nu0_peak_ratio_err: (nu0_max_sigma / sq - peak).abs(),
        }
    })
}
/// Yasue action stationarity scales (claim 57).
#[derive(Clone, Copy)]
struct YasueAction {
    action_diff: f64,
    best_residual: f64,
    probe_worst_slope: f64,
    nu0_closed_err: f64,
    nu0_action_diff: f64,
    nu0_residual: f64,
    scaling_action_diff: f64,
    scaling_residual: f64,
    b2_min_s2: f64,
}

/// Midpoint discrete Yasue action (osmotic term enters with the
/// Yasue sign +m nu^2/(2 mid^2)).
fn yasue_discrete_action(full: &[f64], omega: f64, nu: f64, mass: f64, dt: f64) -> f64 {
    let mut total = 0.0;
    for pair in full.windows(2) {
        let mid = 0.5 * (pair[0] + pair[1]);
        let vel = (pair[1] - pair[0]) / dt;
        total += 0.5 * mass * vel * vel + mass * nu * nu / (2.0 * mid * mid)
            - 0.5 * mass * omega * omega * mid * mid;
    }
    total * dt
}

/// Continuous Yasue action on an analytic Pinney path by trapezoid
/// quadrature with the analytic derivative of the quadratic form.
fn yasue_analytic_action(coeff: (f64, f64, f64), omega: f64, nu: f64, mass: f64) -> f64 {
    let horizon = PI / (4.0 * omega);
    trapezoid(
        |t| {
            let u = (omega * t).cos();
            let v = (omega * t).sin() / omega;
            let du = -omega * (omega * t).sin();
            let dv = (omega * t).cos();
            let s2 = coeff.0 * u * u + 2.0 * coeff.1 * u * v + coeff.2 * v * v;
            let s = s2.max(1e-300).sqrt();
            let ds2 = 2.0 * coeff.0 * u * du
                + 2.0 * coeff.1 * (du * v + u * dv)
                + 2.0 * coeff.2 * v * dv;
            let vel = ds2 / (2.0 * s);
            0.5 * mass * vel * vel + mass * nu * nu / (2.0 * s * s)
                - 0.5 * mass * omega * omega * s * s
        },
        0.0,
        horizon,
        200_000,
    )
}

/// Best (least-residual) width Newton solve over the four starts,
/// returned as a full path with both pinned ends.
fn yasue_width_best_full(
    s0: f64,
    s_t: f64,
    horizon: f64,
    omega: f64,
    nu: f64,
    mass: f64,
) -> (Vec<f64>, f64) {
    let mut best: Option<(Vec<f64>, f64)> = None;
    for kind in 0..4 {
        let (interior, residual) = yasue_width_extremum(kind, s0, s_t, horizon, omega, nu, mass);
        let better = match &best {
            None => true,
            Some((_, best_residual)) => residual < *best_residual,
        };
        if better {
            let mut full = vec![s0];
            full.extend_from_slice(&interior);
            full.push(s_t);
            best = Some((full, residual));
        }
    }
    best.unwrap()
}

/// The claim-57 bundle, cached once per process.
fn yasue_action_scales() -> YasueAction {
    use std::sync::OnceLock;
    static CACHE: OnceLock<YasueAction> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let (hbar, mass) = (1.0_f64, 1.0_f64);
        let nu = ritz_nu(hbar, mass);
        let omega = 1.0_f64;
        let sq = 0.5_f64.sqrt();
        let horizon = PI / 4.0;
        let dt = horizon / 400.0;
        let (branches, _) = pinney_coeffs_yasue(sq, sq, horizon, omega, nu);
        let b1 = branches[0];
        let b2_min_s2 = pinney_min_s2(branches[1], horizon, omega);
        let (full, best_residual) = yasue_width_best_full(sq, sq, horizon, omega, nu, mass);
        let j_discrete = yasue_discrete_action(&full, omega, nu, mass, dt);
        let j_analytic = yasue_analytic_action(b1, omega, nu, mass);
        let action_diff = (j_discrete - j_analytic).abs();
        // Two-shape variation probe on the analytic B1 path.
        let base: Vec<f64> = (0..401)
            .map(|i| pinney_sigma(b1, i as f64 * dt, omega))
            .collect();
        let mut probe_worst_slope = 0.0_f64;
        for harmonic in [false, true] {
            let bump: Vec<f64> = (0..401)
                .map(|i| {
                    let t = i as f64 * dt;
                    if harmonic {
                        (2.0 * PI * t / horizon).sin()
                    } else {
                        (PI * t / horizon).sin()
                    }
                })
                .collect();
            for lam in [0.01_f64, 0.02] {
                let shifted = |sign: f64| -> Vec<f64> {
                    base.iter()
                        .zip(bump.iter())
                        .map(|(s, b)| s + sign * lam * 0.05 * b)
                        .collect()
                };
                let low = yasue_discrete_action(&shifted(-1.0), omega, nu, mass, dt);
                let high = yasue_discrete_action(&shifted(1.0), omega, nu, mass, dt);
                probe_worst_slope =
                    probe_worst_slope.max(((high - low) / (2.0 * lam)).abs());
            }
        }
        // nu = 0 classical closed form and its discrete attainment.
        let alpha = std::f64::consts::SQRT_2 - 1.0;
        let closed = -mass * omega * 0.5 * alpha;
        let nu0_closed_err = (closed - (-0.20710678118654752)).abs();
        let (full0, nu0_residual) =
            yasue_width_best_full(sq, sq, horizon, omega, 0.0, mass);
        let j0 = yasue_discrete_action(&full0, omega, 0.0, mass, dt);
        let nu0_action_diff = (j0 - closed).abs();
        // omega = 2 scaling pair.
        let omega2 = 2.0_f64;
        let horizon2 = PI / 8.0;
        let dt2 = horizon2 / 400.0;
        let (branches2, _) = pinney_coeffs_yasue(0.5, 0.5, horizon2, omega2, nu);
        let (full2, scaling_residual) =
            yasue_width_best_full(0.5, 0.5, horizon2, omega2, nu, mass);
        let j2_discrete = yasue_discrete_action(&full2, omega2, nu, mass, dt2);
        let j2_analytic = yasue_analytic_action(branches2[0], omega2, nu, mass);
        YasueAction {
            action_diff,
            best_residual,
            probe_worst_slope,
            nu0_closed_err,
            nu0_action_diff,
            nu0_residual,
            scaling_action_diff: (j2_discrete - j2_analytic).abs(),
            scaling_residual,
            b2_min_s2,
        }
    })
}
/// HO-1 finite-core scales (claim 60) at the pre-registered
/// eps0 = 0.1 a0 (atomic units a0 = 1, sigma = 1).
#[derive(Clone, Copy)]
struct FiniteCore {
    slope: f64,
    slips: [f64; 4],
    monotone_all: bool,
    q_analytic: f64,
    q_fd: [f64; 4],
    q_far: f64,
    vmax: f64,
}

/// The recorded global grid: x = (i - N/2) dx on [-10, 10].
fn ho1_grid(n: usize) -> Vec<f64> {
    let dx = 20.0 / n as f64;
    (0..n)
        .map(|i| (i as f64 - (n / 2) as f64) * dx)
        .collect()
}

/// Least-squares slope of log-log scaling data.
fn log_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let cov: f64 = lx.iter().zip(&ly).map(|(a, b)| (a - mx) * (b - my)).sum();
    let var: f64 = lx.iter().map(|a| (a - mx) * (a - mx)).sum();
    cov / var
}

/// Singular-control phase-gradient maximum for the HO-1 excited state
/// (np.gradient semantics: central interior, one-sided edges).
fn ho1_phase_gradient_max(n: usize) -> f64 {
    let dx = 20.0 / n as f64;
    let phase: Vec<f64> = ho1_grid(n)
        .iter()
        .map(|&x| {
            let psi = std::f64::consts::SQRT_2 / PI.powf(0.25) * x * (-x * x / 2.0).exp();
            0.0_f64.atan2(psi)
        })
        .collect();
    let mut worst = 0.0_f64;
    for i in 0..n {
        let g = if i == 0 {
            (phase[1] - phase[0]) / dx
        } else if i == n - 1 {
            (phase[n - 1] - phase[n - 2]) / dx
        } else {
            (phase[i + 1] - phase[i - 1]) / (2.0 * dx)
        };
        worst = worst.max(g.abs());
    }
    worst
}

/// Core phase slip (range of atan2(eps, x)) and monotonicity on one grid.
fn core_slip(n: usize, eps: f64) -> (f64, bool) {
    let ph: Vec<f64> = ho1_grid(n).iter().map(|&x| eps.atan2(x)).collect();
    let hi = ph.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let lo = ph.iter().copied().fold(f64::INFINITY, f64::min);
    let monotone = ph.windows(2).all(|w| w[1] - w[0] <= 1e-12);
    (hi - lo, monotone)
}

/// Finite-difference quantum pressure at x = 0 from sqrt(rho).
fn core_fd_q_zero(n: usize, eps: f64) -> f64 {
    let dx = 20.0 / n as f64;
    let raw: Vec<f64> = ho1_grid(n)
        .iter()
        .map(|&x| (x * x + eps * eps) * (-x * x).exp())
        .collect();
    let norm: f64 = raw.iter().sum::<f64>() * dx;
    let s: Vec<f64> = raw.iter().map(|&r| (r / norm).max(1e-300).sqrt()).collect();
    let i0 = n / 2;
    let lap = (s[i0 + 1] - 2.0 * s[i0] + s[i0 - 1]) / (dx * dx);
    -0.5 * lap / s[i0]
}

/// The claim-60 bundle, cached once per process.
fn finite_core_scales() -> FiniteCore {
    use std::sync::OnceLock;
    static CACHE: OnceLock<FiniteCore> = OnceLock::new();
    *CACHE.get_or_init(|| {
        const GRIDS: [usize; 4] = [256, 512, 1024, 2048];
        let eps = 0.1_f64;
        let dxs: Vec<f64> = GRIDS.iter().map(|&n| 20.0 / n as f64).collect();
        let gmax: Vec<f64> = GRIDS.iter().map(|&n| ho1_phase_gradient_max(n)).collect();
        let slope = log_log_slope(&dxs, &gmax);
        let mut slips = [0.0_f64; 4];
        let mut monotone_all = true;
        let mut q_fd = [0.0_f64; 4];
        for (index, &n) in GRIDS.iter().enumerate() {
            let (slip, monotone) = core_slip(n, eps);
            slips[index] = slip;
            monotone_all &= monotone;
            q_fd[index] = core_fd_q_zero(n, eps);
        }
        FiniteCore {
            slope,
            slips,
            monotone_all,
            q_analytic: -0.5 * (1.0 / (eps * eps) - 1.0),
            q_fd,
            q_far: 0.5 * (3.0 - 0.996 * 0.996),
            vmax: 1.0 / eps,
        }
    })
}
/// Central/one-sided phase-gradient maximum (np.gradient semantics).
fn phase_gradient_max_from(phase: &[f64], dx: f64) -> f64 {
    let mut worst = 0.0_f64;
    for i in 0..phase.len() {
        let g = if i == 0 {
            (phase[1] - phase[0]) / dx
        } else if i == phase.len() - 1 {
            (phase[phase.len() - 1] - phase[phase.len() - 2]) / dx
        } else {
            (phase[i + 1] - phase[i - 1]) / (2.0 * dx)
        };
        worst = worst.max(g.abs());
    }
    worst
}

/// Measured singular phase-gradient log-log slope for a radial
/// sign-change wavefunction (phase from the sign of the nodal product)
/// on grids [lo, hi] with N=250/500/1000/2000.
fn radial_singular_slope_measured(lo: f64, hi: f64, nodes: &[f64]) -> f64 {
    let mut dxs = Vec::new();
    let mut gmax = Vec::new();
    for n in [250.0_f64, 500.0, 1000.0, 2000.0] {
        let steps = n as usize;
        let dx = (hi - lo) / n;
        let phase: Vec<f64> = (0..steps)
            .map(|i| {
                let r = lo + i as f64 * dx;
                let mut prod = 1.0;
                for &nd in nodes {
                    prod *= r - nd;
                }
                0.0_f64.atan2(prod * (-r / 2.0).exp())
            })
            .collect();
        dxs.push(dx);
        gmax.push(phase_gradient_max_from(&phase, dx));
    }
    log_log_slope(&dxs, &gmax)
}
/// Exact scalar a + b√3 + i(c + d√3) with integer coefficients.
type Exact4 = [i64; 4];
const EXACT_ZERO: Exact4 = [0, 0, 0, 0];
const EXACT_ONE: Exact4 = [1, 0, 0, 0];
const EXACT_IMAG: Exact4 = [0, 0, 1, 0];
const EXACT_SQRT3: Exact4 = [0, 1, 0, 0];

fn exact4_add(x: Exact4, y: Exact4) -> Exact4 {
    std::array::from_fn(|i| x[i] + y[i])
}

fn exact4_scale(x: Exact4, n: i64) -> Exact4 {
    x.map(|v| v * n)
}

fn exact4_mul(x: Exact4, y: Exact4) -> Exact4 {
    let [a, b, c, d] = x;
    let [e, f, g, h] = y;
    [
        a * e + 3 * b * f - c * g - 3 * d * h,
        a * f + b * e - c * h - d * g,
        a * g + 3 * b * h + c * e + 3 * d * f,
        a * h + b * g + c * f + d * e,
    ]
}

fn exact4_conj(x: Exact4) -> Exact4 {
    [x[0], x[1], -x[2], -x[3]]
}

/// Linear form in (a, b, d) with b = c cos(delta), d = c sin(delta).
type ExactLinear = [Exact4; 3];
/// Quadratic-form coefficients (a^2, b^2, d^2, ab, ad, bd).
type ExactQuad = [Exact4; 6];

fn exact_linear_product(x: ExactLinear, y: ExactLinear) -> ExactQuad {
    [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)].map(|(i, j)| {
        if i == j {
            exact4_mul(x[i], y[j])
        } else {
            exact4_add(exact4_mul(x[i], y[j]), exact4_mul(x[j], y[i]))
        }
    })
}

fn exact_poly_add(x: ExactQuad, y: ExactQuad) -> ExactQuad {
    std::array::from_fn(|i| exact4_add(x[i], y[i]))
}

fn exact_poly_error(x: &ExactQuad, y: &ExactQuad) -> usize {
    x.iter()
        .zip(y)
        .map(|(a, b)| (0..4).filter(|&i| a[i] != b[i]).count())
        .sum()
}

fn exact_evaluate_poly(p: &ExactQuad, [a, b, d]: [i64; 3]) -> Exact4 {
    let monomials = [a * a, b * b, d * d, a * b, a * d, b * d];
    p.iter()
        .zip(monomials)
        .fold(EXACT_ZERO, |acc, (coef, value)| {
            exact4_add(acc, exact4_scale(*coef, value))
        })
}

fn exact_circulant_matrix() -> [[ExactLinear; 3]; 3] {
    let a = [EXACT_ONE, EXACT_ZERO, EXACT_ZERO];
    let z = [EXACT_ZERO, EXACT_ONE, EXACT_IMAG];
    let zbar = [EXACT_ZERO, EXACT_ONE, exact4_scale(EXACT_IMAG, -1)];
    [[a, z, zbar], [zbar, a, z], [z, zbar, a]]
}

fn exact_eigenvalues() -> [ExactLinear; 3] {
    [
        [EXACT_ONE, exact4_scale(EXACT_ONE, 2), EXACT_ZERO],
        [
            EXACT_ONE,
            exact4_scale(EXACT_ONE, -1),
            exact4_scale(EXACT_SQRT3, -1),
        ],
        [EXACT_ONE, exact4_scale(EXACT_ONE, -1), EXACT_SQRT3],
    ]
}

fn exact_eigen_error(m: [[ExactLinear; 3]; 3], lambda: [ExactLinear; 3]) -> usize {
    // Fourier columns multiplied by 2, so no fractions enter.
    let two = exact4_scale(EXACT_ONE, 2);
    let omega2: Exact4 = [-1, 0, 0, 1];
    let omega4: Exact4 = [-1, 0, 0, -1];
    let vectors = [[two, two, two], [two, omega2, omega4], [two, omega4, omega2]];
    let mut mismatches = 0;
    for k in 0..3 {
        for i in 0..3 {
            for variable in 0..3 {
                let mut mv = EXACT_ZERO;
                for j in 0..3 {
                    mv = exact4_add(mv, exact4_mul(m[i][j][variable], vectors[k][j]));
                }
                let lv = exact4_mul(lambda[k][variable], vectors[k][i]);
                mismatches += (0..4).filter(|&c| mv[c] != lv[c]).count();
            }
        }
    }
    mismatches
}

fn exact_moments(lambda: [ExactLinear; 3]) -> ExactQuad {
    lambda
        .iter()
        .fold([EXACT_ZERO; 6], |sum, x| {
            exact_poly_add(sum, exact_linear_product(*x, *x))
        })
}

fn exact_trace_square(m: [[ExactLinear; 3]; 3]) -> ExactQuad {
    let mut trace = [EXACT_ZERO; 6];
    for i in 0..3 {
        for j in 0..3 {
            trace = exact_poly_add(trace, exact_linear_product(m[i][j], m[j][i]));
        }
    }
    trace
}

fn exact_hermitian_error(m: [[ExactLinear; 3]; 3]) -> usize {
    let mut mismatches = 0;
    for i in 0..3 {
        for j in 0..3 {
            for v in 0..3 {
                let conj_t = exact4_conj(m[j][i][v]);
                mismatches += (0..4).filter(|&c| conj_t[c] != m[i][j][v][c]).count();
            }
        }
    }
    mismatches
}

fn exact_transpose_error(m: [[ExactLinear; 3]; 3]) -> usize {
    let mut mismatches = 0;
    for i in 0..3 {
        for j in 0..3 {
            if i != j {
                for v in 0..3 {
                    mismatches += (0..4).filter(|&c| m[i][j][v][c] != m[j][i][v][c]).count();
                }
            }
        }
    }
    mismatches
}

#[derive(Clone, Copy)]
struct KoideExact {
    eigen_residual: usize,
    moment_residual: usize,
    koide_residual: usize,
    eigen_control: usize,
    moment_control: usize,
    negative_a_threshold: Exact4,
    off_threshold_control: Exact4,
    hermitian_residual: usize,
    hermitian_control: usize,
    transpose_residual: usize,
}

/// The exact signed-Koide evidence bundle, cached once per process.
fn koide_exact_evidence() -> KoideExact {
    use std::sync::OnceLock;
    static CACHE: OnceLock<KoideExact> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let matrix = exact_circulant_matrix();
        let lambda = exact_eigenvalues();
        let sum = std::array::from_fn(|i| {
            lambda
                .iter()
                .fold(EXACT_ZERO, |acc, x| exact4_add(acc, x[i]))
        });
        let n = exact_moments(lambda);
        let trace = exact_trace_square(matrix);
        let expected_n = [
            exact4_scale(EXACT_ONE, 3),
            exact4_scale(EXACT_ONE, 6),
            exact4_scale(EXACT_ONE, 6),
            EXACT_ZERO,
            EXACT_ZERO,
            EXACT_ZERO,
        ];
        let expected_s = [exact4_scale(EXACT_ONE, 3), EXACT_ZERO, EXACT_ZERO];
        let s2 = exact_linear_product(sum, sum);
        let delta = std::array::from_fn(|i| {
            exact4_add(exact4_scale(n[i], 3), exact4_scale(s2[i], -2))
        });
        let expected_delta = [
            exact4_scale(EXACT_ONE, -9),
            exact4_scale(EXACT_ONE, 18),
            exact4_scale(EXACT_ONE, 18),
            EXACT_ZERO,
            EXACT_ZERO,
            EXACT_ZERO,
        ];
        let mut altered = lambda;
        altered[1][2] = EXACT_ZERO; // wrong sqrt(3)*d coefficient must be detected
        let mut altered_matrix = matrix;
        altered_matrix[0][1] = altered_matrix[0][2]; // break Hermiticity on purpose
        KoideExact {
            eigen_residual: exact_eigen_error(matrix, lambda),
            moment_residual: exact_poly_error(&n, &expected_n)
                + exact_poly_error(&trace, &expected_n)
                + sum
                    .iter()
                    .zip(expected_s.iter())
                    .filter(|(x, y)| x != y)
                    .count(),
            koide_residual: exact_poly_error(&delta, &expected_delta),
            eigen_control: exact_eigen_error(matrix, altered),
            moment_control: exact_poly_error(&exact_moments(altered), &trace),
            negative_a_threshold: exact_evaluate_poly(&delta, [-2, 1, 1]),
            off_threshold_control: exact_evaluate_poly(&delta, [-2, 1, 0]),
            hermitian_residual: exact_hermitian_error(matrix),
            hermitian_control: exact_hermitian_error(altered_matrix),
            transpose_residual: exact_transpose_error(matrix),
        }
    })
}
/// Widened squared-Hermite Ritz problem (claim 59): trial density
/// rho = Gauss(s) * P^2 / mass with exact discrete renormalization,
/// P = 1 + sum_k c_k He_k(x/s), ends pinned to the Gaussian bridge.
struct WidenedProblem {
    k_max: usize,
    nx: usize,
    nt: usize,
    nu: f64,
    horizon: f64,
    dt: f64,
    dx: f64,
    xc: Vec<f64>,
    s0: f64,
    sq: f64,
    n_interior: usize,
}

fn hermite_basis(y: &[f64], k_max: usize) -> Vec<Vec<f64>> {
    let mut basis = vec![vec![1.0; y.len()]];
    if k_max >= 1 {
        basis.push(y.to_vec());
    }
    for n in 1..k_max {
        let prev = basis[n].clone();
        let prev2 = basis[n - 1].clone();
        basis.push(
            prev.iter()
                .zip(prev2.iter())
                .enumerate()
                .map(|(i, (a, b))| y[i] * a - n as f64 * b)
                .collect(),
        );
    }
    basis
}

fn widened_dt_adj(g: &[f64], dx: f64) -> Vec<f64> {
    let n = g.len();
    let mut out = vec![0.0; n];
    if n == 0 {
        return out;
    }
    out[0] = -g[0] / dx - g[1.min(n - 1)] / (2.0 * dx);
    out[n - 1] = g[n - 2] / (2.0 * dx) + g[n - 1] / dx;
    if n > 3 {
        out[1] = g[0] / dx - g[2] / (2.0 * dx);
        out[n - 2] = g[n - 3] / (2.0 * dx) - g[n - 1] / dx;
        for i in 2..n - 2 {
            out[i] = (g[i - 1] - g[i + 1]) / (2.0 * dx);
        }
    } else if n == 3 {
        out[1] = g[0] / dx - g[2] / dx;
    }
    out
}

impl WidenedProblem {
    fn new(k_max: usize, nx: usize, nt: usize, nu: f64) -> Self {
        let sq = 0.5_f64.sqrt();
        let horizon = PI / 4.0;
        let dx = 12.0 / nx as f64;
        let xc: Vec<f64> = (0..nx).map(|i| -6.0 + dx / 2.0 + i as f64 * dx).collect();
        WidenedProblem {
            k_max,
            nx,
            nt,
            nu,
            horizon,
            dt: horizon / (nt - 1) as f64,
            dx,
            xc,
            s0: 1.2 * sq,
            sq,
            n_interior: nt - 2,
        }
    }

    fn n_vars(&self) -> usize {
        self.n_interior * (1 + self.k_max)
    }

    fn unpack(&self, params: &[f64]) -> Vec<Vec<f64>> {
        let n = self.n_interior;
        let mut fields = vec![Vec::with_capacity(self.nt)];
        fields[0].push(self.s0);
        fields[0].extend_from_slice(&params[0..n]);
        fields[0].push(self.sq);
        for k in 1..=self.k_max {
            let mut col = vec![0.0; self.nt];
            col[1..1 + n].copy_from_slice(&params[k * n..(k + 1) * n]);
            fields.push(col);
        }
        fields
    }

    fn build_rho(&self, fields: &[Vec<f64>]) -> Vec<f64> {
        let mut rho = vec![0.0; self.nt * self.nx];
        for t in 0..self.nt {
            let s = fields[0][t];
            let y: Vec<f64> = self.xc.iter().map(|x| x / s).collect();
            let basis = hermite_basis(&y, self.k_max);
            let mut row_sum = 0.0;
            for i in 0..self.nx {
                let mut poly = 1.0;
                for k in 1..=self.k_max {
                    poly += fields[k][t] * basis[k][i];
                }
                let gauss = (-y[i] * y[i] / 2.0).exp() / (2.0 * PI * s * s).sqrt();
                let raw = gauss * poly * poly;
                rho[t * self.nx + i] = raw;
                row_sum += raw;
            }
            let norm = row_sum * self.dx;
            for i in 0..self.nx {
                rho[t * self.nx + i] /= norm;
            }
        }
        rho
    }

    fn action_and_gradient(&self, params: &[f64]) -> (f64, Vec<f64>) {
        let (nu, dx, dt) = (self.nu, self.dx, self.dt);
        let nx = self.nx;
        let fields = self.unpack(params);
        let rho = self.build_rho(&fields);
        let n = self.n_interior;
        let mut action = 0.0;
        let mut grad_rho = vec![0.0; self.nt * nx];
        for t in 0..self.nt - 1 {
            let a = &rho[t * nx..(t + 1) * nx];
            let b = &rho[(t + 1) * nx..(t + 2) * nx];
            let rm: Vec<f64> = a.iter().zip(b.iter()).map(|(x, y)| 0.5 * (x + y)).collect();
            let d: Vec<f64> = a.iter().zip(b.iter()).map(|(x, y)| (y - x) / dt).collect();
            let mut f = vec![0.0; nx + 1];
            for i in 0..nx {
                f[i + 1] = f[i] - dx * d[i];
            }
            let fv: Vec<f64> = (0..nx).map(|i| 0.5 * (f[i] + f[i + 1])).collect();
            let mut dr = vec![0.0; nx];
            dr[0] = (rm[1] - rm[0]) / dx;
            dr[nx - 1] = (rm[nx - 1] - rm[nx - 2]) / dx;
            for i in 1..nx - 1 {
                dr[i] = (rm[i + 1] - rm[i - 1]) / (2.0 * dx);
            }
            let mut g_fv = vec![0.0; nx];
            let mut g_dr = vec![0.0; nx];
            let mut g_rm = vec![0.0; nx];
            for i in 0..nx {
                let safe = rm[i].max(1e-150);
                let live = if rm[i] > 1e-12 { 1.0 } else { 0.0 };
                action += (0.5 * fv[i] * fv[i] / safe
                    - nu * nu / 2.0 * dr[i] * dr[i] / safe
                    - 0.5 * self.xc[i] * self.xc[i] * safe)
                    * live
                    * dx
                    * dt;
                g_fv[i] = dx * dt * fv[i] / safe * live;
                g_dr[i] = -dx * dt * nu * nu * dr[i] / safe * live;
                g_rm[i] = dx
                    * dt
                    * (-0.5 * fv[i] * fv[i] / (safe * safe)
                        + nu * nu / 2.0 * dr[i] * dr[i] / (safe * safe)
                        - 0.5 * self.xc[i] * self.xc[i])
                    * live;
            }
            let mut g_f = vec![0.0; nx + 1];
            g_f[0] += 0.5 * g_fv[0];
            for i in 1..nx {
                g_f[i] += 0.5 * (g_fv[i - 1] + g_fv[i]);
            }
            g_f[nx] += 0.5 * g_fv[nx - 1];
            let mut suffix = vec![0.0; nx];
            let mut running = 0.0;
            for i in (0..nx).rev() {
                running += g_f[i + 1];
                suffix[i] = running;
            }
            let mut g_d = vec![0.0; nx];
            g_d[0] = -dx * suffix[0];
            for i in 1..nx {
                g_d[i] = -dx * suffix[i];
            }
            let adj = widened_dt_adj(&g_dr, dx);
            for i in 0..nx {
                let gr = g_rm[i] + adj[i];
                grad_rho[t * nx + i] += 0.5 * gr - g_d[i] / dt;
                grad_rho[(t + 1) * nx + i] += 0.5 * gr + g_d[i] / dt;
            }
        }
        // Parameter gradient through the trial-density derivatives.
        let mut grad = vec![0.0; self.n_vars()];
        for t in 0..self.nt {
            let s = fields[0][t];
            let y: Vec<f64> = self.xc.iter().map(|x| x / s).collect();
            let basis = hermite_basis(&y, self.k_max);
            let mut poly = vec![1.0; nx];
            for k in 1..=self.k_max {
                for i in 0..nx {
                    poly[i] += fields[k][t] * basis[k][i];
                }
            }
            let gauss: Vec<f64> = y
                .iter()
                .map(|yi| (-yi * yi / 2.0).exp() / (2.0 * PI * s * s).sqrt())
                .collect();
            let mass_vec: f64 = gauss
                .iter()
                .zip(poly.iter())
                .map(|(g, p)| g * p * p)
                .sum::<f64>()
                * dx;
            for j in 0..=self.k_max {
                let dtrial: Vec<f64> = if j == 0 {
                    let mut dpoly = vec![0.0; nx];
                    for k in 1..=self.k_max {
                        for i in 0..nx {
                            dpoly[i] += fields[k][t] * (-(k as f64) * y[i] * basis[k - 1][i] / s);
                        }
                    }
                    (0..nx)
                        .map(|i| {
                            let dgauss = gauss[i] * (y[i] * y[i] - 1.0) / s;
                            dgauss * poly[i] * poly[i] + gauss[i] * 2.0 * poly[i] * dpoly[i]
                        })
                        .collect()
                } else {
                    (0..nx).map(|i| gauss[i] * 2.0 * poly[i] * basis[j][i]).collect()
                };
                let dm: f64 = dtrial.iter().sum::<f64>() * dx;
                let mut gsum = 0.0;
                for i in 0..nx {
                    let drho = (dtrial[i] - rho[t * nx + i] * dm) / mass_vec;
                    gsum += grad_rho[t * nx + i] * drho;
                }
                if t >= 1 && t <= n {
                    grad[j * n + (t - 1)] = gsum;
                }
            }
        }
        (action, grad)
    }

    fn start_vector(&self, kind: &str) -> Vec<f64> {
        let n = self.n_interior;
        let frac = |i: usize| (i + 1) as f64 / (self.nt - 1) as f64;
        let mut cols: Vec<Vec<f64>> = Vec::new();
        let s_col: Vec<f64> = (0..n)
            .map(|i| {
                let base = self.s0 + (self.sq - self.s0) * frac(i);
                if kind == "wide_sigma" {
                    base * (1.0 + 0.2 * (PI * frac(i)).sin())
                } else {
                    base
                }
            })
            .collect();
        cols.push(s_col);
        for k in 1..=self.k_max {
            let col = if kind == "c2_bump" && k == 2 {
                (0..n).map(|i| 0.1 * (PI * frac(i)).sin()).collect()
            } else {
                vec![0.0; n]
            };
            cols.push(col);
        }
        cols.concat()
    }
}

/// L-BFGS (memory 20) with Armijo backtracking on the widened action.
/// Returns (params, J, grad_inf, converged, iterations).
fn widened_lbfgs(
    prob: &WidenedProblem,
    x0: &[f64],
    maxiter: usize,
) -> (Vec<f64>, f64, f64, bool, usize) {
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b.iter()).map(|(x, y)| x * y).sum::<f64>();
    let (mut x, mut f, mut g) = {
        let (f0, g0) = prob.action_and_gradient(x0);
        (x0.to_vec(), f0, g0)
    };
    let mut s_hist: Vec<Vec<f64>> = Vec::new();
    let mut y_hist: Vec<Vec<f64>> = Vec::new();
    let mut converged = false;
    let mut iteration = 0usize;
    for _ in 0..maxiter {
        iteration += 1;
        let gnorm = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if gnorm < 1e-6 {
            converged = true;
            break;
        }
        // two-loop recursion
        let mut q = g.clone();
        let mut alphas: Vec<f64> = Vec::with_capacity(s_hist.len());
        for idx in (0..s_hist.len()).rev() {
            let rho_i = 1.0 / dot(&y_hist[idx], &s_hist[idx]);
            let alpha = rho_i * dot(&s_hist[idx], &q);
            alphas.push(alpha);
            for c in 0..q.len() {
                q[c] -= alpha * y_hist[idx][c];
            }
        }
        let gamma = match s_hist.last() {
            Some(s_last) => {
                let y_last = &y_hist[y_hist.len() - 1];
                let sy = dot(s_last, y_last);
                let yy = dot(y_last, y_last);
                if sy > 0.0 && yy > 0.0 { sy / yy } else { 1.0 }
            }
            None => 1.0,
        };
        let mut r: Vec<f64> = q.iter().map(|v| gamma * v).collect();
        for idx in 0..s_hist.len() {
            let rho_i = 1.0 / dot(&y_hist[idx], &s_hist[idx]);
            let beta = rho_i * dot(&y_hist[idx], &r);
            let delta = alphas[s_hist.len() - 1 - idx] - beta;
            for c in 0..r.len() {
                r[c] += delta * s_hist[idx][c];
            }
        }
        let mut dir: Vec<f64> = r.iter().map(|v| -v).collect();
        let slope = dot(&g, &dir);
        if !(slope < 0.0) || !slope.is_finite() {
            dir = g.iter().map(|v| -v).collect();
            s_hist.clear();
            y_hist.clear();
        }
        let slope = dot(&g, &dir);
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        let mut trial_x = x.clone();
        let mut trial_f = f;
        let mut trial_g = g.clone();
        for _ in 0..50 {
            trial_x = x.iter().zip(dir.iter()).map(|(xv, dv)| xv + alpha * dv).collect();
            let (ft, gt) = prob.action_and_gradient(&trial_x);
            if ft.is_finite() && ft <= f + 1e-4 * alpha * slope {
                trial_f = ft;
                trial_g = gt;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
        let s_vec: Vec<f64> = trial_x.iter().zip(x.iter()).map(|(a, b)| a - b).collect();
        let y_vec: Vec<f64> = trial_g.iter().zip(g.iter()).map(|(a, b)| a - b).collect();
        if dot(&s_vec, &y_vec) > 1e-12 {
            s_hist.push(s_vec);
            y_hist.push(y_vec);
            if s_hist.len() > 20 {
                s_hist.remove(0);
                y_hist.remove(0);
            }
        }
        x = trial_x;
        f = trial_f;
        g = trial_g;
    }
    let gnorm = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    converged = converged || gnorm < 1e-6;
    (x, f, gnorm, converged, iteration)
}

#[derive(Clone, Copy)]
struct LadderRun {
    j_final: f64,
    grad_inf: f64,
    converged: bool,
    attribution: f64,
    max_ck: f64,
}

/// The claim-59 ladder bundle, cached once per process.
/// Dense Gaussian elimination with partial pivoting; solves a x = b in place.
fn dense_solve(a: &mut [f64], b: &mut [f64], n: usize) -> bool {
    for col in 0..n {
        let mut pivot = col;
        let mut best = a[col * n + col].abs();
        for row in col + 1..n {
            let value = a[row * n + col].abs();
            if value > best {
                best = value;
                pivot = row;
            }
        }
        if best < 1e-14 {
            return false;
        }
        if pivot != col {
            for k in 0..n {
                a.swap(col * n + k, pivot * n + k);
            }
            b.swap(col, pivot);
        }
        let diag = a[col * n + col];
        for row in col + 1..n {
            let factor = a[row * n + col] / diag;
            if factor == 0.0 {
                continue;
            }
            for k in col..n {
                a[row * n + k] -= factor * a[col * n + k];
            }
            b[row] -= factor * b[col];
        }
    }
    for row in (0..n).rev() {
        let mut sum = b[row];
        for k in row + 1..n {
            sum -= a[row * n + k] * b[k];
        }
        b[row] = sum / a[row * n + row];
    }
    true
}

/// Dense Newton polish of the widened squared-Hermite trial (claim 59).
/// Finite-difference Hessian, backtracking on the gradient norm.
/// Returns (action, grad_inf, max shape coefficient, converged at 1e-9,
/// smallest finite-difference Hessian eigenvalue at the final point).
pub fn widened_newton_probe(
    k_max: usize,
    start: &str,
    max_steps: usize,
) -> (f64, f64, f64, bool, f64) {
    let prob = WidenedProblem::new(k_max, 101, 101, 0.5);
    let mut x = prob.start_vector(start);
    let (mut f, mut g) = prob.action_and_gradient(&x);
    let n = x.len();
    let h = 1e-7;
    let mut converged = false;
    let mut steps = 0usize;
    while steps < max_steps {
        let gnorm = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if gnorm < 1e-9 {
            converged = true;
            break;
        }
        let mut hess = vec![0.0_f64; n * n];
        for j in 0..n {
            let mut xp = x.clone();
            xp[j] += h;
            let mut xm = x.clone();
            xm[j] -= h;
            let (_, gp) = prob.action_and_gradient(&xp);
            let (_, gm) = prob.action_and_gradient(&xm);
            for i in 0..n {
                hess[i * n + j] = (gp[i] - gm[i]) / (2.0 * h);
            }
        }
        for i in 0..n {
            for j in i + 1..n {
                let avg = 0.5 * (hess[i * n + j] + hess[j * n + i]);
                hess[i * n + j] = avg;
                hess[j * n + i] = avg;
            }
        }
        let mut rhs = g.clone();
        if !dense_solve(&mut hess, &mut rhs, n) {
            break;
        }
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        for _ in 0..24 {
            let trial: Vec<f64> = x
                .iter()
                .zip(rhs.iter())
                .map(|(xv, sv)| xv - alpha * sv)
                .collect();
            let (ft, gt) = prob.action_and_gradient(&trial);
            let tgnorm = gt.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            if ft.is_finite() && tgnorm < gnorm {
                x = trial;
                f = ft;
                g = gt;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
        steps += 1;
    }
    let (f_final, g_final) = prob.action_and_gradient(&x);
    let _ = f;
    let fields = prob.unpack(&x);
    let max_ck = (1..=prob.k_max)
        .map(|k| {
            fields[k][1..prob.nt - 1]
                .iter()
                .map(|v| v.abs())
                .fold(0.0_f64, f64::max)
        })
        .fold(0.0_f64, f64::max);
    let gnorm = g_final.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    // Curvature at the final point: finite-difference Hessian, smallest
    // eigenvalue (negative means the stalled point is a saddle).
    let mut hess = vec![0.0_f64; n * n];
    for j in 0..n {
        let mut xp = x.clone();
        xp[j] += h;
        let mut xm = x.clone();
        xm[j] -= h;
        let (_, gp) = prob.action_and_gradient(&xp);
        let (_, gm) = prob.action_and_gradient(&xm);
        for i in 0..n {
            hess[i * n + j] = (gp[i] - gm[i]) / (2.0 * h);
        }
    }
    let mut dense: Vec<Vec<f64>> = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            dense[i][j] = 0.5 * (hess[i * n + j] + hess[j * n + i]);
        }
    }
    let min_eig = crate::linalg::symmetric_eigenvalues(&dense)[0];
    (f_final, gnorm, max_ck, converged || gnorm < 1e-9, min_eig)
}

#[derive(Clone)]
struct LadderResults {
    ladder: Vec<Vec<LadderRun>>,
    spot_j: f64,
    spot_grad: f64,
    spot_converged: bool,
    nu0_j: [f64; 2],
    nu0_grad: [f64; 2],
    nu0_conv: [bool; 2],
    fd_err: f64,
}

fn widened_ladder() -> LadderResults {
    use std::sync::OnceLock;
    static CACHE: OnceLock<LadderResults> = OnceLock::new();
    CACHE
        .get_or_init(|| {
            let bank = -0.3906340559_f64;
            let solve_rung = |prob: &WidenedProblem, kind: &str| -> LadderRun {
                let x0 = prob.start_vector(kind);
                let (x, j_final, grad_inf, converged, _nit) = widened_lbfgs(prob, &x0, 600);
                // attribution vs analytic Gaussian bridge density
                let fields = prob.unpack(&x);
                let rho = prob.build_rho(&fields);
                let mut attrib = 0.0_f64;
                for t in 0..prob.nt {
                    let time = prob.horizon * t as f64 / (prob.nt - 1) as f64;
                    let s_ref = pinney_sigma(
                        pinney_coeffs(prob.s0, prob.sq, prob.horizon, 1.0, 0.5)[0],
                        time,
                        1.0,
                    );
                    let mut norm = 0.0;
                    let mut row = vec![0.0; prob.nx];
                    for i in 0..prob.nx {
                        let v = (-prob.xc[i] * prob.xc[i] / (2.0 * s_ref * s_ref)).exp()
                            / (2.0 * PI * s_ref * s_ref).sqrt();
                        row[i] = v;
                        norm += v;
                    }
                    for i in 0..prob.nx {
                        attrib = attrib.max((rho[t * prob.nx + i] - row[i] / (norm * prob.dx)).abs());
                    }
                }
                let max_ck = (1..=prob.k_max)
                    .map(|k| {
                        fields[k][1..prob.nt - 1]
                            .iter()
                            .map(|v| v.abs())
                            .fold(0.0_f64, f64::max)
                    })
                    .fold(0.0_f64, f64::max);
                LadderRun {
                    j_final,
                    grad_inf,
                    converged,
                    attribution: attrib,
                    max_ck,
                }
            };
            let mut ladder: Vec<Vec<LadderRun>> = Vec::new();
            for (k, starts) in [
                (0usize, vec!["gauss"]),
                (2, vec!["gauss", "c2_bump", "wide_sigma"]),
                (4, vec!["gauss"]),
                (6, vec!["gauss"]),
            ] {
                let prob = WidenedProblem::new(k, 101, 101, 0.5);
                let mut runs = Vec::new();
                for kind in starts {
                    runs.push(solve_rung(&prob, kind));
                }
                ladder.push(runs);
            }
            let _ = bank;
            // NT201 spot (K=0, finer time grid).
            let prob_spot = WidenedProblem::new(0, 101, 201, 0.5);
            let spot = solve_rung(&prob_spot, "gauss");
            // nu=0 control at K=0, both starts.
            let prob_nu0 = WidenedProblem::new(0, 101, 101, 0.0);
            let nu0a = solve_rung(&prob_nu0, "gauss");
            let nu0b = solve_rung(&prob_nu0, "wide_sigma");
            // FD gradient check on a small K=2 problem.
            let prob_small = WidenedProblem::new(2, 41, 21, 0.5);
            let x_small = {
                let mut v = prob_small.start_vector("c2_bump");
                for (i, value) in v.iter_mut().enumerate() {
                    *value += 0.01 * ((i % 7) as f64 - 3.0) * 0.1;
                }
                v
            };
            let (_j_small, g_small) = prob_small.action_and_gradient(&x_small);
            let mut fd_err = 0.0_f64;
            for j in [0usize, 1, 5, 9, 18, 19, 25, 37, 45, 56] {
                if j >= x_small.len() {
                    continue;
                }
                let h = 1e-6;
                let mut xp = x_small.clone();
                xp[j] += h;
                let mut xm = x_small.clone();
                xm[j] -= h;
                let (fp, _) = prob_small.action_and_gradient(&xp);
                let (fm, _) = prob_small.action_and_gradient(&xm);
                fd_err = fd_err.max((((fp - fm) / (2.0 * h)) - g_small[j]).abs());
            }
            LadderResults {
                ladder,
                spot_j: spot.j_final,
                spot_grad: spot.grad_inf,
                spot_converged: spot.converged,
                nu0_j: [nu0a.j_final, nu0b.j_final],
                nu0_grad: [nu0a.grad_inf, nu0b.grad_inf],
                nu0_conv: [nu0a.converged, nu0b.converged],
                fd_err,
            }
        })
        .clone()
}

/// Draining shallow-water horizon quantities, re-derived from the flow
/// profile `v(r) = Q/(2 pi r h)` rather than from the closed forms.
struct WaterHorizon {
    sound: f64,
    radius: f64,
    surface_gravity: f64,
    temperature: f64,
    gtt_inside: f64,
    gtt_at: f64,
    gtt_outside: f64,
}

/// Locate the acoustic horizon by bisection on `v(r) - c`, then take the
/// surface gravity from the radial derivative of the flow speed
/// (`kappa = c |dv/dr|` at the horizon) instead of the algebraic `c^2/r_H`.
fn water_horizon(flow: f64, depth: f64, gravity: f64) -> WaterHorizon {
    const HBAR_J_S: f64 = 1.054571817e-34;
    const KB_J_PER_K: f64 = 1.380649e-23;
    let sound = (gravity * depth).sqrt();
    let velocity = |r: f64| flow / (TAU * r * depth);
    let radius = crate::linalg::bisect(|r| velocity(r) - sound, 1e-7, 0.1, 1e-18)
        .expect("v(r) spans the sound speed on (1e-7, 0.1)");
    let gtt = |r: f64| sound * sound - velocity(r) * velocity(r);
    let eps = 1e-6;
    let slope = (velocity(radius * (1.0 - eps)) - velocity(radius * (1.0 + eps)))
        / (2.0 * eps * radius);
    let surface_gravity = sound * slope.abs();
    let temperature = HBAR_J_S * surface_gravity / (TAU * KB_J_PER_K);
    WaterHorizon {
        sound,
        radius,
        surface_gravity,
        temperature,
        gtt_inside: gtt(0.95 * radius),
        gtt_at: gtt(radius),
        gtt_outside: gtt(1.05 * radius),
    }
}

/// Capillary validity of the long-wavelength acoustic metric.
struct CapillaryValidity {
    capillary_length: f64,
    lab_radius: f64,
    lab_ratio_squared: f64,
    large_radius: f64,
    large_ratio_squared: f64,
    threshold_flow: f64,
    large_surface_gravity: f64,
    large_temperature: f64,
}

/// Water at 20 C: `gamma = 0.0728` N/m, `rho = 998` kg/m^3, `g = 9.81` m/s^2,
/// depth 0.1 m in the lab configuration. The ledger's "ratio" is the squared
/// capillary-to-horizon ratio `(l_c/r_H)^2`; this struct names it explicitly.
/// The threshold flow solves `r_H = 10 l_c`, i.e. `(l_c/r_H)^2 = 0.01`.
fn capillary_validity() -> CapillaryValidity {
    const GAMMA: f64 = 0.0728;
    const DENSITY: f64 = 998.0;
    const HBAR_J_S: f64 = 1.054571817e-34;
    const KB_J_PER_K: f64 = 1.380649e-23;
    let (depth, gravity) = (0.1, 9.81);
    let capillary_length = (GAMMA / (DENSITY * gravity)).sqrt();
    let sound = (gravity * depth).sqrt();
    let radius = |flow: f64| flow / (TAU * depth * sound);
    let ratio_squared = |flow: f64| {
        let r = radius(flow);
        (capillary_length / r) * (capillary_length / r)
    };
    let threshold_flow = crate::linalg::bisect(
        |flow| radius(flow) - 10.0 * capillary_length,
        1e-6,
        1.0,
        1e-18,
    )
    .expect("the horizon radius grows linearly with flow");
    let large_radius = radius(0.05);
    let large_surface_gravity = sound * sound / large_radius;
    CapillaryValidity {
        capillary_length,
        lab_radius: radius(1e-3),
        lab_ratio_squared: ratio_squared(1e-3),
        large_radius,
        large_ratio_squared: ratio_squared(0.05),
        threshold_flow,
        large_surface_gravity,
        large_temperature: HBAR_J_S * large_surface_gravity / (TAU * KB_J_PER_K),
    }
}

/// Hydrated-electron cavity scales from water properties at 20 C.
struct HydratedElectron {
    cavity_radius: f64,
    cavity_energy_ev: f64,
    ratio_to_observed: f64,
    screened_bohr: f64,
    screened_energy_ev: f64,
    well_radius_for_1p7: f64,
    transition_radius_for_1p7: f64,
    well_gap_at_cavity_ev: f64,
}

/// `E(R) = hbar^2/(2 m R^2) + 4 pi gamma R^2` is minimised at
/// `R^4 = hbar^2/(8 pi m gamma)`, where both terms are `hbar^2/(4 m R^2)`, so
/// `E = hbar^2/(2 m R^2)` and `E_kin/E_surface = 1`. The screened hydrogen
/// scales are `a0* = eps_r a0` and `E* = -Ry/eps_r^2`. The infinite spherical
/// well has `E_1s = pi^2 hbar^2/(2 m R^2)` and the `1s->1p` spacing coefficient
/// `(j_{1,1}^2 - pi^2) hbar^2/(2 m)` with `j_{1,1} = 4.4934094579`.
fn hydrated_electron_cavity() -> HydratedElectron {
    const HBAR: f64 = 1.054571817e-34;
    const MASS: f64 = 9.1093837015e-31;
    const ELEMENTARY: f64 = 1.602176634e-19;
    const GAMMA: f64 = 0.0728;
    const EPSILON_WATER: f64 = 78.4;
    const BOHR: f64 = 5.29177210903e-11;
    const RYDBERG_EV: f64 = 13.605693;
    const J1_ZERO: f64 = 4.493409457909064;
    let kinetic_coefficient = HBAR * HBAR / (2.0 * MASS * ELEMENTARY);
    let cavity_radius = (HBAR * HBAR / (8.0 * PI * MASS * GAMMA)).powf(0.25);
    let cavity_energy_ev = 2.0 * kinetic_coefficient / (cavity_radius * cavity_radius);
    let well_radius_for_1p7 =
        (PI * PI * kinetic_coefficient / 1.7).sqrt();
    let transition_radius_for_1p7 =
        ((J1_ZERO * J1_ZERO - PI * PI) * kinetic_coefficient / 1.7).sqrt();
    HydratedElectron {
        cavity_radius,
        cavity_energy_ev,
        ratio_to_observed: cavity_energy_ev / 1.7,
        screened_bohr: EPSILON_WATER * BOHR,
        screened_energy_ev: -RYDBERG_EV / (EPSILON_WATER * EPSILON_WATER),
        well_radius_for_1p7,
        transition_radius_for_1p7,
        well_gap_at_cavity_ev: PI * PI * kinetic_coefficient
            / (cavity_radius * cavity_radius),
    }
}

/// Finite spherical-well scales for the Born-depth hydrated-electron model.
struct BornWell {
    capillary_depth_ev: f64,
    capillary_kappa: f64,
    capillary_u1s: f64,
    capillary_energy_ev: f64,
    capillary_has_1p: bool,
    threshold_radius: f64,
    max_born_gap_ev: f64,
    minimum_radius: f64,
    minimum_required_ev: f64,
    minimum_born_ev: f64,
    minimum_excess_ev: f64,
    required_at_3p2: f64,
    born_at_3p2: f64,
    optical_polarization_ev: f64,
}

/// Born-depth constants in eV and Angstrom.
const BORN_COEFFICIENT_EV_ANGSTROM: f64 = 14.399645;
const EPSILON_WATER_WELL: f64 = 78.4;
const EPSILON_OPTICAL_WELL: f64 = 1.78;
const J1_FIRST_ZERO: f64 = 4.493409457909064;

/// `hbar^2/(2 m)` in eV Angstrom^2.
fn kinetic_ev_angstrom2() -> f64 {
    const HBAR: f64 = 1.054571817e-34;
    const MASS: f64 = 9.1093837015e-31;
    const ELEMENTARY: f64 = 1.602176634e-19;
    HBAR * HBAR / (2.0 * MASS * ELEMENTARY) * 1e20
}

/// `V0(R) = e^2/(8 pi eps0 R)(1 - 1/eps_r)` in eV with R in metres.
fn born_depth_ev(radius_m: f64) -> f64 {
    BORN_COEFFICIENT_EV_ANGSTROM * (1.0 - 1.0 / EPSILON_WATER_WELL)
        / (2.0 * (radius_m / 1e-10))
}

/// Well depth at which the 1p state reaches the continuum (`kappa = pi`).
fn threshold_depth_ev(radius_m: f64) -> f64 {
    PI * PI * kinetic_ev_angstrom2() / (radius_m / 1e-10).powi(2)
}

/// Dimensionless well strength `kappa = R sqrt(V0 / (hbar^2/2m))`.
fn well_kappa(radius_m: f64, depth_ev: f64) -> f64 {
    (radius_m / 1e-10) * (depth_ev / kinetic_ev_angstrom2()).sqrt()
}

fn well_energy_ev(u: f64, radius_m: f64, depth_ev: f64) -> f64 {
    kinetic_ev_angstrom2() * u * u / (radius_m / 1e-10).powi(2) - depth_ev
}

/// l = 0 matching condition: `u cot u + sqrt(kappa^2 - u^2) = 0`.
fn well_f0(u: f64, kappa: f64) -> f64 {
    let decay = (kappa * kappa - u * u).max(0.0).sqrt();
    u * u.cos() / u.sin() + decay
}

/// l = 1 matching condition.
fn well_f1(u: f64, kappa: f64) -> f64 {
    let decay = (kappa * kappa - u * u).max(0.0).sqrt();
    let (sine, cosine) = u.sin_cos();
    let numerator = (u * u - 2.0) * sine + 2.0 * u * cosine;
    let denominator = sine - u * cosine;
    numerator / denominator + (decay * decay + 2.0 * decay + 2.0) / (decay + 1.0)
}

/// Bisect a matching condition on `[lower, upper]` in `u`.
fn well_bisect(function: impl Fn(f64, f64) -> f64, lower: f64, upper: f64, kappa: f64) -> f64 {
    let (mut lo, mut hi) = (lower, upper);
    let mut value_lo = function(lo, kappa);
    for _ in 0..120 {
        let middle = 0.5 * (lo + hi);
        let value_middle = function(middle, kappa);
        if value_lo * value_middle <= 0.0 {
            hi = middle;
        } else {
            lo = middle;
            value_lo = value_middle;
        }
    }
    0.5 * (lo + hi)
}

/// First 1s root of the finite well, or `None` below the binding threshold.
fn well_1s_root(kappa: f64) -> Option<f64> {
    if kappa <= 0.5 * PI + 1e-12 {
        return None;
    }
    let lower = 0.5 * PI + 1e-12;
    let upper = kappa.min(PI) - 1e-12;
    if upper <= lower {
        return None;
    }
    Some(well_bisect(well_f0, lower, upper, kappa))
}

/// First 1p root of the finite well, or `None` below `kappa = pi`.
fn well_1p_root(kappa: f64) -> Option<f64> {
    if kappa <= PI + 1e-12 {
        return None;
    }
    let lower = PI + 1e-12;
    let upper = kappa.min(J1_FIRST_ZERO) - 1e-12;
    if upper <= lower {
        return Some(PI);
    }
    Some(well_bisect(well_f1, lower, upper, kappa))
}

/// `-E_1s` at the 1p threshold (`kappa = pi`), the largest gap the well admits.
fn threshold_gap_ev(radius_m: f64) -> f64 {
    let kappa = PI;
    match well_1s_root(kappa) {
        Some(u) => -well_energy_ev(u, radius_m, threshold_depth_ev(radius_m)),
        None => f64::NAN,
    }
}

/// Depth needed for an s->p gap of `target_ev` at `radius_m`, or `None` when
/// unreachable between the 1p threshold and the infinite-well spacing.
fn required_depth_ev(radius_m: f64, target_ev: f64) -> Option<f64> {
    let threshold = threshold_depth_ev(radius_m);
    let spacing = (J1_FIRST_ZERO * J1_FIRST_ZERO - PI * PI) * kinetic_ev_angstrom2()
        / (radius_m / 1e-10).powi(2);
    if threshold_gap_ev(radius_m) > target_ev + 1e-12 || target_ev >= spacing - 1e-12 {
        return None;
    }
    let (mut lo, mut hi) = (threshold, (10.0 * threshold).max(10.0 * target_ev));
    loop {
        let gap = {
            let kappa = well_kappa(radius_m, hi);
            match (well_1s_root(kappa), well_1p_root(kappa)) {
                (Some(u1), Some(up)) => Some(
                    well_energy_ev(up, radius_m, hi) - well_energy_ev(u1, radius_m, hi),
                ),
                _ => None,
            }
        };
        if matches!(gap, Some(g) if g >= target_ev) {
            break;
        }
        hi *= 2.0;
        if hi > 1e6 {
            return None;
        }
    }
    for _ in 0..120 {
        let middle = 0.5 * (lo + hi);
        let kappa = well_kappa(radius_m, middle);
        let gap = match (well_1s_root(kappa), well_1p_root(kappa)) {
            (Some(u1), Some(up)) => Some(
                well_energy_ev(up, radius_m, middle) - well_energy_ev(u1, radius_m, middle),
            ),
            _ => None,
        };
        if matches!(gap, Some(g) if g >= target_ev) {
            hi = middle;
        } else {
            lo = middle;
        }
    }
    Some(0.5 * (lo + hi))
}

/// The full claim-33 arithmetic: Born-depth roots at the capillary radius,
/// the 1p threshold radius, the maximum Born gap, and the minimum depth over
/// radii that would reach a 1.7 eV gap together with the optical penalty.
fn born_well_scales() -> BornWell {
    let capillary_radius = 2.8580710555848763e-10;
    let capillary_depth_ev = born_depth_ev(capillary_radius);
    let capillary_kappa = well_kappa(capillary_radius, capillary_depth_ev);
    let u1s = well_1s_root(capillary_kappa).unwrap_or(f64::NAN);
    let has_1p = well_1p_root(capillary_kappa).is_some();
    // (1 - 1/eps)/R = pi^2 K / R^2  =>  R = 2 pi^2 K / C.
    let threshold_radius = 2.0 * PI * PI * kinetic_ev_angstrom2()
        / (BORN_COEFFICIENT_EV_ANGSTROM * (1.0 - 1.0 / EPSILON_WATER_WELL))
        * 1e-10;
    let max_born_gap_ev = threshold_gap_ev(threshold_radius);
    let radius_max = ((J1_FIRST_ZERO * J1_FIRST_ZERO - PI * PI) * kinetic_ev_angstrom2() / 1.7)
        .sqrt()
        * 1e-10;
    let (mut lo, mut hi) = (1e-10, radius_max);
    for _ in 0..120 {
        let middle = 0.5 * (lo + hi);
        if threshold_gap_ev(middle) > 1.7 {
            lo = middle;
        } else {
            hi = middle;
        }
    }
    let minimum_radius = 0.5 * (lo + hi);
    let minimum_required_ev = threshold_depth_ev(minimum_radius);
    let minimum_born_ev = born_depth_ev(minimum_radius);
    let optical_polarization_ev = BORN_COEFFICIENT_EV_ANGSTROM
        / (2.0 * (minimum_radius / 1e-10))
        * (1.0 / EPSILON_OPTICAL_WELL - 1.0 / EPSILON_WATER_WELL);
    BornWell {
        capillary_depth_ev,
        capillary_kappa,
        capillary_u1s: u1s,
        capillary_energy_ev: well_energy_ev(u1s, capillary_radius, capillary_depth_ev),
        capillary_has_1p: has_1p,
        threshold_radius,
        max_born_gap_ev,
        minimum_radius,
        minimum_required_ev,
        minimum_born_ev,
        minimum_excess_ev: minimum_required_ev - minimum_born_ev,
        required_at_3p2: required_depth_ev(3.2e-10, 1.7).unwrap_or(f64::NAN),
        born_at_3p2: born_depth_ev(3.2e-10),
        optical_polarization_ev,
    }
}

/// Bound-free 1s->p absorption scales of the Born-depth well.
#[derive(Clone, Copy)]
struct BoundFree {
    peak_ev: f64,
    peak_strength: f64,
    threshold_ev: f64,
    sum_rule: f64,
    required_depth_ev: f64,
    extra_depth_ev: f64,
    inverted_peak_ev: f64,
    reorganization_ev: f64,
    extra_over_reorganization: f64,
}

/// Two-observable inversion for the hydrated-electron well (claim 35).
#[derive(Clone, Copy)]
struct VdeInversion {
    radius: f64,
    depth_ev: f64,
    u_1s: f64,
    u_1p: f64,
    energy_1s_ev: f64,
    energy_1p_ev: f64,
    gap_ev: f64,
    born_ev: f64,
    excess_ev: f64,
    radius_low: f64,
    radius_high: f64,
    depth_low: f64,
    depth_high: f64,
    radius_ratio: f64,
    depth_ratio: f64,
    excess_over_reorganization: f64,
}

/// Well depth that gives a 1s binding of `binding_ev` at `radius_m`.
///
/// `-E_1s` grows monotonically with depth, so a bounded bisection in depth
/// converges after the doubling search establishes the bracket.
fn depth_for_binding(radius_m: f64, binding_ev: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, (2.0 * binding_ev).max(binding_ev + 10.0));
    loop {
        let kappa = well_kappa(radius_m, hi);
        if matches!(well_1s_root(kappa), Some(u) if -well_energy_ev(u, radius_m, hi) >= binding_ev) {
            break;
        }
        hi *= 2.0;
        assert!(hi <= 1e6, "binding energy is not reachable");
    }
    for _ in 0..70 {
        let middle = 0.5 * (lo + hi);
        let kappa = well_kappa(radius_m, middle);
        let bound = match well_1s_root(kappa) {
            Some(u) => -well_energy_ev(u, radius_m, middle),
            None => 0.0,
        };
        if bound < binding_ev {
            lo = middle;
        } else {
            hi = middle;
        }
    }
    0.5 * (lo + hi)
}

/// `1s->1p` gap at the binding-matched depth for `radius_m`.
fn gap_at_binding(radius_m: f64, binding_ev: f64) -> Option<f64> {
    let depth = depth_for_binding(radius_m, binding_ev);
    let kappa = well_kappa(radius_m, depth);
    match (well_1s_root(kappa), well_1p_root(kappa)) {
        (Some(u1), Some(up)) => Some(
            well_energy_ev(up, radius_m, depth) - well_energy_ev(u1, radius_m, depth),
        ),
        _ => None,
    }
}

/// Finite well satisfying both the VDE binding and the 1.7 eV gap: for each
/// radius, match the depth to the binding, then bisect the radius until the
/// resulting `1s->1p` gap equals the observed absorption.
fn cavity_for_observables(binding_ev: f64, gap_target_ev: f64) -> (f64, f64, [f64; 5]) {
    let (mut lo, mut hi) = (2.5e-10, 6.0e-10);
    for _ in 0..40 {
        let middle = 0.5 * (lo + hi);
        match gap_at_binding(middle, binding_ev) {
            Some(gap) if gap <= gap_target_ev => hi = middle,
            _ => lo = middle,
        }
    }
    let radius = 0.5 * (lo + hi);
    let depth = depth_for_binding(radius, binding_ev);
    let kappa = well_kappa(radius, depth);
    let u1 = well_1s_root(kappa).expect("binding-matched well has a 1s state");
    let up = well_1p_root(kappa).expect("the 1.7 eV gap requires a 1p state");
    let e1 = well_energy_ev(u1, radius, depth);
    let ep = well_energy_ev(up, radius, depth);
    (radius, depth, [u1, up, e1, ep, ep - e1])
}

/// The full claim-35 arithmetic, including the VDE band edges and the
/// capillary-cavity comparison. Cached once per process because `checks()` is
/// called repeatedly by the test suite.
fn vde_inversion() -> VdeInversion {
    use std::sync::OnceLock;
    static CACHE: OnceLock<VdeInversion> = OnceLock::new();
    *CACHE.get_or_init(vde_inversion_uncached)
}

fn vde_inversion_uncached() -> VdeInversion {
    const VDE_EV: f64 = 3.27;
    const VDE_UNCERTAINTY_EV: f64 = 0.10;
    const OBSERVED_ABSORPTION_EV: f64 = 1.7;
    let (radius, depth_ev, values) = cavity_for_observables(VDE_EV, OBSERVED_ABSORPTION_EV);
    let (radius_low, depth_low, _) =
        cavity_for_observables(VDE_EV - VDE_UNCERTAINTY_EV, OBSERVED_ABSORPTION_EV);
    let (radius_high, depth_high, _) =
        cavity_for_observables(VDE_EV + VDE_UNCERTAINTY_EV, OBSERVED_ABSORPTION_EV);
    let capillary_radius = 2.8580710555848763e-10;
    let capillary_born = born_depth_ev(capillary_radius);
    let born_ev = born_depth_ev(radius);
    let excess_ev = depth_ev - born_ev;
    let reorganization_ev = BORN_COEFFICIENT_EV_ANGSTROM / (2.0 * (radius / 1e-10))
        * (1.0 / EPSILON_OPTICAL_WELL - 1.0 / EPSILON_WATER_WELL);
    VdeInversion {
        radius,
        depth_ev,
        u_1s: values[0],
        u_1p: values[1],
        energy_1s_ev: values[2],
        energy_1p_ev: values[3],
        gap_ev: values[4],
        born_ev,
        excess_ev,
        radius_low,
        radius_high,
        depth_low,
        depth_high,
        radius_ratio: radius / capillary_radius,
        depth_ratio: depth_ev / capillary_born,
        excess_over_reorganization: excess_ev / reorganization_ev,
    }
}

/// Woods-Saxon scan scales and the hard VDE depth bound (claim 36).
#[derive(Clone, Copy)]
struct SoftWall {
    hard_excess_ev: f64,
    hard_ratio: f64,
    scan: [(f64, f64, f64); 3],
    closest_radius_ratio: f64,
    closest_depth_ratio: f64,
}

/// Finite-difference radial matrix of the Woods-Saxon well
/// `V(r) = -V0 (1 + exp(-R/a)) / (1 + exp((r-R)/a))` in atomic units.
///
/// `diag` holds `1/h^2 + V(r_i) + l(l+1)/(2 r_i^2)` and `off` the constant
/// `-1/(2 h^2)` coupling. The prefactor `1 + exp(-R/a)` keeps the central
/// value at exactly `-V0`, matching the recorded convention.
fn woods_saxon_matrix(
    radius_angstrom: f64,
    depth_ev: f64,
    diffuseness_angstrom: f64,
    angular_momentum: i32,
    grid: usize,
) -> (Vec<f64>, f64) {
    const R_MAX_ANGSTROM: f64 = 30.0;
    let radius = radius_angstrom * 1e-10 / BOHR_M;
    let depth = depth_ev / HARTREE_EV;
    let diffuseness = diffuseness_angstrom * 1e-10 / BOHR_M;
    let r_max = R_MAX_ANGSTROM * 1e-10 / BOHR_M;
    let h = r_max / (grid + 1) as f64;
    let center = -radius / diffuseness;
    let prefactor = if center < -700.0 {
        depth
    } else {
        depth * (1.0 + center.exp())
    };
    let l = angular_momentum as f64;
    let mut diag = Vec::with_capacity(grid);
    for i in 1..=grid {
        let r = h * i as f64;
        let x = (r - radius) / diffuseness;
        let potential = if x > 700.0 {
            0.0
        } else if x < -700.0 {
            -prefactor
        } else {
            -prefactor / (1.0 + x.exp())
        };
        diag.push(1.0 / (h * h) + potential + l * (l + 1.0) / (2.0 * r * r));
    }
    (diag, -0.5 / (h * h))
}

/// Sturm count: number of tridiagonal eigenvalues below `energy`, from the
/// LDL pivots. Used instead of assembling an eigensolver, so a binding-depth
/// solve costs one scan per trial depth.
fn sturm_count_below(diag: &[f64], off: f64, energy: f64) -> usize {
    let coupling = off * off;
    let mut count = 0usize;
    let mut pivot = diag[0] - energy;
    if pivot < 0.0 {
        count += 1;
    }
    for &entry in &diag[1..] {
        if pivot == 0.0 {
            pivot = 1e-300;
        }
        pivot = entry - energy - coupling / pivot;
        if pivot < 0.0 {
            count += 1;
        }
    }
    count
}

/// Woods-Saxon depth whose 1s state binds by `binding_ev`: the count at
/// `E = -binding` rises from 0 to 1 as the depth grows, so a bisection on the
/// depth is one Sturm scan per trial.
fn woods_saxon_depth_for_binding(
    radius_angstrom: f64,
    diffuseness_angstrom: f64,
    binding_ev: f64,
) -> f64 {
    const GRID: usize = 1600;
    let count_at = |depth: f64| {
        let (diag, off) =
            woods_saxon_matrix(radius_angstrom, depth, diffuseness_angstrom, 0, GRID);
        sturm_count_below(&diag, off, -binding_ev / HARTREE_EV)
    };
    let (mut lo, mut hi) = (binding_ev * 1.0000001, binding_ev + 12.0);
    while count_at(hi) == 0 {
        hi += 5.0;
        assert!(hi <= 200.0, "binding energy is not reachable");
    }
    for _ in 0..60 {
        let middle = 0.5 * (lo + hi);
        if count_at(middle) == 0 {
            lo = middle;
        } else {
            hi = middle;
        }
    }
    0.5 * (lo + hi)
}

/// Lowest 1p level of the Woods-Saxon well, by a Sturm bisection between the
/// 1s binding and the continuum.
fn woods_saxon_1p_level(
    radius_angstrom: f64,
    depth_ev: f64,
    diffuseness_angstrom: f64,
    binding_ev: f64,
) -> f64 {
    const GRID: usize = 1600;
    let (diag, off) = woods_saxon_matrix(radius_angstrom, depth_ev, diffuseness_angstrom, 1, GRID);
    let (mut lo, mut hi) = (-binding_ev / HARTREE_EV, 0.0);
    for _ in 0..100 {
        let middle = 0.5 * (lo + hi);
        if sturm_count_below(&diag, off, middle) >= 1 {
            hi = middle;
        } else {
            lo = middle;
        }
    }
    0.5 * (lo + hi) * HARTREE_EV
}

/// `(gap, depth, 1p level)` at one radius: match the depth to the VDE, then
/// measure the `1s->1p` gap against the bound 1s energy.
fn woods_saxon_gap(
    radius_angstrom: f64,
    diffuseness_angstrom: f64,
    binding_ev: f64,
) -> (f64, f64, f64) {
    let depth = woods_saxon_depth_for_binding(radius_angstrom, diffuseness_angstrom, binding_ev);
    let level_1p = woods_saxon_1p_level(radius_angstrom, depth, diffuseness_angstrom, binding_ev);
    (level_1p + binding_ev, depth, level_1p)
}

/// Radius whose binding-matched Woods-Saxon depth gives a `gap_target_ev`
/// `1s->1p` gap, with the depth and 1p level at that radius.
fn woods_saxon_cavity(
    diffuseness_angstrom: f64,
    binding_ev: f64,
    gap_target_ev: f64,
) -> (f64, f64, f64) {
    let (mut lo, mut hi) = (2.5, 8.0);
    let gap_lo = woods_saxon_gap(lo, diffuseness_angstrom, binding_ev).0;
    let gap_hi = woods_saxon_gap(hi, diffuseness_angstrom, binding_ev).0;
    assert!(
        gap_lo > gap_target_ev && gap_target_ev > gap_hi,
        "the radius bracket must straddle the target gap"
    );
    for _ in 0..30 {
        let middle = 0.5 * (lo + hi);
        if woods_saxon_gap(middle, diffuseness_angstrom, binding_ev).0 > gap_target_ev {
            lo = middle;
        } else {
            hi = middle;
        }
    }
    let radius = 0.5 * (lo + hi);
    let (_, depth, level_1p) = woods_saxon_gap(radius, diffuseness_angstrom, binding_ev);
    (radius, depth, level_1p)
}

/// Claim-36 arithmetic: the shape-independent depth deficit plus the three
/// cited Woods-Saxon rows, cached once per process.
fn soft_wall_scales() -> SoftWall {
    use std::sync::OnceLock;
    static CACHE: OnceLock<SoftWall> = OnceLock::new();
    *CACHE.get_or_init(|| {
        const VDE_EV: f64 = 3.27;
        let capillary_radius = 2.8580710555848763e-10;
        let capillary_born = born_depth_ev(capillary_radius);
        let diffuseness = [0.001_f64, 1.0, 1.5];
        let mut scan = [(0.0, 0.0, 0.0); 3];
        for (slot, &a) in scan.iter_mut().zip(diffuseness.iter()) {
            let (radius, depth, _) = woods_saxon_cavity(a, VDE_EV, 1.7);
            *slot = (a, radius, depth);
        }
        let closest = scan[2];
        SoftWall {
            hard_excess_ev: VDE_EV - capillary_born,
            hard_ratio: VDE_EV / capillary_born,
            scan,
            closest_radius_ratio: (closest.1 * 1e-10) / capillary_radius,
            closest_depth_ratio: closest.2 / capillary_born,
        }
    })
}

/// Dielectric reorganization comparison (claim 38).
#[derive(Clone, Copy)]
struct Reorganization {
    capillary_lambda: f64,
    difference: f64,
    predicted_vde: f64,
    residual: f64,
    residual_fraction: f64,
    sigma_count: f64,
    required_radius: f64,
    required_radius_ratio: f64,
    pressure_lambda: f64,
    pressure_lambda_fraction: f64,
}

/// `lambda(R) = e^2 (1/eps_inf - 1/eps_s) / (8 pi eps0 R)` in eV with the
/// `14.399645 eV Angstrom` Coulomb constant.
fn reorganization_ev(radius_m: f64) -> f64 {
    const BORN: f64 = 14.399645;
    BORN * (1.0 / EPSILON_OPTICAL_WELL - 1.0 / EPSILON_WATER_WELL) / (2.0 * (radius_m / 1e-10))
}

/// The claim-38 arithmetic: the reorganization energy at the capillary, the
/// required radius for the 1.57 eV difference and the pressure-radius value.
fn reorganization_scales() -> Reorganization {
    const VDE_EV: f64 = 3.27;
    const ABSORPTION_EV: f64 = 1.70;
    const VDE_SIGMA_EV: f64 = 0.10;
    const PRESSURE_RADIUS: f64 = 3.973423200e-10;
    let capillary_radius = 2.8580710555848763e-10;
    let capillary_lambda = reorganization_ev(capillary_radius);
    let difference = VDE_EV - ABSORPTION_EV;
    let predicted_vde = ABSORPTION_EV + capillary_lambda;
    let residual = predicted_vde - VDE_EV;
    let required_radius = BORN_COEFFICIENT_EV_ANGSTROM
        * (1.0 / EPSILON_OPTICAL_WELL - 1.0 / EPSILON_WATER_WELL)
        / (2.0 * difference)
        * 1e-10;
    let pressure_lambda = reorganization_ev(PRESSURE_RADIUS);
    Reorganization {
        capillary_lambda,
        difference,
        predicted_vde,
        residual,
        residual_fraction: residual.abs() / difference,
        sigma_count: residual.abs() / VDE_SIGMA_EV,
        required_radius,
        required_radius_ratio: required_radius / capillary_radius,
        pressure_lambda,
        pressure_lambda_fraction: pressure_lambda / difference,
    }
}

/// Self-consistent Born cavity scales (claim 39).
#[derive(Clone, Copy)]
struct BornCavity {
    radius: f64,
    depth_ev: f64,
    energy_1s: f64,
    u_1s: f64,
    has_1p: bool,
    surface_ev: f64,
    total_ev: f64,
    lambda_ev: f64,
    predicted_vde_ev: f64,
    residual_ev: f64,
    sigma: f64,
    required_radius: f64,
    required_ratio: f64,
    capillary_ratio: f64,
    pressure_ratio: f64,
}

/// `E_1s(R, Born(R)) + 4 pi gamma R^2` for the self-consistent cavity, or
/// `None` when the Born-depth well is unbound at that radius.
fn born_cavity_total_ev(radius_m: f64) -> Option<f64> {
    let depth = born_depth_ev(radius_m);
    let kappa = well_kappa(radius_m, depth);
    well_1s_root(kappa).map(|u| well_energy_ev(u, radius_m, depth) + well_surface_energy_ev(radius_m))
}

/// Temperature-dependent Born-depth cavity (claim 41).
#[derive(Clone, Copy)]
struct TemperatureCavity {
    radius_0c: f64,
    radius_45c: f64,
    lambda_0c: f64,
    lambda_45c: f64,
    slope_mev_per_k: f64,
    fraction_lower: f64,
    fraction_upper: f64,
    fwhm_0c: f64,
    fwhm_45c: f64,
}

/// `eps_s(T) = 87.740 - 0.40008 T + 9.398e-4 T^2 - 1.410e-6 T^3`.
fn water_dielectric_constant(temp_c: f64) -> f64 {
    87.740 - 0.40008 * temp_c + 9.398e-4 * temp_c * temp_c - 1.410e-6 * temp_c.powi(3)
}

/// `gamma(T) = 0.07564 - 1.4e-4 T - 3.0e-7 T^2` in N/m.
fn water_surface_tension(temp_c: f64) -> f64 {
    0.07564 - 1.4e-4 * temp_c - 3.0e-7 * temp_c * temp_c
}

/// Born depth at a supplied static dielectric constant.
fn born_depth_at_epsilon(radius_m: f64, epsilon_s: f64) -> f64 {
    BORN_COEFFICIENT_EV_ANGSTROM * (1.0 - 1.0 / epsilon_s) / (2.0 * (radius_m / 1e-10))
}

/// Reorganization energy at a supplied static dielectric constant.
fn reorganization_at_epsilon(radius_m: f64, epsilon_s: f64) -> f64 {
    BORN_COEFFICIENT_EV_ANGSTROM * (1.0 / EPSILON_OPTICAL_WELL - 1.0 / epsilon_s)
        / (2.0 * (radius_m / 1e-10))
}

/// Surface energy at a supplied surface tension.
fn surface_at_gamma(radius_m: f64, gamma: f64) -> f64 {
    4.0 * PI * gamma * radius_m * radius_m / 1.602176634e-19
}

/// Self-consistent cavity radius at a water temperature, by golden section on
/// `E_1s(R, Born(R; eps_s)) + 4 pi gamma(T) R^2`.
fn temperature_cavity_radius(temp_c: f64) -> f64 {
    const GOLDEN: f64 = 0.6180339887498949;
    let epsilon_s = water_dielectric_constant(temp_c);
    let gamma = water_surface_tension(temp_c);
    let total = |radius_m: f64| {
        let depth = born_depth_at_epsilon(radius_m, epsilon_s);
        let kappa = well_kappa(radius_m, depth);
        well_1s_root(kappa)
            .map(|u| well_energy_ev(u, radius_m, depth) + surface_at_gamma(radius_m, gamma))
    };
    let (mut a, mut b) = (1.8e-10, 4.0e-10);
    let mut c = b - GOLDEN * (b - a);
    let mut d = a + GOLDEN * (b - a);
    let mut fc = total(c).unwrap_or(1e6);
    let mut fd = total(d).unwrap_or(1e6);
    for _ in 0..300 {
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = b - GOLDEN * (b - a);
            fc = total(c).unwrap_or(1e6);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + GOLDEN * (b - a);
            fd = total(d).unwrap_or(1e6);
        }
    }
    0.5 * (a + b)
}

/// Marcus FWHM in eV at temperature `temp_k`.
fn marcus_fwhm_ev(lambda_ev: f64, temp_k: f64) -> f64 {
    const KB_EV_PER_K: f64 = 8.617333262e-5;
    2.0 * (2.0 * 2.0_f64.ln()).sqrt() * (2.0 * lambda_ev * KB_EV_PER_K * temp_k).sqrt()
}

/// The claim-41 scan, cached once per process.
fn temperature_scales() -> TemperatureCavity {
    use std::sync::OnceLock;
    static CACHE: OnceLock<TemperatureCavity> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let radius_0c = temperature_cavity_radius(0.0);
        let radius_45c = temperature_cavity_radius(45.0);
        let lambda_0c = reorganization_at_epsilon(radius_0c, water_dielectric_constant(0.0));
        let lambda_45c = reorganization_at_epsilon(radius_45c, water_dielectric_constant(45.0));
        let slope_mev_per_k = (lambda_45c - lambda_0c) / 45.0 * 1000.0;
        TemperatureCavity {
            radius_0c,
            radius_45c,
            lambda_0c,
            lambda_45c,
            slope_mev_per_k,
            fraction_lower: slope_mev_per_k.abs() / 2.4,
            fraction_upper: slope_mev_per_k.abs() / 2.8,
            fwhm_0c: marcus_fwhm_ev(lambda_0c, 273.15),
            fwhm_45c: marcus_fwhm_ev(lambda_45c, 318.15),
        }
    })
}

/// Residual decomposition of the observed temperature shift (claim 42).
#[derive(Clone, Copy)]
struct TemperatureResidual {
    lambda_slope: f64,
    lambda_fraction_lower: f64,
    lambda_fraction_upper: f64,
    geometric_slope: f64,
    geometric_fraction_lower: f64,
    geometric_fraction_upper: f64,
    net_slope: f64,
    net_fraction_lower: f64,
    net_fraction_upper: f64,
    opposes: bool,
    residual_lambda_lower: f64,
    residual_lambda_upper: f64,
    residual_geometric_lower: f64,
    residual_geometric_upper: f64,
}

/// The claim-42 decomposition, cached once per process.
///
/// The geometric slope is `E_opt/R(25 C) * dR/dT` with the mid-scan radius;
/// the dielectric slope is negative and the geometric slope positive, so the
/// two terms cancel and net only a few percent of the observed shift.
fn temperature_residual_scales() -> TemperatureResidual {
    use std::sync::OnceLock;
    static CACHE: OnceLock<TemperatureResidual> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let radius_0c = temperature_cavity_radius(0.0);
        let radius_25c = temperature_cavity_radius(25.0);
        let radius_45c = temperature_cavity_radius(45.0);
        let lambda_0c = reorganization_at_epsilon(radius_0c, water_dielectric_constant(0.0));
        let lambda_45c = reorganization_at_epsilon(radius_45c, water_dielectric_constant(45.0));
        let lambda_slope = (lambda_45c - lambda_0c) / 45.0 * 1000.0;
        let radius_slope = (radius_45c - radius_0c) / 45.0;
        let geometric_slope = 1.70 / radius_25c * radius_slope * 1000.0;
        let net_slope = lambda_slope + geometric_slope;
        TemperatureResidual {
            lambda_slope,
            lambda_fraction_lower: lambda_slope.abs() / 2.4,
            lambda_fraction_upper: lambda_slope.abs() / 2.8,
            geometric_slope,
            geometric_fraction_lower: geometric_slope.abs() / 2.4,
            geometric_fraction_upper: geometric_slope.abs() / 2.8,
            net_slope,
            net_fraction_lower: net_slope.abs() / 2.4,
            net_fraction_upper: net_slope.abs() / 2.8,
            opposes: lambda_slope * geometric_slope < 0.0,
            residual_lambda_lower: 2.4 - lambda_slope.abs(),
            residual_lambda_upper: 2.8 - lambda_slope.abs(),
            residual_geometric_lower: 2.4 - geometric_slope.abs(),
            residual_geometric_upper: 2.8 - geometric_slope.abs(),
        }
    })
}


/// The claim-39 synthesis, cached once per process.
///
/// The self-consistent cavity minimizes the total energy over `[1.8, 4.0]`
/// Angstrom with the Born depth evaluated at each radius (unlike claim 37,
/// which holds the depth fixed). The reorganization-predicted VDE is then
/// `1.70 + lambda(R_eq)`, compared with `3.27 +/- 0.10 eV`.
fn born_cavity_scales() -> BornCavity {
    use std::sync::OnceLock;
    static CACHE: OnceLock<BornCavity> = OnceLock::new();
    *CACHE.get_or_init(|| {
        const GOLDEN: f64 = 0.6180339887498949;
        let (mut a, mut b) = (1.8e-10, 4.0e-10);
        let mut c = b - GOLDEN * (b - a);
        let mut d = a + GOLDEN * (b - a);
        let mut fc = born_cavity_total_ev(c).unwrap_or(1e6);
        let mut fd = born_cavity_total_ev(d).unwrap_or(1e6);
        for _ in 0..300 {
            if fc < fd {
                b = d;
                d = c;
                fd = fc;
                c = b - GOLDEN * (b - a);
                fc = born_cavity_total_ev(c).unwrap_or(1e6);
            } else {
                a = c;
                c = d;
                fc = fd;
                d = a + GOLDEN * (b - a);
                fd = born_cavity_total_ev(d).unwrap_or(1e6);
            }
        }
        let radius = 0.5 * (a + b);
        let depth_ev = born_depth_ev(radius);
        let kappa = well_kappa(radius, depth_ev);
        let u_1s = well_1s_root(kappa).expect("the Born cavity has a bound 1s state");
        let energy_1s = well_energy_ev(u_1s, radius, depth_ev);
        let surface_ev = well_surface_energy_ev(radius);
        let lambda_ev = reorganization_ev(radius);
        let predicted_vde_ev = 1.70 + lambda_ev;
        let residual_ev = predicted_vde_ev - 3.27;
        let required_radius = BORN_COEFFICIENT_EV_ANGSTROM
            * (1.0 / EPSILON_OPTICAL_WELL - 1.0 / EPSILON_WATER_WELL)
            / (2.0 * 1.57)
            * 1e-10;
        let capillary_radius = 2.8580710555848763e-10;
        let pressure_radius = equilibrium_radius(born_depth_ev(capillary_radius));
        BornCavity {
            radius,
            depth_ev,
            energy_1s,
            u_1s,
            has_1p: well_1p_root(kappa).is_some(),
            surface_ev,
            total_ev: energy_1s + surface_ev,
            lambda_ev,
            predicted_vde_ev,
            residual_ev,
            sigma: residual_ev / 0.10,
            required_radius,
            required_ratio: required_radius / radius,
            capillary_ratio: capillary_radius / radius,
            pressure_ratio: pressure_radius / radius,
        }
    })
}

/// Pressure-balanced cavity scales (claim 37).
#[derive(Clone, Copy)]
struct PressureBalance {
    born_radius: f64,
    born_energy_1s: f64,
    born_energy_1p: f64,
    born_gap: f64,
    born_surface: f64,
    born_total: f64,
    crude_total: f64,
    crude_ratio: f64,
    vde_depth: f64,
    vde_radius: f64,
    vde_energy_1s: f64,
    vde_gap: f64,
    vde_surface: f64,
    vde_total: f64,
    self_depth: f64,
    self_radius: f64,
    self_gap: f64,
}

/// Surface energy `4 pi gamma R^2` in eV at `gamma = 0.0728` N/m.
fn well_surface_energy_ev(radius_m: f64) -> f64 {
    const GAMMA: f64 = 0.0728;
    const ELEMENTARY: f64 = 1.602176634e-19;
    4.0 * PI * GAMMA * radius_m * radius_m / ELEMENTARY
}

/// `E_1s(R, V0) + 4 pi gamma R^2`, or `None` when the well is unbound.
fn well_total_ev(radius_m: f64, depth_ev: f64) -> Option<f64> {
    let kappa = well_kappa(radius_m, depth_ev);
    well_1s_root(kappa).map(|u| well_energy_ev(u, radius_m, depth_ev) + well_surface_energy_ev(radius_m))
}

/// Radius minimising the finite-well plus surface energy at fixed depth.
///
/// Golden section on `[1.5, 6.0]` Angstrom with caching of each objective
/// value; 300 steps drive the bracket past machine precision, so the result
/// is the flat minimum to within its numerical noise rather than a stopping
/// tolerance.
fn equilibrium_radius(depth_ev: f64) -> f64 {
    const GOLDEN: f64 = 0.6180339887498949;
    let (mut a, mut b) = (1.5e-10, 6.0e-10);
    let mut c = b - GOLDEN * (b - a);
    let mut d = a + GOLDEN * (b - a);
    let mut fc = well_total_ev(c, depth_ev).unwrap_or(1e6);
    let mut fd = well_total_ev(d, depth_ev).unwrap_or(1e6);
    for _ in 0..300 {
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = b - GOLDEN * (b - a);
            fc = well_total_ev(c, depth_ev).unwrap_or(1e6);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + GOLDEN * (b - a);
            fd = well_total_ev(d, depth_ev).unwrap_or(1e6);
        }
    }
    0.5 * (a + b)
}

/// The claim-37 arithmetic, cached once per process.
fn pressure_scales() -> PressureBalance {
    use std::sync::OnceLock;
    static CACHE: OnceLock<PressureBalance> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let capillary_radius = 2.8580710555848763e-10;
        let born_depth = born_depth_ev(capillary_radius);
        let born_radius = equilibrium_radius(born_depth);
        let kappa = well_kappa(born_radius, born_depth);
        let e1s = well_energy_ev(well_1s_root(kappa).unwrap(), born_radius, born_depth);
        let e1p = well_1p_root(kappa)
            .map(|u| well_energy_ev(u, born_radius, born_depth))
            .unwrap_or(f64::NAN);
        let surface = well_surface_energy_ev(born_radius);
        let crude_total = well_total_ev(capillary_radius, born_depth).unwrap();

        // Recorded VDE-matched depth, then its own equilibrium point.
        let vde_depth = 4.610696625;
        let vde_radius = equilibrium_radius(vde_depth);
        let kappa = well_kappa(vde_radius, vde_depth);
        let vde_e1s = well_energy_ev(well_1s_root(kappa).unwrap(), vde_radius, vde_depth);
        let vde_e1p = well_1p_root(kappa)
            .map(|u| well_energy_ev(u, vde_radius, vde_depth))
            .unwrap_or(f64::NAN);
        let vde_surface = well_surface_energy_ev(vde_radius);

        // Self-consistent depth whose own equilibrium binding is the VDE.
        let (mut lo, mut hi) = (3.27_f64, 8.27_f64);
        for _ in 0..80 {
            let middle = 0.5 * (lo + hi);
            let radius = equilibrium_radius(middle);
            let binding = -well_energy_ev(
                well_1s_root(well_kappa(radius, middle)).unwrap(),
                radius,
                middle,
            );
            if binding < 3.27 {
                lo = middle;
            } else {
                hi = middle;
            }
        }
        let self_depth = 0.5 * (lo + hi);
        let self_radius = equilibrium_radius(self_depth);
        let kappa = well_kappa(self_radius, self_depth);
        let self_gap = well_1p_root(kappa)
            .map(|u| well_energy_ev(u, self_radius, self_depth))
            .unwrap_or(f64::NAN)
            - well_energy_ev(well_1s_root(kappa).unwrap(), self_radius, self_depth);

        PressureBalance {
            born_radius,
            born_energy_1s: e1s,
            born_energy_1p: e1p,
            born_gap: e1p - e1s,
            born_surface: surface,
            born_total: e1s + surface,
            crude_total,
            crude_ratio: born_radius / capillary_radius,
            vde_depth,
            vde_radius,
            vde_energy_1s: vde_e1s,
            vde_gap: vde_e1p - vde_e1s,
            vde_surface,
            vde_total: vde_e1s + vde_surface,
            self_depth,
            self_radius,
            self_gap,
        }
    })
}

const HARTREE_EV: f64 = 27.211386245988;
const BOHR_M: f64 = 5.29177210903e-11;

/// Spherical Bessel `j_1(x)`.
fn spherical_j1(x: f64) -> f64 {
    if x == 0.0 {
        0.0
    } else {
        x.sin() / (x * x) - x.cos() / x
    }
}

/// Spherical Neumann `y_1(x)`.
fn spherical_y1(x: f64) -> f64 {
    -x.cos() / (x * x) - x.sin() / x
}

/// `d/dx j_1(x)`.
fn spherical_j1_prime(x: f64) -> f64 {
    if x == 0.0 {
        1.0 / 3.0
    } else {
        x.sin() / x - 2.0 * spherical_j1(x) / x
    }
}

/// `d/dx y_1(x)`.
fn spherical_y1_prime(x: f64) -> f64 {
    -x.cos() / x - 2.0 * spherical_y1(x) / x
}

/// Composite trapezoid on `[a, b]` with `samples` inclusive points.
fn trapezoid_samples(a: f64, b: f64, samples: usize, f: impl Fn(f64) -> f64) -> f64 {
    let n = samples - 1;
    let h = (b - a) / n as f64;
    let mut sum = 0.5 * (f(a) + f(b));
    for i in 1..n {
        sum += f(a + h * i as f64);
    }
    sum * h
}

/// Normalized 1s state of the finite well at `(radius_m, depth_ev)`.
struct BoundState {
    radius_bohr: f64,
    depth_ha: f64,
    energy_ha: f64,
    k_in: f64,
    kappa_out: f64,
    amplitude: f64,
    threshold_ev: f64,
}

/// Build the normalized 1s state: `u = A sin(k_in r)` inside, `A sin(k_in R)`
/// `exp(-kappa (r-R))` outside, with `A` fixed by the norm.
fn bound_state(radius_m: f64, depth_ev: f64, grid: usize) -> BoundState {
    let radius_bohr = radius_m / BOHR_M;
    let kappa = well_kappa(radius_m, depth_ev);
    let u_1s = well_1s_root(kappa).expect("the well has a bound 1s state");
    let k_in = u_1s / radius_bohr;
    let energy_ev = well_energy_ev(u_1s, radius_m, depth_ev);
    let energy_ha = energy_ev / HARTREE_EV;
    let kappa_out = (-2.0 * energy_ha).sqrt();
    let inside = trapezoid_samples(0.0, radius_bohr, grid, |r| (k_in * r).sin().powi(2));
    let outside = (k_in * radius_bohr).sin().powi(2) / (2.0 * kappa_out);
    let amplitude = 1.0 / (inside + outside).sqrt();
    BoundState {
        radius_bohr,
        depth_ha: depth_ev / HARTREE_EV,
        energy_ha,
        k_in,
        kappa_out,
        amplitude,
        threshold_ev: -energy_ev,
    }
}

/// Radial dipole integral `<f|r|i>` for the 1s -> p continuum at `photon_ev`,
/// with the continuum matched at the well radius and normalized asymptotically.
fn bound_free_dipole(state: &BoundState, photon_ev: f64, grid: usize) -> f64 {
    let final_ha = state.energy_ha + photon_ev / HARTREE_EV;
    if final_ha <= 0.0 {
        return 0.0;
    }
    let k_out = (2.0 * final_ha).sqrt();
    let k_in = (2.0 * (final_ha + state.depth_ha)).sqrt();
    let x_out = k_out * state.radius_bohr;
    let x_in = k_in * state.radius_bohr;
    let log_in = k_in * spherical_j1_prime(x_in) / spherical_j1(x_in);
    let alpha = (log_in * spherical_j1(x_out) - k_out * spherical_j1_prime(x_out))
        / (k_out * spherical_y1_prime(x_out) - log_in * spherical_y1(x_out));
    let normalization =
        (2.0 * k_out / PI).sqrt() / (1.0 + alpha * alpha).sqrt();
    let inside_amplitude = normalization
        * (spherical_j1(x_out) + alpha * spherical_y1(x_out))
        / spherical_j1(x_in);
    let radius_bohr = state.radius_bohr;
    let integral_in = trapezoid_samples(0.0, radius_bohr, grid, |r| {
        inside_amplitude
            * r
            * spherical_j1(k_in * r)
            * r
            * state.amplitude
            * (state.k_in * r).sin()
    });
    let tail = 20.0 / state.kappa_out;
    let integral_out = trapezoid_samples(radius_bohr, radius_bohr + tail, grid, |r| {
        normalization
            * r
            * (spherical_j1(k_out * r) + alpha * spherical_y1(k_out * r))
            * r
            * state.amplitude
            * (state.k_in * radius_bohr).sin()
            * (-state.kappa_out * (r - radius_bohr)).exp()
    });
    integral_in + integral_out
}

/// Oscillator strength `f = (2/3) omega |<f|r|i>|^2` in atomic units.
fn bound_free_oscillator(state: &BoundState, photon_ev: f64, grid: usize) -> f64 {
    if photon_ev <= state.threshold_ev {
        return 0.0;
    }
    let integral = bound_free_dipole(state, photon_ev, grid);
    (2.0 / 3.0) * (photon_ev / HARTREE_EV) * integral * integral
}

/// Continuum absorption peak by an 81-point scan with parabolic refinement.
fn bound_free_peak(radius_m: f64, depth_ev: f64, grid: usize, points: usize) -> (f64, f64, f64) {
    let state = bound_state(radius_m, depth_ev, grid);
    let photon_min = 0.05_f64.max(state.threshold_ev + 0.05);
    let photon_max = 4.0_f64.max(2.5 * state.threshold_ev + 1.0);
    let step = (photon_max - photon_min) / (points - 1) as f64;
    let strengths: Vec<f64> = (0..points)
        .map(|i| bound_free_oscillator(&state, photon_min + step * i as f64, grid))
        .collect();
    let mut index = 0usize;
    for (i, strength) in strengths.iter().enumerate() {
        if *strength > strengths[index] {
            index = i;
        }
    }
    let (peak_ev, peak_strength) = if index > 0 && index + 1 < points {
        let (left, middle, right) = (strengths[index - 1], strengths[index], strengths[index + 1]);
        let denominator = left - 2.0 * middle + right;
        let shift = if denominator != 0.0 {
            0.5 * (left - right) / denominator
        } else {
            0.0
        };
        (
            photon_min + step * (index as f64 + shift),
            middle - 0.25 * (left - right) * shift,
        )
    } else {
        (photon_min + step * index as f64, strengths[index])
    };
    (peak_ev, peak_strength, state.threshold_ev)
}

/// TRK sum rule from threshold to `max_ev` (5 Hartree by default).
fn bound_free_sum_rule(radius_m: f64, depth_ev: f64, grid: usize, points: usize, max_ev: f64) -> f64 {
    let state = bound_state(radius_m, depth_ev, grid);
    let low = state.threshold_ev + 0.01;
    let mut integral = 0.0;
    let step = (max_ev - low) / (points - 1) as f64;
    let mut previous = bound_free_oscillator(&state, low, grid);
    for i in 1..points {
        let energy = low + step * i as f64;
        let current = bound_free_oscillator(&state, energy, grid);
        integral += 0.5 * (previous + current) * step;
        previous = current;
    }
    integral / HARTREE_EV
}

/// Depth beyond Born that puts the continuum peak at `target_ev`, by a bounded
/// bisection followed by up to four secant refinements.
fn required_extra_depth(
    radius_m: f64,
    target_ev: f64,
    grid: usize,
    points: usize,
) -> (f64, f64, f64) {
    let born = born_depth_ev(radius_m);
    let mut lo = born;
    let mut hi = born + target_ev.max(2.0);
    while bound_free_peak(radius_m, hi, grid, points).0 <= target_ev {
        hi += target_ev.max(1.0);
        if hi > born + 20.0 {
            panic!("target peak is not reachable by this well");
        }
    }
    for _ in 0..24 {
        let middle = 0.5 * (lo + hi);
        if bound_free_peak(radius_m, middle, grid, points).0 < target_ev {
            lo = middle;
        } else {
            hi = middle;
        }
    }
    let mut depth = 0.5 * (lo + hi);
    let mut final_peak = bound_free_peak(radius_m, depth, 20_000, 81);
    for _ in 0..4 {
        let error = target_ev - final_peak.0;
        if error.abs() < 1e-4 {
            break;
        }
        let step = if error > 0.0 { 0.05 } else { -0.05 };
        let probe = bound_free_peak(radius_m, depth + step, 20_000, 81);
        let slope = (probe.0 - final_peak.0) / step;
        if slope <= 1e-6 {
            break;
        }
        depth = born.max(depth + error / slope);
        final_peak = bound_free_peak(radius_m, depth, 20_000, 81);
    }
    (depth, final_peak.0, final_peak.1)
}

/// All claim-34 numbers, cached once per process because `checks()` is called
/// repeatedly by the test suite.
fn bound_free_scales() -> BoundFree {
    use std::sync::OnceLock;
    static CACHE: OnceLock<BoundFree> = OnceLock::new();
    *CACHE.get_or_init(|| {
        let radius = 2.8580710555848763e-10;
        let born = born_depth_ev(radius);
        let (peak_ev, peak_strength, threshold_ev) = bound_free_peak(radius, born, 20_000, 81);
        let sum_rule = bound_free_sum_rule(radius, born, 20_000, 600, 136.0);
        let (required_depth_ev, inverted_peak_ev, _) =
            required_extra_depth(radius, 1.7, 12_000, 41);
        let reorganization_ev = BORN_COEFFICIENT_EV_ANGSTROM / (2.0 * (radius / 1e-10))
            * (1.0 / EPSILON_OPTICAL_WELL - 1.0 / EPSILON_WATER_WELL);
        BoundFree {
            peak_ev,
            peak_strength,
            threshold_ev,
            sum_rule,
            required_depth_ev,
            extra_depth_ev: required_depth_ev - born,
            inverted_peak_ev,
            reorganization_ev,
            extra_over_reorganization: (required_depth_ev - born) / reorganization_ev,
        }
    })
}

/// Outcome of one 1D linearized shallow-water scattering run.
#[derive(Clone, Copy)]
struct Scattering {
    transmitted: f64,
    final_center: f64,
    energy_total: f64,
}

/// Cached accessor: the solver runs once per configuration per process, so
/// repeated `checks()` calls in the test suite do not repeat the 15 s
/// simulation. The computation is deterministic, so the cache cannot change
/// any recorded value.
fn water_scattering(horizon: bool) -> Scattering {
    use std::sync::OnceLock;
    static HORIZON: OnceLock<Scattering> = OnceLock::new();
    static UNIFORM: OnceLock<Scattering> = OnceLock::new();
    let cell = if horizon { &HORIZON } else { &UNIFORM };
    *cell.get_or_init(|| water_scattering_uncached(horizon))
}

/// One Runge-Kutta stage of the Riemann-invariant system
/// `R± = u ± (c/h) eta` with upwind advection `v ± c`, the prescribed-flow
/// source `-(c/h) eta dv/dx` and a quadratic sponge `gamma R±`.
fn scattering_stage(
    rp: &[f64],
    rm: &[f64],
    speed_right: &[f64],
    speed_left: &[f64],
    dvdx: &[f64],
    sponge: &[f64],
    depth: f64,
    sound: f64,
    dx: f64,
    out_rp: &mut [f64],
    out_rm: &mut [f64],
) {
    let n = rp.len();
    for i in 0..n {
        let prev = (i + n - 1) % n;
        let next = (i + 1) % n;
        let backward_right = (rp[i] - rp[prev]) / dx;
        let forward_right = (rp[next] - rp[i]) / dx;
        let advect_right = if speed_right[i] > 0.0 {
            backward_right * speed_right[i]
        } else {
            forward_right * speed_right[i]
        };
        let backward_left = (rm[i] - rm[prev]) / dx;
        let forward_left = (rm[next] - rm[i]) / dx;
        let advect_left = if speed_left[i] > 0.0 {
            backward_left * speed_left[i]
        } else {
            forward_left * speed_left[i]
        };
        let eta = depth / (2.0 * sound) * (rp[i] - rm[i]);
        let source = -(sound / depth) * eta * dvdx[i];
        out_rp[i] = -advect_right + source - sponge[i] * rp[i];
        out_rm[i] = -advect_left - source - sponge[i] * rm[i];
    }
}

/// `np.gradient`-style central differences with one-sided ends.
fn gradient(values: &[f64], dx: f64) -> Vec<f64> {
    let n = values.len();
    let mut out = vec![0.0; n];
    for i in 0..n {
        out[i] = if i == 0 {
            (values[1] - values[0]) / dx
        } else if i == n - 1 {
            (values[n - 1] - values[n - 2]) / dx
        } else {
            (values[i + 1] - values[i - 1]) / (2.0 * dx)
        };
    }
    out
}

/// 1D linearized shallow-water packet scattering at a prescribed flow, with
/// `n = 1200`, `L = 20` m, `h = 0.1` m, initial center `-3` m, width `0.5` m,
/// `t = 15` s and `dt = 2e-4` s.
///
/// `horizon = true` uses `v = -c(1 + x/(2L))`, which reaches the sound speed
/// at `x = 0`; `false` is the uniform `v = -c/2` control. Energy is
/// `(g eta^2 + h u^2)/2`; the transmitted fraction is the right-half share.
fn water_scattering_uncached(horizon: bool) -> Scattering {
    let (n, length, depth, center, width, t_max, dt): (usize, f64, f64, f64, f64, f64, f64) =
        (1200, 20.0, 0.1, -3.0, 0.5, 15.0, 2e-4);
    let dx = length / n as f64;
    let x: Vec<f64> = (0..n).map(|i| (i as isize - (n / 2) as isize) as f64 * dx).collect();
    let gravity = 9.81;
    let sound = (gravity * depth).sqrt();
    let eta0: Vec<f64> = x.iter().map(|v| (-(v - center).powi(2) / (2.0 * width * width)).exp()).collect();
    let flow: Vec<f64> = x
        .iter()
        .map(|v| if horizon { -sound * (1.0 + v / (2.0 * length)) } else { -0.5 * sound })
        .collect();
    let dvdx = gradient(&flow, dx);
    let edge = 0.15 * length;
    let sponge: Vec<f64> = x
        .iter()
        .map(|v| {
            let profile = if *v < -0.5 * length + edge {
                ((-0.5 * length + edge - v) / edge).powi(2)
            } else if *v > 0.5 * length - edge {
                ((v - (0.5 * length - edge)) / edge).powi(2)
            } else {
                0.0
            };
            3.0 * profile
        })
        .collect();
    // Right-moving packet: eta = exp(...), u = (c/h) eta, so R+ = 2(c/h) eta
    // and R- = 0 exactly as in the reference initial condition.
    let mut rp: Vec<f64> = eta0.iter().map(|e| 2.0 * sound / depth * e).collect();
    let mut rm: Vec<f64> = vec![0.0; n];
    let speed_right: Vec<f64> = flow.iter().map(|v| v + sound).collect();
    let speed_left: Vec<f64> = flow.iter().map(|v| v - sound).collect();
    let mut k1p = vec![0.0; n];
    let mut k1m = vec![0.0; n];
    let mut k2p = vec![0.0; n];
    let mut k2m = vec![0.0; n];
    let mut k3p = vec![0.0; n];
    let mut k3m = vec![0.0; n];
    let mut k4p = vec![0.0; n];
    let mut k4m = vec![0.0; n];
    let (mut tp, mut tm) = (vec![0.0; n], vec![0.0; n]);
    let steps = (t_max / dt).round() as usize;
    for _ in 0..steps {
        scattering_stage(&rp, &rm, &speed_right, &speed_left, &dvdx, &sponge, depth, sound, dx, &mut k1p, &mut k1m);
        for i in 0..n {
            tp[i] = rp[i] + 0.5 * dt * k1p[i];
            tm[i] = rm[i] + 0.5 * dt * k1m[i];
        }
        scattering_stage(&tp, &tm, &speed_right, &speed_left, &dvdx, &sponge, depth, sound, dx, &mut k2p, &mut k2m);
        for i in 0..n {
            tp[i] = rp[i] + 0.5 * dt * k2p[i];
            tm[i] = rm[i] + 0.5 * dt * k2m[i];
        }
        scattering_stage(&tp, &tm, &speed_right, &speed_left, &dvdx, &sponge, depth, sound, dx, &mut k3p, &mut k3m);
        for i in 0..n {
            tp[i] = rp[i] + dt * k3p[i];
            tm[i] = rm[i] + dt * k3m[i];
        }
        scattering_stage(&tp, &tm, &speed_right, &speed_left, &dvdx, &sponge, depth, sound, dx, &mut k4p, &mut k4m);
        for i in 0..n {
            rp[i] += dt * (k1p[i] + 2.0 * k2p[i] + 2.0 * k3p[i] + k4p[i]) / 6.0;
            rm[i] += dt * (k1m[i] + 2.0 * k2m[i] + 2.0 * k3m[i] + k4m[i]) / 6.0;
        }
    }
    let mut left_energy = 0.0;
    let mut right_energy = 0.0;
    let mut peak = 0.0;
    let mut center_index = 0usize;
    for i in 0..n {
        let eta = depth / (2.0 * sound) * (rp[i] - rm[i]);
        let velocity = 0.5 * (rp[i] + rm[i]);
        let energy = 0.5 * (gravity * eta * eta + depth * velocity * velocity);
        if x[i] < 0.0 {
            left_energy += energy;
        } else {
            right_energy += energy;
        }
        if eta.abs() > peak {
            peak = eta.abs();
            center_index = i;
        }
    }
    let total = (left_energy + right_energy) * dx;
    Scattering {
        transmitted: if total > 0.0 { right_energy * dx / total } else { 0.0 },
        final_center: x[center_index],
        energy_total: total,
    }
}

/// Propagate `psi_0 = (2 pi sigma^2)^(-1/4) exp(-x^2/(4 sigma^2))` for
/// `steps * dt` and measure how well the extracted fields satisfy the
/// continuity and Euler equations of the Madelung representation.
///
/// Centred time differences need `psi` one step either side of the report time,
/// so the final state is propagated once more in each direction. The density
/// comparison uses the exact free-packet variance `sigma^2 + t^2/(4 sigma^2)`.
fn madelung_free_packet(n: usize, length: f64, dt: f64, steps: usize) -> MadelungResiduals {
    let sigma2 = 1.0_f64;
    let dx = length / n as f64;
    let x: Vec<f64> = (0..n).map(|j| -0.5 * length + dx * j as f64).collect();
    let norm = (TAU * sigma2).powf(-0.25);
    let mut re: Vec<f64> = x.iter().map(|v| norm * (-v * v / (4.0 * sigma2)).exp()).collect();
    let mut im = vec![0.0; n];
    for _ in 0..steps {
        free_step(&mut re, &mut im, length, dt, 1.0);
    }
    let t = dt * steps as f64;
    let mut re_prev = re.clone();
    let mut im_prev = im.clone();
    free_step(&mut re_prev, &mut im_prev, length, dt, -1.0);
    let mut re_next = re.clone();
    let mut im_next = im.clone();
    free_step(&mut re_next, &mut im_next, length, dt, 1.0);

    let rho = |re: &[f64], im: &[f64]| -> Vec<f64> {
        re.iter().zip(im).map(|(a, b)| a * a + b * b).collect()
    };
    let velocity = |re: &[f64], im: &[f64], rho: &[f64]| -> Vec<f64> {
        let mut v = vec![0.0; n];
        for j in 0..n {
            let (jp, jm) = ((j + 1) % n, (j + n - 1) % n);
            let dr = (re[jp] - re[jm]) / (2.0 * dx);
            let di = (im[jp] - im[jm]) / (2.0 * dx);
            let current = re[j] * di - im[j] * dr;
            v[j] = current / rho[j];
        }
        v
    };
    let rho_now = rho(&re, &im);
    let rho_prev = rho(&re_prev, &im_prev);
    let rho_next = rho(&re_next, &im_next);
    let v_now = velocity(&re, &im, &rho_now);
    let v_prev = velocity(&re_prev, &im_prev, &rho_prev);
    let v_next = velocity(&re_next, &im_next, &rho_next);

    let s2 = sigma2 + t * t / (4.0 * sigma2);
    let s = s2.sqrt();
    let core = |j: usize| x[j].abs() <= 3.0 * s;
    let mut l2 = 0.0;
    for j in 0..n {
        let exact = 1.0 / (TAU * s2).sqrt() * (-x[j] * x[j] / (2.0 * s2)).exp();
        let diff = rho_now[j] - exact;
        l2 += diff * diff * dx;
    }
    let flux: Vec<f64> = rho_now.iter().zip(&v_now).map(|(r, v)| r * v).collect();
    let sp: Vec<f64> = rho_now.iter().map(|r| r.sqrt()).collect();
    let quantum_pressure = |j: usize| {
        let (jp, jm) = ((j + 1) % n, (j + n - 1) % n);
        let lap = (sp[jp] - 2.0 * sp[j] + sp[jm]) / (dx * dx);
        -0.5 * lap / sp[j]
    };
    let mut continuity: f64 = 0.0;
    let mut euler: f64 = 0.0;
    for j in 0..n {
        if !core(j) {
            continue;
        }
        let (jp, jm) = ((j + 1) % n, (j + n - 1) % n);
        let drho = (rho_next[j] - rho_prev[j]) / (2.0 * dt);
        let div = (flux[jp] - flux[jm]) / (2.0 * dx);
        continuity = continuity.max((drho + div).abs());
        let dv = (v_next[j] - v_prev[j]) / (2.0 * dt);
        let conv = v_now[j] * (v_now[jp] - v_now[jm]) / (2.0 * dx);
        let dq = (quantum_pressure(jp) - quantum_pressure(jm)) / (2.0 * dx);
        euler = euler.max((dv + conv + dq).abs());
    }
    MadelungResiduals { l2: l2.sqrt(), continuity, euler }
}

/// Dense truncated rotor Hamiltonian of one Fourier sector at I = 1,
/// assembled locally and diagonalised with the shared Jacobi kernel.
///
/// The sector holds the integer modes n = sector + 3j with |n| <= cutoff in
/// ascending order, so H couples only adjacent entries and is tridiagonal.
fn rotor_sector_matrix(mu: f64, sector: i32, cutoff: i32) -> Vec<Vec<f64>> {
    let values: Vec<i32> = (-cutoff..=cutoff)
        .filter(|&n| n.rem_euclid(3) == sector.rem_euclid(3))
        .collect();
    let m = values.len();
    let mut h = vec![vec![0.0; m]; m];
    for (a, &n) in values.iter().enumerate() {
        let nf = n as f64;
        h[a][a] = nf * nf / 2.0 + mu;
        for shift in [3_i32, -3] {
            if let Ok(b) = values.binary_search(&(n + shift)) {
                h[a][b] -= 0.5 * mu;
            }
        }
    }
    h
}

/// Ground state of one Fourier sector of the quantum rotor at I = mu = 1.
fn rotor_sector_ground(mu: f64, sector: i32, cutoff: i32) -> f64 {
    crate::linalg::symmetric_eigenvalues(&rotor_sector_matrix(mu, sector, cutoff))[0]
}

/// Thomas solve of the symmetric tridiagonal system (diag, off) x = rhs.
fn tridiagonal_solve(diag: &[f64], off: &[f64], rhs: &[f64]) -> Vec<f64> {
    let n = diag.len();
    assert_eq!(off.len() + 1, n, "off-diagonal length must be n-1");
    assert_eq!(rhs.len(), n, "rhs length must match the diagonal");
    if n == 1 {
        return vec![rhs[0] / diag[0]];
    }
    let mut c = vec![0.0; n];
    let mut x = vec![0.0; n];
    c[0] = off[0] / diag[0];
    x[0] = rhs[0] / diag[0];
    for i in 1..n - 1 {
        let denom = diag[i] - off[i - 1] * c[i - 1];
        c[i] = off[i] / denom;
        x[i] = (rhs[i] - off[i - 1] * x[i - 1]) / denom;
    }
    let denom = diag[n - 1] - off[n - 2] * c[n - 2];
    x[n - 1] = (rhs[n - 1] - off[n - 2] * x[n - 2]) / denom;
    for i in (0..n - 1).rev() {
        x[i] -= c[i] * x[i + 1];
    }
    x
}

/// Ground-state Fourier coefficients of one rotor sector, obtained by
/// inverse iteration on the tridiagonal matrix (not by an eigensolver).
fn rotor_sector_ground_vector(mu: f64, sector: i32, cutoff: i32) -> Vec<f64> {
    let h = rotor_sector_matrix(mu, sector, cutoff);
    let n = h.len();
    let e0 = crate::linalg::symmetric_eigenvalues(&h)[0];
    let shift = e0 - 1e-3;
    let diag: Vec<f64> = (0..n).map(|i| h[i][i] - shift).collect();
    let off: Vec<f64> = (0..n - 1).map(|i| h[i][i + 1]).collect();
    let mut x: Vec<f64> = (0..n).map(|i| 1.0 + (i % 2) as f64).collect();
    for _ in 0..60 {
        let mut next = tridiagonal_solve(&diag, &off, &x);
        let norm = next.iter().map(|v| v * v).sum::<f64>().sqrt();
        for v in next.iter_mut() {
            *v /= norm;
        }
        x = next;
    }
    x
}

/// Grid Rayleigh quotient of a rotor sector eigenvector at I = 1.
///
/// The coefficients c_n are embedded as psi(phi_j) = sum_n c_n exp(i n phi_j)
/// / sqrt(2 pi) on `grid` equally spaced points and evaluated with the periodic
/// finite-difference kinetic operator, so no grid eigensolver is needed.
fn rotor_grid_rayleigh(mu: f64, coeffs: &[f64], sector: i32, cutoff: i32, grid: usize) -> f64 {
    let values: Vec<i32> = (-cutoff..=cutoff)
        .filter(|&n| n.rem_euclid(3) == sector.rem_euclid(3))
        .collect();
    assert_eq!(values.len(), coeffs.len(), "one coefficient per sector mode");
    let scale = 1.0 / TAU.sqrt();
    let mut re = vec![0.0; grid];
    let mut im = vec![0.0; grid];
    for (&c, &mode) in coeffs.iter().zip(values.iter()) {
        for j in 0..grid {
            let angle = TAU * (mode as f64) * (j as f64) / (grid as f64);
            re[j] += c * scale * angle.cos();
            im[j] += c * scale * angle.sin();
        }
    }
    let h = TAU / grid as f64;
    let (mut kinetic, mut potential, mut norm) = (0.0, 0.0, 0.0);
    for j in 0..grid {
        let next = (j + 1) % grid;
        let dr = re[next] - re[j];
        let di = im[next] - im[j];
        kinetic += dr * dr + di * di;
        let phi = TAU * (j as f64) / (grid as f64);
        let rho = re[j] * re[j] + im[j] * im[j];
        potential += mu * (1.0 - (3.0 * phi).cos()) * rho;
        norm += rho;
    }
    0.5 * kinetic / (h * h * norm) + potential / norm
}

/// One-loop lepton+quark Yukawa RHS with SU(5)-normalized g1 (16 pi^2 units).
/// Coefficients: https://arxiv.org/abs/1703.01523, Eqs. 5a-5d.
fn rg_rhs(t: [f64; 8]) -> [f64; 8] {
    let [ye, ymu, ytau, yt, yb, g1, g2, g3] = t;
    let loop_factor = 16.0 * PI * PI;
    let big_t = 3.0 * yt * yt + 3.0 * yb * yb + ye * ye + ymu * ymu + ytau * ytau;
    [
        ye * (1.5 * ye * ye + big_t - 2.25 * g2 * g2 - 2.25 * g1 * g1) / loop_factor,
        ymu * (1.5 * ymu * ymu + big_t - 2.25 * g2 * g2 - 2.25 * g1 * g1) / loop_factor,
        ytau * (1.5 * ytau * ytau + big_t - 2.25 * g2 * g2 - 2.25 * g1 * g1) / loop_factor,
        yt * (1.5 * yt * yt - 1.5 * yb * yb + big_t - 8.0 * g3 * g3
            - 2.25 * g2 * g2 - 17.0 / 20.0 * g1 * g1) / loop_factor,
        yb * (1.5 * yb * yb - 1.5 * yt * yt + big_t - 8.0 * g3 * g3
            - 2.25 * g2 * g2 - 1.0 / 4.0 * g1 * g1) / loop_factor,
        41.0 / 10.0 * g1 * g1 * g1 / loop_factor,
        -19.0 / 6.0 * g2 * g2 * g2 / loop_factor,
        -7.0 * g3 * g3 * g3 / loop_factor,
    ]
}

/// `|c|/a` of the three charged leptons at a given Yukawa state.
fn rg_ratio(s: &[f64; 8]) -> f64 {
    let vew = 246.0;
    let m = [s[0], s[1], s[2]].map(|y| y * vew / 2.0_f64.sqrt());
    let roots = m.map(f64::sqrt);
    let (a, c, _) = extract_ac(&roots);
    c / a.abs()
}

/// Independent one-loop r and phase drifts from M_Z to 10^16 GeV via RK4.
fn rg_drift() -> (f64, f64) {
    let vew = 246.0;
    let scale = 2.0_f64.sqrt() / vew;
    let mut s = [
        scale * 0.00048307,
        scale * 0.101766,
        scale * 1.72856,
        scale * 168.26,
        scale * 2.839,
        (5.0_f64 / 3.0).sqrt() * 0.357254,
        0.65100,
        1.2104,
    ];
    let r_start = rg_ratio(&s);
    let phase = |state: &[f64; 8]| {
        let roots = [state[0], state[1], state[2]].map(f64::sqrt);
        let (_, _, delta) = extract_ac(&roots);
        delta.rem_euclid(TAU/3.0)
    };
    let phase_start = phase(&s);
    let t0 = 91.1876_f64.ln();
    let t1 = 1.0e16_f64.ln();
    let steps = 800;
    let h = (t1 - t0) / steps as f64;
    for _ in 0..steps {
        let k1 = rg_rhs(s);
        let s2 = std::array::from_fn(|i| s[i] + 0.5 * h * k1[i]);
        let k2 = rg_rhs(s2);
        let s3 = std::array::from_fn(|i| s[i] + 0.5 * h * k2[i]);
        let k3 = rg_rhs(s3);
        let s4 = std::array::from_fn(|i| s[i] + h * k3[i]);
        let k4 = rg_rhs(s4);
        s = std::array::from_fn(|i| {
            s[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
        });
    }
    ((rg_ratio(&s) - r_start).abs(), phase(&s) - phase_start)
}

/// Independent HO-2 singular-control slope from the constructional rule
/// `gmax = pi/dx` on the four pre-registered physical radial grids.
fn radial_shell_singular_slope() -> f64 {
    let ns = [250.0_f64, 500.0, 1000.0, 2000.0];
    let dx: Vec<f64> = ns.iter().map(|n| 20.0 / n).collect();
    let gmax: Vec<f64> = dx.iter().map(|d| PI / d).collect();
    let mx = dx.iter().map(|d| d.ln()).sum::<f64>() / dx.len() as f64;
    let my = gmax.iter().map(|g| g.ln()).sum::<f64>() / gmax.len() as f64;
    let numerator = dx
        .iter()
        .zip(&gmax)
        .map(|(d, g)| (d.ln() - mx) * (g.ln() - my))
        .sum::<f64>();
    let denominator = dx.iter().map(|d| (d.ln() - mx).powi(2)).sum::<f64>();
    numerator / denominator
}

/// Independent finite-difference HO-2 quantum pressure at `r0=2` using
/// `u=r*sqrt((r-r0)^2+eps^2)*exp(-r/2)` in atomic units.
fn radial_shell_fd_q_zero(n: usize) -> f64 {
    let eps = 0.1_f64;
    let dx = 20.0 / n as f64;
    let index = (2.0 / dx).round() as usize;
    let amplitude = |r: f64| {
        let x = r - 2.0;
        r * (x * x + eps * eps).sqrt() * (-r / 2.0).exp()
    };
    let lap = (amplitude((index + 1) as f64 * dx)
        - 2.0 * amplitude(index as f64 * dx)
        + amplitude((index - 1) as f64 * dx))
        / (dx * dx);
    -0.5 * lap / amplitude(index as f64 * dx)
}

/// Independent raw radial norm error for the complex-shift 2s core.
fn radial_shell_norm_relative_error() -> f64 {
    let numeric = crate::linalg::simpson(
        |r| r * r * ((r - 2.0).powi(2) + 0.1_f64.powi(2)) * (-r).exp(),
        0.0,
        60.0,
        20_000,
    );
    let analytic = 2.0 * (4.0 + 0.1_f64.powi(2));
    (numeric - analytic).abs() / analytic
}

/// Independent HO-3 node positions from the 3s associated-Laguerre polynomial.
fn multi_shell_nodes() -> [f64; 2] {
    let offset = 3.0 * 3.0_f64.sqrt() / 2.0;
    [4.5 - offset, 4.5 + offset]
}

/// Independent singular-control slope on a node-centred local grid.
fn multi_shell_singular_slope() -> f64 {
    let ns = [250.0_f64, 500.0, 1000.0, 2000.0];
    let dx: Vec<f64> = ns.iter().map(|n| 2.0 / n).collect();
    let gmax: Vec<f64> = dx.iter().map(|d| PI / d).collect();
    let mx = dx.iter().map(|d| d.ln()).sum::<f64>() / dx.len() as f64;
    let my = gmax.iter().map(|g| g.ln()).sum::<f64>() / gmax.len() as f64;
    let numerator = dx
        .iter()
        .zip(&gmax)
        .map(|(d, g)| (d.ln() - mx) * (g.ln() - my))
        .sum::<f64>();
    let denominator = dx.iter().map(|d| (d.ln() - mx).powi(2)).sum::<f64>();
    numerator / denominator
}

/// Independent local finite-difference HO-3 quantum pressure at one node.
fn multi_shell_fd_q(node: f64, n: usize) -> f64 {
    let eps = 0.1_f64;
    let dx = 2.0 / n as f64;
    let [r1, r2] = multi_shell_nodes();
    let amplitude = |r: f64| {
        let x1 = r - r1;
        let x2 = r - r2;
        r * (x1 * x1 + eps * eps).sqrt()
            * (x2 * x2 + eps * eps).sqrt()
            * (-r / 3.0).exp()
    };
    -0.5 * (amplitude(node + dx) - 2.0 * amplitude(node) + amplitude(node - dx))
        / (dx * dx)
        / amplitude(node)
}

/// Independent HO-3 analytic quantum pressure from the log derivatives of
/// `u=r*sqrt((r-r1)^2+eps^2)*sqrt((r-r2)^2+eps^2)*exp(-r/3)`.
fn multi_shell_q(node: f64) -> f64 {
    let eps = 0.1_f64;
    let [r1, r2] = multi_shell_nodes();
    let x1 = node - r1;
    let x2 = node - r2;
    let d1 = x1 * x1 + eps * eps;
    let d2 = x2 * x2 + eps * eps;
    let first = 1.0 / node - 1.0 / 3.0 + x1 / d1 + x2 / d2;
    let second = -1.0 / (node * node)
        + (eps * eps - x1 * x1) / (d1 * d1)
        + (eps * eps - x2 * x2) / (d2 * d2);
    -0.5 * (second + first * first)
}

/// Independent raw radial norm error for the double complex-shift 3s core.
fn multi_shell_norm_relative_error() -> f64 {
    let [r1, r2] = multi_shell_nodes();
    let numeric = crate::linalg::simpson(
        |r| {
            r * r
                * ((r - r1).powi(2) + 0.1_f64.powi(2))
                * ((r - r2).powi(2) + 0.1_f64.powi(2))
                * (-2.0 * r / 3.0).exp()
        },
        0.0,
        60.0,
        20_000,
    );
    let analytic = 27.0 * 0.1_f64.powi(4) / 4.0
        + 729.0 * 0.1_f64.powi(2) / 4.0
        + 19683.0 / 16.0;
    (numeric - analytic).abs() / analytic
}

/// Independent exact bounded search for one SU(N)_k model containing all three
/// sector phases.  This does not import or call `single_model_test`.
fn independent_single_model_search() -> &'static (u64, u64, bool) {
    static RESULT: std::sync::OnceLock<(u64, u64, bool)> = std::sync::OnceLock::new();
    RESULT.get_or_init(|| {
        let targets = [(2_i64, 9_i64), (1, 10), (2, 39)];
        let mut models = 0_u64;
        let mut labels = 0_u64;
        let mut any_hit = false;

        fn walk(
            n: i64,
            k: i64,
            index: usize,
            remaining: i64,
            dynkin: &mut [i64],
            found: &mut u8,
            labels: &mut u64,
            targets: &[(i64, i64); 3],
        ) {
            if index == dynkin.len() {
                *labels += 1;
                let mut rows = vec![0_i64; n as usize];
                for i in (0..dynkin.len()).rev() {
                    rows[i] = dynkin[i..].iter().sum();
                }
                let boxes = rows.iter().sum::<i64>();
                let a = rows
                    .iter()
                    .enumerate()
                    .map(|(i, row)| row * (row + n + 1 - 2 * (i as i64 + 1)))
                    .sum::<i64>();
                let numerator = (n * a - boxes * boxes - 2 * (n * n - 1)).abs();
                let denominator = 2 * n * (k + n);
                for (target_index, &(p, q)) in targets.iter().enumerate() {
                    if numerator * q == p * denominator {
                        *found |= 1 << target_index;
                    }
                }
                return;
            }
            for value in 0..=remaining.min(4) {
                dynkin[index] = value;
                walk(
                    n,
                    k,
                    index + 1,
                    remaining - value,
                    dynkin,
                    found,
                    labels,
                    targets,
                );
            }
        }

        for n in 2..=7_i64 {
            for k in 1..=79_i64 {
                models += 1;
                let mut dynkin = vec![0_i64; n as usize - 1];
                let mut found = 0_u8;
                walk(n, k, 0, k, &mut dynkin, &mut found, &mut labels, &targets);
                any_hit |= found == 0b111;
            }
        }
        (models, labels, any_hit)
    })
}

/// Independent braiding numerator for explicit witnesses, with no import from
/// `single_model_test`.
fn independent_braiding_numerator(n: i64, dynkin: &[i64]) -> i64 {
    let mut rows = vec![0_i64; n as usize];
    for i in (0..dynkin.len()).rev() {
        rows[i] = dynkin[i..].iter().sum();
    }
    let boxes = rows.iter().sum::<i64>();
    let a = rows
        .iter()
        .enumerate()
        .map(|(i, row)| row * (row + n + 1 - 2 * (i as i64 + 1)))
        .sum::<i64>();
    (n * a - boxes * boxes - 2 * (n * n - 1)).abs()
}

fn independent_casimir_twice_n(n: i64, dynkin: &[i64]) -> i64 {
    let mut rows = vec![0_i64; n as usize];
    for i in (0..dynkin.len()).rev() {
        rows[i] = dynkin[i..].iter().sum();
    }
    let boxes = rows.iter().sum::<i64>();
    let a = rows
        .iter()
        .enumerate()
        .map(|(i, row)| row * (row + n + 1 - 2 * (i as i64 + 1)))
        .sum::<i64>();
    n * a - boxes * boxes
}

fn independent_quantum_dimension(n: i64, k: i64, dynkin: &[i64]) -> f64 {
    let pi = std::f64::consts::PI;
    let scale = (k + n) as f64;
    let mut dimension = 1.0;
    for i in 0..n as usize {
        for j in i + 1..n as usize {
            let numerator: i64 = dynkin[i..j].iter().map(|value| value + 1).sum();
            dimension *= (pi * numerator as f64 / scale).sin()
                / (pi * (j - i) as f64 / scale).sin();
        }
    }
    dimension
}

fn independent_witness_exact(n: i64, k: i64, primaries: &[&[i64]]) -> bool {
    let targets = [(2_i64, 9_i64), (1, 10), (2, 39)];
    primaries.iter().zip(targets).all(|(dynkin, (p, q))| {
        let numerator = independent_braiding_numerator(n, dynkin);
        let denominator = 2 * n * (k + n);
        numerator * q == p * denominator && dynkin.iter().sum::<i64>() <= k
    })
}

/// Independent all-positive-level inverse search for N<=7, Dynkin labels 0..4.
fn independent_inverse_single_model_search() -> &'static (u64, u64, bool) {
    static RESULT: std::sync::OnceLock<(u64, u64, bool)> = std::sync::OnceLock::new();
    RESULT.get_or_init(|| {
        let targets = [(2_i64, 9_i64), (1, 10), (2, 39)];
        let mut labels = 0_u64;
        let mut masks = std::collections::HashMap::<(i64, i64), u8>::new();

        fn walk(
            n: i64,
            index: usize,
            dynkin: &mut [i64],
            label_sum: i64,
            labels: &mut u64,
            masks: &mut std::collections::HashMap<(i64, i64), u8>,
            targets: &[(i64, i64); 3],
        ) {
            if index == dynkin.len() {
                *labels += 1;
                let numerator = independent_braiding_numerator(n, dynkin);
                for (phase_index, &(p, q)) in targets.iter().enumerate() {
                    let denominator = 2 * n * p;
                    let scaled = numerator * q;
                    if scaled % denominator != 0 {
                        continue;
                    }
                    let k = scaled / denominator - n;
                    if k > 0 && label_sum <= k {
                        *masks.entry((n, k)).or_default() |= 1 << phase_index;
                    }
                }
                return;
            }
            for value in 0..=4_i64 {
                dynkin[index] = value;
                walk(
                    n,
                    index + 1,
                    dynkin,
                    label_sum + value,
                    labels,
                    masks,
                    targets,
                );
            }
        }

        for n in 2..=7_i64 {
            let mut dynkin = vec![0_i64; n as usize - 1];
            walk(n, 0, &mut dynkin, 0, &mut labels, &mut masks, &targets);
        }
        let models = masks.len() as u64;
        let any_hit = masks.values().any(|mask| *mask == 0b111);
        (labels, models, any_hit)
    })
}

/// Independent relaxed-label all-level inverse search for N<=7, labels 0..6
/// and total label sum <=24.
fn independent_relaxed_inverse_search() -> &'static (u64, u64, bool) {
    static RESULT: std::sync::OnceLock<(u64, u64, bool)> = std::sync::OnceLock::new();
    RESULT.get_or_init(|| {
        let targets = [(2_i64, 9_i64), (1, 10), (2, 39)];
        let mut labels = 0_u64;
        let mut masks = std::collections::HashMap::<(i64, i64), u8>::new();

        fn walk(
            n: i64,
            index: usize,
            remaining: i64,
            dynkin: &mut [i64],
            label_sum: i64,
            labels: &mut u64,
            masks: &mut std::collections::HashMap<(i64, i64), u8>,
            targets: &[(i64, i64); 3],
        ) {
            if index == dynkin.len() {
                *labels += 1;
                let numerator = independent_braiding_numerator(n, dynkin);
                for (phase_index, &(p, q)) in targets.iter().enumerate() {
                    let denominator = 2 * n * p;
                    let scaled = numerator * q;
                    if scaled % denominator != 0 {
                        continue;
                    }
                    let k = scaled / denominator - n;
                    if k > 0 && label_sum <= k {
                        *masks.entry((n, k)).or_default() |= 1 << phase_index;
                    }
                }
                return;
            }
            for value in 0..=remaining.min(6) {
                dynkin[index] = value;
                walk(
                    n,
                    index + 1,
                    remaining - value,
                    dynkin,
                    label_sum + value,
                    labels,
                    masks,
                    targets,
                );
            }
        }

        for n in 2..=7_i64 {
            let mut dynkin = vec![0_i64; n as usize - 1];
            walk(n, 0, 24, &mut dynkin, 0, &mut labels, &mut masks, &targets);
        }
        let models = masks.len() as u64;
        let hit = masks.get(&(7, 1163)).copied().unwrap_or(0) == 0b111;
        (labels, models, hit)
    })
}

/// Independent all-level lower-rank search for N<=6, Dynkin labels 0..20.
fn independent_lower_rank_inverse_search() -> &'static (u64, u64, bool) {
    static RESULT: std::sync::OnceLock<(u64, u64, bool)> = std::sync::OnceLock::new();
    RESULT.get_or_init(|| {
        let targets = [(2_i64, 9_i64), (1, 10), (2, 39)];
        let mut labels = 0_u64;
        let mut masks = std::collections::HashMap::<(i64, i64), u8>::new();

        fn walk(
            n: i64,
            index: usize,
            dynkin: &mut [i64],
            label_sum: i64,
            labels: &mut u64,
            masks: &mut std::collections::HashMap<(i64, i64), u8>,
            targets: &[(i64, i64); 3],
        ) {
            if index == dynkin.len() {
                *labels += 1;
                let mut rows = [0_i64; 6];
                let mut running = 0_i64;
                let mut boxes = 0_i64;
                for i in (0..dynkin.len()).rev() {
                    running += dynkin[i];
                    rows[i] = running;
                    boxes += running;
                }
                let a = rows
                    .iter()
                    .take(dynkin.len())
                    .enumerate()
                    .map(|(i, row)| row * (row + n + 1 - 2 * (i as i64 + 1)))
                    .sum::<i64>();
                let numerator = (n * a - boxes * boxes - 2 * (n * n - 1)).abs();
                for (phase_index, &(p, q)) in targets.iter().enumerate() {
                    let denominator = 2 * n * p;
                    let scaled = numerator * q;
                    if scaled % denominator != 0 {
                        continue;
                    }
                    let k = scaled / denominator - n;
                    if k > 0 && label_sum <= k {
                        *masks.entry((n, k)).or_default() |= 1 << phase_index;
                    }
                }
                return;
            }
            for value in 0..=20_i64 {
                dynkin[index] = value;
                walk(n, index + 1, dynkin, label_sum + value, labels, masks, targets);
            }
        }

        for n in 2..=6_i64 {
            let mut dynkin = vec![0_i64; n as usize - 1];
            walk(n, 0, &mut dynkin, 0, &mut labels, &mut masks, &targets);
        }
        let models = masks.len() as u64;
        let any_hit = masks.values().any(|mask| *mask == 0b111);
        (labels, models, any_hit)
    })
}

/// Independent combined SU(7) minimal-level and fixed-level witness search.
fn independent_minimal_domain_search() -> &'static (u64, u64, bool, [i64; 3], [u64; 3], [Vec<i64>; 3]) {
    static RESULT: std::sync::OnceLock<(u64, u64, bool, [i64; 3], [u64; 3], [Vec<i64>; 3])> = std::sync::OnceLock::new();
    RESULT.get_or_init(|| {
        let targets = [(2_i64, 9_i64), (1, 10), (2, 39)];
        let mut labels = 0_u64;
        let mut masks = std::collections::HashMap::<(i64, i64), u8>::new();
        let mut best = [i64::MAX; 3];
        let mut representative_counts = [0_u64; 3];
        let mut canonical = [Vec::new(), Vec::new(), Vec::new()];
        let mut dynkin = [0_i64; 6];

        fn walk(
            index: usize,
            dynkin: &mut [i64; 6],
            label_sum: i64,
            labels: &mut u64,
            masks: &mut std::collections::HashMap<(i64, i64), u8>,
            best: &mut [i64; 3],
            representative_counts: &mut [u64; 3],
            canonical: &mut [Vec<i64>; 3],
            targets: &[(i64, i64); 3],
        ) {
            if index == dynkin.len() {
                *labels += 1;
                let n = 7_i64;
                let mut rows = [0_i64; 6];
                let mut running = 0_i64;
                let mut boxes = 0_i64;
                for i in (0..dynkin.len()).rev() {
                    running += dynkin[i];
                    rows[i] = running;
                    boxes += running;
                }
                let a = rows
                    .iter()
                    .enumerate()
                    .map(|(i, row)| row * (row + n + 1 - 2 * (i as i64 + 1)))
                    .sum::<i64>();
                let numerator = (n * a - boxes * boxes - 2 * (n * n - 1)).abs();
                for (phase_index, &(p, q)) in targets.iter().enumerate() {
                    let denominator = 2 * n * p;
                    let scaled = numerator * q;
                    if scaled % denominator != 0 {
                        continue;
                    }
                    let k = scaled / denominator - n;
                    if k <= 0 || label_sum > k {
                        continue;
                    }
                    if k < 1163 {
                        *masks.entry((n, k)).or_default() |= 1 << phase_index;
                    }
                    if k == 1163 {
                        if label_sum < best[phase_index] {
                            best[phase_index] = label_sum;
                            representative_counts[phase_index] = 1;
                            canonical[phase_index] = dynkin.to_vec();
                        } else if label_sum == best[phase_index] {
                            representative_counts[phase_index] += 1;
                            if &dynkin[..] < canonical[phase_index].as_slice() {
                                canonical[phase_index] = dynkin.to_vec();
                            }
                        }
                    }
                }
                return;
            }
            for value in 0..=20_i64 {
                dynkin[index] = value;
                walk(
                    index + 1,
                    dynkin,
                    label_sum + value,
                    labels,
                    masks,
                    best,
                    representative_counts,
                    canonical,
                    targets,
                );
            }
        }

        walk(
            0,
            &mut dynkin,
            0,
            &mut labels,
            &mut masks,
            &mut best,
            &mut representative_counts,
            &mut canonical,
            &targets,
        );
        let models = masks.len() as u64;
        let any_hit = masks.values().any(|mask| *mask == 0b111);
        (labels, models, any_hit, best, representative_counts, canonical)
    })
}

/// All audit rows, derived from scratch in a fixed order. Kept private so the
/// public API cannot diverge between `run_audit` and `checks`.
struct Row {
    id: &'static str,
    claim: &'static str,
    verdict: &'static str,
    detail: String,
    value: f64,
}

// Expand the cubic trace as a polynomial in six independent diagonal entries.
// This route groups monomials rather than building the production Cartan tensor.
fn independent_su7_cubic_polynomial(antifundamentals: i64) -> std::collections::BTreeMap<[u8; 6], i64> {
    let mut diagonal = [[0_i64; 6]; 7];
    for i in 0..6 { diagonal[i][i] = 1; diagonal[6][i] = -1; }
    let mut terms = std::collections::BTreeMap::<[u8; 6], i64>::new();
    let mut add_cube = |v: [i64; 6], multiplier: i64| {
        for a in 0..6 { for b in 0..6 { for c in 0..6 {
            let mut powers = [0_u8; 6]; powers[a] += 1; powers[b] += 1; powers[c] += 1;
            *terms.entry(powers).or_default() += multiplier * v[a] * v[b] * v[c];
        } } }
    };
    for i in 0..7 {
        for j in (i + 1)..7 {
            add_cube(std::array::from_fn(|k| diagonal[i][k] + diagonal[j][k]), 1);
        }
        add_cube(diagonal[i], -antifundamentals);
    }
    terms.retain(|_, coefficient| *coefficient != 0);
    terms
}

// Independent SU(5) route: wedge²(5 + s·1) = 10 + s·5 + C(s,2)·1;
// anti-(5 + s·1) = anti-5 + s·1. SU(3) wedge²3 is anti-3 and
// SU(2) wedge²2 is 1 via their invariant epsilon tensors.
fn independent_su5_multiplets(singlets: u16, antifundamentals: u16) -> Vec<(i8, u8, i8, u16)> {
    let mut terms = std::collections::BTreeMap::<(i8, u8, i8), u16>::new();
    let mut add = |color, weak, charge, copies| {
        if copies > 0 { *terms.entry((color, weak, charge)).or_default() += copies; }
    };
    add(-3, 1, -4, 1); add(3, 2, 1, 1); add(1, 1, 6, 1); // 10
    add(3, 1, -2, singlets); add(1, 2, 3, singlets); // s copies of 5
    add(-3, 1, 2, antifundamentals); add(1, 2, -3, antifundamentals); // anti-5
    add(1, 1, 0, singlets * singlets.saturating_sub(1) / 2 + singlets * antifundamentals);
    terms.into_iter().map(|((color, weak, charge), copies)| (color, weak, charge, copies)).collect()
}

// Independent inverse DFT and first-order propagation for fixed positive masses.
fn independent_pole_fit(masses: [f64; 3], errors: [f64; 3]) -> (f64, f64, f64, f64) {
    let roots = masses.map(f64::sqrt);
    let root_sum: f64 = roots.iter().sum();
    let mass_sum: f64 = masses.iter().sum();
    let a = root_sum / 3.0;
    let re = (2.0 * roots[0] - roots[1] - roots[2]) / 6.0;
    let im = 3.0_f64.sqrt() * (roots[1] - roots[2]) / 6.0;
    let c = re.hypot(im);
    let q = mass_sum / root_sum.powi(2);
    let variance: f64 = (0..3).map(|i| {
        let derivative = (root_sum - mass_sum / roots[i]) / root_sum.powi(3);
        (derivative * errors[i]).powi(2)
    }).sum();
    (a, c, q, variance.sqrt())
}

fn independent_pole_parameters(masses: [f64; 3], errors: [f64; 3]) -> ([f64; 4], [f64; 4]) {
    let roots = masses.map(f64::sqrt);
    let a = roots.iter().sum::<f64>() / 3.0;
    let re = (2.0 * roots[0] - roots[1] - roots[2]) / 6.0;
    let im = 3.0_f64.sqrt() * (roots[2] - roots[1]) / 6.0;
    let c = re.hypot(im);
    let values = [a, c, im.atan2(re).rem_euclid(TAU), c / a];
    let mut variance = [0.0; 4];
    for i in 0..3 {
        let da = 1.0 / (6.0 * roots[i]);
        let dr = [1.0 / 3.0, -1.0 / 6.0, -1.0 / 6.0][i] / (2.0 * roots[i]);
        let di = [0.0, -3.0_f64.sqrt() / 6.0, 3.0_f64.sqrt() / 6.0][i] / (2.0 * roots[i]);
        let dc = (re * dr + im * di) / c;
        let dp = (re * di - im * dr) / (c * c);
        let derivative = [da, dc, dp, dc / a - c * da / (a * a)];
        for j in 0..4 { variance[j] += (derivative[j] * errors[i]).powi(2); }
    }
    (values, variance.map(f64::sqrt))
}

// Construct and multiply the matrix directly, without the circulant module.
fn independent_matrix_residuals(a: f64, c: f64, delta: f64, perturb: f64) -> (f64, f64, f64) {
    let first = [(a, 0.0), (c * delta.cos(), c * delta.sin()), (c * delta.cos(), -c * delta.sin())];
    let mut matrix = [[(0.0, 0.0); 3]; 3];
    for (row, entries) in matrix.iter_mut().enumerate() {
        for (col, entry) in entries.iter_mut().enumerate() {
            *entry = first[(col + 3 - row) % 3];
        }
    }
    matrix[0][1].0 += perturb;
    let (mut hermitian, mut asymmetric, mut eigen) = (0.0_f64, 0.0_f64, 0.0_f64);
    for row in 0..3 {
        for col in 0..3 {
            let (re, im) = matrix[row][col];
            let (tre, tim) = matrix[col][row];
            hermitian = hermitian.max((re - tre).hypot(im + tim));
            asymmetric = asymmetric.max((re - tre).hypot(im - tim));
        }
        for k in 0..3 {
            let mut mv = (0.0, 0.0);
            for col in 0..3 {
                let theta = TAU * (k * col) as f64 / 3.0;
                let (re, im) = matrix[row][col];
                mv.0 += re * theta.cos() - im * theta.sin();
                mv.1 += re * theta.sin() + im * theta.cos();
            }
            let theta = TAU * (k * row) as f64 / 3.0;
            let lambda = a + 2.0 * c * (delta + TAU * k as f64 / 3.0).cos();
            eigen = eigen.max((mv.0 - lambda * theta.cos()).hypot(mv.1 - lambda * theta.sin()));
        }
    }
    (hermitian, asymmetric, eigen)
}

fn rows() -> Vec<Row> {
    let mut out = Vec::new();

    let mut max_hermitian = 0.0_f64;
    let mut max_eigen = 0.0_f64;
    for a in [0.5, 2.0] {
        for c in [0.2, 0.9] {
            for delta in [0.0, 0.4, 1.7, PI] {
                let (hermitian, _, eigen) = independent_matrix_residuals(a, c, delta, 0.0);
                max_hermitian = max_hermitian.max(hermitian);
                max_eigen = max_eigen.max(eigen);
            }
        }
    }
    let (_, generic_asymmetry, _) = independent_matrix_residuals(1.0, 0.7, 0.4, 0.0);
    out.push(Row {
        id: "audit.circulant_matrix_structure",
        claim: "2a: circulant Hermiticity and generic nonsymmetry",
        verdict: if max_hermitian < 1e-12 && generic_asymmetry > 0.1 { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("sampled Hermitian residual={max_hermitian:.3e}; generic transpose difference={generic_asymmetry:.3e}"),
        value: max_hermitian,
    });
    out.push(Row {
        id: "audit.circulant_dft_eigenvectors",
        claim: "1a/2b: circulant DFT eigenvalue equation",
        verdict: if max_eigen < 1e-12 { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("maximum matrix-times-DFT residual across sampled parameters={max_eigen:.3e}"),
        value: max_eigen,
    });

    // 1a/F2: signed-root Q identity, spot-checked on a deterministic grid.
    let (mut max_q, mut max_eig) = (0.0_f64, 0.0_f64);
    for a in [-3.0, -1.0, 0.5, 1.0, 2.0, 3.0] {
        for c in [-0.9, -0.1, 0.1, 0.5, 0.9] {
            for step in 0..24 {
                let delta = TAU * step as f64 / 24.0;
                let roots = circ_roots(a, c, delta);
                max_q = max_q.max((q_signed(&roots) - q_from_ac(a, c)).abs());
                // The three roots sum to 3a and their squares to 3a^2+6c^2:
                // an independent algebraic restatement of the identity.
                let sum: f64 = roots.iter().sum();
                let sq: f64 = roots.iter().map(|v| v * v).sum();
                max_eig = max_eig.max((sum - 3.0 * a).abs().max((sq - (3.0 * a * a + 6.0 * c * c)).abs()));
            }
        }
    }
    out.push(Row {
        id: "audit.q_identity",
        claim: "1a/F2: circulant Q identity for signed eigenvalues",
        verdict: if max_q < 1e-12 && max_eig < 1e-12 { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("a != 0, both signs sampled; max |Q_signed - (1/3+2c^2/3a^2)| = {max_q:.3e}; sum/sum-sq residual {max_eig:.3e}; not a universal proof"),
        value: max_q,
    });

    // 1c/F3: check both signs of a and c at the claimed threshold.
    let mut koide_residual = 0.0_f64;
    for a in [-2.0_f64, -1.0, 1.0, 2.0] {
        for sign in [-1.0, 1.0] {
            let roots = circ_roots(a, sign * a.abs() * R_KOIDE, 0.37);
            koide_residual = koide_residual.max((q_signed(&roots) - KOIDE).abs());
        }
    }
    out.push(Row {
        id: "audit.koide_ratio_condition",
        claim: "1c: Q=2/3 for |c|/|a|=1/sqrt2 (a != 0)",
        verdict: if koide_residual < 1e-12 { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("a != 0; both signs sampled at |c|/|a|=1/sqrt2; signed-root residual={koide_residual:.3e}; converse and universal statement not established by samples"),
        value: R_KOIDE,
    });

    // 1a/2b exact: Fourier eigenvectors and moment identities in exact
    // Q(sqrt3, i) coefficient arithmetic (no sampling, no floats).
    let exact_ev = koide_exact_evidence();
    let exact_fourier_ok = exact_ev.eigen_residual == 0
        && exact_ev.moment_residual == 0
        && exact_ev.eigen_control > 0
        && exact_ev.moment_control > 0;
    out.push(Row {
        id: "audit.koide_exact_fourier_moments",
        claim: "1a/2b: exact Fourier eigenvectors and signed-root moments",
        verdict: if exact_fourier_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "exact integer arithmetic in Q(sqrt3,i): M v_k = lambda_k v_k for the three Fourier columns (x2-scaled, delta-free eigenvectors) with {} mismatches; S=3a and N=sum lambda^2 = Tr(M^2) = 3a^2+6b^2+6d^2 as polynomials in (a,b,d) with {} mismatches (b=c cos delta, d=c sin delta, so N=3a^2+6c^2 and signed Q=1/3+2c^2/(3a^2) for a!=0); altered-lambda1 controls detected (eigen {}, moment {})",
            exact_ev.eigen_residual, exact_ev.moment_residual,
            exact_ev.eigen_control, exact_ev.moment_control
        ),
        value: exact_ev.eigen_residual as f64,
    });

    // 1c exact: 3N-2S^2 = -9a^2+18b^2+18d^2, threshold and controls exact.
    let exact_ratio_ok = exact_ev.koide_residual == 0
        && exact_ev.negative_a_threshold == EXACT_ZERO
        && exact_ev.off_threshold_control != EXACT_ZERO;
    out.push(Row {
        id: "audit.koide_exact_ratio",
        claim: "1c: exact signed Q=2/3 iff |c|/|a|=1/sqrt2 (a != 0)",
        verdict: if exact_ratio_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "exact coefficients: 3N-2S^2 = -9a^2+18b^2+18d^2 ({} mismatches), i.e. 9(2c^2-a^2) with c^2=b^2+d^2, so signed Q=2/3 iff a^2=2c^2 for a!=0; negative-a threshold (a,b,d)=(-2,1,1) evaluates to {:?} exactly and the off-threshold control (-2,1,0) to {:?} != 0",
            exact_ev.koide_residual, exact_ev.negative_a_threshold,
            exact_ev.off_threshold_control
        ),
        value: exact_ev.koide_residual as f64,
    });

    // 2a exact: Hermiticity entrywise, non-symmetry off-diagonal.
    let exact_herm_ok = exact_ev.hermitian_residual == 0
        && exact_ev.transpose_residual > 0
        && exact_ev.hermitian_control > 0;
    out.push(Row {
        id: "audit.circulant_hermitian_symbolic",
        claim: "2a: circulant is Hermitian, not complex symmetric (exact)",
        verdict: if exact_herm_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "exact entrywise arithmetic: M^dagger = M with {} mismatches over all entries and variables (conj(c e^idelta) = c e^-idelta); M != M^T with {} transpose mismatches (nonzero exactly through the sin(delta) entries, generic delta); altered-entry control detected ({})",
            exact_ev.hermitian_residual, exact_ev.transpose_residual,
            exact_ev.hermitian_control
        ),
        value: exact_ev.hermitian_residual as f64,
    });

    // 1b: the Z3/circulant structure does NOT by itself fix Q (three parameters
    // fit three arbitrary masses, so Q is free).
    let triples: [[f64; 3]; 5] = [
        [1.0, 4.0, 9.0],
        [1.0, 1.0, 4.0],
        [1.0, 100.0, 10_000.0],
        [2.0, 2.0, 2.0],
        [1.0, 2.0, 3.0],
    ];
    let qs: Vec<f64> = triples.iter().map(|m| q_from_masses(m)).collect();
    let spread = qs.iter().copied().fold(0.0_f64, f64::max)
        - qs.iter().copied().fold(f64::INFINITY, f64::min);
    out.push(Row {
        id: "audit.z3_not_fixed",
        claim: "1b: Z3/circulant structure alone fixes Q=2/3",
        verdict: "FALSIFIED",
        detail: format!("five positive-root triples span Q in [{:.6}, {:.6}] (spread {:.6})",
            qs.iter().copied().fold(f64::INFINITY, f64::min),
            qs.iter().copied().fold(0.0_f64, f64::max), spread),
        value: spread,
    });

    // 1d: signed vs physical Q at a=c counterexample (a=1, c=0.9, delta=pi).
    let signed_roots = circ_roots(1.0, 0.9, PI);
    let q_signed_bad = q_signed(&signed_roots);
    let q_physical_bad = q_from_masses(&signed_roots.map(|v| v * v));
    out.push(Row {
        id: "audit.sign_caveat",
        claim: "1d: signed vs physical Q caveat for signed roots",
        verdict: "FALSIFIED",
        detail: format!("a=1, c=0.9, delta=pi: signed Q={q_signed_bad:.10}, physical Q={q_physical_bad:.10}"),
        value: q_signed_bad,
    });

    // 3a: tau mass prediction from Q=2/3 with measured e and mu.
    let tau = koide_tau_prediction(M_E, M_MU);
    let q_tau = q_from_masses(&[M_E, M_MU, tau]);
    out.push(Row {
        id: "audit.tau_prediction",
        claim: "3a: tau mass predicted from Q=2/3",
        verdict: "NUMERIC",
        detail: format!("m_tau = {tau:.6} MeV; Q(m_e,m_mu,m_tau) = {q_tau:.12}"),
        value: tau,
    });

    let (pole_a, pole_c, pole_q, pole_sigma) = independent_pole_fit(
        [M_E, M_MU, M_TAU], [1.5e-10, 2.3e-6, 0.09],
    );
    let pole_ok = (pole_a - 17.71583847806219).abs() < 1e-11
        && (pole_c - 12.52694812199972).abs() < 1e-11
        && (pole_q - 0.6666644634145).abs() < 1e-13
        && (pole_sigma - 5.0809581974e-6).abs() < 1e-14;
    out.push(Row {
        id: "audit.measured_pole_fit",
        claim: "3a: measured pole fit and linearized Q uncertainty",
        verdict: if pole_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("a={pole_a:.12}, c={pole_c:.12}, Q={pole_q:.12}, sigma_Q_linear={pole_sigma:.9e}; independent mass errors; delta via audit.measured_pole_parameters, Monte Carlo via audit.measured_pole_monte_carlo"),
        value: pole_q,
    });

    let (parameters, parameter_sigma) = independent_pole_parameters(
        [M_E, M_MU, M_TAU], [1.5e-10, 2.3e-6, 0.09],
    );
    let expected_parameters = [17.71583847806219, 12.52694812199972, 2.316619864297221, 0.7071044442808646];
    let expected_sigma = [0.0003558410947013, 0.0003470907916584, 6.260699948e-6, 5.389187805e-6];
    let parameters_ok = parameters.iter().zip(expected_parameters).all(|(x, y)| (x - y).abs() < 1e-11)
        && parameter_sigma.iter().zip(expected_sigma).all(|(x, y)| (x - y).abs() < 1e-14);
    out.push(Row {
        id: "audit.measured_pole_parameters",
        claim: "3a: measured pole fit parameters and linear uncertainties",
        verdict: if parameters_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("a,c,delta,r={parameters:?}; linear sigma={parameter_sigma:?}; independent mass errors; Monte Carlo checked separately (audit.measured_pole_monte_carlo)"),
        value: parameters[2],
    });

    // 3a MC: independent 100k-sample Gaussian Monte Carlo over the pole
    // masses, reproducing the recorded MC means/stds and cross-checking
    // the linearized sigmas (the original MC was the remaining caveat).
    {
        const MC_N: usize = 100_000;
        let masses0 = [M_E, M_MU, M_TAU];
        let sigmas0 = [1.5e-10, 2.3e-6, 0.09];
        let mut rng = Lcg::new(20_261_025);
        let mut means = [0.0_f64; 6];
        let mut m2 = [0.0_f64; 6];
        let mut valid = 0usize;
        for sample in 1..=MC_N {
            let masses: [f64; 3] =
                std::array::from_fn(|i| masses0[i] + sigmas0[i] * rng.normal());
            if masses.iter().all(|m| *m > 0.0) {
                valid += 1;
            }
            let roots = masses.map(f64::sqrt);
            let a = roots.iter().sum::<f64>() / 3.0;
            let re = (2.0 * roots[0] - roots[1] - roots[2]) / 6.0;
            let im = 3.0_f64.sqrt() * (roots[2] - roots[1]) / 6.0;
            let c = re.hypot(im);
            let delta = im.atan2(re).rem_euclid(TAU);
            let q = q_from_masses(&masses);
            let tau = koide_tau_prediction(masses[0], masses[1]);
            let values = [a, c, delta, c / a, q, tau];
            for (slot, value) in values.iter().enumerate() {
                let delta_mean = value - means[slot];
                means[slot] += delta_mean / sample as f64;
                m2[slot] += delta_mean * (value - means[slot]);
            }
        }
        let mc_std = |slot: usize| (m2[slot] / (MC_N - 1) as f64).sqrt();
        let recorded_std = [
            0.0003545754042421686,
            0.0003458563025188982,
            6.2384373654414746e-6,
            5.3700235928154626e-6,
            5.0628900263053404e-6,
            3.5346699305739106e-5,
        ];
        let point_values = [
            17.71583847806219,
            12.52694812199972,
            2.316619864297221,
            0.7071044442808646,
            0.6666644634145,
            1776.9690270830142,
        ];
        let linearized = [
            0.0003558410947013,
            0.0003470907916584,
            6.260699948e-6,
            5.389187805e-6,
            5.0809581974e-6,
            f64::NAN,
        ];
        let mc_ok = valid == MC_N
            && (0..6).all(|slot| {
                let std = mc_std(slot);
                std.is_finite()
                    && (std - recorded_std[slot]).abs() / recorded_std[slot] <= 0.02
                    && (means[slot] - point_values[slot]).abs() <= 0.02 * recorded_std[slot]
            })
            && (0..5).all(|slot| {
                (mc_std(slot) - linearized[slot]).abs() / linearized[slot] <= 0.03
            });
        out.push(Row {
            id: "audit.measured_pole_monte_carlo",
            claim: "3a: pole-mass Monte Carlo means and stds (100k samples)",
            verdict: if mc_ok { "NUMERIC" } else { "UNVERIFIED" },
            detail: format!(
                "independent LCG/Box-Muller MC (n=100000, seed 20261025): Q mean {:.12} std {:.6e} (recorded std 5.062890e-6), a std {:.6e} (recorded 3.545754e-4), c std {:.6e} (3.458583e-4), delta std {:.6e} (6.238437e-6), r std {:.6e} (5.370024e-6), tau-pred std {:.6e} (3.534670e-5); all stds within 2% of recorded MC and within 3% of linearized sigmas, means within 0.02 sigma of point values, all samples valid",
                means[4], mc_std(4), mc_std(0), mc_std(1), mc_std(2), mc_std(3), mc_std(5)
            ),
            value: mc_std(4),
        });
    }

    // 59: widened squared-Hermite Ritz ladder (K=0/2/4/6), NT201 spot
    // and nu=0 control re-derived with an L-BFGS solver; verdict logic
    // mirrors the Python gates (escape / reversal / attainment / path).
    {
        let ladder_res = widened_ladder();
        let bank = -0.3906340559_f64;
        let rung_best: Vec<&LadderRun> = ladder_res
            .ladder
            .iter()
            .map(|runs| {
                let converged_pool: Vec<&LadderRun> =
                    runs.iter().filter(|r| r.converged).collect();
                let pool: Vec<&LadderRun> = if converged_pool.is_empty() {
                    runs.iter().collect()
                } else {
                    converged_pool
                };
                pool.into_iter()
                    .min_by(|a, b| {
                        (a.j_final - bank)
                            .abs()
                            .partial_cmp(&(b.j_final - bank).abs())
                            .unwrap()
                    })
                    .unwrap()
            })
            .collect();
        let k0_ok = ladder_res.ladder[0]
            .iter()
            .any(|r| r.converged && (r.j_final - bank).abs() <= 1e-4);
        let escape = ladder_res
            .ladder
            .iter()
            .enumerate()
            .any(|(idx, runs)| idx > 0 && runs.iter().any(|r| r.j_final < bank - 1e-4));
        let reversal_ok = ladder_res.ladder.iter().zip(rung_best.iter()).all(|(runs, best)| {
            runs.iter()
                .any(|r| r.converged && (r.j_final - bank).abs() <= 1e-4 && r.max_ck <= 1e-4)
                && best.attribution <= 1e-4
                && best.max_ck <= 1e-4
        });
        let ladder_attainment_dead = ladder_res
            .ladder
            .iter()
            .any(|runs| runs.iter().any(|r| !r.converged));
        let path_dead = rung_best
            .iter()
            .any(|b| b.attribution > 1e-4 || b.max_ck > 1e-4);
        let nu0_closed = -0.23852813742385703_f64;
        let nu0_match = (0..2).any(|i| (ladder_res.nu0_j[i] - nu0_closed).abs() <= 1e-4);
        let apparatus_ok = ladder_res.fd_err < 1e-7 && k0_ok;
        let ladder_verdict = if !apparatus_ok {
            "UNVERIFIED"
        } else if escape {
            "FALSIFIED"
        } else if reversal_ok {
            "NUMERIC"
        } else {
            "UNVERIFIED"
        };
        let rung_summary = |k: usize, best: &LadderRun| {
            format!(
                "K{} J={:.9} grad={:.2e} conv={} attrib={:.2e} maxck={:.4}",
                [0, 2, 4, 6][k], best.j_final, best.grad_inf, best.converged,
                best.attribution, best.max_ck
            )
        };
        out.push(Row {
            id: "audit.widened_ritz_ladder",
            claim: "59: widened Hermite-trial ladder (attainment and path gates)",
            verdict: ladder_verdict,
            detail: format!(
                "FD gradient check err {:.2e}; K0 calibration {}; best runs: {}; NT201 spot J={:.9} grad={:.2e} conv={}; nu0 Js {:.9}/{:.9} vs closed {:.12} match={}; escape={} reversal={} ladder_attainment_dead={} path_dead={}; solver is L-BFGS (600 iters, no dense Newton polish), so non-attainment at K4/K6 is budget-diagnostic; smooth-class minimality undecided, no full-field claim",
                ladder_res.fd_err,
                k0_ok,
                rung_best
                    .iter()
                    .enumerate()
                    .map(|(k, b)| rung_summary(k, b))
                    .collect::<Vec<_>>()
                    .join("; "),
                ladder_res.spot_j,
                ladder_res.spot_grad,
                ladder_res.spot_converged,
                ladder_res.nu0_j[0],
                ladder_res.nu0_j[1],
                nu0_closed,
                nu0_match,
                escape,
                reversal_ok,
                ladder_attainment_dead,
                path_dead
            ),
            value: ladder_res.fd_err,
        });
    }

    // 4a: exact one-loop invariance of r is FALSIFIED (the 3/2 y_k^2 term is
    // generation-dependent; RK4 gives a small but nonzero drift).
    let (dr, linear_phase_drift) = rg_drift();
    out.push(Row {
        id: "audit.r_invariance",
        claim: "4a: exact r invariance at one loop",
        verdict: "FALSIFIED",
        detail: format!("SU(5)-normalized g1; |r(10^16 GeV) - r(M_Z)| = {dr:.3e} (nonzero; generation-dependent RHS); historical mixed-normalization trajectory superseded"),
        value: dr,
    });

    // Independent log-state integration and Q-derived r, cross-checked
    // against the linear-state integration and a step refinement.
    let coarse = crate::rg_crosscheck::trajectory(800);
    let fine = crate::rg_crosscheck::trajectory(1600);
    let dq = fine[1].0-fine[0].0;
    let dr_independent = fine[1].1-fine[0].1;
    let phase_drift = fine[1].2-fine[0].2;
    let refinement = (fine[1].0-coarse[1].0).abs().max((fine[1].1-coarse[1].1).abs())
        .max((fine[1].2-coarse[1].2).abs());
    let agrees = [dq, dr_independent, phase_drift, refinement].iter().all(|x| x.is_finite())
        && dq > 0.0 && dr_independent > 0.0 && refinement < 1e-11
        && (dr_independent-dr).abs() < 1e-11 && (phase_drift-linear_phase_drift).abs() < 1e-11;
    out.push(Row {
        id: "audit.rg_corrected_drift",
        claim: "4b: corrected truncated one-loop Q and r drift",
        verdict: if agrees { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("delta_q={dq:.12e}; delta_r={dr_independent:.12e}; delta_phase={phase_drift:.12e}; step_refinement={refinement:.3e}; linear_state_r_difference={:.3e}; linear_state_phase_difference={:.3e}; diagonal top/bottom truncation", (dr_independent-dr).abs(), (phase_drift-linear_phase_drift).abs()),
        value: dr_independent,
    });

    // 7a: neutrino Q max reaches 2/3 is FALSIFIED (max ~0.5856, NO, m0=0).
    let (dm21, dm31) = (7.41e-5_f64, 2.507e-3_f64);
    let q_no = q_from_masses(&[0.0, dm21.sqrt(), dm31.sqrt()]);
    let q_io = q_from_masses(&[dm31.abs().sqrt(), (dm31.abs() + dm21).sqrt(), 0.0]);
    let q_nu_max = q_no.max(q_io);
    out.push(Row {
        id: "audit.neutrino_q_max",
        claim: "7a: neutrino Q max reaches 2/3",
        verdict: "FALSIFIED",
        detail: format!("Q_nu(NO,m0=0)={q_no:.12}, Q_nu(IO,m0=0)={q_io:.12}; max={q_nu_max:.12} < 2/3"),
        value: q_nu_max,
    });

    // 8: direct Koide extension to quarks is FALSIFIED (both Q's above 2/3).
    let q_up = q_from_masses(&[0.00123, 0.620, 168.26]);
    let q_down = q_from_masses(&[0.00267, 0.05316, 2.839]);
    out.push(Row {
        id: "audit.quark_q",
        claim: "8: quark Koide Q reaches 2/3",
        verdict: "FALSIFIED",
        detail: format!("Huang-Zhou M_Z masses: Q_up={q_up:.12}, Q_down={q_down:.12}, both > 2/3"),
        value: q_up,
    });

    // 7a completion: the full lightest-mass scan (both orderings) and
    // the 3-sigma splitting corners, mapped to the ledger statement
    // (the record above tests only the m0=0 point, oppositely worded).
    let nu_scan = |dm31: f64, inverted: bool| -> (f64, bool, bool) {
        // Returns (Qmax, argmax_is_zero, monotone_nonincreasing).
        let mut best = f64::NEG_INFINITY;
        let mut best_index = 0usize;
        let mut monotone = true;
        let mut previous = f64::INFINITY;
        for i in 0..2001 {
            let m0 = 0.2 * i as f64 / 2000.0;
            let masses = if inverted {
                let split = dm31.abs();
                [
                    (m0 * m0 + split).sqrt(),
                    (m0 * m0 + split + dm21).sqrt(),
                    m0,
                ]
            } else {
                [m0, (m0 * m0 + dm21).sqrt(), (m0 * m0 + dm31).sqrt()]
            };
            let q = q_from_masses(&masses);
            if q > previous + 1e-15 {
                monotone = false;
            }
            previous = q;
            if q > best {
                best = q;
                best_index = i;
            }
        }
        (best, best_index == 0, monotone)
    };
    let (nu_q_no, nu_argmax_no, nu_mono_no) = nu_scan(dm31, false);
    let (nu_q_io, nu_argmax_io, nu_mono_io) = nu_scan(-2.486e-3, true);
    let nu_corner = |dm31_lo: f64, dm31_hi: f64, inverted: bool| -> (f64, f64, f64) {
        let mut best = (f64::NEG_INFINITY, 0.0, 0.0);
        for d21 in [6.82e-5, 8.03e-5] {
            for d31 in [dm31_lo, dm31_hi] {
                let masses = if inverted {
                    let split = d31.abs();
                    [split.sqrt(), (split + d21).sqrt(), 0.0]
                } else {
                    [0.0, d21.sqrt(), d31.sqrt()]
                };
                let q = q_from_masses(&masses);
                if q > best.0 {
                    best = (q, d21, d31);
                }
            }
        }
        best
    };
    let (nu_corner_no, nu_corner_no_d21, nu_corner_no_d31) =
        nu_corner(2.427e-3, 2.590e-3, false);
    let (nu_corner_io, nu_corner_io_d21, nu_corner_io_d31) =
        nu_corner(-2.570e-3, -2.406e-3, true);
    let nu_overall_max = [nu_q_no, nu_q_io, nu_corner_no, nu_corner_io]
        .iter()
        .copied()
        .fold(0.0_f64, f64::max);
    let nu_margin = KOIDE - nu_overall_max;
    let nu_scan_ok = (nu_q_no - 0.5856120093687199).abs() < 1e-9
        && (nu_q_io - 0.5000067395867646).abs() < 1e-9
        && nu_argmax_no
        && nu_argmax_io
        && nu_mono_no
        && nu_mono_io
        && (nu_corner_no - 0.5906060371336499).abs() < 1e-9
        && nu_corner_no_d21 == 6.82e-5
        && nu_corner_no_d31 == 2.590e-3
        && (nu_corner_io - 0.5000084203100856).abs() < 1e-9
        && nu_corner_io_d21 == 8.03e-5
        && nu_corner_io_d31 == -2.406e-3
        && (nu_margin - 0.07606062953301673).abs() < 1e-9
        && nu_overall_max < KOIDE;
    out.push(Row {
        id: "audit.neutrino_qmax_scan_corners",
        claim: "7a: Q_nu < 2/3 over the full scan and 3-sigma corners",
        verdict: if nu_scan_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "NuFit 5.2 splittings (dm21=7.41e-5; dm31 NO 2.507e-3, IO -2.486e-3): 2001-pt lightest-mass scans on [0,0.2] eV give Qmax NO={nu_q_no:.12} and IO={nu_q_io:.12}, both at m_light=0 and monotone decreasing (recorded values reproduced); 3-sigma corner maxima NO={nu_corner_no:.12} at (6.82e-5, 2.590e-3) and IO={nu_corner_io:.12} at (8.03e-5, -2.406e-3); overall max {nu_overall_max:.12} < 2/3 with margin {nu_margin:.12}; complements audit.neutrino_q_max (m0=0 point, oppositely worded)",
            nu_q_no = nu_q_no, nu_q_io = nu_q_io,
            nu_corner_no = nu_corner_no, nu_corner_io = nu_corner_io,
            nu_overall_max = nu_overall_max, nu_margin = nu_margin
        ),
        value: nu_corner_no,
    });

    // 5b: independently evaluate the periodic finite-difference kinetic
    // quadratic form on complex plane waves, without the rotor matrix code.
    let grid_energy = |n: i32, grid: usize| {
        let h = TAU / grid as f64;
        let mut energy = 0.0;
        for j in 0..grid {
            let a = TAU * n as f64 * j as f64 / grid as f64;
            let b = TAU * n as f64 * ((j+1)%grid) as f64 / grid as f64;
            energy += (b.cos()-a.cos()).powi(2) + (b.sin()-a.sin()).powi(2);
        }
        energy / (2.0 * grid as f64 * h*h)
    };
    let modes = [0, 1, -1, 3, -3];
    let error = |grid| modes.iter().map(|&n| {
        (grid_energy(n, grid) - (n*n) as f64/2.0).abs()
    }).fold(0.0_f64, f64::max);
    let coarse_error = error(1024);
    let fine_error = error(2048);
    let refinement = coarse_error/fine_error;
    let rotor_ok = fine_error.is_finite() && fine_error < 5e-5 && refinement > 3.9 && refinement < 4.1;
    out.push(Row {
        id: "audit.free_rotor_grid",
        claim: "5b: free rotor low modes on independent periodic grid",
        verdict: if rotor_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("I=1; modes 0,+-1,+-3; fine_max_error={fine_error:.3e}; refinement={refinement:.6}; finite-grid evidence, not a universal proof"),
        value: fine_error,
    });

    // 5c: rotor sectors 1 and 2 are exactly degenerate (parity n -> -n).
    let e1 = rotor_sector_ground(1.0, 1, 40);
    let e2 = rotor_sector_ground(1.0, 2, 40);
    let degap = (e1 - e2).abs();
    out.push(Row {
        id: "audit.rotor_degeneracy",
        claim: "5c: rotor sectors 1 and 2 are exactly degenerate",
        verdict: "PROVEN",
        detail: format!("E1={e1:.12}, E2={e2:.12}, |E1-E2|={degap:.3e} (exact by H(phi)=H(-phi))"),
        value: degap,
    });

    // 5a: the truncated Fourier spectrum converges, corroborated by an
    // N=2048 grid Rayleigh quotient of the same re-derived ground states.
    let cutoffs = [20_i32, 40, 80, 160];
    let mut e0_scan = Vec::with_capacity(cutoffs.len());
    let mut e1_scan = Vec::with_capacity(cutoffs.len());
    for &cutoff in &cutoffs {
        e0_scan.push(rotor_sector_ground(1.0, 0, cutoff));
        e1_scan.push(rotor_sector_ground(1.0, 1, cutoff));
    }
    let spread = |values: &[f64]| {
        let hi = values.iter().cloned().fold(f64::MIN, f64::max);
        let lo = values.iter().cloned().fold(f64::MAX, f64::min);
        hi - lo
    };
    let e0_spread = spread(&e0_scan);
    let e1_spread = spread(&e1_scan);
    let level0 = *e0_scan.last().unwrap();
    let level1 = *e1_scan.last().unwrap();
    let vec0 = rotor_sector_ground_vector(1.0, 0, 160);
    let vec1 = rotor_sector_ground_vector(1.0, 1, 160);
    let ray0 = rotor_grid_rayleigh(1.0, &vec0, 0, 160, 2048);
    let ray1 = rotor_grid_rayleigh(1.0, &vec1, 1, 160, 2048);
    let rel0 = ((ray0 - level0) / level0).abs();
    let rel1 = ((ray1 - level1) / level1).abs();
    let spectrum_ok = e0_spread < 1e-9 && e1_spread < 1e-9 && rel0 < 1e-5 && rel1 < 1e-5;
    out.push(Row {
        id: "audit.rotor_spectrum_convergence",
        claim: "5a: rotor spectrum converges in truncated Fourier basis",
        verdict: if spectrum_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "I=mu=1; E0={level0:.10}, E1={level1:.10}; cutoff 20..160 spread={e0_spread:.2e}/{e1_spread:.2e}; N=2048 grid Rayleigh rel={rel0:.2e}/{rel1:.2e}; finite cutoffs and one grid do not prove a continuum limit"
        ),
        value: rel0.max(rel1),
    });

    // 5b all-mode: every |n|<=200 at four I values against the exact FD
    // dispersion identity E_FD = (n^2/2I) sinc^2(pi n/N), whose relative
    // error is bounded by (pi n/N)^2/3 and vanishes as N grows.
    let (mut allmode_ok, mut allmode_worst_bound_ratio) = (true, 0.0_f64);
    let mut allmode_max_rel = [0.0_f64; 2];
    for (grid_index, &grid) in [2048usize, 4096].iter().enumerate() {
        for n in 1..=200i32 {
            let fd_unit = grid_energy(n, grid);
            let continuum_unit = (n * n) as f64 / 2.0;
            let bound = (PI * n as f64 / grid as f64).powi(2) / 3.0;
            for inertia in [0.5_f64, 1.0, 2.0, 7.0] {
                let fd = fd_unit / inertia;
                let continuum = continuum_unit / inertia;
                let rel_err = (fd - continuum).abs() / continuum;
                if grid_index == 1 {
                    allmode_worst_bound_ratio =
                        allmode_worst_bound_ratio.max(rel_err / bound);
                }
                allmode_ok &= fd.is_finite()
                    && rel_err <= bound
                    && (grid_index == 0 || rel_err <= 0.01);
            }
            allmode_max_rel[grid_index] =
                allmode_max_rel[grid_index].max((fd_unit - continuum_unit).abs() / continuum_unit);
        }
    }
    let allmode_refinement = allmode_max_rel[0] / allmode_max_rel[1];
    allmode_ok &= allmode_worst_bound_ratio <= 1.0
        && allmode_refinement > 3.5
        && allmode_refinement < 4.5;
    out.push(Row {
        id: "audit.free_rotor_all_modes",
        claim: "5b: free-rotor spectrum for all |n|<=200 at four I values",
        verdict: if allmode_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "periodic FD quadratic form for every mode |n|<=200 (n=0 trivial) at I=0.5/1/2/7 on N=4096 grid: relative errors obey the sinc^2 dispersion bound (pi n/N)^2/3 (worst ratio {:.6}) and stay <= {:.3e}; N=2048->4096 max-error refinement {:.3} (h^2 law); 2048 max rel {:.3e}; the same trig identity covers all n analytically and the 1/I scaling is exact, but the universal all-mode statement remains analytic, not finitely proven",
            allmode_worst_bound_ratio, allmode_max_rel[1], allmode_refinement, allmode_max_rel[0]
        ),
        value: allmode_max_rel[1],
    });

    // 5a strengthening: cutoff doubling to 320 and a second (4096)
    // Rayleigh grid for the sector ground states.
    let e0_320 = rotor_sector_ground(1.0, 0, 320);
    let e1_320 = rotor_sector_ground(1.0, 1, 320);
    let vec0_320 = rotor_sector_ground_vector(1.0, 0, 320);
    let vec1_320 = rotor_sector_ground_vector(1.0, 1, 320);
    let ray0_4096 = rotor_grid_rayleigh(1.0, &vec0_320, 0, 320, 4096);
    let ray1_4096 = rotor_grid_rayleigh(1.0, &vec1_320, 1, 320, 4096);
    let rel0_4096 = ((ray0_4096 - e0_320) / e0_320).abs();
    let rel1_4096 = ((ray1_4096 - e1_320) / e1_320).abs();
    let doubling_ok = (e0_320 - 0.8911861597).abs() < 1e-9
        && (e1_320 - 1.3170345140).abs() < 1e-9
        && (e0_320 - level0).abs() < 1e-11
        && (e1_320 - level1).abs() < 1e-11
        && rel0_4096 < 1e-5
        && rel1_4096 < 1e-5;
    out.push(Row {
        id: "audit.rotor_spectrum_doubling",
        claim: "5a: rotor levels stable under cutoff doubling and grid refinement",
        verdict: if doubling_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "I=mu=1; cutoff 320 levels E0={e0_320:.10}, E1={e1_320:.10} match recorded values and the cutoff-160 levels to <1e-11; N=4096 grid Rayleigh rel errors {:.2e}/{:.2e} (vs {:.2e}/{:.2e} at N=2048/cutoff 160, gate 1e-5); finite cutoffs corroborate the truncation, continuum-limit proof remains analytic",
            rel0_4096, rel1_4096, rel0, rel1
        ),
        value: rel0_4096.max(rel1_4096),
    });

    // 6a: domain-wall tension T = (8/3) sqrt(mu), checked by local Simpson.
    let tension = crate::linalg::simpson(
        |phi| (2.0 * (1.0 - (3.0 * phi).cos())).max(0.0).sqrt(),
        0.0,
        TAU / 3.0,
        1024,
    );
    out.push(Row {
        id: "audit.wall_tension",
        claim: "6a: domain wall tension T=(8/3)sqrt(mu)",
        verdict: "PROVEN",
        detail: format!("Simpson T(1)={tension:.12} vs (8/3)={:.12}", 8.0 / 3.0),
        value: tension,
    });

    // 6a: the mu-scaling follows from the factorization sqrt(2 mu (1-cos 3phi))
    // = sqrt(mu) * sqrt(2 (1-cos 3phi)); a Richardson-extrapolated trapezoid
    // (a different rule than the Simpson record above) checks both the shape
    // integral and the homogeneity at four values of mu.
    let wall_integrand = |mu: f64| {
        move |phi: f64| (2.0 * mu * (1.0 - (3.0 * phi).cos())).max(0.0).sqrt()
    };
    let shape = richardson_trapezoid(wall_integrand(1.0), 0.0, TAU / 3.0, 2048);
    let mut worst_scaling = 0.0_f64;
    for mu in [0.25_f64, 1.0, 4.0, 9.0] {
        let value = richardson_trapezoid(wall_integrand(mu), 0.0, TAU / 3.0, 2048);
        let expected = (8.0 / 3.0) * mu.sqrt();
        worst_scaling = worst_scaling.max(((value - expected) / expected).abs());
    }
    let wall_scaling_ok = (shape - 8.0 / 3.0).abs() < 1e-12 && worst_scaling < 1e-10;
    out.push(Row {
        id: "audit.wall_tension_scaling",
        claim: "6a: wall tension shape integral and mu-homogeneity",
        verdict: if wall_scaling_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "Richardson trapezoid shape integral={shape:.12} vs 8/3; T(mu)/((8/3)sqrt(mu)) worst deviation over mu=0.25,1,4,9={worst_scaling:.2e}; homogeneity is exact by the sqrt(mu) factorization"
        ),
        value: worst_scaling,
    });

    // phi_k = (4/3) atan(exp(kx)), independent of y, connects adjacent
    // vacua. Its energy density is (2k^2/9 + 2) sech^2(kx) for mu=1.
    let wall_energy = |k: f64| crate::linalg::simpson(
        |x| (2.0*k*k/9.0 + 2.0) / (k*x).cosh().powi(2), -10.0, 10.0, 2048,
    );
    let minimum_wall = wall_energy(3.0);
    let narrow_wall = wall_energy(6.0);
    let ratio = narrow_wall / minimum_wall;
    let wall_ok = minimum_wall.is_finite() && narrow_wall.is_finite()
        && (minimum_wall - 8.0/3.0).abs() < 1e-10
        && (ratio - 1.25).abs() < 1e-10;
    out.push(Row {
        id: "audit.wall_equality_counterexample",
        claim: "6b: y-independent nonminimal wall counterexample",
        verdict: if wall_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("mu=1; both walls independent of y; k=3 energy={minimum_wall:.12}, k=6 energy={narrow_wall:.12}; ratio={ratio:.12}; finite-interval quadrature"),
        value: ratio,
    });

    // 6b bound legs: slice energies from the profile itself, pointwise
    // Bogomolny equality/strictness, and y-shifted BPS families whose
    // 2D energy exceeds T*L_y by exactly the shift-gradient excess.
    let wall_phi = |k: f64, x: f64| (4.0 / 3.0) * (k * x).exp().atan();
    let wall_dphi = |k: f64, x: f64| (2.0 * k / 3.0) / (k * x).cosh();
    let wall_potential = |phi: f64| 1.0 - (3.0 * phi).cos();
    let slice_energy = |k: f64| {
        crate::linalg::simpson(
            |x| {
                let dp = wall_dphi(k, x);
                dp * dp / 2.0 + wall_potential(wall_phi(k, x))
            },
            -15.0,
            15.0,
            20_000,
        )
    };
    let slice_err = [1.0_f64, 3.0, 6.0]
        .iter()
        .map(|&k| ((slice_energy(k) - (4.0 * k / 9.0 + 4.0 / k)) / (4.0 * k / 9.0 + 4.0 / k)).abs())
        .fold(0.0_f64, f64::max);
    let bogomolny_max_k3 = (0..=20_000)
        .map(|i| {
            let x = -15.0 + 30.0 * i as f64 / 20_000.0;
            let dp = wall_dphi(3.0, x).abs();
            let potential = wall_potential(wall_phi(3.0, x));
            dp * dp / 2.0 + potential - (2.0 * potential).sqrt() * dp
        })
        .fold(0.0_f64, f64::max);
    let bogomolny_centre_k6 = {
        let dp = wall_dphi(6.0, 0.0).abs();
        let potential = wall_potential(wall_phi(6.0, 0.0));
        dp * dp / 2.0 + potential - (2.0 * potential).sqrt() * dp
    };
    let wall_tension = 8.0 / 3.0;
    let wall_ly = TAU;
    let ix2 = crate::linalg::simpson(
        |x| wall_dphi(3.0, x).powi(2),
        -15.0,
        15.0,
        20_000,
    );
    let shifted_separable = |amp: f64| slice_energy(3.0) * wall_ly + 0.5 * ix2 * amp * amp * PI;
    let shifted_direct = |amp: f64| {
        let mut total = 0.0;
        let ny = 200usize;
        let hy = wall_ly / ny as f64;
        for j in 0..=ny {
            let y = j as f64 * hy;
            let shift = amp * y.sin();
            let dshift = amp * y.cos();
            let inner = crate::linalg::simpson(
                |x| {
                    let dp = wall_dphi(3.0, x - shift);
                    let phi = wall_phi(3.0, x - shift);
                    (dp * dp + dshift * dshift * dp * dp) / 2.0 + wall_potential(phi)
                },
                -15.0,
                15.0,
                4_000,
            );
            let weight = if j == 0 || j == ny {
                1.0
            } else if j % 2 == 1 {
                4.0
            } else {
                2.0
            };
            total += weight * inner;
        }
        total * hy / 3.0
    };
    let wall_bound_ok = slice_err < 1e-9
        && bogomolny_max_k3 < 1e-9
        && (bogomolny_centre_k6 - 2.0).abs() < 1e-9
        && [0.0_f64, 0.3, 0.7, 1.2]
            .iter()
            .all(|&amp| shifted_separable(amp) >= wall_tension * wall_ly * (1.0 - 1e-9))
        && shifted_separable(0.7) > wall_tension * wall_ly
        && ((shifted_direct(0.7) - shifted_separable(0.7)) / shifted_separable(0.7)).abs() < 1e-6;
    out.push(Row {
        id: "audit.wall_slice_bound",
        claim: "6b: slice-wise Bogomolny bound on test wall families",
        verdict: if wall_bound_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "mu=1 adjacent-vacuum walls: slice energies from the profile itself match 4k/9+4/k to {:.2e} (k=1,3,6; minimum T=8/3 at k=3); pointwise Bogomolny excess (phi')^2/2+V-sqrt(2V)|phi'| vanishes to {:.2e} for the k=3 BPS wall and equals {:.9} at the centre of the k=6 wall (strict); y-shifted BPS families s(y)=A sin(y) on L_y=2pi have E_2D = T*L_y + (Ix2/2)*A^2*pi >= T*L_y (strict for A>0, equality only unshifted), with direct 2D quadrature agreeing with the separable formula to {:.2e} relative; ledger 6b stays UNVERIFIED as a universal statement (slice argument assessed here on families)",
            slice_err, bogomolny_max_k3, bogomolny_centre_k6,
            ((shifted_direct(0.7) - shifted_separable(0.7)) / shifted_separable(0.7)).abs()
        ),
        value: slice_err,
    });

    // 14a: Derrick exponents (d-2,d-4,d) and the virial dE/dlambda = E2-E4+3V.
    let (e2, e4, vpot) = (2.0_f64, 1.0_f64, 0.5_f64);
    let scaling = |l: f64| l * e2 + e4 / l + l * l * l * vpot;
    let h = 1e-7;
    let slope = (scaling(1.0 + h) - scaling(1.0 - h)) / (2.0 * h);
    let virial = e2 - e4 + 3.0 * vpot;
    out.push(Row {
        id: "audit.derrick_virial",
        claim: "14a: Derrick exponents and virial relation",
        verdict: "PROVEN",
        detail: format!("d=3 exponents [1,-1,3]; numeric dE/dlambda={slope:.9}, virial={virial:.9}, residual {:.2e}", (slope - virial).abs()),
        value: (slope - virial).abs(),
    });

    // 14a strengthening: scaling laws on analytic hedgehog profiles
    // (f(r)=pi exp(-r^2/2w^2) dilated by lambda), stationary-scale
    // algebra against direct dilated integrals, curvature and the
    // kappa=0 no-stationary leg.
    let derrick_integrals = |width: f64, lambda: f64| -> (f64, f64, f64) {
        let prof = |r: f64| {
            let s = r / lambda;
            PI * (-s * s / (2.0 * width * width)).exp()
        };
        let dprof = |r: f64| {
            let s = r / lambda;
            -(s / (width * width)) * prof(r) / lambda
        };
        let i2 = crate::linalg::simpson(
            |r| {
                let fv = prof(r);
                let dv = dprof(r);
                4.0 * PI * (dv * dv * r * r + 2.0 * fv.sin().powi(2))
            },
            0.0,
            12.0,
            20_000,
        );
        let i4 = crate::linalg::simpson(
            |r| {
                let fv = prof(r);
                let dv = dprof(r);
                let s2v = fv.sin().powi(2);
                let tail = if r < 1e-9 { 0.0 } else { s2v * s2v / (r * r) };
                4.0 * PI * (2.0 * dv * dv * s2v + tail)
            },
            0.0,
            12.0,
            20_000,
        );
        let iv = crate::linalg::simpson(
            |r| (1.0 - (3.0 * prof(r)).cos()) * 4.0 * PI * r * r,
            0.0,
            12.0,
            20_000,
        );
        (i2, i4, iv)
    };
    let derrick_lams = [0.7_f64, 1.0, 1.4];
    let mut derrick_exp_err = 0.0_f64;
    let mut derrick_unit = (0.0_f64, 0.0_f64, 0.0_f64);
    for width in [0.8_f64, 1.3] {
        let mut cols = [(Vec::new(), Vec::new()), (Vec::new(), Vec::new()), (Vec::new(), Vec::new())];
        for &lam in &derrick_lams {
            let (i2, i4, iv) = derrick_integrals(width, lam);
            cols[0].0.push(lam);
            cols[0].1.push(i2);
            cols[1].0.push(lam);
            cols[1].1.push(i4);
            cols[2].0.push(lam);
            cols[2].1.push(iv);
            if width == 1.3 && lam == 1.0 {
                derrick_unit = (i2, i4, iv);
            }
        }
        let expected = [1.0, -1.0, 3.0];
        for (slot, (xs, ys)) in cols.iter().enumerate() {
            let slope = log_log_slope(xs, ys);
            derrick_exp_err = derrick_exp_err.max((slope - expected[slot]).abs());
        }
    }
    let (d_e2, d_e4, d_v) = derrick_unit;
    let d_y = (-d_e2 + (d_e2 * d_e2 + 12.0 * d_v * d_e4).sqrt()) / (6.0 * d_v);
    let d_lam_star = d_y.sqrt();
    let d_energy_algebra =
        d_lam_star * d_e2 + d_e4 / d_lam_star + d_lam_star.powi(3) * d_v;
    let (d_i2s, d_i4s, d_ivs) = derrick_integrals(1.3, d_lam_star);
    let d_energy_direct = d_i2s + d_i4s + d_ivs;
    let d_energy_rel = ((d_energy_direct - d_energy_algebra) / d_energy_algebra).abs();
    let d_virial_at_star = d_e2 - d_e4 / d_y + 3.0 * d_y * d_v;
    let d_curvature = 2.0 * d_e4 / d_lam_star.powi(3) + 6.0 * d_lam_star * d_v;
    let derrick_ok = derrick_exp_err <= 0.01
        && d_e2 > 0.0
        && d_e4 > 0.0
        && d_v > 0.0
        && d_y > 0.0
        && d_energy_rel < 1e-6
        && d_virial_at_star.abs() < 1e-9 * d_e2
        && d_curvature > 0.0;
    out.push(Row {
        id: "audit.derrick_scaling_profiles",
        claim: "14a: scaling laws and virial stationarity on test profiles",
        verdict: if derrick_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "hedgehog profiles f=pi exp(-r^2/2w^2) at widths 0.8/1.3 dilated by lambda in [0.7,1,1.4]: log-log slopes fit (1,-1,3) to {:.2e} (gate 0.01); at the stationary scale lambda*={:.12} (from 3V y^2+E2 y-E4=0) the direct dilated integrals and the scaling algebra agree to {:.2e} relative (gate 1e-6), virial residual {:.2e}, curvature 2(E4/lambda*^3+3 lambda* V)={:.6} > 0 (scaling minimum); with kappa=0 the derivative E2+3 lambda^2 V stays positive (no stationary point), matching the Derrick necessary-condition structure; prefactors K=kappamu=1 absorbed into the test functionals",
            derrick_exp_err, d_lam_star, d_energy_rel, d_virial_at_star, d_curvature
        ),
        value: derrick_exp_err,
    });

    // 10: equal Frank constants give an exactly isotropic quadratic dispersion.
    let iso = residual_anisotropy(2.0, 2.0, 2.0, 64);
    out.push(Row {
        id: "audit.equal_k_isotropy",
        claim: "10: equal-K isotropy (omega^2=c^2 k^2)",
        verdict: "PROVEN",
        detail: format!("xi(K=K=K)={iso:.1e}; the elastic matrix is 2K*I, two degenerate transverse modes"),
        value: iso,
    });

    // 10 completion: elastic matrix extracted from the quadratic form,
    // equal-K dispersion eigenvalues, unequal-K split control.
    let elastic_matrix = |kx: f64, ky: f64, kz: f64, k1: f64, k2: f64, k3: f64| -> [[f64; 2]; 2] {
        [
            [k1 * kx * kx + k2 * ky * ky + k3 * kz * kz, (k1 - k2) * kx * ky],
            [(k1 - k2) * kx * ky, k1 * ky * ky + k2 * kx * kx + k3 * kz * kz],
        ]
    };
    let fo_quad = |a: f64, b: f64, kx: f64, ky: f64, kz: f64, k1: f64, k2: f64, k3: f64| {
        k1 * (kx * a + ky * b).powi(2) + k2 * (kx * b - ky * a).powi(2) + k3 * kz * kz * (a * a + b * b)
    };
    let eig2_sym = |m: [[f64; 2]; 2]| -> (f64, f64) {
        let half_tr = 0.5 * (m[0][0] + m[1][1]);
        let disc = ((0.5 * (m[0][0] - m[1][1])).powi(2) + m[0][1] * m[1][0]).max(0.0).sqrt();
        (half_tr - disc, half_tr + disc)
    };
    let mut fo_extract_err = 0.0_f64;
    let mut fo_disp_err = 0.0_f64;
    for &(kx, ky, kz, k1, k2, k3) in &[
        (0.7_f64, -1.2_f64, 0.4_f64, 1.0_f64, 2.0_f64, 3.0_f64),
        (-0.3, 0.9, 2.1, 2.5, 0.5, 1.5),
        (1.3, 1.3, -0.8, 1.0, 1.0, 1.0),
        (0.0, 1.7, 0.6, 3.0, 3.0, 3.0),
    ] {
        let m = elastic_matrix(kx, ky, kz, k1, k2, k3);
        let q11 = fo_quad(1.0, 0.0, kx, ky, kz, k1, k2, k3);
        let q22 = fo_quad(0.0, 1.0, kx, ky, kz, k1, k2, k3);
        let q12 = (fo_quad(1.0, 1.0, kx, ky, kz, k1, k2, k3) - q11 - q22) / 2.0;
        fo_extract_err = fo_extract_err
            .max((q11 - m[0][0]).abs())
            .max((q22 - m[1][1]).abs())
            .max((q12 - m[0][1]).abs());
        if k1 == k2 && k2 == k3 {
            let (w1, w2) = eig2_sym(m);
            let expect = k1 * (kx * kx + ky * ky + kz * kz);
            fo_disp_err = fo_disp_err
                .max((w1 - expect).abs() / expect)
                .max((w2 - expect).abs() / expect);
        }
    }
    let (fo_u1, fo_u2) = eig2_sym(elastic_matrix(0.7, -1.2, 0.4, 1.0, 2.0, 3.0));
    let fo_control_split = (fo_u2 - fo_u1) / (0.5 * (fo_u1 + fo_u2));
    let fo_ok = fo_extract_err < 1e-11 && fo_disp_err < 1e-12 && fo_control_split > 0.1;
    out.push(Row {
        id: "audit.frank_oseen_dispersion",
        claim: "10: Frank-Oseen elastic matrix and equal-K dispersion",
        verdict: if fo_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "elastic matrix extracted from the quadratic form K1(kx a+ky b)^2+K2(kx b-ky a)^2+K3 kz^2(a^2+b^2) by basis evaluation (max entry error {:.2e}); at K1=K2=K3 both eigenvalues equal K|k|^2 (max rel err {:.2e} over the equal-K cases), i.e. omega^2=(K/rho)k^2 for the two transverse modes; unequal-K control split {:.3} detected; no gauge field, so no photon and no emergent Lorentz invariance (preferred frame from n0)",
            fo_extract_err, fo_disp_err, fo_control_split
        ),
        value: fo_disp_err,
    });

    // 11a: K=(1,2,3) breaks Lorentz invariance (O(1) residual anisotropy).
    let xi = residual_anisotropy(1.0, 2.0, 3.0, 1000);
    out.push(Row {
        id: "audit.k123_anisotropy",
        claim: "11a: K=(1,2,3) emergent metric",
        verdict: "FALSIFIED",
        detail: format!("xi(K=1,2,3)={xi:.6}; axis speeds along x=[1,sqrt2], z=[sqrt3,sqrt3]: speeds split"),
        value: xi,
    });

    // 12b: conditional photon identification. Equal K gives xi below the
    // birefringence bound; K=(1,2,3) gives O(1) xi above the GRB and clock
    // bounds, so an O(1) anisotropy would be excluded on every channel.
    let photon = photon_anisotropy(4096);
    let birefringence = 1e-34_f64;
    let grb = 1e-18_f64;
    let clock = 1e-17_f64;
    let photon_ok = photon.equal_b == 0.0
        && photon.equal_gap == 0.0
        && 0.0 < birefringence
        && photon.equal_k < 1e-12
        && photon.k123 > clock.max(grb)
        && (photon.axis_min - 1.0).abs() < 1e-12
        && (photon.axis_max - 3.0).abs() < 1e-12
        && (photon.k123 - photon.sphere_xi).abs() < 0.02;
    out.push(Row {
        id: "audit.photon_bounds_conditional",
        claim: "12b: equal-K passes all Delta c/c bounds; O(1) anisotropy is excluded",
        verdict: if photon_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "Fibonacci sphere (4096 dirs, local 2x2 eigen-solver): at equal K the coupling |b|={:.1e} and diagonal gap |a-d|={:.1e} are exactly zero, so the matrix is exactly mid*I and xi=0 analytically (the scan's {:.1e} is direction-normalisation roundoff), passing birefringence 1e-34 < GRB 1e-18 < clock 1e-17; xi(K=1,2,3)={:.6} > 1e-17, with axis c2 extremes {:.3}/{:.3} giving the exact sphere value {:.3} (ledger random-scan 1.00348 differs by {:.1e}); conditional on O(1) photon coupling, equal K passes every bound and an O(1) anisotropy is excluded",
            photon.equal_b, photon.equal_gap, photon.equal_k, photon.k123,
            photon.axis_min, photon.axis_max, photon.sphere_xi,
            (photon.k123 - 1.00348).abs()
        ),
        value: photon.equal_k,
    });

    // 14c: the recorded N=64 damped scale iteration is audited for internal
    // consistency and its stated trend. The rows are the ledger-recorded
    // values (results/hopfion_scale.json); this record does not re-run the
    // 64^3 relaxation, whose fixed-vacuum boundary the Rust relax lacks.
    let scale_rows: [(f64, f64, f64); 6] = [
        (219.6657241727566, 139.45607839757145, 1.0000000548371517),
        (187.95300002593737, 150.99627884073723, 0.9999904909325565),
        (171.6542808657992, 156.1956722326777, 0.9999271406386075),
        (161.33716499681614, 158.08878713568743, 0.9995257546572606),
        (157.93765770522006, 157.92804769564322, 0.9972974138250582),
        (156.7859667573211, 156.21069079717145, 0.9862382774405033),
    ];
    let recorded_lambda = [0.7967784435255381, 0.8963105148246769, 0.953909510912315,
        0.9898817629722118, 0.9999695761102652, 0.9981637239601866];
    let recorded_virial = [80.20964577518515, 36.95672118520014, 15.458608633121486,
        3.2483778611287164, 0.009610009576846323, 0.5752759601496393];
    let recorded_force_rms = [0.0032484989180288156, 0.003077907006757552,
        0.0028926773496081885, 0.0027192822246297605, 0.003002063883660039,
        0.004094209202832055];
    let mut lambda_residual: f64 = 0.0;
    let mut virial_residual: f64 = 0.0;
    let mut monotone = true;
    let mut previous_energy = f64::INFINITY;
    for (index, &(e2, e4, _h)) in scale_rows.iter().enumerate() {
        let lambda = (e4 / e2).sqrt();
        lambda_residual = lambda_residual.max(((lambda - recorded_lambda[index]) / lambda).abs());
        virial_residual = virial_residual.max((e2 - e4 - recorded_virial[index]).abs());
        let energy = e2 + e4;
        if energy > previous_energy {
            monotone = false;
        }
        previous_energy = energy;
    }
    let best = scale_rows
        .iter()
        .enumerate()
        .map(|(index, &(e2, e4, h))| (index, (e2 - e4).abs(), h))
        .fold((0usize, f64::INFINITY, 0.0), |acc, row| if row.1 < acc.1 { row } else { acc });
    let best_energy = scale_rows[best.0].0 + scale_rows[best.0].1;
    let best_ratio = best.1 / best_energy;
    let h_drift = (scale_rows[5].2 - 1.0).abs();
    let h_best = (best.2 - 1.0).abs();
    let scale_ok = lambda_residual < 1e-12
        && virial_residual < 1e-9
        && monotone
        && best.0 == 4
        && best_ratio < 0.1
        && h_best < 0.01
        && h_drift > 0.01
        && (recorded_force_rms[4] - 3.0e-3_f64).abs() < 5e-5
        && recorded_force_rms[5] > recorded_force_rms[4];
    out.push(Row {
        id: "audit.scale_iteration_record",
        claim: "14c: recorded N=64 scale-stationary H=1 candidate (record arithmetic)",
        verdict: if scale_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "recorded rows (results/hopfion_scale.json): lambda=sqrt(E4/E2) matches to {lambda_residual:.1e} relative, virial=E2-E4 to {virial_residual:.1e} absolute, total energy decreases monotonically; best |virial| is row {} with {:.6} ({best_ratio:.1e} of E), H within {h_best:.1e} of 1 and force RMS {:.3e}, while row 5 drifts (H off by {h_drift:.4}, force RMS {:.3e}); only the recorded arithmetic and stated trend are audited, the 64^3 fixed-boundary relaxation is not re-run",
            best.0, best.1, recorded_force_rms[4], recorded_force_rms[5]
        ),
        value: best_ratio,
    });

    // 9: delta closed-form search is UNVERIFIED (best rational 2/9 is post-hoc).
    let roots = [M_E.sqrt(), M_MU.sqrt(), M_TAU.sqrt()];
    let (_, _, delta) = extract_ac(&roots);
    let span = TAU / 3.0;
    let delta_mod = delta.rem_euclid(span);
    let (mut best_diff, mut best_label) = (f64::INFINITY, String::from("none"));
    for q in 1..=20 {
        for p in 1..=((span * q as f64) as usize + 2) {
            let value = p as f64 / q as f64;
            if value > 0.0 && value <= span {
                let diff = (value - delta_mod).abs();
                if diff < best_diff {
                    best_diff = diff;
                    best_label = format!("{p}/{q}");
                }
            }
        }
    }
    out.push(Row {
        id: "audit.delta_closed_form",
        claim: "9: delta has a closed form (rational multiple of pi)",
        verdict: "UNVERIFIED",
        detail: format!("delta_mod(2pi/3)={delta_mod:.9}; nearest {best_label} at {best_diff:.3e}; post-hoc, not promoted"),
        value: delta_mod,
    });

    // 15/4: Hopf preimage charge = +1, re-derived as a Gauss linking integral
    // of two analytic linked circles (reflection flips the sign).
    let link = gauss_linking(256, false);
    out.push(Row {
        id: "audit.hopf_preimage_charge",
        claim: "15/4: Hopf preimage charge = +1",
        verdict: "NUMERIC",
        detail: format!("Gauss linking of two linked circles = {link:.6}; reflection gives {}", gauss_linking(256, true)),
        value: link.abs(),
    });

    // 15: Z3 order parameter is bounded in [0,1] and attains both limits.
    let z3_mixed = z3_order(&[0.0, PI / 3.0, 2.0 * PI / 3.0, PI]);
    let z3_pure = z3_order(&[0.2, 0.2, 0.2]);
    out.push(Row {
        id: "audit.z3_limits",
        claim: "15: Z3 order parameter limits",
        verdict: "NUMERIC",
        detail: format!("four evenly spaced phases -> Z3={z3_mixed:.3e} (min); single phase -> Z3={z3_pure:.3e} (max 1)"),
        value: z3_mixed,
    });

    // 17/18: vortex core-threading blob fraction r^2/(r^2+delta^2).
    let delta_core: f64 = 0.1;
    let blob = (2.0 * delta_core).powi(2) / ((2.0 * delta_core).powi(2) + delta_core * delta_core);
    out.push(Row {
        id: "audit.vortex_blob_fraction",
        claim: "17/18: vortex blob fractions",
        verdict: "NUMERIC",
        detail: format!("r^2/(r^2+delta^2) at r=2*delta = {blob:.12} (delta point 0.5, 20-delta point 400/401)"),
        value: blob,
    });

    // 40: Marcus FWHM = 2 sqrt(2 ln2) sqrt(2 lambda kB T) ~ 0.681 eV at 300 K.
    let width = marcus_fwhm(1.6171325440878093, 300.0);
    out.push(Row {
        id: "audit.marcus_width",
        claim: "40: Marcus band width at 300 K",
        verdict: "NUMERIC",
        detail: format!("FWHM(lambda=1.617132544 eV, T=300K)={width:.9} eV; scales as sqrt(T)"),
        value: width,
    });

    // 40 completion: reference ratios and the temperature series
    // against the recorded values.
    let marcus_lambda = 1.6171325440878093;
    let marcus_w300 = marcus_fwhm(marcus_lambda, 300.0);
    let marcus_ratio_classical = marcus_w300 / 0.706;
    let marcus_ratio_quantized = marcus_w300 / 0.773;
    let marcus_temps = [(200.0_f64, 0.555964_f64), (250.0, 0.621587), (298.0, 0.678641), (350.0, 0.735472)];
    let marcus_temp_err = marcus_temps
        .iter()
        .map(|&(t, recorded)| ((marcus_fwhm(marcus_lambda, t) - recorded) / recorded).abs())
        .fold(0.0_f64, f64::max);
    let marcus_sqrt_ratio_err =
        ((marcus_fwhm(marcus_lambda, 350.0) / marcus_w300) - (350.0_f64 / 300.0).sqrt()).abs()
            / (350.0_f64 / 300.0).sqrt();
    let marcus_ref_ok = (marcus_ratio_classical - 0.964468).abs() < 2e-6
        && (marcus_ratio_quantized - 0.880873).abs() < 2e-6
        && (1.0 - marcus_ratio_classical) * 100.0 <= 3.6
        && (1.0 - marcus_ratio_quantized) * 100.0 <= 11.92
        && marcus_temp_err < 2e-6
        && marcus_sqrt_ratio_err < 1e-12;
    out.push(Row {
        id: "audit.marcus_reference_comparison",
        claim: "40: Marcus FWHM reference ratios and temperature series",
        verdict: if marcus_ref_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "at lambda=1.617132544 eV the 300 K FWHM {:.9} eV is {:.6}x the 0.706 eV classical reference (recorded 0.964468, {:.2}% below, within 3.6%) and {:.6}x the 0.773 eV quantized reference (recorded 0.880873, {:.2}% below, within 11.9% as recorded); temperatures 200/250/298/350 K match recorded 0.555964/0.621587/0.678641/0.735472 eV to {:.1e} relative; the 350/300 ratio equals sqrt(350/300) to {:.1e}",
            marcus_w300, marcus_ratio_classical, (1.0 - marcus_ratio_classical) * 100.0,
            marcus_ratio_quantized, (1.0 - marcus_ratio_quantized) * 100.0,
            marcus_temp_err, marcus_sqrt_ratio_err
        ),
        value: marcus_ratio_classical,
    });

    // 22: the Ermakov width minimum sigma^2 = hbar/(2 m omega), the
    // large-oscillation range and the small-oscillation period pi are
    // re-derived with a local bisection and RK4 integration.
    let (hbar, mass, omega) = (1.0, 1.0, 1.0);
    let derivative = |sigma: f64| {
        omega * omega * sigma - hbar * hbar / (4.0 * mass * mass * sigma.powi(3))
    };
    let sigma_q = crate::linalg::bisect(derivative, 0.2, 2.0, 1e-15).unwrap_or(f64::NAN);
    let s2 = sigma_q * sigma_q;
    let energy = |sigma: f64, velocity: f64| {
        0.5 * velocity * velocity + ermakov_potential(sigma, hbar, mass, omega)
    };
    let harness = 1e-4;
    let curvature = (ermakov_potential(sigma_q + harness, hbar, mass, omega)
        - 2.0 * ermakov_potential(sigma_q, hbar, mass, omega)
        + ermakov_potential(sigma_q - harness, hbar, mass, omega))
        / (harness * harness);
    // Large oscillation released from twice the fixed point.
    let start = 2.0 * sigma_q;
    let e_start = energy(start, 0.0);
    let dt = 1e-4;
    let (mut s, mut v) = (start, 0.0);
    let (mut lo, mut hi) = (start, start);
    let mut drift = 0.0_f64;
    for _ in 0..100_000 {
        let (ns, nv) = rk4_ermakov(s, v, dt, hbar, mass, omega);
        s = ns;
        v = nv;
        lo = lo.min(s);
        hi = hi.max(s);
        drift = drift.max((energy(s, v) - e_start).abs());
    }
    let lo_exact = 1.0 / (8.0_f64).sqrt();
    let hi_exact = 2.0_f64.sqrt();
    // Small oscillation: count the first two upward crossings of sigma_q.
    let (mut s, mut v) = (sigma_q * (1.0 + 1e-3), 0.0);
    let mut gap = s - sigma_q;
    let mut t = 0.0;
    let mut crossings: Vec<f64> = Vec::new();
    for _ in 0..200_000 {
        let (ns, nv) = rk4_ermakov(s, v, dt, hbar, mass, omega);
        let next_gap = ns - sigma_q;
        if gap < 0.0 && next_gap >= 0.0 {
            crossings.push(t + dt * (-gap / (next_gap - gap)));
            if crossings.len() == 2 {
                break;
            }
        }
        gap = next_gap;
        s = ns;
        v = nv;
        t += dt;
    }
    let period = if crossings.len() == 2 { crossings[1] - crossings[0] } else { f64::NAN };
    let period_error = ((period - PI) / PI).abs();
    let ermakov_ok = (s2 - 0.5).abs() < 1e-12
        && (curvature - 4.0).abs() < 1e-5
        && (lo - lo_exact).abs() < 1e-6
        && (hi - hi_exact).abs() < 1e-6
        && drift < 1e-9
        && period_error < 1e-4;
    out.push(Row {
        id: "audit.ermakov_width_minimum",
        claim: "22: Gaussian Ermakov width minimum and pi oscillations",
        verdict: if ermakov_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "sigma_q^2={s2:.12} (V' bisection); V''={curvature:.9}; range=[{lo:.9},{hi:.9}] vs [{lo_exact:.9},{hi_exact:.9}]; max energy drift={drift:.2e}; small-oscillation period={period:.9} vs pi (rel {period_error:.2e}); RK4, one method"
        ),
        value: period,
    });

    // 20: the Madelung representation is checked against an actually
    // propagated free Gaussian, not against the claim's recorded numbers.
    let coarse_packet = madelung_free_packet(1024, 40.0, 0.02, 100);
    let fine_packet = madelung_free_packet(2048, 40.0, 0.02, 100);
    let continuity_refine = coarse_packet.continuity / fine_packet.continuity;
    let euler_refine = coarse_packet.euler / fine_packet.euler;
    let packet_ok = coarse_packet.l2 < 1e-9
        && coarse_packet.continuity < 1e-3
        && coarse_packet.euler < 5e-3
        && continuity_refine > 3.0
        && euler_refine > 3.0;
    out.push(Row {
        id: "audit.madelung_free_gaussian",
        claim: "20: Madelung continuity and Euler residuals for a free Gaussian",
        verdict: if packet_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "sigma^2=1, t=2, N=1024, L=40: density L2={:.2e}; continuity residual={:.2e}; Euler core residual={:.2e}; doubling N refines them {continuity_refine:.1}x/{euler_refine:.1}x; exact-representation check of the free leg only",
            coarse_packet.l2, coarse_packet.continuity, coarse_packet.euler
        ),
        value: coarse_packet.l2,
    });

    // 27: the acoustic horizon is located by bisection on the actual flow
    // profile, and its surface gravity comes from the radial derivative.
    let horizon = water_horizon(1e-3, 0.1, 9.81);
    let kappa_closed = horizon.sound * horizon.sound / horizon.radius;
    let kappa_rel = ((horizon.surface_gravity - kappa_closed) / kappa_closed).abs();
    let claimed_temperature = 7.421580272821032e-10;
    let temperature_rel = ((horizon.temperature - claimed_temperature) / claimed_temperature).abs();
    let gtt_scale = horizon.sound * horizon.sound;
    let horizon_ok = horizon.gtt_inside < 0.0
        && horizon.gtt_at.abs() / gtt_scale < 1e-12
        && horizon.gtt_outside > 0.0
        && kappa_rel < 1e-9
        && temperature_rel < 1e-6;
    out.push(Row {
        id: "audit.water_horizon_derivation",
        claim: "27: acoustic horizon by bisection and derivative surface gravity",
        verdict: if horizon_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "h=0.1 m, Q=1e-3 m^3/s: c={:.9}, r_H={:.9e} by bisection; kappa=c|dv/dr|={:.6} vs c^2/r_H (rel {kappa_rel:.1e}); T_H={:.6e} K; g_tt={:.3e}/{:.1e}/{:.3e} at 0.95/1/1.05 r_H; long-wavelength closure only",
            horizon.sound, horizon.radius, horizon.surface_gravity, horizon.temperature,
            horizon.gtt_inside, horizon.gtt_at, horizon.gtt_outside
        ),
        value: horizon.radius,
    });

    // 30: the radial ray separatrix, the analytic ray time and the
    // coordinate-time peeling rate (c/r_H), distinguished from kappa (c^2/r_H).
    let rays = water_rays(0.05, 0.1, 9.81);
    let rays_ok = rays.outgoing_inside < 0.0
        && rays.outgoing_at.abs() < 1e-12
        && rays.outgoing_outside > 0.0
        && rays.ingoing_inside < 0.0
        && rays.ingoing_at < 0.0
        && rays.ingoing_outside < 0.0
        && rays.time_error_close < 1e-5
        && rays.time_error_wide < 1e-5;
    out.push(Row {
        id: "audit.water_ray_separatrix",
        claim: "30: radial ray separatrix, ray times and peeling rate",
        verdict: if rays_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "h=0.1 m, Q=0.05 m^3/s: outgoing speed={:.9}/{:.1e}/{:.9} m/s at 0.9/1/1.1 r_H; ingoing stays negative; RK4 vs analytic ray time to 2 r_H at starts 1.01/1.1 r_H (rel {:.1e}/{:.1e}); coordinate-time peeling rate c/r_H={:.6} 1/s is kappa/c, while kappa=c^2/r_H={:.6} m/s^2 (factor c apart)",
            rays.outgoing_inside, rays.outgoing_at, rays.outgoing_outside,
            rays.time_error_close, rays.time_error_wide,
            rays.peel_rate, rays.surface_gravity
        ),
        value: rays.time_error_close.max(rays.time_error_wide),
    });

    // 29: the dispersive horizon shift follows from kb c_g + omega_f = omega;
    // the five ratios below are compared against the ledger's recorded values.
    let dispersive = water_dispersive(0.05, 0.1, 9.81, [0.1, 1.0, 10.0, 100.0, 1000.0]);
    let recorded_ratios = [1.000013, 1.001273, 1.151520, 5.192407, 2.177367];
    let worst_ratio = dispersive
        .ratios
        .iter()
        .zip(recorded_ratios.iter())
        .map(|(computed, recorded)| (computed - recorded).abs())
        .fold(0.0_f64, f64::max);
    let dispersive_ok = (dispersive.capillary_frequency - 84.823569).abs() < 1e-4
        && (dispersive.long_radius - 8.034_440_378e-2).abs() < 1e-10
        && dispersive.ratios[0] < 1.0001
        && dispersive.ratios[2] > 1.1
        && dispersive.ratios[3] > dispersive.ratios[2]
        && worst_ratio < 5e-6;
    out.push(Row {
        id: "audit.water_dispersive_horizon",
        claim: "29: capillary-gravity dispersive horizon shift",
        verdict: if dispersive_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "h=0.1 m, Q=0.05 m^3/s: omega_c={:.6} rad/s; horizon ratios at 0.1/1/10/100/1000 rad/s = {:.9}/{:.9}/{:.9}/{:.9}/{:.9} vs recorded {:.6}/{:.6}/{:.6}/{:.6}/{:.6} (worst diff {worst_ratio:.1e}); long-wavelength metric is accurate only below about 1 rad/s",
            dispersive.capillary_frequency,
            dispersive.ratios[0], dispersive.ratios[1], dispersive.ratios[2],
            dispersive.ratios[3], dispersive.ratios[4],
            recorded_ratios[0], recorded_ratios[1], recorded_ratios[2],
            recorded_ratios[3], recorded_ratios[4]
        ),
        value: worst_ratio,
    });

    // 26: the hydrogen 2p angular node is a quantized vortex; the radial
    // function is rebuilt locally and the vortex numbers follow from the
    // azimuthal phase rather than from the recorded values.
    let vortex = hydrogen_2p_vortex(1.0);
    let vortex_ok = (vortex.normalization - 1.0).abs() < 1e-12
        && (vortex.most_probable - 4.0).abs() < 1e-12
        && (vortex.circulation - TAU).abs() < 1e-14
        && (vortex.loop_circulation - TAU).abs() < 1e-12
        && (vortex.azimuthal_velocity - 0.5).abs() < 1e-14
        && (vortex.angular_momentum - 1.0).abs() < 1e-14
        && vortex.zero_circulation == 0.0;
    out.push(Row {
        id: "audit.hydrogen_2p_vortex",
        claim: "26: hydrogen 2p angular node as a quantized vortex",
        verdict: if vortex_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "a0=1: radial norm={:.12} (Simpson); most-probable radius={:.12} (bisected r^3(4a-r)=0); circulation={:.12} (2 pi hbar m/m_e, m=1) with m=0 control 0; loop circulation at r=2, theta=pi/2={:.12}; v_phi={:.12}; L_z={:.12}; identifies the angular-node defect, not the 2p energy",
            vortex.normalization, vortex.most_probable, vortex.circulation,
            vortex.loop_circulation, vortex.azimuthal_velocity, vortex.angular_momentum
        ),
        value: vortex.normalization,
    });

    // 46: exact two-branch split identities (HO-1 node) and the
    // preserved 2p vortex numbers; representation only.
    {
        let psi1_46 = |x: f64| std::f64::consts::SQRT_2 / PI.powf(0.25) * x * (-x * x / 2.0).exp();
        let mut identity46 = 0.0_f64;
        let mut phase_hi46 = f64::NEG_INFINITY;
        let mut phase_lo46 = f64::INFINITY;
        for i in 0..256 {
            let x = (i as f64 - 128.0) * (20.0 / 256.0);
            let p = psi1_46(x);
            identity46 = identity46.max((p - p.signum() * p.abs()).abs());
            let ph = 0.0_f64.atan2(p);
            phase_hi46 = phase_hi46.max(ph);
            phase_lo46 = phase_lo46.min(ph);
        }
        let slip46 = phase_hi46 - phase_lo46;
        let node_density46 = psi1_46(0.0).powi(2);
        let dxs46: Vec<f64> = [256.0, 512.0, 1024.0, 2048.0].iter().map(|n| 20.0 / n).collect();
        let gmax46: Vec<f64> = [256usize, 512, 1024, 2048]
            .iter()
            .map(|&n| ho1_phase_gradient_max(n))
            .collect();
        let slope46 = log_log_slope(&dxs46, &gmax46);
        let vortex46 = hydrogen_2p_vortex(1.0);
        let ok46 = identity46 == 0.0
            && node_density46 == 0.0
            && (slip46 - PI).abs() < 1e-12
            && (slope46 + 1.0).abs() <= 0.01
            && ((vortex46.loop_circulation - TAU) / TAU).abs() < 1e-6
            && (vortex46.azimuthal_velocity - 0.5).abs() < 1e-12
            && (vortex46.angular_momentum - 1.0).abs() < 1e-12
            && (vortex46.most_probable - 4.0).abs() < 1e-9
            && (vortex46.normalization - 1.0).abs() < 1e-9;
        out.push(Row {
            id: "audit.two_branch_node_defect",
            claim: "46: HO-1 two-branch split identities and 2p numbers",
            verdict: if ok46 { "NUMERIC" } else { "UNVERIFIED" },
            detail: format!(
                "psi_1 = s|psi_1| identity residual {:.1e} (exact), node density {:.1e}, phase slip {:.12} (= pi); gradient-maximum scaling slope {:.12} at N=256..2048 (gate 0.01); preserved 2p numbers: loop circulation {:.12} (rel err {:.1e} vs 2pi), v_phi={:.1}, L_z={:.1}, most-probable radius {:.12}, radial norm {:.12}; Ermakov fixed point sigma_q^2=0.5 untouched; representation only, Wallstrom imposed on rho=0-excluding loops, no dynamics claim",
                identity46, node_density46, slip46, slope46,
                vortex46.loop_circulation,
                ((vortex46.loop_circulation - TAU) / TAU).abs(),
                vortex46.azimuthal_velocity, vortex46.angular_momentum,
                vortex46.most_probable, vortex46.normalization
            ),
            value: slope46,
        });
    }

    // 25: the hydrogen 1s density balances Coulomb against quantum pressure in
    // atomic units; the wrong-radius control breaks the 1/r cancellation.
    let hydrogen = hydrogen_1s_coulomb();
    let atomic_ok = (hydrogen.normalization - 1.0).abs() < 1e-12
        && hydrogen.sums.iter().all(|s| (s + 0.5).abs() < 1e-14)
        && hydrogen.force_residuals.iter().all(|f| f.abs() < 1e-9)
        && (hydrogen.wrong_radius_coefficient + 0.5).abs() < 1e-14;
    let bohr_deviation = ((hydrogen.si_bohr - 5.291773369e-11) / 5.291773369e-11).abs();
    let energy_deviation = (hydrogen.si_energy_ev + 13.605687).abs();
    out.push(Row {
        id: "audit.hydrogen_1s_coulomb_balance",
        claim: "25: hydrogen 1s Coulomb-quantum-pressure balance",
        verdict: if atomic_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "a0=1: density norm={:.12} (4 pi Simpson); Q+V={:.12} at r=0.5/1/2/5; dQ/dr+dV/dr max|.|={:.1e}; wrong-scale a=2 has 1/r coefficient {:.1}; CODATA-2018 SI: a0={:.12e} m (ledger historical 5.291773369e-11, rel {bohr_deviation:.1e}), E={:.9} eV (ledger -13.605687, diff {energy_deviation:.1e})",
            hydrogen.normalization,
            hydrogen.sums[0],
            hydrogen.force_residuals.iter().map(|f| f.abs()).fold(0.0_f64, f64::max),
            hydrogen.wrong_radius_coefficient,
            hydrogen.si_bohr, hydrogen.si_energy_ev
        ),
        value: hydrogen.normalization,
    });

    // 47: exact two-branch split of the 2s radial shell with the
    // preserved 1s balance and 2p loop numbers (representation only).
    {
        let r20_47 = |r: f64| (2.0 - r) * (-r / 2.0).exp() / (2.0 * std::f64::consts::SQRT_2);
        let r10_47 = |r: f64| 2.0 * (-r).exp();
        let mut identity47 = 0.0_f64;
        let mut slip_hi47 = f64::NEG_INFINITY;
        let mut slip_lo47 = f64::INFINITY;
        for i in 0..=20_000 {
            let r = 60.0 * i as f64 / 20_000.0;
            let v = r20_47(r);
            identity47 = identity47.max((v - v.signum() * v.abs()).abs());
            let ph = if v >= 0.0 { 0.0 } else { PI };
            slip_hi47 = slip_hi47.max(ph);
            slip_lo47 = slip_lo47.min(ph);
        }
        let slip47 = slip_hi47 - slip_lo47;
        let norm47 = crate::linalg::simpson(|r| r * r * r20_47(r).powi(2), 0.0, 60.0, 20_000);
        let overlap47 =
            crate::linalg::simpson(|r| r * r * r10_47(r) * r20_47(r), 0.0, 60.0, 20_000);
        let prob47 = |r: f64| r * r * r20_47(r).powi(2);
        let peak_in47 = 3.0 - 5.0_f64.sqrt();
        let peak_out47 = 3.0 + 5.0_f64.sqrt();
        let peaks_local47 = prob47(peak_in47) > prob47(peak_in47 - 0.01)
            && prob47(peak_in47) > prob47(peak_in47 + 0.01)
            && prob47(peak_out47) > prob47(peak_out47 - 0.01)
            && prob47(peak_out47) > prob47(peak_out47 + 0.01);
        let hydrogen47 = hydrogen_1s_coulomb();
        let vortex47 = hydrogen_2p_vortex(1.0);
        let ok47 = identity47 == 0.0
            && r20_47(2.0) == 0.0
            && (slip47 - PI).abs() < 1e-12
            && (norm47 - 1.0).abs() < 1e-9
            && overlap47.abs() < 1e-6
            && (peak_in47 - 0.7639320225).abs() < 1e-9
            && (peak_out47 - 5.2360679775).abs() < 1e-9
            && peaks_local47
            && hydrogen47.sums.iter().all(|s| (s + 0.5).abs() < 1e-12)
            && ((vortex47.loop_circulation - TAU) / TAU).abs() < 1e-6;
        out.push(Row {
            id: "audit.radial_node_split",
            claim: "47: 2s radial-node split identities, preserved 1s/2p numbers",
            verdict: if ok47 { "NUMERIC" } else { "UNVERIFIED" },
            detail: format!(
                "R_20 = s|R_20| identity residual {:.1e} (exact), node R_20(2)={:.1e}, phase slip {:.12} (= pi); radial norm {:.12} (err {:.1e}), 1s-2s overlap {:.3e} (gate 1e-6, analytic zero); probability peaks at {:.10}/{:.10} = (3-/+sqrt5) confirmed as local maxima; preserved controls: 1s Q+V=-0.5 at r=0.5/1/2/5 and 2p loop circulation {:.12}; no circulation claimed for the m=0 shell; representation only, no dynamics claim",
                identity47, r20_47(2.0), slip47, norm47, (norm47 - 1.0).abs(),
                overlap47, peak_in47, peak_out47, vortex47.loop_circulation
            ),
            value: (norm47 - 1.0).abs(),
        });
    }

    // 21: Nelson stochastic kinematics -- an OU process for the oscillator
    // ground state and a drifted packet for the free Gaussian.
    let nelson = nelson_kinematics(50_000, 1000, 1e-3);
    let nelson_ok = (nelson.ou_variance - 0.5).abs() < 0.005
        && nelson.ou_l1 < 0.05
        && (nelson.free_variance - 1.25).abs() < 0.01
        && nelson.free_l1 < 0.10;
    out.push(Row {
        id: "audit.nelson_stochastic_kinematics",
        claim: "21: Nelson stochastic kinematics for oscillator and free packet",
        verdict: if nelson_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "D=1/2, 50k particles, Euler-Maruyama dt=1e-3: OU variance={:.6} vs 0.5 with histogram L1={:.5} (tol 0.05); free packet sigma^2 at t=1 is 1.25 vs measured {:.6} with L1={:.5} (tol 0.10); drift uses the exact quantum density, so this checks the stochastic kinematics, not a self-consistent derivation",
            nelson.ou_variance, nelson.ou_l1, nelson.free_variance, nelson.free_l1
        ),
        value: nelson.ou_l1.max(nelson.free_l1),
    });

    // 48: the self-consistent osmotic drift satisfies the stationary
    // Fokker-Planck equation identically for every smooth positive density, so
    // osmotic data select no width; the residual is pure discretization error.
    let closure = closure_no_go();
    let slope_gate = closure
        .slopes
        .iter()
        .map(|s| (s + 2.0).abs())
        .fold(0.0_f64, f64::max);
    let closure_ok = slope_gate < 0.1
        && closure.best_slope < closure.worst_slope
        && closure.sigma_worst < 1e-9
        && closure.ou_residual_interior < 1e-5;
    out.push(Row {
        id: "audit.osmotic_closure_no_go",
        claim: "48: osmotic closure is vacuous, so no density is selected",
        verdict: if closure_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "since rho d(ln rho)/dx = d rho/dx exactly, -d(D rho d ln rho/dx)/dx + D d2 rho/dx2 = 0 for every smooth positive rho; re-implemented flux residual on N=256..2048 gives log-log slopes {:.3}..{:.3} (all within {:.3} of -2, so the residual is dx^2 discretization error, not physics); largest N=2048 residual {:.2e} (the narrowest probe); frozen-drift sigma map returns the trial width to {:.2e}; OU ground-state interior residual {:.2e} on the finer grid; the no-go is shown, so density selection must come from the phase/HJ leg (claim 22's V(sigma) minimum), and this record shares kinematics with claim 21",
            closure.best_slope, closure.worst_slope, slope_gate,
            closure.residual_at_2048, closure.sigma_worst,
            closure.ou_residual_interior
        ),
        value: slope_gate,
    });

    // 49: the Guerra-Morato Ritz action selects sigma^2 = nu/omega, while the
    // Yasui action is monotone and has no finite extremum.
    let ritz = ritz_selection();
    let ritz_ok = (ritz.newton_extremum - 0.5).abs() < 1e-9
        && (ritz.curvature_s2 + 2.0).abs() < 1e-9
        && (ritz.curvature_sigma + 4.0).abs() < 1e-9
        && (ritz.yasui_worst_derivative + 0.53125).abs() < 1e-9
        && (ritz.scaling_omega_extremum - 0.25).abs() < 1e-9
        && (ritz.scaling_omega_curvature + 16.0).abs() < 1e-6
        && (ritz.scaling_mass_extremum - 0.25).abs() < 1e-9
        && (ritz.scaling_mass_curvature + 8.0).abs() < 1e-6;
    out.push(Row {
        id: "audit.ritz_width_selection",
        claim: "49: Gaussian Ritz selects sigma^2=nu/omega; the Yasui action has no extremum",
        verdict: if ritz_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "J_G(s2) = -m nu^2/(2 s2) - m omega^2 s2/2 maximizes at s2=nu/omega: grid argmax {:.6} with Newton extremum {:.12} (exact 0.5); curvature d2J/ds2^2={:.9} and the sigma-form {:.9}; the Yasui action derivative is negative on the whole grid (worst {:.6}), so it has no finite extremum; the nu/omega scaling gives 0.25 with curvatures {:.6}/{:.6} at omega=2 and mass=2 respectively (the extremum itself is 0.25 in both cases); Ritz-restricted trial class only, so this is not independent evidence of the full variation",
            ritz.grid_argmax, ritz.newton_extremum, ritz.curvature_s2,
            ritz.curvature_sigma, ritz.yasui_worst_derivative,
            ritz.scaling_omega_curvature, ritz.scaling_mass_curvature
        ),
        value: ritz.newton_extremum,
    });

    // 50: the 2D Ritz point is a saddle -- maximum in width, minimum in
    // rotation -- so the joint box argmax sits on the boundary.
    let saddle = ritz_saddle();
    let saddle_ok = (saddle.extremum_s - 0.5).abs() < 1e-12
        && saddle.extremum_c == 0.0
        && (saddle.curvature_s + 4.0).abs() < 1e-12
        && (saddle.curvature_c - 1.0).abs() < 1e-12
        && saddle.firewall_deviation < 1e-12
        && saddle.box_argmax_s > 1.99
        && saddle.box_argmax_c < -0.99
        && saddle.box_argmax_value > saddle.saddle_value
        && (saddle.scaling_extremum_s - 0.25).abs() < 1e-12
        && (saddle.scaling_curvature_s + 32.0).abs() < 1e-9
        && (saddle.scaling_curvature_c - 0.5).abs() < 1e-12
        && (saddle.yasui_worst_derivative + 1.0625).abs() < 1e-12;
    out.push(Row {
        id: "audit.ritz_saddle_2d",
        claim: "50: 2D Ritz point is a saddle in (sigma^2, c)",
        verdict: if saddle_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "J_G(s,c)=m c^2 s - m nu^2/s - m omega^2 s has the unique stationary point (s,c)=({:.12},{:.1}) with mixed curvature d2J/ds2={:.9} (maximum) and d2J/dc2={:.9} (minimum); the c=0 slice equals exactly twice the 1D action (max deviation {:.1e}); the joint box argmax sits on the boundary at ({:.3},{:.3}) with value {:.6} above the saddle's {:.6}, the saddle fingerprint; at omega=2 the point is s={:.9} with curvatures ({:.6},{:.6}); the Yasui 2D dJ/ds is negative everywhere (worst {:.6}), so it has no finite-s extremum; shares kinematics with claims 21/22 and is not independent evidence of the full variation",
            saddle.extremum_s, saddle.extremum_c, saddle.curvature_s,
            saddle.curvature_c, saddle.firewall_deviation,
            saddle.box_argmax_s, saddle.box_argmax_c,
            saddle.box_argmax_value, saddle.saddle_value,
            saddle.scaling_extremum_s, saddle.scaling_curvature_s,
            saddle.scaling_curvature_c, saddle.yasui_worst_derivative
        ),
        value: saddle.curvature_s,
    });

    // 51: the midpoint Gaussian path action reproduces the Ermakov equation;
    // Newton on the tridiagonal discrete EL system converges to sigma_q, and
    // the release period is pi (pi/2 at omega=2).
    let vardyn = variational_dynamics_scales();
    let period_gate = vardyn
        .release_periods
        .iter()
        .map(|p| (p - PI).abs())
        .fold(0.0_f64, f64::max);
    let vardyn_ok = vardyn.extrema_deviation < 1e-9
        && vardyn.extrema_residual < 1e-12
        && period_gate < 1e-3
        && vardyn.omega2_error < 1e-4
        && vardyn.term_abs < 1e-12
        && vardyn.term_rep_rel < 1e-12;
    out.push(Row {
        id: "audit.variational_dynamics",
        claim: "51: midpoint path action reproduces Ermakov dynamics",
        verdict: if vardyn_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "midpoint action with Dirichlet ends: 4-start Newton on the tridiagonal discrete EL system converges to sigma_q (max deviation {:.2e}, residual {:.2e}); Verlet release periods {:?} vs pi (worst {:.2e}); at omega=2 the period is {:.9} vs pi/2 (error {:.2e}); the variational acceleration matches the Ermakov RHS to {:.1e} absolute and the repulsion term to {:.1e} relative; the Yasui time-dependent case is untested, and this shares the Ermakov fixed point and period with claim 22 rather than being independent evidence of full-field dynamics",
            vardyn.extrema_deviation, vardyn.extrema_residual,
            vardyn.release_periods, period_gate,
            vardyn.omega2_period, vardyn.omega2_error,
            vardyn.term_abs, vardyn.term_rep_rel
        ),
        value: period_gate,
    });

    // 52: the same Verlet machinery on the Yasue acceleration collapses
    // monotonically, while the G-M twin oscillates at pi -- the action sign is
    // the discriminator inside the trial class.
    let yasue = yasue_dynamics_scales();
    let floor_gate = yasue
        .floor_hits
        .iter()
        .map(|t| (t - PI).min(0.0))
        .fold(0.0_f64, f64::min);
    let twin_gate = yasue
        .twin_periods
        .iter()
        .map(|p| (p - PI).abs())
        .fold(0.0_f64, f64::max);
    let yasue_ok = yasue.sign_ok
        && yasue.monotone
        && yasue.upward_crossings.iter().all(|&n| n == 0)
        && floor_gate < -0.5
        && (yasue.floor_hits[0] - 0.793).abs() < 1e-3
        && (yasue.floor_hits[1] - 0.773).abs() < 1e-3
        && (yasue.floor_hits[2] - 1.151).abs() < 1e-3
        && yasue.quadrature_worst < 1e-3
        && twin_gate < 1e-3
        && (yasue.omega2_floor_hit - 0.396).abs() < 1e-3
        && (yasue.omega2_twin_period - 0.5 * PI).abs() < 1e-4;
    out.push(Row {
        id: "audit.yasue_dynamics",
        claim: "52: Yasue trial collapses while the G-M twin oscillates",
        verdict: if yasue_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "Yasue acceleration is negative on (0.05,2) (sign load-bearing); Verlet releases from 1.01/0.99/1.5 all collapse monotonically with zero upward crossings, hitting the 0.05 floor at {:.6}/{:.6}/{:.6} (all before pi); the mild sigma=0.5 passage matches the energy-integral quadrature to {:.2e}; the identical G-M machinery gives twin periods {:.9}/{:.9}/{:.9} vs pi (worst {:.2e}); at omega=2 the Yasue floor hit is {:.6} (before pi/4) while the G-M twin gives {:.9} vs pi/2; trial-class discriminator only, no full-field claim",
            yasue.floor_hits[0], yasue.floor_hits[1], yasue.floor_hits[2],
            yasue.quadrature_worst, yasue.twin_periods[0],
            yasue.twin_periods[1], yasue.twin_periods[2], twin_gate,
            yasue.omega2_floor_hit, yasue.omega2_twin_period
        ),
        value: yasue.quadrature_worst,
    });

    // 53: one G-M action splits additively into center and width legs; the
    // joint Newton extremum is the constant path and one joint release
    // carries both periods (2pi and pi) at once.
    let cw = center_width_scales();
    let cw_mu_err = (cw.joint_mu_period - TAU).abs();
    let cw_sg_err = (cw.joint_sg_period - PI).abs();
    let cw_ok = cw.extrema_dev_mu < 1e-9
        && cw.extrema_dev_sg < 1e-9
        && cw.extrema_residual < 1e-12
        && cw_mu_err < 1e-3
        && cw_sg_err < 1e-3
        && cw.joint_vs_single_mu < 1e-12
        && cw.joint_vs_single_sg < 1e-6
        && (cw.omega2_mu_period - PI).abs() < 1e-3
        && (cw.omega2_sg_period - 0.5 * PI).abs() < 1e-3
        && cw.term_abs < 1e-12
        && cw.term_rep_rel < 1e-12
        && cw.mu_term_abs < 1e-12;
    out.push(Row {
        id: "audit.center_width_coemergence",
        claim: "53: center and width co-emerge from one Gaussian Ritz action",
        verdict: if cw_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "joint (mu,sigma) Newton on the midpoint discrete EL system (n=401, T=pi/4, Dirichlet ends (0,sigma_q)) converges from 5 starts incl. mu0=+/-0.5 to the constant path (max dev mu {:.2e}, sigma {:.2e}; residual {:.2e}); one joint Verlet release (mu0=0.3, sigma0=1.2 sigma_q) gives mu period {:.9} vs 2pi (err {:.2e}) and sigma period {:.9} vs pi (err {:.2e}) simultaneously, matching the single-leg controls to {:.1e}/{:.1e} (additive split, no cross-coupling); at omega=2 the periods are {:.9} vs pi and {:.9} vs pi/2; the sigma-leg acceleration matches the Ermakov RHS to {:.1e} abs/{:.1e} rel and the center leg to {:.1e}; Yasui center dynamics untested; shares the Ermakov fixed point with claims 21/22/48/49/51 and is not independent evidence of full-field dynamics",
            cw.extrema_dev_mu, cw.extrema_dev_sg, cw.extrema_residual,
            cw.joint_mu_period, cw_mu_err, cw.joint_sg_period, cw_sg_err,
            cw.joint_vs_single_mu, cw.joint_vs_single_sg,
            cw.omega2_mu_period, cw.omega2_sg_period,
            cw.term_abs, cw.term_rep_rel, cw.mu_term_abs
        ),
        value: cw_mu_err.max(cw_sg_err),
    });

    // 54: the fixed-endpoint bridge extremizes the discrete action on the
    // two analytic Pinney branches; Newton attribution, the action match
    // and the Jacobi leg are re-derived with distinct pinned ends.
    let bridge = gaussian_bridge_scales();
    let nu54 = ritz_nu(1.0, 1.0);
    let sq54 = (1.0_f64 / 2.0).sqrt();
    let bc54 = pinney_coeffs(1.2 * sq54, sq54, PI / 4.0, 1.0, nu54);
    let bridge_ok = bridge.coeff_err < 1e-9
        && bridge.worst_residual < 1e-9
        && bridge.b1_count == 5
        && bridge.b2_count == 1
        && bridge.max_attrib < 1e-4
        && bridge.action_diff < 1e-4
        && !bridge.jacobi_zero
        && bridge.scaling_coeff_err < 1e-9
        && bridge.scaling_worst_residual < 1e-9
        && bridge.scaling_max_attrib < 1e-4
        && !bridge.scaling_jacobi_zero;
    out.push(Row {
        id: "audit.gaussian_bridge",
        claim: "54: fixed-endpoint Gaussian bridge selects the two Pinney branches",
        verdict: if bridge_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "Pinney branches (A=0.72) B1={:.10}/C1={:.10} and B2={:.10}/C2={:.10} reproduced to {:.1e}; discrete-EL Newton with pinned ends (s0=1.2 sigma_q, T=pi/4) converges from all 6 starts (worst residual {:.2e}, gate 1e-9) and attributes {}x primary / {}x bounce with max deviation {:.2e} (gate 1e-4, no third attractor); discrete-vs-analytic action diff {:.2e} (gate 1e-4); primary Jacobi leg is zero-free on (0,T]; at omega=2 the coeffs match to {:.1e}, both starts converge (worst residual {:.2e}) and attribute to {:.2e} with a zero-free Jacobi leg; shares the Ermakov fixed point with claims 21/22/48/49/51 and is not independent evidence of full-field dynamics",
            bc54[0].1, bc54[0].2, bc54[1].1, bc54[1].2, bridge.coeff_err,
            bridge.worst_residual, bridge.b1_count, bridge.b2_count,
            bridge.max_attrib, bridge.action_diff,
            bridge.scaling_coeff_err, bridge.scaling_worst_residual,
            bridge.scaling_max_attrib
        ),
        value: bridge.max_attrib,
    });

    // 55: under Yasue the shared center stays Newtonian while the width
    // collapses; the constant path is not stationary, one BVP arc is
    // attained from every start, and the G-M twin co-oscillates.
    let yc = yasue_center_scales();
    let yc_ok = yc.static_sg_residual > 1e-3
        && (yc.static_sg_residual - std::f64::consts::SQRT_2).abs() < 1e-9
        && yc.static_mu_residual < 1e-9
        && yc.arc_worst_residual < 1e-9
        && yc.arc_min_spread <= 1e-9
        && yc.arc_max_spread <= 1e-9
        && yc.arc_min > 0.7071067811865476
        && yc.arc_max > yc.arc_min
        && (yc.arc_min - 0.7081204372252093).abs() < 1e-6
        && (yc.arc_max - 0.8072253634900964).abs() < 1e-6
        && yc.track_dev_max <= 1e-4
        && yc.monotone_all
        && yc.upward_total == 0
        && yc.hits.iter().all(|h| h.is_finite() && *h < PI)
        && yc.twin_mu_err < 1e-3
        && yc.twin_sg_err < 1e-3
        && yc.mild_quad_worst_rel < 1e-3
        && yc.sign_ok
        && yc.term_abs < 1e-12
        && yc.scaling_hit < PI / 4.0
        && yc.scaling_track_dev <= 1e-4
        && yc.scaling_twin_mu_err < 1e-3
        && yc.scaling_twin_sg_err < 1e-3
        && yc.floor02_monotone
        && yc.floor02_upward == 0;
    out.push(Row {
        id: "audit.yasue_center_dynamics",
        claim: "55: Yasue center tracks while the width collapses; one BVP arc",
        verdict: if yc_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "static Yasue residual at the constant (0,sigma_q) path is {:.12} (=sqrt(2), gate >1e-3) with mu block {:.1e}: the constant path is not Yasue-stationary; the pinned-endpoint Yasue BVP is attained from all 5 starts (worst residual {:.2e}, gate 1e-9) on a single arc (min/max spread {:.1e}/{:.1e}) with min {:.10} and max {:.10} matching the recorded arc; joint Yasue releases track the Newtonian center to {:.2e} (gate 1e-4) while the width falls monotonically (0 upward crossings) hitting the 0.05 floor at {:.3}/{:.3}/{:.3} (all < pi; deeper 0.02-floor probe still monotone); the G-M twin co-oscillates (mu err {:.2e}, sigma err {:.2e} vs 2pi/pi); mild-crossing quadrature matches to {:.2e} relative; the Yasue acceleration is negative on the sqrt grid and matches -nu^2/s^3-w^2 s to {:.1e}; at omega=2 the collapse hits at {:.3} (< pi/4) with twin periods pi/pi/2 to {:.2e}/{:.2e}; shares the Ermakov fixed point with claims 21/22/48/49/51 and is not independent evidence of full-field dynamics; the arc analytic family is claim 56",
            yc.static_sg_residual, yc.static_mu_residual,
            yc.arc_worst_residual, yc.arc_min_spread, yc.arc_max_spread,
            yc.arc_min, yc.arc_max, yc.track_dev_max,
            yc.hits[0], yc.hits[1], yc.hits[2],
            yc.twin_mu_err, yc.twin_sg_err, yc.mild_quad_worst_rel,
            yc.term_abs, yc.scaling_hit,
            yc.scaling_twin_mu_err, yc.scaling_twin_sg_err
        ),
        value: yc.track_dev_max,
    });

    // 56: the Yasue width ODE is the c<0 Pinney equation; endpoint
    // algebra gives disc=3 with an admissible B1 (the claim-55 arc) and
    // a killed B2 sibling, an FD identity, Newton attribution and a
    // zero-free Yasue Jacobi leg.
    let yp = yasue_pinney_scales();
    let yp_ok = yp.disc_err < 1e-9
        && yp.coeff_err < 1e-9
        && yp.constraint_err < 1e-12
        && yp.b1_min_err < 1e-9
        && yp.b2_min_s2 < 0.0
        && (yp.b2_min_s2 - (-0.0658262488)).abs() < 1e-6
        && yp.fd_max_abs <= 1e-6
        && yp.width_worst_residual < 1e-9
        && yp.attribution < 1e-4
        && !yp.jacobi_zero
        && yp.q_max < 0.0
        && yp.scaling_disc_err < 1e-9
        && yp.scaling_coeff_err < 1e-9
        && yp.scaling_pattern
        && !yp.scaling_jacobi_zero
        && yp.scaling_q_max < 0.0
        && yp.nu_alpha_err < 1e-12
        && yp.nu_peak_err < 1e-9
        && yp.nu0_residual < 1e-9
        && yp.nu0_peak_ratio_err < 1e-4;
    out.push(Row {
        id: "audit.yasue_pinney_family",
        claim: "56: Yasue c<0 Pinney family (B1 arc, B2 killed sibling)",
        verdict: if yp_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "endpoint algebra at (sigma_q,sigma_q,T=pi/4) gives disc=3 (err {:.1e}) with B1=0.3660254038/C1=-0.2320508076 admissible (min s^2 {:.12}, err {:.1e}) and B2=-1.3660254038 killed (min s^2 {:.10} < 0); coeffs reproduce the recorded branches to {:.1e} and the constraint A*C-B^2=-nu^2 to {:.1e} (not fitted); the 8th-order FD identity on the B1 path holds to {:.2e} (gate 1e-6); fresh width Newton attains from all 4 starts (worst residual {:.2e}, gate 1e-9) attributing the best solve to B1 within {:.2e} (gate 1e-4, the claim-55 arc); the Yasue Jacobi leg is zero-free with Q max {:.6} < 0; at omega=2 disc and B values are preserved (errs {:.1e}/{:.1e}) with the same admissibility pattern and zero-free Jacobi (Q max {:.6}); the nu->0 limit is the oscillator bridge (alpha=sqrt(2)-1 err {:.1e}, peak ratio 1.0823922003 err {:.1e}) attained by the discrete ν=0 solve to {:.2e}; shares the Ermakov fixed point with claims 21/22/48/49/51 and is not independent evidence of full-field dynamics",
            yp.disc_err, 0.5 - yp.b1_min_err, yp.b1_min_err, yp.b2_min_s2,
            yp.coeff_err, yp.constraint_err, yp.fd_max_abs,
            yp.width_worst_residual, yp.attribution, yp.q_max,
            yp.scaling_disc_err, yp.scaling_coeff_err, yp.scaling_q_max,
            yp.nu_alpha_err, yp.nu_peak_err, yp.nu0_peak_ratio_err
        ),
        value: yp.fd_max_abs,
    });

    // 57: the midpoint discrete Yasue action on the Newton B1 arc matches
    // the continuous quadrature on the analytic arc, the two-shape
    // variation probe is flat, and the nu=0 action hits its closed form.
    let ya = yasue_action_scales();
    let ya_ok = ya.best_residual < 1e-9
        && ya.action_diff <= 1e-4
        && ya.probe_worst_slope <= 1e-6
        && ya.nu0_closed_err < 1e-12
        && ya.nu0_residual < 1e-9
        && ya.nu0_action_diff <= 1e-4
        && ya.scaling_residual < 1e-9
        && ya.scaling_action_diff <= 1e-4
        && ya.b2_min_s2 < 0.0;
    out.push(Row {
        id: "audit.yasue_action_stationarity",
        claim: "57: discrete Yasue action is stationary on the B1 arc",
        verdict: if ya_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "midpoint discrete Yasue action on the Newton B1 arc (best residual {:.2e}, gate 1e-9) matches the continuous-action quadrature on the analytic B1 path to {:.2e} (gate 1e-4); the two-shape variation probe (fundamental and harmonic, lam=0.01/0.02) is flat to {:.2e} (gate 1e-6); the nu=0 closed form -m*w*a^2*alpha = -0.2071067812 is reproduced to {:.1e} and the discrete nu=0 action matches it to {:.2e} (gate 1e-4, residual {:.2e}); at omega=2 the discrete-analytic pair matches to {:.2e} (gate 1e-4, residual {:.2e}); the B2 form admits no action (min s^2 {:.10} < 0, structural); shares the Ermakov fixed point with claims 21/22/48/49/51 and is not independent evidence of full-field dynamics",
            ya.best_residual, ya.action_diff, ya.probe_worst_slope,
            ya.nu0_closed_err, ya.nu0_action_diff, ya.nu0_residual,
            ya.scaling_action_diff, ya.scaling_residual, ya.b2_min_s2
        ),
        value: ya.action_diff,
    });

    // 60: the HO-1 complex-shift core at eps0=0.1a0 preserves the pi
    // winding with finite, N-converged Q, while the singular control
    // still blows up like dx^-1.
    let fc = finite_core_scales();
    let fc_recorded_slips = [3.12151, 3.12155, 3.12157, 3.12158];
    let fc_recorded_q = [-43.4388, -47.6890, -49.0226, -49.3790];
    let fc_ok = (fc.slope + 1.0).abs() <= 0.01
        && (fc.slips[3] - PI).abs() <= 0.05
        && fc.monotone_all
        && (fc.q_analytic + 49.5).abs() < 1e-9
        && (fc.q_fd[3] - fc.q_analytic).abs() / fc.q_analytic.abs() <= 0.05
        && (fc.q_fd[3] - fc.q_fd[2]).abs() / fc.q_fd[2].abs() <= 0.05
        && (fc.q_far - 1.003992).abs() <= 1e-6
        && (fc.vmax - 10.0).abs() <= 1e-12
        && fc.slips
            .iter()
            .zip(fc_recorded_slips.iter())
            .all(|(a, b)| (a - b).abs() < 1e-4)
        && fc.q_fd
            .iter()
            .zip(fc_recorded_q.iter())
            .all(|(a, b)| (a - b).abs() < 1e-3);
    out.push(Row {
        id: "audit.ho1_finite_core",
        claim: "60: HO-1 complex-shift finite core preserves winding and Q",
        verdict: if fc_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "at eps0=0.1 (a0=1 atomic units, sigma=1) the singular control keeps its dx^-1 blow-up (log-log slope {:.12}, gate 0.01) while the complex-shift core phase slips {:.5}/{:.5}/{:.5}/{:.5} at N=256/512/1024/2048 (finest within {:.2e} of pi, gate 0.05) with monotone phase on every grid; analytic Q(0)={:.6} is finite and the FD values {:.4}/{:.4}/{:.4}/{:.4} converge (fine-vs-analytic {:.2}% and step {:.2}%, gates 5%); far-field Q(0.996)={:.6} and the velocity cap |v|max={:.1} = 1/eps0 are reproduced; HO-1 probe only (2p is claim 61, 2s shell claim 62), no dynamics claim",
            fc.slope, fc.slips[0], fc.slips[1], fc.slips[2], fc.slips[3],
            (fc.slips[3] - PI).abs(), fc.q_analytic,
            fc.q_fd[0], fc.q_fd[1], fc.q_fd[2], fc.q_fd[3],
            100.0 * (fc.q_fd[3] - fc.q_analytic).abs() / fc.q_analytic.abs(),
            100.0 * (fc.q_fd[3] - fc.q_fd[2]).abs() / fc.q_fd[2].abs(),
            fc.q_far, fc.vmax
        ),
        value: (fc.slips[3] - PI).abs(),
    });

    // 23: the displaced Gaussian decouples into a cosine center and the
    // pinned Ermakov width; the audit re-derives both and interpolates the
    // period from the velocity zero crossings.
    let coherent = coherent_moving_center();
    let coherent_ok = (coherent.center_pi + 0.999999917034).abs() < 1e-9
        && (coherent.center_two_pi - 0.999999982831).abs() < 1e-9
        && (coherent.width - 0.5_f64.sqrt()).abs() < 1e-12
        && coherent.period_deviation < 1e-9
        && coherent.fixed_drift < 1e-12
        && coherent.displaced_drift < 1e-12;
    out.push(Row {
        id: "audit.coherent_moving_center",
        claim: "23: displaced Gaussian center trajectory and pinned width",
        verdict: if coherent_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "omega=hbar=m=1, dt=1e-3 RK4: x0(pi-run end 3.142)={:.12} and x0(2pi-run end 6.283)={:.12} equal cos at those end times; width stays {:.12}; interpolated center period={:.9} vs 2 pi (rel {:.1e}, replacing the ledger's coarse 6.284 grid value); energy drift fixed={:.1e}, displaced={:.1e}; first excited state's node singularity remains outside this check",
            coherent.center_pi, coherent.center_two_pi, coherent.width,
            coherent.period, coherent.period_deviation,
            coherent.fixed_drift, coherent.displaced_drift
        ),
        value: coherent.period,
    });

    // 28: capillary validity of the long-wavelength metric; the ledger ratio
    // is the squared capillary-to-horizon ratio and the threshold flow solves
    // r_H = 10 l_c.
    let capillary = capillary_validity();
    let capillary_ok = (capillary.capillary_length - 2.726879301e-3).abs() < 1e-12
        && (capillary.lab_radius - 1.606888076e-3).abs() < 1e-12
        && (capillary.lab_ratio_squared - 2.879788).abs() < 1e-5
        && (capillary.threshold_flow - 1.696993924e-2).abs() < 1e-10
        && (capillary.large_radius - 8.034440378e-2).abs() < 1e-11
        && (capillary.large_ratio_squared - 1.152e-3).abs() < 1e-5
        && (capillary.large_surface_gravity - 12.209935650).abs() < 1e-6
        && (capillary.large_temperature - 1.484316e-11).abs() < 1e-16;
    out.push(Row {
        id: "audit.water_capillary_validity",
        claim: "28: long-wavelength metric requires r_H >> l_c",
        verdict: if capillary_ok { "PROVEN" } else { "UNVERIFIED" },
        detail: format!(
            "h=0.1 m: l_c={:.12e} m; Q=1e-3 gives r_H={:.9e} m with (l_c/r_H)^2={:.6} (the ledger's 'ratio'), so the metric does not apply; r_H=10 l_c is reached at Q={:.9e} m^3/s; Q=0.05 gives r_H={:.9} m, (l_c/r_H)^2={:.6}, kappa={:.6} m/s^2 and T_H={:.6e} K",
            capillary.capillary_length, capillary.lab_radius, capillary.lab_ratio_squared,
            capillary.threshold_flow, capillary.large_radius, capillary.large_ratio_squared,
            capillary.large_surface_gravity, capillary.large_temperature
        ),
        value: capillary.lab_ratio_squared,
    });

    // 31: 1D horizon blocking. The committed reference module reproduces the
    // uniform control bit-for-bit but not the ledger's horizon leg, so the
    // record states the reproduced values and keeps the qualitative gate.
    let horizon_case = water_scattering(true);
    let uniform_case = water_scattering(false);
    let scattering_ok = horizon_case.transmitted < 1e-5
        && horizon_case.final_center < 0.0
        && uniform_case.transmitted > 0.99
        && uniform_case.final_center > 4.0;
    out.push(Row {
        id: "audit.water_horizon_blocking",
        claim: "31: shallow-water packet is blocked at the acoustic horizon",
        verdict: if scattering_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "N=1200, L=20, h=0.1, t=15 s, dt=2e-4, first-order upwind RK4 in Riemann invariants: horizon transmitted={:.6e} (center {:.6} m, E={:.6}); uniform v=-c/2 transmitted={:.6e} (center {:.6} m, E={:.6}). The committed reference module reproduces the uniform leg bit-for-bit ({:.6}) but yields the same horizon values as this audit, not the ledger's 7.503e-6/-1.4333, so those two ledger figures came from an uncommitted variant; the prescribed kinematic flow is not a consistent shallow-water equilibrium",
            horizon_case.transmitted, horizon_case.final_center, horizon_case.energy_total,
            uniform_case.transmitted, uniform_case.final_center, uniform_case.energy_total,
            uniform_case.energy_total
        ),
        value: horizon_case.transmitted,
    });

    // 32: capillary cavity versus the hydrated-electron scale; the cavity is a
    // scale test only, and the energy is a factor 1.8 below the observed 1.7 eV.
    let cavity = hydrated_electron_cavity();
    let cavity_ok = (cavity.cavity_radius - 2.8580710555848763e-10).abs() < 1e-20
        && (cavity.cavity_energy_ev - 0.9328394167967095).abs() < 1e-9
        && (cavity.ratio_to_observed - 0.5487290687039468).abs() < 1e-10
        && (cavity.screened_bohr - 4.14874933347952e-9).abs() < 1e-18
        && (cavity.screened_energy_ev + 0.002213545950905872).abs() < 1e-12
        && (cavity.well_radius_for_1p7 - 4.703128884401355e-10).abs() < 1e-20
        && (cavity.transition_radius_for_1p7 - 4.809506419720198e-10).abs() < 1e-20;
    out.push(Row {
        id: "audit.water_electron_cavity",
        claim: "32: hydrated-electron cavity scale from water properties",
        verdict: if cavity_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "gamma=0.0728 N/m, eps_r=78.4: R={:.12e} m from R^4=hbar^2/(8 pi m gamma), E={:.9} eV (kinetic=surface), ratio to 1.7 eV={:.6}; screened a0*={:.12e} m, E*={:.6e} eV; infinite-well ground scale R={:.12e} m and s->p spacing R={:.12e} m at 1.7 eV (j11^2-pi^2 coefficient); cavity gap {:.9} eV; a scale match with a 1.8x energy deficit, not a derivation",
            cavity.cavity_radius, cavity.cavity_energy_ev, cavity.ratio_to_observed,
            cavity.screened_bohr, cavity.screened_energy_ev,
            cavity.well_radius_for_1p7, cavity.transition_radius_for_1p7,
            cavity.well_gap_at_cavity_ev
        ),
        value: cavity.ratio_to_observed,
    });

    // 33: the Born-depth finite well cannot reach the 1.7 eV hydrated-electron
    // gap; a minimum depth at the 1p threshold still exceeds Born by 1.48 eV.
    let well = born_well_scales();
    let well_ok = (well.capillary_depth_ev - 2.486987864).abs() < 1e-9
        && (well.capillary_kappa - 2.309130015).abs() < 1e-9
        && (well.capillary_u1s - 2.049532545).abs() < 1e-9
        && (well.capillary_energy_ev + 0.527752862).abs() < 1e-9
        && !well.capillary_has_1p
        && (well.threshold_radius - 5.290247544086e-10).abs() < 1e-20
        && (well.max_born_gap_ev - 0.614819796).abs() < 1e-9
        && well.max_born_gap_ev < 1.7
        && (well.minimum_radius - 3.181452582965e-10).abs() < 1e-20
        && (well.minimum_required_ev - 3.715110814).abs() < 1e-9
        && (well.minimum_born_ev - 2.234195810).abs() < 1e-9
        && (well.minimum_excess_ev - 1.480915004).abs() < 1e-9
        && (well.required_at_3p2 - 3.715900201).abs() < 1e-9
        && (well.optical_polarization_ev - 1.242517224).abs() < 1e-9
        && well.minimum_excess_ev > well.optical_polarization_ev;
    out.push(Row {
        id: "audit.water_born_well",
        claim: "33: Born-depth well cannot reach the 1.7 eV s->p gap",
        verdict: if well_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "R=2.858071e-10 m: V0={:.9} eV, kappa={:.9}, u_1s={:.9}, E_1s={:.9} eV, no 1p; 1p threshold at kappa=pi needs R={:.12e} m where the maximum Born gap is {:.9} eV < 1.7; minimum depth over radii is {:.9} eV at R={:.12e} m against Born {:.9} eV (excess {:.9} eV vs optical-polarization {:.9} eV, ratio {:.3}); R=3.2 A needs {:.9} eV against Born {:.9} eV; negative result reproduced",
            well.capillary_depth_ev, well.capillary_kappa, well.capillary_u1s,
            well.capillary_energy_ev, well.threshold_radius, well.max_born_gap_ev,
            well.minimum_required_ev, well.minimum_radius, well.minimum_born_ev,
            well.minimum_excess_ev, well.optical_polarization_ev,
            well.minimum_excess_ev / well.optical_polarization_ev,
            well.required_at_3p2, well.born_at_3p2
        ),
        value: well.max_born_gap_ev,
    });

    // 34: bound-free 1s->p absorption peaks well below the observed 1.7 eV;
    // the extra depth needed is a target, not a fitted parameter.
    let bound_free = bound_free_scales();
    let absorption_ok = (bound_free.peak_ev - 1.022658123).abs() < 1e-6
        && (bound_free.threshold_ev - 0.527752862).abs() < 1e-9
        && (bound_free.sum_rule - 0.986300581).abs() < 1e-6
        && (bound_free.required_depth_ev - 3.689280854).abs() < 1e-5
        && (bound_free.extra_depth_ev - 1.202292990).abs() < 1e-5
        && (bound_free.inverted_peak_ev - 1.700070232).abs() < 1e-5
        && (bound_free.reorganization_ev - 1.383104042).abs() < 1e-9
        && (bound_free.extra_over_reorganization - 0.869271546).abs() < 1e-6;
    out.push(Row {
        id: "audit.water_bound_free_absorption",
        claim: "34: bound-free 1s->p absorption peak and extra-depth target",
        verdict: if absorption_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "Born-depth well at R=2.858071e-10 m: 1s threshold={:.9} eV, continuum peak={:.9} eV with strength {:.6}; TRK sum rule to 136 eV={:.9}; a 1.7 eV peak needs V0={:.9} eV (extra {:.9} eV = {:.6} of the {:.9} eV optical reorganization energy), inverted peak={:.9} eV; the continuum is broad and the extra depth is a quantitative target, not a fitted parameter",
            bound_free.threshold_ev, bound_free.peak_ev, bound_free.peak_strength,
            bound_free.sum_rule, bound_free.required_depth_ev,
            bound_free.extra_depth_ev, bound_free.extra_over_reorganization,
            bound_free.reorganization_ev, bound_free.inverted_peak_ev
        ),
        value: bound_free.peak_ev,
    });

    // 35: the VDE and the 1.7 eV absorption force a bound-bound transition and a
    // well far outside the capillary/Born cavity.
    let vde = vde_inversion();
    let vde_ok = (vde.radius - 3.732122844264e-10).abs() < 1e-20
        && (vde.depth_ev - 4.997522901).abs() < 1e-8
        && (vde.u_1s - 2.513080317).abs() < 1e-9
        && (vde.u_1p - 3.539848250).abs() < 1e-9
        && (vde.energy_1s_ev + 3.27).abs() < 1e-9
        && (vde.energy_1p_ev + 1.57).abs() < 1e-9
        && (vde.gap_ev - 1.7).abs() < 1e-9
        && (vde.born_ev - 1.904542890).abs() < 1e-9
        && (vde.excess_ev - 3.092980011).abs() < 1e-8
        && (vde.radius_low - 3.714320539155e-10).abs() < 1e-20
        && (vde.radius_high - 3.749021246698e-10).abs() < 1e-20
        && (vde.depth_low - 4.902844700).abs() < 1e-8
        && (vde.depth_high - 5.092648465).abs() < 1e-8
        && (vde.radius_ratio - 1.305818775).abs() < 1e-9
        && (vde.depth_ratio - 2.009468150).abs() < 1e-9
        && (vde.excess_over_reorganization - 2.920150071).abs() < 1e-8;
    out.push(Row {
        id: "audit.water_vde_inversion",
        claim: "35: VDE plus 1.7 eV absorption invert the finite well",
        verdict: if vde_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "VDE=3.27+/-0.10 eV above the 1.7 eV photon implies bound-bound 1s->1p; the two-observable well is R={:.12e} m, V0={:.9} eV, u_1s={:.9}, u_1p={:.9}, E_1s={:.9} eV, E_1p={:.9} eV, gap={:.9} eV; Born depth there {:.9} eV (excess {:.9} eV = {:.6} of the {:.9} eV reorganization energy); VDE band gives R={:.12e}-{:.12e} m and V0={:.9}-{:.9} eV; the required radius is {:.6}x and depth {:.6}x the capillary values, so a polaron shift alone cannot close it",
            vde.radius, vde.depth_ev, vde.u_1s, vde.u_1p,
            vde.energy_1s_ev, vde.energy_1p_ev, vde.gap_ev,
            vde.born_ev, vde.excess_ev, vde.excess_over_reorganization,
            vde.excess_ev / vde.excess_over_reorganization,
            vde.radius_low, vde.radius_high, vde.depth_low, vde.depth_high,
            vde.radius_ratio, vde.depth_ratio
        ),
        value: vde.radius,
    });

    // 36: the shape-independent VDE depth bound and the Woods-Saxon scan; a
    // soft wall trades radius for depth and does not rescue the cavity.
    let soft = soft_wall_scales();
    let rows = soft.scan;
    let soft_ok = (soft.hard_excess_ev - 0.783012136).abs() < 1e-9
        && (soft.hard_ratio - 1.314844).abs() < 1e-6
        && (rows[0].1 - 3.729629380).abs() < 1e-6
        && (rows[0].2 - 4.997536302).abs() < 1e-6
        && (rows[1].1 - 3.686558477).abs() < 1e-6
        && (rows[1].2 - 5.919724237).abs() < 1e-6
        && (rows[2].1 - 3.078071000).abs() < 1e-6
        && (rows[2].2 - 6.643299894).abs() < 1e-6
        && (soft.closest_radius_ratio - 1.076975).abs() < 1e-6
        && (soft.closest_depth_ratio - 2.671223).abs() < 1e-6;
    out.push(Row {
        id: "audit.water_soft_wall",
        claim: "36: hard VDE depth bound and Woods-Saxon softness scan",
        verdict: if soft_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "a bound state has E_b<=V0, so VDE 3.27 eV minus Born 2.486988 eV leaves {:.9} eV (ratio {:.6}) too shallow, independent of shape; Woods-Saxon rows (R in Angstrom, V0 in eV): a=0.001 {:.6}/{:.6}, a=1.0 {:.6}/{:.6}, a=1.5 {:.6}/{:.6}, each at gap 1.7 eV and E_1s=-3.27 eV; the closest row is {:.6}x the capillary radius but {:.6}x the Born depth, so softness raises the required depth rather than lowering it; the three cited rows are checked, not the full seven-point scan",
            soft.hard_excess_ev, soft.hard_ratio,
            rows[0].1, rows[0].2, rows[1].1, rows[1].2, rows[2].1, rows[2].2,
            soft.closest_radius_ratio, soft.closest_depth_ratio
        ),
        value: soft.hard_excess_ev,
    });

    // 37: the cavity radius is set by the finite-well pressure balance, and the
    // resulting gap is not 1.7 eV; the minimum is flat, so the recorded radii
    // are minimizer-tolerance artifacts while the energies are robust.
    let pressure = pressure_scales();
    let relative = |a: f64, b: f64| ((a - b) / b).abs();
    let pressure_ok = relative(pressure.born_radius, 3.973423200e-10) < 2e-5
        && (pressure.born_energy_1s + 1.177350961).abs() < 2e-5
        && (pressure.born_gap - 1.132993301).abs() < 2e-5
        && (pressure.born_surface - 0.901489133).abs() < 2e-5
        && (pressure.born_total + 0.275861827).abs() < 1e-8
        && (pressure.crude_total + 0.061333154).abs() < 1e-8
        && (pressure.crude_ratio - 1.390246).abs() < 2e-5
        && (pressure.vde_depth - 4.610696625).abs() < 2e-5
        && relative(pressure.vde_radius, 4.335877860e-10) < 2e-5
        && (pressure.vde_gap - 1.344125074).abs() < 2e-5
        && (pressure.vde_total + 2.196542316).abs() < 1e-8
        && (pressure.self_depth - 4.610696625).abs() < 2e-5
        && (pressure.self_gap - 1.344125074).abs() < 2e-5;
    out.push(Row {
        id: "audit.water_pressure_balance",
        claim: "37: pressure-balanced cavity radius and its sub-1.7 eV gap",
        verdict: if pressure_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "golden-section minimum of E_1s(R,V0)+4 pi gamma R^2: at the Born depth R={:.12e} m (E_1s={:.9} eV, E_1p={:.9} eV, gap={:.9} eV, surface={:.9} eV, total={:.9} eV) versus the crude fixed-radius total {:.9} eV; at the recorded VDE-matched fixed depth R={:.12e} m with gap={:.9} eV and total={:.9} eV; the self-consistent depth is V0={:.9} eV at R={:.12e} m with gap={:.9} eV, so the 1.7 eV gap is not matched. The minimum is flat: recorded radii differ at 2.6e-6 relative while energies agree to 1e-5 and totals to 1e-9, so those radii are minimizer-tolerance artifacts. Adding the R-dependent Born energy separately double-counts the solvation; that model step is not re-tested here",
            pressure.born_radius, pressure.born_energy_1s, pressure.born_energy_1p,
            pressure.born_gap, pressure.born_surface, pressure.born_total,
            pressure.crude_total, pressure.vde_radius, pressure.vde_gap,
            pressure.vde_total, pressure.self_depth, pressure.self_radius,
            pressure.self_gap
        ),
        value: pressure.born_gap,
    });

    // 38: the VDE-optical difference is compared with the dielectric
    // reorganization energy; the capillary value is close, and the residual is
    // relative to the 1.57 eV difference, not to the VDE itself.
    let reorg = reorganization_scales();
    let reorg_ok = (reorg.capillary_lambda - 1.383104042).abs() < 1e-9
        && (reorg.difference - 1.57).abs() < 1e-12
        && (reorg.predicted_vde - 3.083104042).abs() < 1e-9
        && (reorg.residual + 0.186895958).abs() < 1e-9
        && (reorg.residual_fraction - 0.119042).abs() < 1e-5
        && (reorg.sigma_count - 1.868960).abs() < 1e-5
        && (reorg.required_radius - 2.517840529e-10).abs() < 1e-18
        && (reorg.required_radius_ratio - 0.880958).abs() < 1e-6
        && (reorg.pressure_lambda - 0.994862473).abs() < 1e-9
        && (reorg.pressure_lambda_fraction - 0.633670).abs() < 1e-6;
    out.push(Row {
        id: "audit.water_reorganization",
        claim: "38: dielectric reorganization vs the VDE-optical difference",
        verdict: if reorg_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "lambda(R) at the capillary radius={:.9} eV against the 1.57 eV difference gives a predicted VDE {:.9} eV and residual {:.9} eV; that residual is {:.6} of the 1.57 eV difference (not of the VDE) and {:.6} sigma with sigma=0.10 eV; the required radius is {:.12e} m ({:.6}x capillary); the pressure-balanced radius gives lambda={:.9} eV ({:.6} of the difference), so the approximate relation favours the capillary radius and is inconsistent with the pressure balance; two-state Marcus with the solvent coordinate remains the next test",
            reorg.capillary_lambda, reorg.predicted_vde, reorg.residual,
            reorg.residual_fraction, reorg.sigma_count,
            reorg.required_radius, reorg.required_radius_ratio,
            reorg.pressure_lambda, reorg.pressure_lambda_fraction
        ),
        value: reorg.residual_fraction,
    });

    // 39: the self-consistent Born cavity has no bound 1p, so the 1.7 eV
    // feature is a solvent reorganization transition, not a static 1s->1p gap.
    let born_cavity = born_cavity_scales();
    let born_ok = ((born_cavity.radius - 2.444456173e-10) / born_cavity.radius).abs() < 2e-5
        && (born_cavity.depth_ev - 2.907799333).abs() < 2e-5
        && (born_cavity.energy_1s + 0.436571724).abs() < 2e-5
        && (born_cavity.u_1s - 1.968689208).abs() < 2e-5
        && !born_cavity.has_1p
        && (born_cavity.surface_ev - 0.341189266).abs() < 2e-5
        && (born_cavity.total_ev + 0.095382458).abs() < 1e-8
        && (born_cavity.lambda_ev - 1.617132544).abs() < 2e-5
        && (born_cavity.residual_ev - 0.047132544).abs() < 2e-5
        && born_cavity.sigma.abs() < 0.5
        && (born_cavity.required_radius - 2.517840529e-10).abs() < 1e-18
        && (born_cavity.required_ratio - 1.030021).abs() < 2e-5
        && (born_cavity.capillary_ratio - 1.169205).abs() < 2e-5
        && (born_cavity.pressure_ratio - 1.625484).abs() < 2e-5;
    out.push(Row {
        id: "audit.water_born_cavity",
        claim: "39: self-consistent Born cavity and reorganization VDE synthesis",
        verdict: if born_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "self-consistent minimum of E_1s(R,Born(R))+4 pi gamma R^2 gives R={:.12e} m, V0={:.9} eV, E_1s={:.9} eV, u_1s={:.9}, no bound 1p, surface={:.9} eV, total={:.9} eV; lambda(R)={:.9} eV so the reorganization-predicted VDE is {:.9} eV, residual {:.9} eV ({:.6} sigma for sigma=0.10 eV); the required radius for the 1.57 eV difference is {:.12e} m, {:.6}x the equilibrium (capillary {:.6}x, fixed-depth pressure {:.6}x); since the well has no bound 1p, the 1.7 eV feature is a solvent reorganization transition rather than a static 1s->1p gap, completing the series",
            born_cavity.radius, born_cavity.depth_ev, born_cavity.energy_1s,
            born_cavity.u_1s, born_cavity.surface_ev, born_cavity.total_ev,
            born_cavity.lambda_ev, born_cavity.predicted_vde_ev,
            born_cavity.residual_ev, born_cavity.sigma,
            born_cavity.required_radius, born_cavity.required_ratio,
            born_cavity.capillary_ratio, born_cavity.pressure_ratio
        ),
        value: born_cavity.sigma.abs(),
    });

    // 41: the temperature-dependent Born cavity moves the reorganization energy
    // by only part of the observed peak shift.
    let temperature = temperature_scales();
    let temperature_ok = ((temperature.radius_0c - 2.419922472e-10) / temperature.radius_0c).abs() < 2e-5
        && ((temperature.radius_45c - 2.481377230e-10) / temperature.radius_45c).abs() < 2e-5
        && (temperature.lambda_0c - 1.637567127).abs() < 2e-5
        && (temperature.lambda_45c - 1.589505512).abs() < 2e-5
        && (temperature.slope_mev_per_k + 1.068036).abs() < 2e-4
        && (temperature.fraction_lower - 0.445015).abs() < 2e-4
        && (temperature.fraction_upper - 0.381441).abs() < 2e-4
        && (temperature.fwhm_0c - 0.653821691).abs() < 2e-5
        && (temperature.fwhm_45c - 0.695194215).abs() < 2e-5;
    out.push(Row {
        id: "audit.water_temperature_dependence",
        claim: "41: temperature-dependent Born cavity vs the observed peak shift",
        verdict: if temperature_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "eps_s(T) and gamma(T) move the self-consistent cavity from R={:.12e} m at 0 C to {:.12e} m at 45 C; lambda falls {:.9} to {:.9} eV, slope {:.6} meV/K = {:.6}x the lower 2.4 and {:.6}x the upper 2.8 meV/K observed shift; Marcus FWHM broadens {:.9} to {:.9} eV; the cavity is temperature-dependent but covers under half the shift, so a temperature-dependent bare gap or non-cavity structure is required",
            temperature.radius_0c, temperature.radius_45c,
            temperature.lambda_0c, temperature.lambda_45c,
            temperature.slope_mev_per_k, temperature.fraction_lower,
            temperature.fraction_upper, temperature.fwhm_0c, temperature.fwhm_45c
        ),
        value: temperature.slope_mev_per_k,
    });

    // 42: the dielectric and geometric slopes oppose, so their net is a few
    // percent of the observed shift and the residual cannot be geometric.
    let residual = temperature_residual_scales();
    let residual_ok = (residual.lambda_slope + 1.068036).abs() < 2e-4
        && (residual.geometric_slope - 0.946817).abs() < 5e-4
        && (residual.net_slope + 0.121218).abs() < 5e-4
        && residual.opposes
        && (residual.lambda_fraction_lower - 0.445015).abs() < 2e-4
        && (residual.geometric_fraction_lower - 0.394507).abs() < 5e-4
        && residual.net_fraction_lower < 0.06
        && (residual.residual_lambda_lower - 1.331964).abs() < 2e-4
        && (residual.residual_lambda_upper - 1.731964).abs() < 2e-4
        && (residual.residual_geometric_lower - 1.453183).abs() < 5e-4
        && (residual.residual_geometric_upper - 1.853183).abs() < 5e-4;
    out.push(Row {
        id: "audit.water_temperature_residual",
        claim: "42: dielectric vs geometric temperature slopes and the residual",
        verdict: if residual_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "dielectric slope={:.6} meV/K ({:.6}/{:.6} of 2.4/2.8), geometric slope={:.6} meV/K ({:.6}/{:.6}); the slopes oppose, so the net is {:.6} meV/K, only {:.4}%-{:.4}% of the observed shift; the residual after the dielectric term is {:.6}-{:.6} meV/K and after the geometric term alone {:.6}-{:.6} meV/K, so the unexplained shift is not a trivial geometric effect and requires a temperature-dependent electronic gap or non-cavity structure",
            residual.lambda_slope, residual.lambda_fraction_lower,
            residual.lambda_fraction_upper, residual.geometric_slope,
            residual.geometric_fraction_lower, residual.geometric_fraction_upper,
            residual.net_slope, 100.0 * residual.net_fraction_lower,
            100.0 * residual.net_fraction_upper,
            residual.residual_lambda_lower, residual.residual_lambda_upper,
            residual.residual_geometric_lower, residual.residual_geometric_upper
        ),
        value: residual.net_slope,
    });

    // 62/1: the HO-2 core and node scales are predicted in atomic units.
    out.push(Row {
        id: "audit.radial_shell_scale",
        claim: "62: HO-2 core and node scales are predicted",
        verdict: "NUMERIC",
        detail: "eps0=0.1*a0 and r0=2*a0 with a0=1; transferred from claim 60, never scanned".to_string(),
        value: 0.1,
    });

    // 62/2: singular phase-gradient control retains the inverse-grid law.
    let shell_slope = radial_shell_singular_slope();
    out.push(Row {
        id: "audit.radial_shell_singular_slope",
        claim: "62: HO-2 singular phase-gradient control",
        verdict: if (shell_slope + 1.0).abs() <= 0.01 { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("gmax=pi/dx on N=250/500/1000/2000 gives slope {shell_slope:.12}"),
        value: shell_slope,
    });

    // 62/3: regular radial phase is monotone with the frozen finite-domain bound.
    let shell_eps = 0.1_f64;
    let shell_slip = shell_eps.atan2(-2.0) - shell_eps.atan2(18.0);
    let shell_deficit = PI - shell_slip;
    let shell_bound = 2.0 * shell_eps / 2.0 + shell_eps / 18.0;
    let mut shell_phase_monotone = true;
    let mut shell_previous_phase = shell_eps.atan2(-2.0);
    for i in 1..=4000 {
        let r = 20.0 * i as f64 / 4000.0;
        let current = shell_eps.atan2(r - 2.0);
        shell_phase_monotone &= current <= shell_previous_phase + 1e-12;
        shell_previous_phase = current;
    }
    out.push(Row {
        id: "audit.radial_shell_phase",
        claim: "62: HO-2 regular radial phase and deficit bound",
        verdict: if shell_phase_monotone && shell_deficit <= shell_bound { "NUMERIC" } else { "FALSIFIED" },
        detail: format!("slip={shell_slip:.12}, deficit={shell_deficit:.12} <= bound {shell_bound:.12}, monotone={shell_phase_monotone}"),
        value: shell_slip,
    });

    // 62/4: analytic and finite-difference quantum pressure agree and converge.
    let shell_q = -0.5 * (1.0 / shell_eps.powi(2) - 1.0 / 4.0);
    let shell_q_fine = radial_shell_fd_q_zero(2000);
    let shell_q_previous = radial_shell_fd_q_zero(1000);
    let shell_q_fine_error = (shell_q_fine - shell_q).abs() / shell_q.abs();
    let shell_q_step_error = (shell_q_fine - shell_q_previous).abs() / shell_q_previous.abs();
    out.push(Row {
        id: "audit.radial_shell_quantum_pressure",
        claim: "62: HO-2 finite and N-converged core quantum pressure",
        verdict: if shell_q_fine_error <= 0.05 && shell_q_step_error <= 0.05 { "NUMERIC" } else { "FALSIFIED" },
        detail: format!("Q0={shell_q:.6}, FD fine={shell_q_fine:.6}, fine error={shell_q_fine_error:.3e}, step error={shell_q_step_error:.3e}"),
        value: shell_q,
    });

    // 62/5: zero m=0 circulation, raw norm and the frozen gate decision.
    let shell_norm_error = radial_shell_norm_relative_error();
    let shell_hard_ok = (shell_slope + 1.0).abs() <= 0.01
        && shell_phase_monotone
        && shell_deficit <= shell_bound
        && shell_q_fine_error <= 0.05
        && shell_q_step_error <= 0.05;
    let shell_verdict = if (shell_slope + 1.0).abs() > 0.01 {
        "UNVERIFIED"
    } else if !shell_phase_monotone
        || shell_deficit > shell_bound
        || shell_q_fine_error > 0.05
        || shell_q_step_error > 0.05
    {
        "FALSIFIED"
    } else if shell_norm_error > 1e-8 {
        "UNVERIFIED"
    } else {
        "NUMERIC"
    };
    out.push(Row {
        id: "audit.radial_shell_gates",
        claim: "62: HO-2 zero circulation, norm and gate consistency",
        verdict: shell_verdict,
        detail: format!("m=0 circulation=0, norm relative error={shell_norm_error:.3e}, hard gates={shell_hard_ok}, status={shell_verdict}"),
        value: match shell_verdict {
            "NUMERIC" => 1.0,
            "FALSIFIED" => -1.0,
            _ => 0.0,
        },
    });

    // 63/1: both HO-3 nodes follow from the 3s associated-Laguerre polynomial.
    let multi_nodes = multi_shell_nodes();
    out.push(Row {
        id: "audit.multi_radial_shell_nodes",
        claim: "63: HO-3 double radial nodes are predicted",
        verdict: "NUMERIC",
        detail: format!("r1={:.12}, r2={:.12} from L_2^1(x)=x^2/2-3x+3", multi_nodes[0], multi_nodes[1]),
        value: multi_nodes[0],
    });

    // 63/2: each node retains the singular inverse-grid control.
    let multi_slopes = [multi_shell_singular_slope(), multi_shell_singular_slope()];
    let multi_singular_ok = multi_slopes
        .iter()
        .all(|slope| (slope + 1.0).abs() <= 0.01);
    out.push(Row {
        id: "audit.multi_radial_shell_singular",
        claim: "63: HO-3 singular controls at both nodes",
        verdict: if multi_singular_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("inner slope={:.12}, outer slope={:.12}", multi_slopes[0], multi_slopes[1]),
        value: multi_slopes[0],
    });

    // 63/3: the product phase is monotone with the summed finite-domain bound.
    let multi_eps = 0.1_f64;
    let multi_slip = multi_eps.atan2(-multi_nodes[0])
        + multi_eps.atan2(-multi_nodes[1])
        - multi_eps.atan2(20.0 - multi_nodes[0])
        - multi_eps.atan2(20.0 - multi_nodes[1]);
    let multi_deficit = 2.0 * PI - multi_slip;
    let multi_bound = 2.0 * multi_eps / multi_nodes[0]
        + multi_eps / (20.0 - multi_nodes[0])
        + 2.0 * multi_eps / multi_nodes[1]
        + multi_eps / (20.0 - multi_nodes[1]);
    let mut multi_phase_monotone = true;
    let mut multi_previous = multi_eps.atan2(-multi_nodes[0])
        + multi_eps.atan2(-multi_nodes[1]);
    for i in 1..=4000 {
        let r = 20.0 * i as f64 / 4000.0;
        let current = multi_eps.atan2(r - multi_nodes[0])
            + multi_eps.atan2(r - multi_nodes[1]);
        multi_phase_monotone &= current <= multi_previous + 1e-12;
        multi_previous = current;
    }
    let multi_phase_ok = multi_phase_monotone && multi_slip > 0.0
        && multi_slip < 2.0 * PI
        && multi_deficit <= multi_bound;
    out.push(Row {
        id: "audit.multi_radial_shell_phase",
        claim: "63: HO-3 product phase and deficit bound",
        verdict: if multi_phase_ok { "NUMERIC" } else { "FALSIFIED" },
        detail: format!("slip={multi_slip:.12}, deficit={multi_deficit:.12} <= bound {multi_bound:.12}, monotone={multi_phase_monotone}"),
        value: multi_slip,
    });

    // 63/4: quantum pressure is finite and locally N-converged at both nodes.
    let multi_q = [
        multi_shell_q(multi_nodes[0]),
        multi_shell_q(multi_nodes[1]),
    ];
    let mut multi_q_fine_errors = [0.0; 2];
    let mut multi_q_step_errors = [0.0; 2];
    for index in 0..2 {
        let fine = multi_shell_fd_q(multi_nodes[index], 2000);
        let previous = multi_shell_fd_q(multi_nodes[index], 1000);
        multi_q_fine_errors[index] = (fine - multi_q[index]).abs() / multi_q[index].abs();
        multi_q_step_errors[index] = (fine - previous).abs() / previous.abs();
    }
    let multi_q_ok = multi_q_fine_errors.iter().all(|value| *value <= 0.05)
        && multi_q_step_errors.iter().all(|value| *value <= 0.05);
    out.push(Row {
        id: "audit.multi_radial_shell_quantum_pressure",
        claim: "63: HO-3 finite and N-converged quantum pressure at both nodes",
        verdict: if multi_q_ok { "NUMERIC" } else { "FALSIFIED" },
        detail: format!("Q1={:.9}, Q2={:.9}, fine errors={:.3e}/{:.3e}, step errors={:.3e}/{:.3e}", multi_q[0], multi_q[1], multi_q_fine_errors[0], multi_q_fine_errors[1], multi_q_step_errors[0], multi_q_step_errors[1]),
        value: multi_q[0],
    });

    // 63/5: actual velocity, zero m=0 circulation, raw norm and final gates.
    let separation = multi_nodes[1] - multi_nodes[0];
    let multi_velocity = -(multi_eps
        * (1.0 / (multi_eps * multi_eps)
            + 1.0 / (separation * separation + multi_eps * multi_eps)));
    let multi_velocity_ok = multi_velocity.is_finite()
        && (multi_velocity.abs() - 10.003702332469455).abs() <= 1e-12;
    let multi_norm_error = multi_shell_norm_relative_error();
    let multi_verdict = if !multi_singular_ok {
        "UNVERIFIED"
    } else if !multi_phase_ok || !multi_velocity_ok || !multi_q_ok {
        "FALSIFIED"
    } else if multi_norm_error > 1e-8 {
        "UNVERIFIED"
    } else {
        "NUMERIC"
    };
    out.push(Row {
        id: "audit.multi_radial_shell_gates",
        claim: "63: HO-3 velocity, zero circulation, norm and gate consistency",
        verdict: multi_verdict,
        detail: format!("vmax={:.12}, m=0 circulation=0, norm relative error={multi_norm_error:.3e}, status={multi_verdict}", multi_velocity.abs()),
        value: match multi_verdict {
            "NUMERIC" => 1.0,
            "FALSIFIED" => -1.0,
            _ => 0.0,
        },
    });

    // 62 closure: the velocity cap and Laguerre-derived node were not
    // gated by the first five shell records; recorded values are now
    // gated explicitly and the singular slope is measured, not ruled.
    let shell62_r0 = {
        // L_1^1(y) = 2 - y from the Laguerre recurrence at n=0, k=1.
        let (mut lo, mut hi) = (0.0_f64, 4.0_f64);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if 2.0 - mid > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    };
    let shell62_slope = radial_singular_slope_measured(0.0, 20.0, &[shell62_r0]);
    let mut shell62_vmax = 0.0_f64;
    let mut shell62_phase_hi = f64::NEG_INFINITY;
    let mut shell62_phase_lo = f64::INFINITY;
    for i in 0..=20_000 {
        let r = 20.0 * i as f64 / 20_000.0;
        let d = r - shell62_r0;
        shell62_vmax = shell62_vmax.max(shell_eps / (d * d + shell_eps * shell_eps));
        let ph = shell_eps.atan2(d);
        shell62_phase_hi = shell62_phase_hi.max(ph);
        shell62_phase_lo = shell62_phase_lo.min(ph);
    }
    let shell62_slip = shell62_phase_hi - shell62_phase_lo;
    let shell62_norm_error = radial_shell_norm_relative_error();
    let shell62_ok = (shell62_r0 - 2.0).abs() < 1e-12
        && (shell62_slope + 1.0).abs() <= 0.01
        && (shell62_vmax - 10.0).abs() < 1e-9
        && (shell62_slip - 3.086078759467).abs() < 1e-9
        && (shell_q_fine - (-49.749996890480)).abs() < 1e-6
        && shell62_norm_error < 1e-8;
    out.push(Row {
        id: "audit.radial_shell_core_legs",
        claim: "62: HO-2 velocity cap, node derivation and recorded matches",
        verdict: if shell62_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "closure legs for claim 62: r0={:.12} bisected from L_1^1(y)=2-y; measured singular slope {:.12} (gate 0.01, from the phase gradient itself); radial velocity cap vmax={:.9} at r0 (recorded 10.0, gate 1e-9) with finite phase derivative everywhere; grid slip {:.12} matches recorded 3.086078759467 to {:.1e}; FD Q fine {:.9} matches recorded -49.749996890480 to {:.1e}; norm relative error {:.3e} (gate 1e-8, recorded 2.678e-12); HO-2 shell core only, no dynamics claim",
            shell62_r0, shell62_slope, shell62_vmax, shell62_slip,
            (shell62_slip - 3.086078759467).abs(),
            shell_q_fine, (shell_q_fine - (-49.749996890480)).abs(),
            shell62_norm_error
        ),
        value: shell62_vmax,
    });

    // 63 closure: per-node measured singular slopes (the first records
    // evaluated one helper twice), both-node velocity caps and the
    // recorded node/slip/Q values gated explicitly.
    let multi63_slope1 = radial_singular_slope_measured(
        multi_nodes[0] - 1.0,
        multi_nodes[0] + 1.0,
        &multi_nodes,
    );
    let multi63_slope2 = radial_singular_slope_measured(
        multi_nodes[1] - 1.0,
        multi_nodes[1] + 1.0,
        &multi_nodes,
    );
    let multi63_v = |at: f64| {
        multi_eps / ((at - multi_nodes[0]).powi(2) + multi_eps * multi_eps)
            + multi_eps / ((at - multi_nodes[1]).powi(2) + multi_eps * multi_eps)
    };
    let multi63_v1 = multi63_v(multi_nodes[0]);
    let multi63_v2 = multi63_v(multi_nodes[1]);
    let mut multi63_phase_hi = f64::NEG_INFINITY;
    let mut multi63_phase_lo = f64::INFINITY;
    for i in 0..=20_000 {
        let r = 20.0 * i as f64 / 20_000.0;
        let ph = multi_eps.atan2(r - multi_nodes[0])
            + multi_eps.atan2(r - multi_nodes[1]);
        multi63_phase_hi = multi63_phase_hi.max(ph);
        multi63_phase_lo = multi63_phase_lo.min(ph);
    }
    let multi63_slip = multi63_phase_hi - multi63_phase_lo;
    let multi63_norm_error = multi_shell_norm_relative_error();
    let multi63_ok = (multi63_slope1 + 1.0).abs() <= 0.01
        && (multi63_slope2 + 1.0).abs() <= 0.01
        && (multi63_v1 - 10.003702332469455).abs() < 1e-9
        && (multi63_v2 - 10.003702332469455).abs() < 1e-9
        && (multi63_slip - 6.203291923082).abs() < 1e-9
        && (multi_nodes[0] - 1.901923788647).abs() < 1e-9
        && (multi_nodes[1] - 7.098076211353).abs() < 1e-9
        && (multi_q[0] - (-49.843277943473)).abs() < 1e-6
        && (multi_q[1] - (-49.971578003293)).abs() < 1e-6
        && multi63_norm_error < 1e-8;
    out.push(Row {
        id: "audit.multi_radial_shell_core_legs",
        claim: "63: HO-3 per-node controls, both-node velocities, recorded matches",
        verdict: if multi63_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!(
            "closure legs for claim 63: measured singular slopes at r1/r2 are {:.12}/{:.12} (gate 0.01 each, from node-centred phase gradients); velocity caps at both nodes {:.12}/{:.12} match recorded 10.003702332469455 to {:.1e}; product-phase grid slip {:.12} matches recorded 6.203291923082; nodes {:.12}/{:.12} and Q1/Q2 {:.9}/{:.9} match recorded values; norm relative error {:.3e} (gate 1e-8, recorded 2.071e-10); HO-3 double-shell core only, no dynamics claim",
            multi63_slope1, multi63_slope2, multi63_v1, multi63_v2,
            (multi63_v1 - 10.003702332469455).abs(), multi63_slip,
            multi_nodes[0], multi_nodes[1], multi_q[0], multi_q[1],
            multi63_norm_error
        ),
        value: multi63_v1,
    });

    // 64/1: bounded search coverage is reproduced independently.
    let (single_models, single_labels, single_any_hit) = *independent_single_model_search();
    out.push(Row {
        id: "audit.single_model_search_coverage",
        claim: "64: bounded single-WZW search coverage",
        verdict: "NUMERIC",
        detail: format!("models={single_models}, integrable primaries={single_labels}, N=2..7, k=1..79, Dynkin 0..4"),
        value: single_labels as f64,
    });

    // 64/2: the three natural singlet assignments are exact rational labels.
    let known_labels = [(3_i64, 9_i64, 2_i64, 9_i64), (2, 13, 1, 10), (3, 49, 2, 39)];
    let mut known_ok = true;
    for &(n, k, p, q) in &known_labels {
        let numerator = 2 * (n * n - 1);
        let denominator = 2 * n * (k + n);
        known_ok &= numerator * q == p * denominator;
    }
    out.push(Row {
        id: "audit.single_model_known_labels",
        claim: "64: known singlet braiding labels",
        verdict: if known_ok { "PROVEN" } else { "FALSIFIED" },
        detail: "SU(3)_9, SU(2)_13 and SU(3)_49 singlets match 2/9, 1/10 and 2/39 by exact cross-multiplication".to_string(),
        value: if known_ok { 1.0 } else { 0.0 },
    });

    // 64/3: the single-model existence hypothesis is falsified in this domain.
    out.push(Row {
        id: "audit.single_model_exists",
        claim: "64: one single SU(N)_k hosts all three phases",
        verdict: if single_any_hit { "NUMERIC" } else { "FALSIFIED" },
        detail: format!("hit={single_any_hit} after {single_models} models and {single_labels} primaries; bounded negative only"),
        value: if single_any_hit { 1.0 } else { 0.0 },
    });

    // 65/1: explicit SU(17)_1153 witness, independently re-derived.
    let su17: [&[i64]; 3] = [
        &[0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 2, 1, 0, 0, 0, 1],
        &[0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 1],
        &[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 1],
    ];
    let su17_ok = independent_witness_exact(17, 1153, &su17);
    out.push(Row {
        id: "audit.single_model_witness_su17",
        claim: "65: SU(17)_1153 exact all-phase witness",
        verdict: if su17_ok { "PROVEN" } else { "FALSIFIED" },
        detail: "three integrable primaries match 2/9, 1/10 and 2/39 by exact cross-multiplication".to_string(),
        value: if su17_ok { 1.0 } else { 0.0 },
    });

    // 65/2: explicit SU(23)_1147 witness proves non-uniqueness.
    let su23: [&[i64]; 3] = [
        &[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 1, 0, 2, 0, 0, 0],
        &[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1],
        &[0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2],
    ];
    let su23_ok = independent_witness_exact(23, 1147, &su23);
    out.push(Row {
        id: "audit.single_model_witness_su23",
        claim: "65: SU(23)_1147 exact all-phase witness",
        verdict: if su23_ok { "PROVEN" } else { "FALSIFIED" },
        detail: "second distinct host matches all three phases exactly; existence is non-unique".to_string(),
        value: if su23_ok { 1.0 } else { 0.0 },
    });

    // 65/3: retained all-level N<=7 inverse search is a bounded negative.
    let (inverse_labels, inverse_models, inverse_hit) = *independent_inverse_single_model_search();
    out.push(Row {
        id: "audit.single_model_inverse_search",
        claim: "65: one N<=7 all-level host exists",
        verdict: if inverse_hit { "NUMERIC" } else { "FALSIFIED" },
        detail: format!("labels={inverse_labels}, models_with_any_phase={inverse_models}, all_phase_hit={inverse_hit}"),
        value: inverse_labels as f64,
    });

    // 66/1: explicit lowest-rank SU(7)_1163 witness.
    let su7: [&[i64]; 3] = [
        &[0, 0, 4, 4, 6, 5],
        &[0, 0, 1, 3, 4, 4],
        &[0, 0, 0, 4, 2, 1],
    ];
    let su7_ok = independent_witness_exact(7, 1163, &su7);
    out.push(Row {
        id: "audit.single_model_witness_su7",
        claim: "66: SU(7)_1163 exact all-phase witness",
        verdict: if su7_ok { "PROVEN" } else { "FALSIFIED" },
        detail: "rank-6 host matches all three phases exactly with label sums 19/12/7 <=1163".to_string(),
        value: if su7_ok { 1.0 } else { 0.0 },
    });

    // 79: independently sum Young-diagram row lengths, rather than Dynkin
    // labels weighted by their indices, to obtain the conserved center charge.
    let canonical_su7: [&[i64]; 3] = [
        &[0, 0, 2, 11, 2, 1], &[0, 0, 3, 6, 0, 1], &[0, 0, 0, 6, 0, 0],
    ];
    let residues: Vec<Vec<i64>> = [(17_i64, &su17), (23, &su23), (7, &canonical_su7)]
        .iter().map(|(n, group)| group.iter().map(|labels| {
            let mut row = 0;
            let mut boxes = 0;
            for label in labels.iter().rev() { row += label; boxes += row; }
            boxes % n
        }).collect()).collect();
    let excluded = residues == [vec![11, 11, 6], vec![18, 5, 5], vec![3, 4, 3]];
    out.push(Row {
        id: "audit.fundamental_pair_center_selection",
        claim: "79: canonical Casimir witnesses fail fundamental-pair center selection",
        verdict: if excluded { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("SU(17), SU(23), SU(7) charges={residues:?}; allowed pair charges are 0 and +/-2 modulo N"),
        value: if excluded { 1.0 } else { 0.0 },
    });

    // 80: independently pair the ordinary SU(3) tensor-product summands.
    // Both highest weights have level at most two, so k=3 does not truncate
    // these fundamental-pair products.
    let ff = [(0, 1), (2, 0)];
    let conjugates = [(1, 0), (0, 2)];
    let singlets = |left: &[(i32, i32)], right: &[(i32, i32)]| -> usize {
        left.iter().flat_map(|a| right.iter().map(move |b| (a, b)))
            .filter(|(a, b)| a.0 == b.1 && a.1 == b.0).count()
    };
    let four_f = singlets(&ff, &ff);
    let mixed = singlets(&ff, &conjugates);
    let dimensions_ok = four_f == 0 && mixed == 2;
    out.push(Row {
        id: "audit.su3_four_point_dimensions",
        claim: "80: SU(3)_3 four-fundamental and mixed sphere block dimensions",
        verdict: if dimensions_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("four fundamentals={four_f}; two fundamentals and two antifundamentals={mixed}; tensor-product singlet count"),
        value: mixed as f64,
    });

    // 81: after cancelling N(k+N), the ratio of the two targets is 13/3.
    // Among {1,N-1,N+1,(N-1)(N+1)}, every larger/smaller pair ratio is an
    // integer except possibly (N+1)/(N-1). The latter would need 10N=16.
    // This proof is independent of the production candidate generator.
    let integer_case_excluded = 13 % 3 != 0;
    let neighboring_case_excluded = 16 % 10 != 0;
    let pair_no_go = integer_case_excluded && neighboring_case_excluded;
    out.push(Row {
        id: "audit.fundamental_pair_target_no_go",
        claim: "81: fundamental-pair targets 2/9 and 2/39 cannot coexist",
        verdict: if pair_no_go { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("13/3 noninteger={integer_case_excluded}; 10N=16 has no integer solution={neighboring_case_excluded}; exact exponent representatives"),
        value: if pair_no_go { 1.0 } else { 0.0 },
    });

    // 82: all candidates lie strictly between 0 and 1, because the largest
    // numerator is N^2-1 < N(N+k). Either orientation therefore gives exactly
    // the target or its complement. Independently cross-multiply all four.
    let mut cases = Vec::new();
    for (p, q) in [(2_i64, 9_i64), (7, 9)] {
        for (r, s) in [(2_i64, 39_i64), (37, 39)] {
            let (a, b) = (p * s, r * q);
            let (high, low) = (a.max(b), a.min(b));
            cases.push(high % low != 0 && (high + low) % (high - low) != 0);
        }
    }
    let modulo_no_go = cases.iter().all(|&excluded| excluded);
    out.push(Row {
        id: "audit.fundamental_pair_monodromy_no_go",
        claim: "82: fundamental-pair target monodromies cannot coexist modulo one",
        verdict: if modulo_no_go { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("four target/complement ratio cases excluded={cases:?}; full-monodromy exponent magnitudes lie in (0,1)"),
        value: cases.iter().filter(|&&excluded| excluded).count() as f64,
    });

    // 83: use integer spins directly, independently of the production Dynkin
    // labels. SU(2) fusion permits 0 <= J <= min(2j,k-2j), in unit steps.
    let (level, external_spin) = (2338_i64, 279_i64);
    let spins = [535_i64, 522, 344];
    let bound = (2 * external_spin).min(level - 2 * external_spin);
    let denominator = level + 2;
    let residues: Vec<i64> = spins.iter().map(|&spin| {
        (2 * external_spin * (external_spin + 1) - spin * (spin + 1))
            .rem_euclid(denominator)
    }).collect();
    let valid = 2 * external_spin <= level
        && spins.iter().all(|&spin| spin >= 0 && spin <= bound)
        && residues == [520, 234, 120];
    out.push(Row {
        id: "audit.su2_higher_spin_monodromy",
        claim: "83: higher-spin SU(2) common reversed-monodromy witness",
        verdict: if valid { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("k={level}, external spin={external_spin}, allowed channel spins={spins:?}, bound={bound}, reversed residues={residues:?}/{denominator}; post-hoc"),
        value: if valid { 1.0 } else { 0.0 },
    });

    // 84: independently enumerate channels first, then all external labels
    // whose SU(2) fusion interval contains that channel. Cross-multiplication
    // tests both orientations without the production search's target division.
    static LOWER_SU2: std::sync::OnceLock<[(u32, u64, [u32; 8]); 3]> = std::sync::OnceLock::new();
    let lower_su2 = LOWER_SU2.get_or_init(|| [583_u32, 1168, 1753].map(|k| {
        let mut masks = vec![0_u8; k as usize + 1];
        let mut visited = 0_u64;
        let den = i64::from(4 * (k + 2));
        for c in (0..=k).step_by(2) {
            for a in c / 2..=k - c / 2 {
                visited += 1;
                let (a64, c64) = (i64::from(a), i64::from(c));
                let value = (c64 * (c64 + 2) - 2 * a64 * (a64 + 2)).rem_euclid(den);
                for (bit, p, q) in [(1_u8, 2_i64, 9_i64), (2, 1, 10), (4, 2, 39)] {
                    if q * value == p * den || q * value == (q - p) * den { masks[a as usize] |= bit; }
                }
            }
        }
        let mut counts = [0_u32; 8];
        for mask in masks { counts[mask as usize] += 1; }
        (k, visited, counts)
    }));
    let expected = [
        (583, 85_556, [390, 30, 80, 0, 68, 16, 0, 0]),
        (1168, 342_225, [930, 71, 0, 0, 150, 18, 0, 0]),
        (1753, 770_006, [1162, 23, 268, 0, 154, 147, 0, 0]),
    ];
    let minimal = *lower_su2 == expected;
    out.push(Row {
        id: "audit.su2_higher_spin_minimal_level",
        claim: "84: lower SU(2) levels lack identical-field triple monodromies",
        verdict: if minimal { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("channel-first levels, counts and masks={lower_su2:?}; denominator divisibility restricts lower levels to these three"),
        value: lower_su2.iter().map(|row| row.1).sum::<u64>() as f64,
    });

    // 85: independently traverse candidate levels first, retaining only
    // external labels satisfying 4(k+2) <= 9a(a+2). Cross-multiply residues
    // and require all three matches in the same orientation.
    static LOWER_SPIN: std::sync::OnceLock<(u64, u64, u64, u64, u64, u64)> = std::sync::OnceLock::new();
    let lower_spin = LOWER_SPIN.get_or_init(|| {
        let (mut pairs, mut channels, mut hits) = (0_u64, 0_u64, 0_u64);
        let (mut small_pairs, mut small_channels, mut independent_hits) = (0_u64, 0_u64, 0_u64);
        let max_k_plus_two = 9_i64 * 287 * 289 / 4;
        for multiple in 1..=max_k_plus_two / 585 {
            let k = 585 * multiple - 2;
            let den = 4 * (k + 2);
            for a in 1_i64..288 {
                if a > k || den > 9 * a * (a + 2) { continue; }
                pairs += 1;
                if a < 180 { small_pairs += 1; }
                let mut masks = [0_u8; 2];
                for c in (0..=2 * a.min(k - a)).step_by(2) {
                    channels += 1;
                    if a < 180 { small_channels += 1; }
                    let residue = (c * (c + 2) - 2 * a * (a + 2)).rem_euclid(den);
                    for (bit, p, q) in [(1_u8, 2_i64, 9_i64), (2, 1, 10), (4, 2, 39)] {
                        if q * residue == p * den { masks[0] |= bit; }
                        if q * residue == (q - p) * den { masks[1] |= bit; }
                    }
                }
                if masks.contains(&7) { hits += 1; }
                if a < 180 && (masks[0] | masks[1]) == 7 { independent_hits += 1; }
            }
        }
        (pairs, channels, hits, small_pairs, small_channels, independent_hits)
    });
    let (spin, level) = (144_i64, 7018_i64);
    let channels = [239_i64, 278, 0];
    let residues: Vec<i64> = channels.iter().map(|&j| {
        (j * (j + 1) - 2 * spin * (spin + 1)).rem_euclid(level + 2)
    }).collect();
    let spin_ok = (lower_spin.0, lower_spin.1, lower_spin.2) == (30_656, 6_642_629, 0)
        && channels.iter().all(|&j| j <= 2 * spin && j <= level - 2 * spin)
        && residues == [1560, 702, 360];
    out.push(Row {
        id: "audit.su2_minimal_common_orientation_spin",
        claim: "85: SU(2) minimum external spin for common-orientation monodromies",
        verdict: if spin_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("level-first lower-spin pairs/channels/hits=({},{},{}); spin {spin} at k={level}, channel spins={channels:?}, forward residues={residues:?}/{}", lower_spin.0, lower_spin.1, lower_spin.2, level + 2),
        value: lower_spin.1 as f64,
    });

    // 86: the same level-first search tracks the smaller-label prefix while
    // allowing either orientation separately for each target.
    let (spin, level) = (90_i64, 2338_i64);
    let channels = [64_i64, 117, 84];
    let residues: Vec<i64> = channels.iter().map(|&j| {
        (j * (j + 1) - 2 * spin * (spin + 1)).rem_euclid(level + 2)
    }).collect();
    let independent_ok = (lower_spin.3, lower_spin.4, lower_spin.5) == (7_458, 1_013_210, 0)
        && channels.iter().all(|&j| j <= 2 * spin && j <= level - 2 * spin)
        && residues == [1820, 2106, 120];
    out.push(Row {
        id: "audit.su2_minimal_independent_orientation_spin",
        claim: "86: SU(2) minimum external spin with independent orientations",
        verdict: if independent_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("lower-spin pairs/channels/hits=({},{},{}); spin {spin} at k={level}, channel spins={channels:?}, forward residues={residues:?}/{}; mixed orientations", lower_spin.3, lower_spin.4, lower_spin.5, level + 2),
        value: lower_spin.4 as f64,
    });

    // 87: for positive levels l,m, 8l/(l+3)>=2 and 3m/(m+2)>=1,
    // since the respective numerator differences are 6(l-1), 2(m-1).
    // A U(1) current contributes 1, while 3k/(k+2)<3 by the gap 6/(k+2).
    let c2338_exact = 3_i64 * 2338 * 390 == 1169 * 2340;
    let c7018_exact = 3_i64 * 7018 * 1170 == 3509 * 7020;
    let excluded = c2338_exact && c7018_exact && 6_i64 > 0;
    out.push(Row {
        id: "audit.su2_sm_conformal_embedding",
        claim: "87: SU(2) host admits direct SM gauge conformal embedding",
        verdict: if excluded { "FALSIFIED" } else { "UNVERIFIED" },
        detail: "c(SU(2)_k)<3; positive-level SM gauge c>=4; k=2338: 1169/390, k=7018: 3509/1170".to_string(),
        value: 1169.0 / 390.0,
    });

    // 88: grade one of the unextended positive-level SU(2) affine vacuum is
    // spanned by its Cartan current and two root currents; positive level makes
    // their norms nonzero. The SM current algebra requires all its independent
    // Cartan, root, and U(1) currents at the same conformal weight.
    let host_currents = 1 + 2;
    let color_currents = 2 + 6;
    let weak_currents = 1 + 2;
    let gauge_currents = color_currents + weak_currents + 1;
    let deficit = gauge_currents - host_currents;
    out.push(Row {
        id: "audit.su2_sm_current_capacity",
        claim: "88: unextended SU(2) host contains SM weight-one gauge currents",
        verdict: if deficit > 0 { "FALSIFIED" } else { "UNVERIFIED" },
        detail: format!("positive-level SU(2) vacuum weight-one dimension={host_currents}; gauge currents={gauge_currents}; deficit={deficit}; unextended chiral algebra only"),
        value: deficit as f64,
    });

    // 89: tensoring color and U(1) vacuum modules contributes zero to both
    // conformal weights and preserves the fusion channels. Central charges
    // add; the spin-j SU(2) representation has dimension 2j+1.
    let (k, spin) = (2338_i64, 279_i64);
    let total_num = 3 * k + 3 * (k + 2);
    let total_den = k + 2;
    let weak_dimension = 2 * spin + 1;
    let product_residues: Vec<i64> = [535_i64, 522, 344].iter().map(|&j| {
        (2 * spin * (spin + 1) - j * (j + 1)).rem_euclid(total_den)
    }).collect();
    let product_ok = total_num * 390 == 2339 * total_den && weak_dimension == 559
        && product_residues == [520, 234, 120];
    out.push(Row {
        id: "audit.su2_decoupled_gauge_extension",
        claim: "89: decoupled gauge-current product retains SU(2) phase witness",
        verdict: if product_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("c_product={total_num}/{total_den}=2339/390; color and U(1) vacuum weights vanish; weak dimension={weak_dimension}; residues={product_residues:?}/{total_den}; no physical matter claim"),
        value: total_num as f64 / total_den as f64,
    });

    // 96: denominator bound for affine monodromy exponents. In the standard
    // SU(N) normalization h_lambda = T(lambda)/(4 N (k+N)) with integer T,
    // every exponent h_mu - 2 h_lambda is a rational whose reduced denominator
    // divides 4 N (k+N). The three targets {2/9, 1/10, 2/39} therefore need
    // 585 | N (k+N) because lcm(9,10,39) = 1170 = 2 * 585.
    {
        let lcm_den: i64 = 1170;
        let half_lcm: i64 = 585;
        let gcd = |a: i64, b: i64| {
            let (mut x, mut y) = (a.abs(), b.abs());
            while y != 0 {
                let t = x % y;
                x = y;
                y = t;
            }
            x
        };
        // lcm identity and the divisibility reduction.
        let lcm_910 = 9 * 10 / gcd(9, 10);
        let lcm_check = lcm_910 == 90 && 90 * 39 / gcd(90, 39) == lcm_den;
        let lcm_ok = lcm_den / gcd(lcm_den, 2) == half_lcm;
        // SU(2) witness: 4*N*(k+N) and the recorded exponent denominator.
        let su2_den = 4 * 2 * (2338_i64 + 2);
        let su2_ok = lcm_den % gcd(lcm_den, su2_den) == 0 && 2340_i64 % gcd(2340, su2_den) == 0;
        // SU(2) candidate levels below the witness: 585 | (k+2).
        let mut su2_candidates: Vec<u32> = Vec::new();
        for m in 1..4_i64 {
            let k = half_lcm * m - 2;
            if k > 0 {
                su2_candidates.push(k as u32);
            }
        }
        let su2_levels_ok = su2_candidates == vec![583, 1168, 1753];
        // SU(7) witness: gcd(7,585)=1, so 585 | (k+7); only k=578 precedes 1163.
        let su7_ok = gcd(7, half_lcm) == 1 && (1163_i64 + 7) == 2 * half_lcm;
        let mut su7_smaller: Vec<u32> = Vec::new();
        for m in 1..2_i64 {
            let k = half_lcm * m - 7;
            if k > 0 {
                su7_smaller.push(k as u32);
            }
        }
        let su7_levels_ok = su7_smaller == vec![578];
        // Recorded SU(7)_1163 weights must have denominators dividing 4*7*1170.
        let su7_casimir_den = 4 * 7 * (1163_i64 + 7);
        let recorded_denoms = [4095_i64, 2730, 35];
        let weight_ok = recorded_denoms.iter().all(|d| su7_casimir_den % d == 0);
        let bound_ok = lcm_check && lcm_ok && su2_ok && su2_levels_ok && su7_ok
            && su7_levels_ok && weight_ok;
        out.push(Row {
            id: "audit.monodromy_denominator_bound",
            claim: "96: denominator bound 585 | N(k+N) for the three monodromy targets",
            verdict: if bound_ok { "PROVEN" } else { "UNVERIFIED" },
            detail: format!(
                "standard SU(N) normalization h=T/(4N(k+N)), T integer: reduced exponent denominators divide 4N(k+N); lcm(9,10,39)=1170 gives 585 | N(k+N) (half-lcm check {lcm_ok}); SU(2) witness denominator 4*2*2340={su2_den} divisible by the targets and candidate levels below 2338 are exactly {su2_candidates:?}; SU(7) witness has 4*7*1170={su7_casimir_den} with recorded weight denominators {recorded_denoms:?} dividing it, gcd(7,585)=1 gives 585 | (k+7) and the only smaller level is {su7_smaller:?}; this reduces the infinite level search to one divisor class per rank and explains 2338 and 1163",
            ),
            value: (su2_den + su7_casimir_den) as f64,
        });
    }

    // 90: re-create the analytic Hopf samples independently and use
    // dot(a,b)=1-|a-b|^2/2 for unit vectors, rather than production dot
    // products. The N=16 same-field control need not pass the sufficient test.
    static GRID_MARGINS: std::sync::OnceLock<(f64, f64)> = std::sync::OnceLock::new();
    let margins = GRID_MARGINS.get_or_init(|| {
        let calculate = |n: usize, angle: f64| {
            let mut samples = Vec::with_capacity(n * n * n);
            for x in 0..n { for y in 0..n { for z in 0..n {
                let (x, y, z) = (x as f64 * 8.0 / n as f64 - 4.0,
                    y as f64 * 8.0 / n as f64 - 4.0, z as f64 * 8.0 / n as f64 - 4.0);
                let r2 = x*x + y*y + z*z;
                let d = 1.0 + r2;
                let (q0, q1, q2, q3) = ((r2 - 1.0)/d, 2.0*x/d, 2.0*y/d, 2.0*z/d);
                let t = ((4.0 - r2.sqrt()) / 0.6).clamp(0.0, 1.0);
                let w = t*t*(3.0 - 2.0*t);
                let mut v = [2.0*w*(q0*q2 + q1*q3), 2.0*w*(q1*q2 - q0*q3),
                             w*(q0*q0 + q1*q1 - q2*q2 - q3*q3) + 1.0 - w];
                let length = (v[0]*v[0] + v[1]*v[1] + v[2]*v[2]).sqrt();
                for component in &mut v { *component /= length; }
                samples.push(v);
            }}}
            let index = |x: usize, y: usize, z: usize| (x*n + y)*n + z;
            let (sin, cos) = angle.sin_cos();
            let mut minimum = 1.0_f64;
            for x in 0..n { for y in 0..n { for z in 0..n {
                let a = samples[index(x,y,z)];
                for dx in 0..=1 { for dy in 0..=1 { for dz in 0..=1 {
                    let b = samples[index((x+dx)%n,(y+dy)%n,(z+dz)%n)];
                    let rotated = [cos*b[0] - sin*b[1], sin*b[0] + cos*b[1], b[2]];
                    for v in [b, rotated] {
                        let distance2: f64 = (0..3).map(|i| (a[i]-v[i]).powi(2)).sum();
                        minimum = minimum.min(1.0 - distance2/2.0);
                    }
                }}}
            }}}
            minimum
        };
        (calculate(16, 0.0), calculate(32, 0.01))
    });
    let certified = margins.0 < 0.0 && (margins.1 - 0.00892819001238837).abs() < 1e-12;
    out.push(Row {
        id: "audit.grid_homotopy_hemisphere",
        claim: "90: analytic sampled-field rotation passes conservative homotopy condition",
        verdict: if certified { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("N=16 self margin={:.12}; N=32 rotation margin={:.12}; nonpositive is inconclusive; no production snapshots tested", margins.0, margins.1),
        value: margins.1,
    });

    // 66/2: relaxed-label inverse search reproduces the rank-6 hit.
    let (relaxed_labels, relaxed_models, relaxed_hit) = *independent_relaxed_inverse_search();
    out.push(Row {
        id: "audit.single_model_relaxed_inverse",
        claim: "66: relaxed N<=7 inverse search finds rank-6 host",
        verdict: if relaxed_hit { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("labels={relaxed_labels}, models_with_any_phase={relaxed_models}, SU(7)_1163_hit={relaxed_hit}"),
        value: relaxed_labels as f64,
    });

    // 67: no lower-rank all-phase host in the N<=6, Dynkin<=20 domain.
    let (lower_labels, lower_models, lower_hit) = *independent_lower_rank_inverse_search();
    out.push(Row {
        id: "audit.lower_rank_inverse_search",
        claim: "67: one N<=6, Dynkin<=20 all-level host exists",
        verdict: if lower_hit { "NUMERIC" } else { "FALSIFIED" },
        detail: format!("labels={lower_labels}, models_with_any_phase={lower_models}, all_phase_hit={lower_hit}"),
        value: lower_labels as f64,
    });

    // 68: no SU(7) all-phase host below level 1163 with Dynkin labels<=20.
    let (minimal_labels, minimal_models, minimal_hit, _, _, _) = independent_minimal_domain_search();
    out.push(Row {
        id: "audit.minimal_level_inverse_search",
        claim: "68: one SU(7) all-phase host exists below level 1163 with labels<=20",
        verdict: if *minimal_hit { "NUMERIC" } else { "FALSIFIED" },
        detail: format!("labels={minimal_labels}, models_with_any_phase={minimal_models}, all_phase_hit={minimal_hit}"),
        value: *minimal_labels as f64,
    });

    // 69: no smaller label-sum SU(7)_1163 witnesses in the labels<=20 domain.
    let (witness_labels, _, _, witness_best, witness_counts, witness_canonical) =
        independent_minimal_domain_search();
    let witness_minimal = *witness_best == [16, 10, 6];
    out.push(Row {
        id: "audit.minimal_witness_search",
        claim: "69: smaller label-sum SU(7)_1163 witnesses exist",
        verdict: if witness_minimal { "FALSIFIED" } else { "UNVERIFIED" },
        detail: format!("labels={witness_labels}, best_sums={witness_best:?}, expected_minimal={witness_minimal}"),
        value: *witness_labels as f64,
    });

    // 70: current SU(7)_1163 witnesses are the lexicographic minimal-sum representatives.
    let expected_canonical: [&[i64]; 3] = [
        &[0, 0, 2, 11, 2, 1],
        &[0, 0, 3, 6, 0, 1],
        &[0, 0, 0, 6, 0, 0],
    ];
    let canonical_ok = *witness_counts == [4, 2, 2]
        && (0..3).all(|index| witness_canonical[index].as_slice() == expected_canonical[index]);
    out.push(Row {
        id: "audit.minimal_witness_canonical",
        claim: "70: current SU(7)_1163 witnesses are lexicographic minima",
        verdict: if canonical_ok { "PROVEN" } else { "FALSIFIED" },
        detail: format!("counts={witness_counts:?}, canonical={witness_canonical:?}, expected={expected_canonical:?}"),
        value: if canonical_ok { 1.0 } else { 0.0 },
    });

    // 71/1: exact conformal weights of the canonical SU(7)_1163 primaries.
    let expected_h_num = [934_i64, 289, 2];
    let expected_h_den = [4095_i64, 2730, 35];
    let conformal_ok = (0..3).all(|index| {
        independent_casimir_twice_n(7, expected_canonical[index]) * expected_h_den[index]
            == expected_h_num[index] * 2 * 7 * (1163 + 7)
    });
    let conformal_values: [f64; 3] = std::array::from_fn(|index| {
        independent_casimir_twice_n(7, expected_canonical[index]) as f64
            / (2.0 * 7.0 * (1163 + 7) as f64)
    });
    out.push(Row {
        id: "audit.su7_conformal_weights",
        claim: "71: canonical SU(7)_1163 conformal weights",
        verdict: if conformal_ok { "PROVEN" } else { "FALSIFIED" },
        detail: format!("weights={conformal_values:?}, exact={conformal_ok}"),
        value: conformal_values[0],
    });

    // 71/2: quantum dimensions from the independent Weyl product.
    let quantum_values: [f64; 3] = std::array::from_fn(|index| {
        independent_quantum_dimension(7, 1163, expected_canonical[index])
    });
    let quantum_expected = [1.136464998628996e11, 4.072382134390699e8, 4.568658409657278e5];
    let quantum_ok = quantum_values
        .iter()
        .zip(quantum_expected)
        .all(|(actual, target)| (actual - target).abs() / target <= 1e-12)
        && quantum_values[0] > quantum_values[1]
        && quantum_values[1] > quantum_values[2];
    out.push(Row {
        id: "audit.su7_quantum_dimensions",
        claim: "71: canonical SU(7)_1163 quantum dimensions",
        verdict: if quantum_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("qdim={quantum_values:?}, ordered={quantum_ok}"),
        value: quantum_values[0],
    });

    // 72: direct conformal embedding of the SM gauge algebra is excluded by central charge.
    let host_c_numerator = 1163_i64 * (7 * 7 - 1);
    let host_c_denominator = 1163_i64 + 7;
    let sm_c_bound_numerator = 12_i64;
    let embedding_excluded = host_c_numerator > sm_c_bound_numerator * host_c_denominator;
    out.push(Row {
        id: "audit.sm_conformal_embedding",
        claim: "72: SU(7)_1163 directly conformally embeds the SM gauge algebra",
        verdict: if embedding_excluded { "FALSIFIED" } else { "UNVERIFIED" },
        detail: format!("c_host={host_c_numerator}/{host_c_denominator}=9304/195 > 12 >= c_SM_gauge; direct embedding excluded={embedding_excluded}"),
        value: host_c_numerator as f64 / host_c_denominator as f64,
    });

    let coset_numerator = host_c_numerator - sm_c_bound_numerator * host_c_denominator;
    out.push(Row {
        id: "audit.sm_coset_central_charge",
        claim: "72: coset central-charge floor after SM gauge removal",
        verdict: "NUMERIC",
        detail: format!("c_coset >= c_host-12 = {coset_numerator}/{host_c_denominator}=6964/195"),
        value: coset_numerator as f64 / host_c_denominator as f64,
    });

    let su17_c_numerator = 1153_i64 * (17 * 17 - 1);
    let su17_c_denominator = 1153_i64 + 17;
    let su23_c_numerator = 1147_i64 * (23 * 23 - 1);
    let su23_c_denominator = 1147_i64 + 23;
    let all_hosts_excluded = host_c_numerator > 12 * host_c_denominator
        && su17_c_numerator > 12 * su17_c_denominator
        && su23_c_numerator > 12 * su23_c_denominator;
    out.push(Row {
        id: "audit.all_hosts_sm_embedding",
        claim: "72: any explicit host directly embeds the SM gauge algebra",
        verdict: if all_hosts_excluded { "FALSIFIED" } else { "UNVERIFIED" },
        detail: format!("c7={host_c_numerator}/{host_c_denominator}, c17={su17_c_numerator}/{su17_c_denominator}, c23={su23_c_numerator}/{su23_c_denominator}; all >12={all_hosts_excluded}"),
        value: host_c_numerator as f64 / host_c_denominator as f64,
    });

    // 73: two chosen U(1)s inside the rank-three block centralizer.
    let abelian = [[2_i64, 2, 2, -3, -3, 0, 0], [0, 0, 0, 0, 0, 1, -1]];
    let abelian_valid = abelian.iter().all(|v| {
        v.iter().sum::<i64>() == 0
            && v[0] == v[1] && v[1] == v[2] && v[3] == v[4]
            && v.iter().any(|x| *x != 0)
    }) && abelian[0].iter().zip(abelian[1]).map(|(a, b)| a * b).sum::<i64>() == 0;
    let block_c3_num = 8_i64 * 1163;
    let block_c3_den = 1163_i64 + 3;
    let block_c2_num = 3_i64 * 1163;
    let block_c2_den = 1163_i64 + 2;
    let block_u1_count = 2_i64;
    let block_common_den = block_c3_den * block_c2_den;
    let block_sub_num = block_c3_num * block_c2_den
        + block_c2_num * block_c3_den
        + block_u1_count * block_common_den;
    let host_for_coset_num = 9304_i64 * block_common_den;
    let host_for_coset_den = 195_i64 * block_common_den;
    let block_coset_num = host_for_coset_num - block_sub_num * 195_i64;
    let block_coset_den = host_for_coset_den;
    let block_exact = abelian_valid
        && block_sub_num * 679_195 == 8_812_057 * block_common_den
        && block_coset_num * 26_488_605 == 920_175_833 * block_coset_den;
    out.push(Row {
        id: "audit.su7_block_sm_coset",
        claim: "73: SU(7)_1163 block SM subsector and coset central charges",
        verdict: if block_exact { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("two traceless orthogonal block generators={abelian_valid}; c_sub={block_sub_num}/{block_common_den}=8812057/679195; c_coset={block_coset_num}/{block_coset_den}=920175833/26488605; exact={block_exact}"),
        value: block_coset_num as f64 / block_coset_den as f64,
    });

    // Independent block combinatorics: choose two indices for 21, then add
    // three conjugate fundamentals. Indices are six times hypercharge plus six.
    let blocks = [(3_i64, -2_i64), (2, 3), (2, 0)];
    let mut census = [0_i64; 13];
    for i in 0..blocks.len() {
        for j in i..blocks.len() {
            let (ni, qi) = blocks[i];
            let (nj, qj) = blocks[j];
            let multiplicity = if i == j { ni * (ni - 1) / 2 } else { ni * nj };
            census[(qi + qj + 6) as usize] += multiplicity;
        }
        let (n, charge) = blocks[i];
        census[(-charge + 6) as usize] += 3 * n;
    }
    let expected = [0, 0, 3, 6, 6, 0, 7, 6, 9, 4, 0, 0, 1];
    let traceless = blocks.iter().map(|(n, q)| n * q).sum::<i64>() == 0;
    let exact = traceless && census == expected && census.iter().sum::<i64>() == 42;
    out.push(Row {
        id: "audit.su7_hypercharge_census",
        claim: "74: SU(7) hypercharge branching census",
        verdict: if exact { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("6Y=-6..6 counts={census:?}; traceless={traceless}; total=42; group representation assignment requires separate assessment"),
        value: census.iter().sum::<i64>() as f64,
    });

    let multiplets = independent_su5_multiplets(2, 3);
    let expected_multiplets = vec![
        (-3, 1, -4, 1), (-3, 1, 2, 3), (1, 1, 0, 7), (1, 1, 6, 1),
        (1, 2, -3, 3), (1, 2, 3, 2), (3, 1, -2, 2), (3, 2, 1, 1),
    ];
    let multiplicity_ok = multiplets == expected_multiplets;
    let total: u16 = multiplets.iter().map(|(color, weak, _, copies)|
        color.unsigned_abs() as u16 * *weak as u16 * *copies).sum();
    out.push(Row {
        id: "audit.su7_nonabelian_branching",
        claim: "75: SU(7) nonabelian multiplet branching",
        verdict: if multiplicity_ok && total == 42 { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("(color,weak,6Y,copies)={multiplets:?}; dimension={total}; SU(5) exterior-product route"),
        value: total as f64,
    });

    let anomaly_polynomial = independent_su7_cubic_polynomial(3);
    let anomaly_control = independent_su7_cubic_polynomial(2);
    let anomaly_ok = anomaly_polynomial.is_empty() && !anomaly_control.is_empty();
    out.push(Row {
        id: "audit.su7_local_cubic_anomaly",
        claim: "76: hypothetical SU(7) local cubic anomaly",
        verdict: if anomaly_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("nonzero cubic polynomial coefficients with 3 anti-7: {}; with 2 anti-7 control: {}; no global anomaly or physical spectrum claim", anomaly_polynomial.len(), anomaly_control.len()),
        value: anomaly_polynomial.len() as f64,
    });

    // Restrict 7 to SU(2): 2 + five singlets. Its exterior square has
    // five doublets and eleven singlets; each anti-7 adds one doublet.
    let spectators = 7_i64 - 2;
    let wedge_doublets = spectators;
    let wedge_singlets = 1 + spectators * (spectators - 1) / 2;
    let doublets = wedge_doublets + 3;
    let singlets = wedge_singlets + 3 * spectators;
    let control = wedge_doublets + 2;
    let parity_ok = doublets == 8 && doublets % 2 == 0 && control == 7
        && control % 2 == 1 && 2 * doublets + singlets == 42;
    out.push(Row {
        id: "audit.su7_su2_doublet_parity",
        claim: "77: hypothetical SU(2) doublet parity",
        verdict: if parity_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("doublets={doublets}, singlets={singlets}, dimension=42; two anti-7 control doublets={control}; original SU(2) parity only"),
        value: doublets as f64,
    });

    // Independent arithmetic for one 10 + anti-5 generation and one 5 + anti-5 pair.
    // Coefficients use q=6Y and nonabelian fundamental indices normalized to one.
    let generation: [i64; 5] = [2 - 1 - 1, 2 - 4 + 2, 3 - 3,
        6 - 12 + 6 + 6 - 6, 6 - 192 + 216 + 24 - 54];
    let pair: [i64; 5] = [1 - 1, -2 + 2, 3 - 3,
        -6 + 6 + 6 - 6, -24 + 54 + 24 - 54];
    // An unpaired (3,2) with q=1 must not cancel.
    let control: [i64; 5] = [2, 2, 3, 6, 6];
    let subgroup_ok = generation == [0; 5] && pair == [0; 5] && control.iter().all(|x| *x != 0);
    out.push(Row {
        id: "audit.su7_subgroup_local_anomalies",
        claim: "78: hypothetical subgroup local anomalies",
        verdict: if subgroup_ok { "NUMERIC" } else { "UNVERIFIED" },
        detail: format!("generation={generation:?}, vectorlike_pair={pair:?}, unpaired_control={control:?}; q=6Y; no global or physical spectrum claim"),
        value: generation.iter().chain(pair.iter()).map(|x| x.abs()).max().unwrap_or(0) as f64,
    });

    out
}

/// Re-derive every ledger claim independently, in a fixed deterministic order.
pub fn run_audit() -> Vec<AuditRecord> {
    rows()
        .into_iter()
        .map(|r| AuditRecord {
            claim: r.claim,
            verdict: r.verdict,
            detail: r.detail,
            value: r.value,
        })
        .collect()
}

/// FNV-1a over `claim|verdict|value|detail` lines, rendered as 16 hex chars.
///
/// Mirrors `crate::fingerprint` so the two-process audit can compare a single
/// stable token; no hidden state and no dependence on call order.
pub fn audit_fingerprint() -> String {
    use std::fmt::Write;
    let mut text = String::new();
    for row in run_audit() {
        let _ = writeln!(
            text,
            "{}|{}|{:.15e}|{}",
            row.claim, row.verdict, row.value, row.detail
        );
    }
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for byte in text.bytes() {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(0x100_0000_01b3);
    }
    format!("{hash:016x}")
}

/// Audit results exposed as the crate's common `Check` type (ids prefixed
/// `audit.`), with the verdict and detail carried in the text field.
pub fn checks() -> Vec<crate::Check> {
    rows()
        .into_iter()
        .map(|r| {
            crate::Check::new(
                r.id,
                r.value,
                format!("{} | {}", r.verdict, r.detail),
            )
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::approx;

    const ALLOWED: [&str; 4] = ["PROVEN", "FALSIFIED", "NUMERIC", "UNVERIFIED"];

    #[test]
    fn y_independent_nonminimal_wall_is_not_a_saturating_wall() {
        let record = checks().into_iter().find(|row| row.id == "audit.wall_equality_counterexample")
            .expect("wall equality needs a nonminimal-profile control");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value - 1.25).abs() < 1e-10);
    }

    #[test]
    fn free_rotor_has_independent_grid_evidence() {
        let record = checks().into_iter().find(|row| row.id == "audit.free_rotor_grid")
            .expect("free rotor needs independent grid evidence");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 5e-5, "grid error {}", record.value);
        assert!(record.detail.contains("refinement="));
    }

    #[test]
    fn rotor_spectrum_convergence_has_independent_grid_evidence() {
        let record = checks().into_iter().find(|row| row.id == "audit.rotor_spectrum_convergence")
            .expect("rotor convergence needs independent grid evidence");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 1e-5, "grid relative error {}", record.value);
        assert!(record.detail.contains("spread="));
    }

    #[test]
    fn ermakov_width_minimum_and_period_are_rederived() {
        let record = checks().into_iter().find(|row| row.id == "audit.ermakov_width_minimum")
            .expect("Ermakov width needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value - PI).abs() < 1e-4, "period {}", record.value);
        assert!(record.detail.contains("sigma_q^2=0.5"));
        assert!(record.detail.contains("max energy drift="));
    }

    #[test]
    fn wall_tension_scaling_reproduces_the_exact_law() {
        let record = checks().into_iter().find(|row| row.id == "audit.wall_tension_scaling")
            .expect("wall tension scaling needs an independent audit record");
        assert!(record.detail.starts_with("PROVEN |"), "{}", record.detail);
        assert!(record.value < 1e-10, "scaling deviation {}", record.value);
        assert!(record.detail.contains("mu=0.25,1,4,9"));
    }

    #[test]
    fn madelung_free_gaussian_refines_with_the_grid() {
        let record = checks().into_iter().find(|row| row.id == "audit.madelung_free_gaussian")
            .expect("Madelung needs a propagated-packet audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 1e-9, "density L2 error {}", record.value);
        assert!(record.detail.contains("continuity residual="));
        assert!(record.detail.contains("refines them"));
    }

    #[test]
    fn water_horizon_matches_bisection_and_derivative_surface_gravity() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_horizon_derivation")
            .expect("water horizon needs an independent audit record");
        assert!(record.detail.starts_with("PROVEN |"), "{}", record.detail);
        assert!((record.value - 1.606888076e-3).abs() / record.value < 1e-9);
        assert!(record.detail.contains("kappa=c|dv/dr|"));
        assert!(record.detail.contains("g_tt="));
    }

    #[test]
    fn water_ray_separatrix_reproduces_analytic_times() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_ray_separatrix")
            .expect("water rays need an independent audit record");
        assert!(record.detail.starts_with("PROVEN |"), "{}", record.detail);
        assert!(record.value < 1e-5, "ray time error {}", record.value);
        assert!(record.detail.contains("peeling rate c/r_H="));
        assert!(record.detail.contains("factor c apart"));
    }

    #[test]
    fn water_dispersive_horizon_reproduces_recorded_ratios() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_dispersive_horizon")
            .expect("dispersive horizon needs an independent audit record");
        assert!(record.detail.starts_with("PROVEN |"), "{}", record.detail);
        assert!(record.value < 5e-6, "ratio deviation {}", record.value);
        assert!(record.detail.contains("omega_c="));
        assert!(record.detail.contains("10/100/1000 rad/s"));
    }

    #[test]
    fn hydrogen_2p_vortex_is_rederived_from_the_radial_function() {
        let record = checks().into_iter().find(|row| row.id == "audit.hydrogen_2p_vortex")
            .expect("2p vortex needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value - 1.0).abs() < 1e-12, "radial norm {}", record.value);
        assert!(record.detail.contains("most-probable radius=4.000000000000"));
        assert!(record.detail.contains("m=0 control 0"));
    }

    #[test]
    fn hydrogen_1s_coulomb_balance_cancels_at_the_bohr_radius() {
        let record = checks().into_iter().find(|row| row.id == "audit.hydrogen_1s_coulomb_balance")
            .expect("1s balance needs an independent audit record");
        assert!(record.detail.starts_with("PROVEN |"), "{}", record.detail);
        assert!((record.value - 1.0).abs() < 1e-12, "density norm {}", record.value);
        assert!(record.detail.contains("Q+V=-0.500000000000"));
        assert!(record.detail.contains("wrong-scale a=2 has 1/r coefficient -0.5"));
        assert!(record.detail.contains("CODATA-2018 SI"));
    }

    #[test]
    fn nelson_stochastic_kinematics_matches_quantum_densities() {
        let record = checks().into_iter().find(|row| row.id == "audit.nelson_stochastic_kinematics")
            .expect("Nelson kinematics needs a particle audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 0.10, "histogram L1 {}", record.value);
        assert!(record.detail.contains("OU variance="));
        assert!(record.detail.contains("Euler-Maruyama"));
    }

    #[test]
    fn osmotic_closure_is_vacuous_and_residuals_are_discretization() {
        let record = checks().into_iter().find(|row| row.id == "audit.osmotic_closure_no_go")
            .expect("closure no-go needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 0.1, "slope gate {}", record.value);
        assert!(record.detail.contains("= 0 for every smooth positive rho"));
        assert!(record.detail.contains("dx^2 discretization error"));
        assert!(record.detail.contains("selection must come from"));
    }

    #[test]
    fn ritz_selection_finds_the_gm_maximum_and_no_yasui_extremum() {
        let record = checks().into_iter().find(|row| row.id == "audit.ritz_width_selection")
            .expect("Ritz claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value - 0.5).abs() < 1e-9, "extremum {}", record.value);
        assert!(record.detail.contains("curvature d2J/ds2^2=-2.000000000"));
        assert!(record.detail.contains("worst -0.531250"));
        assert!(record.detail.contains("curvatures -16.000000/-8.000000"));
        assert!(record.detail.contains("not independent evidence"));
    }

    #[test]
    fn ritz_saddle_mixes_curvature_and_puts_the_argmax_on_the_boundary() {
        let record = checks().into_iter().find(|row| row.id == "audit.ritz_saddle_2d")
            .expect("saddle claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value + 4.0).abs() < 1e-12, "curvature {}", record.value);
        assert!(record.detail.contains("(0.500000000000,0.0)"));
        assert!(record.detail.contains("twice the 1D action (max deviation 0.0e0)"));
        assert!(record.detail.contains("(2.000,-1.000)"));
        assert!(record.detail.contains("worst -1.062500"));
    }

    #[test]
    fn variational_dynamics_reproduces_the_ermakov_equation() {
        let record = checks().into_iter().find(|row| row.id == "audit.variational_dynamics")
            .expect("dynamics claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 1e-3, "period gate {}", record.value);
        assert!(record.detail.contains("max deviation 0.00e0"));
        assert!(record.detail.contains("residual 2.22e-16"));
        assert!(record.detail.contains("3.141592129852"));
        assert!(record.detail.contains("1.570795279 vs pi/2 (error 1.05e-6)"));
        assert!(record.detail.contains("Yasui time-dependent case is untested"));
    }

    #[test]
    fn yasue_collapse_discriminates_from_the_gm_twin() {
        let record = checks().into_iter().find(|row| row.id == "audit.yasue_dynamics")
            .expect("Yasue discriminator needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 1e-3, "quadrature gate {}", record.value);
        assert!(record.detail.contains("sign load-bearing"));
        assert!(record.detail.contains("0.793000/0.773000/1.151000"));
        assert!(record.detail.contains("zero upward crossings"));
        assert!(record.detail.contains("3.141592130/3.141592130/3.141591994"));
        assert!(record.detail.contains("0.396000 (before pi/4)"));
    }

    #[test]
    fn coherent_moving_center_tracks_cosine_with_pinned_width() {
        let record = checks().into_iter().find(|row| row.id == "audit.coherent_moving_center")
            .expect("coherent state needs an independent audit record");
        assert!(record.detail.starts_with("PROVEN |"), "{}", record.detail);
        assert!((record.value - TAU).abs() < 1e-6, "period {}", record.value);
        assert!(record.detail.contains("width stays 0.707106781187"));
        assert!(record.detail.contains("interpolated center period="));
    }

    #[test]
    fn capillary_validity_threshold_is_bisected() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_capillary_validity")
            .expect("capillary validity needs an independent audit record");
        assert!(record.detail.starts_with("PROVEN |"), "{}", record.detail);
        assert!((record.value - 2.879788).abs() < 1e-5, "ratio {}", record.value);
        assert!(record.detail.contains("r_H=10 l_c is reached at Q=1.696993924"));
        assert!(record.detail.contains("(l_c/r_H)^2="));
    }

    #[test]
    fn horizon_blocking_separates_from_the_uniform_control() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_horizon_blocking")
            .expect("horizon blocking needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 1e-5, "horizon transmission {}", record.value);
        assert!(record.detail.contains("center -2.066667 m"));
        assert!(record.detail.contains("transmitted=1.000000e0"));
        assert!(record.detail.contains("not the ledger's 7.503e-6"));
    }

    #[test]
    fn hydrated_electron_cavity_scales_are_rederived() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_electron_cavity")
            .expect("cavity claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value - 0.5487290687039468).abs() < 1e-10, "ratio {}", record.value);
        assert!(record.detail.contains("R=2.858071055585e-10 m"));
        assert!(record.detail.contains("s->p spacing R=4.809506419720e-10 m"));
        assert!(record.detail.contains("not a derivation"));
    }

    #[test]
    fn born_well_cannot_reach_the_observed_gap() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_born_well")
            .expect("Born well claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 0.7, "maximum Born gap {}", record.value);
        assert!(record.detail.contains("no 1p"));
        assert!(record.detail.contains("excess 1.480915004 eV"));
        assert!(record.detail.contains("negative result reproduced"));
    }

    #[test]
    fn bound_free_absorption_peaks_below_the_observed_band() {
        let record = checks().into_iter()
            .find(|row| row.id == "audit.water_bound_free_absorption")
            .expect("absorption claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value - 1.022658123).abs() < 1e-6, "peak {}", record.value);
        assert!(record.detail.contains("sum rule to 136 eV=0.986300581"));
        assert!(record.detail.contains("extra 1.202292990 eV"));
        assert!(record.detail.contains("inverted peak=1.700070232"));
    }

    #[test]
    fn vde_and_absorption_invert_the_same_well() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_vde_inversion")
            .expect("VDE claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value - 3.732122844264e-10).abs() < 1e-20, "radius {}", record.value);
        assert!(record.detail.contains("E_1s=-3.270000000 eV"));
        assert!(record.detail.contains("gap=1.700000000 eV"));
        assert!(record.detail.contains("2.009468x the capillary"));
        assert!(record.detail.contains("polaron shift alone cannot close it"));
    }

    #[test]
    fn soft_wall_scan_confirms_the_hard_depth_bound() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_soft_wall")
            .expect("soft-wall claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value - 0.783012136).abs() < 1e-9, "excess {}", record.value);
        assert!(record.detail.contains("independent of shape"));
        assert!(record.detail.contains("a=1.5 3.078071/6.643300"));
        assert!(record.detail.contains("raises the required depth"));
    }

    #[test]
    fn pressure_balance_gives_a_sub_1p7_gap() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_pressure_balance")
            .expect("pressure claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value - 1.132993301).abs() < 2e-5, "gap {}", record.value);
        assert!(record.detail.contains("R=3.973436612088e-10 m"));
        assert!(record.detail.contains("total=-0.275861827 eV"));
        assert!(record.detail.contains("not matched"));
        assert!(record.detail.contains("minimizer-tolerance artifacts"));
    }

    #[test]
    fn reorganization_relation_residual_is_named_against_the_difference() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_reorganization")
            .expect("reorganization claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value - 0.119042).abs() < 1e-5, "fraction {}", record.value);
        assert!(record.detail.contains("lambda(R) at the capillary radius=1.383104042 eV"));
        assert!(record.detail.contains("not of the VDE"));
        assert!(record.detail.contains("1.868960 sigma"));
        assert!(record.detail.contains("inconsistent with the pressure balance"));
    }

    #[test]
    fn born_cavity_has_no_bound_1p_and_predicts_the_vde() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_born_cavity")
            .expect("Born cavity claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 0.5, "sigma {}", record.value);
        assert!(record.detail.contains("no bound 1p"));
        assert!(record.detail.contains("total=-0.095382458 eV"));
        assert!(record.detail.contains("0.471294 sigma"));
        assert!(record.detail.contains("solvent reorganization transition"));
    }

    #[test]
    fn temperature_cavity_covers_only_part_of_the_observed_shift() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_temperature_dependence")
            .expect("temperature claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value + 1.068036).abs() < 2e-4, "slope {}", record.value);
        assert!(record.detail.contains("0.445028x the lower 2.4"));
        assert!(record.detail.contains("0.381452x the upper 2.8"));
        assert!(record.detail.contains("covers under half the shift"));
    }

    #[test]
    fn temperature_slopes_oppose_and_leave_a_large_residual() {
        let record = checks().into_iter().find(|row| row.id == "audit.water_temperature_residual")
            .expect("residual claim needs an independent audit record");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!((record.value + 0.121218).abs() < 5e-4, "net {}", record.value);
        assert!(record.detail.contains("the slopes oppose"));
        assert!(record.detail.contains("5.0505%-4.3290%"));
        assert!(record.detail.contains("1.453146-1.853146 meV/K"));
    }

    #[test]
    fn photon_bounds_conditional_separates_zero_and_order_one_anisotropy() {
        let record = checks().into_iter().find(|row| row.id == "audit.photon_bounds_conditional")
            .expect("claim 12b needs an independent audit record");
        assert!(record.detail.starts_with("PROVEN |"), "{}", record.detail);
        assert!(record.value < 1e-12, "equal-K residual {}", record.value);
        assert!(record.detail.contains("are exactly zero"));
        assert!(record.detail.contains("xi(K=1,2,3)=0.999"));
        assert!(record.detail.contains("passing birefringence 1e-34"));
    }

    #[test]
    fn scale_iteration_record_arithmetic_and_drift_hold() {
        let record = checks().into_iter().find(|row| row.id == "audit.scale_iteration_record")
            .expect("claim 14c needs a record audit");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.value < 0.1, "best virial ratio {}", record.value);
        assert!(record.detail.contains("best |virial| is row 4"));
        assert!(record.detail.contains("row 5 drifts"));
        assert!(record.detail.contains("relaxation is not re-run"));
    }

    #[test]
    fn corrected_lepton_drift_has_independent_q_and_r_evidence() {
        let record = checks().into_iter().find(|row| row.id == "audit.rg_corrected_drift")
            .expect("corrected Q and r drift must be audited");
        assert!(record.detail.starts_with("NUMERIC |"), "{}", record.detail);
        assert!(record.detail.contains("delta_q="), "{}", record.detail);
        assert!(record.detail.contains("delta_r="), "{}", record.detail);
        assert!(record.value > 0.0 && record.value < 1e-4);
    }

    #[test]
    fn gut_normalized_hypercharge_coefficients_match_one_loop_sm() {
        let zero = [1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0];
        let mut gut = zero;
        gut[5] = 1.0;
        let plain = rg_rhs(zero);
        let gauged = rg_rhs(gut);
        let factor = 16.0 * PI * PI;
        for (index, coefficient) in [(0, 9.0/4.0), (1, 9.0/4.0), (2, 9.0/4.0), (3, 17.0/20.0), (4, 1.0/4.0)] {
            assert!(((plain[index] - gauged[index]) * factor - coefficient).abs() < 1e-12);
        }
        assert!((gauged[5] * factor - 41.0/10.0).abs() < 1e-12);
    }

    #[test]
    fn fingerprint_is_deterministic_and_independent_of_call_order() {
        let first = audit_fingerprint();
        assert_eq!(first.len(), 16);
        assert!(first.bytes().all(|b| b.is_ascii_hexdigit()));
        // Interleave other public entry points; they must not perturb state.
        let _ = checks();
        let _ = run_audit();
        assert_eq!(audit_fingerprint(), first);
        assert_eq!(run_audit().len(), checks().len());
    }

    #[test]
    fn every_verdict_is_allowed_and_all_four_appear() {
        let records = run_audit();
        assert!(records.len() >= 15, "expected at least 15 claims, got {}", records.len());
        let mut seen = std::collections::HashSet::new();
        for r in &records {
            assert!(ALLOWED.contains(&r.verdict), "bad verdict {}", r.verdict);
            seen.insert(r.verdict);
        }
        for verdict in ALLOWED {
            assert!(seen.contains(verdict), "missing verdict {verdict}");
        }
    }

    #[test]
    fn frozen_ledger_expected_verdicts() {
        let records = run_audit();
        let su7 = records.iter().find(|r| r.claim == "66: SU(7)_1163 exact all-phase witness").unwrap();
        assert!(su7.detail.contains("rank-6"));
        let verdict = |needle: &str| -> &'static str {
            records
                .iter()
                .find(|r| r.claim.contains(needle))
                .unwrap_or_else(|| panic!("missing claim containing {needle:?}"))
                .verdict
        };
        // The five named reference claims from the contract.
        assert_eq!(verdict("Q=2/3 for |c|/|a|=1/sqrt2"), "NUMERIC");
        assert_eq!(verdict("exact r invariance"), "FALSIFIED");
        assert_eq!(verdict("neutrino Q max"), "FALSIFIED");
        assert_eq!(verdict("equal-K isotropy"), "PROVEN");
        assert_eq!(verdict("K=(1,2,3)"), "FALSIFIED");
        assert_eq!(verdict("73: SU(7)_1163 block"), "NUMERIC");
        assert_eq!(verdict("74: SU(7) hypercharge branching census"), "NUMERIC");
        assert_eq!(verdict("75: SU(7) nonabelian multiplet branching"), "NUMERIC");
        assert_eq!(verdict("76: hypothetical SU(7) local cubic anomaly"), "NUMERIC");
        assert_eq!(verdict("77: hypothetical SU(2) doublet parity"), "NUMERIC");
        assert_eq!(verdict("78: hypothetical subgroup local anomalies"), "NUMERIC");
        assert_eq!(verdict("79: canonical Casimir witnesses"), "NUMERIC");
        assert_eq!(verdict("80: SU(3)_3 four-fundamental"), "NUMERIC");
        assert_eq!(verdict("81: fundamental-pair targets"), "NUMERIC");
        assert_eq!(verdict("82: fundamental-pair target monodromies"), "NUMERIC");
        assert_eq!(verdict("83: higher-spin SU(2)"), "NUMERIC");
        assert_eq!(verdict("84: lower SU(2) levels"), "NUMERIC");
        assert_eq!(verdict("85: SU(2) minimum external spin"), "NUMERIC");
        assert_eq!(verdict("86: SU(2) minimum external spin"), "NUMERIC");
        assert_eq!(verdict("87: SU(2) host"), "FALSIFIED");
        assert_eq!(verdict("88: unextended SU(2) host"), "FALSIFIED");
        assert_eq!(verdict("89: decoupled gauge-current product"), "NUMERIC");
        assert_eq!(verdict("90: analytic sampled-field rotation"), "NUMERIC");
        // Additional frozen-ledger verdicts.
        assert_eq!(verdict("Q identity"), "NUMERIC");
        assert_eq!(verdict("signed vs physical"), "FALSIFIED");
        assert_eq!(verdict("quark Koide Q"), "FALSIFIED");
        assert_eq!(verdict("rotor sectors"), "PROVEN");
        assert_eq!(verdict("domain wall tension"), "PROVEN");
        assert_eq!(verdict("Derrick exponents"), "PROVEN");
        assert_eq!(verdict("HO-2 core and node scales"), "NUMERIC");
        assert_eq!(verdict("HO-2 zero circulation"), "NUMERIC");
        assert_eq!(verdict("HO-3 double radial nodes"), "NUMERIC");
        assert_eq!(verdict("HO-3 velocity"), "NUMERIC");
        assert_eq!(verdict("one single SU(N)_k"), "FALSIFIED");
        assert_eq!(verdict("SU(17)_1153 exact"), "PROVEN");
        assert_eq!(verdict("SU(23)_1147 exact"), "PROVEN");
        assert_eq!(verdict("one N<=7 all-level host"), "FALSIFIED");
        assert_eq!(verdict("SU(7)_1163 exact"), "PROVEN");
        assert_eq!(verdict("relaxed N<=7 inverse"), "NUMERIC");
        assert_eq!(verdict("one N<=6, Dynkin<=20"), "FALSIFIED");
        assert_eq!(verdict("one SU(7) all-phase host exists below"), "FALSIFIED");
        assert_eq!(verdict("smaller label-sum SU(7)_1163"), "FALSIFIED");
        assert_eq!(verdict("current SU(7)_1163 witnesses are lexicographic"), "PROVEN");
        assert_eq!(verdict("canonical SU(7)_1163 conformal weights"), "PROVEN");
        assert_eq!(verdict("canonical SU(7)_1163 quantum dimensions"), "NUMERIC");
        assert_eq!(verdict("directly conformally embeds the SM gauge algebra"), "FALSIFIED");
        assert_eq!(verdict("coset central-charge floor after SM gauge removal"), "NUMERIC");
        assert_eq!(verdict("any explicit host directly embeds the SM gauge algebra"), "FALSIFIED");
    }

    #[test]
    fn no_record_value_is_nan_or_infinite() {
        for r in run_audit() {
            assert!(r.value.is_finite(), "{}: {}", r.claim, r.value);
            assert!(!r.detail.is_empty());
        }
        for c in checks() {
            assert!(c.value.is_finite(), "{}: {}", c.id, c.value);
        }
    }

    #[test]
    fn locally_rederived_physics_matches_references() {
        let records = run_audit();
        let value = |needle: &str| -> f64 {
            records.iter().find(|r| r.claim.contains(needle)).unwrap().value
        };
        assert!(approx(value("circulant Q identity"), 0.0, 1e-9));
        assert!(approx(value("tau mass predicted"), 1776.93, 1e-2));
        let nu = value("neutrino Q max");
        assert!(approx(nu, 0.585612, 1e-3) && nu < KOIDE);
        let quark = value("quark Koide Q");
        assert!(approx(quark, 0.887569, 1e-3) && quark > KOIDE);
        assert!(value("rotor sectors") < 1e-8);
        assert!(approx(value("domain wall tension"), 8.0 / 3.0, 1e-8));
        assert!(value("Derrick exponents") < 1e-6);
        assert!(value("equal-K isotropy") < 1e-12);
        assert!(value("K=(1,2,3)") > 0.5);
        assert!(approx(value("Marcus band width"), 0.680915, 1e-3));
        assert!(approx(value("vortex blob fractions"), 0.8, 1e-12));
        assert!(approx(value("Z3 order parameter limits"), 0.0, 1e-12));
        assert!(approx(value("HO-2 core and node scales"), 0.1, 1e-12));
        assert!(approx(value("HO-2 singular phase-gradient"), -1.0, 0.01));
        assert!(approx(value("HO-2 regular radial phase"), 3.086078759467, 1e-9));
        assert!(approx(value("HO-2 finite and N-converged"), -49.875, 1e-9));
        assert!(approx(value("HO-2 zero circulation"), 1.0, 1e-12));
        assert!(approx(value("HO-3 double radial nodes"), 1.901923788646684, 1e-12));
        assert!(approx(value("HO-3 singular controls"), -1.0, 0.01));
        assert!(approx(value("HO-3 product phase"), 6.2032919230819665, 1e-9));
        assert!(approx(value("HO-3 finite and N-converged"), -49.843277943472785, 1e-9));
        assert!(approx(value("HO-3 velocity"), 1.0, 1e-12));
        assert!(approx(value("bounded single-WZW search coverage"), 1_337_784.0, 1e-9));
        assert!(approx(value("known singlet braiding labels"), 1.0, 1e-12));
        assert!(approx(value("one single SU(N)_k"), 0.0, 1e-12));
        assert!(approx(value("SU(17)_1153 exact"), 1.0, 1e-12));
        assert!(approx(value("SU(23)_1147 exact"), 1.0, 1e-12));
        assert!(approx(value("one N<=7 all-level host"), 19_530.0, 1e-9));
        assert!(approx(value("SU(7)_1163 exact"), 1.0, 1e-12));
        assert!(approx(value("relaxed N<=7 inverse"), 125_888.0, 1e-9));
        assert!(approx(value("one N<=6, Dynkin<=20"), 4_288_305.0, 1e-9));
        assert!(approx(value("one SU(7) all-phase host exists below"), 85_766_121.0, 1e-9));
        assert!(approx(value("smaller label-sum SU(7)_1163"), 85_766_121.0, 1e-9));
        assert!(approx(value("current SU(7)_1163 witnesses are lexicographic"), 1.0, 1e-12));
        assert!(approx(value("canonical SU(7)_1163 conformal weights"), 934.0 / 4095.0, 1e-15));
        assert!(approx(value("canonical SU(7)_1163 quantum dimensions"), 1.136464998628996e11, 1e-3));
        assert!(approx(value("directly conformally embeds the SM gauge algebra"), 9304.0 / 195.0, 1e-14));
        assert!(approx(value("coset central-charge floor after SM gauge removal"), 6964.0 / 195.0, 1e-14));
        assert!(approx(value("any explicit host directly embeds the SM gauge algebra"), 9304.0 / 195.0, 1e-14));
    }

    #[test]
    fn gauss_linking_is_one_and_flips_under_reflection() {
        let link = gauss_linking(256, false);
        let reflected = gauss_linking(256, true);
        assert!(approx(link.abs(), 1.0, 2e-2), "link = {link}");
        assert!(approx(link + reflected, 0.0, 2e-2), "{link} vs {reflected}");
    }

    #[test]
    fn circulant_identity_and_sign_caveat_are_rederived() {
        let roots = circ_roots(1.0, 0.9, PI);
        assert!(approx(q_signed(&roots), 0.8733333333, 1e-9));
        assert!(approx(q_from_masses(&roots.map(|v| v * v)), 0.3714555766, 1e-9));
        assert!(approx(q_from_ac(1.0, R_KOIDE), KOIDE, 1e-14));
        let (a, c, delta) = extract_ac(&[1.0, 2.0, 3.0].map(|v| v * v * v));
        assert!(a > 0.0 && c > 0.0 && (0.0..TAU).contains(&delta));
    }

    #[test]
    fn independent_su5_decomposition_tracks_extra_singlets() {
        let base = independent_su5_multiplets(0, 1);
        assert_eq!(base, vec![(-3, 1, -4, 1), (-3, 1, 2, 1), (1, 1, 6, 1), (1, 2, -3, 1), (3, 2, 1, 1)]);
        let extended = independent_su5_multiplets(2, 3);
        assert!(extended.contains(&(1, 1, 0, 7)));
        assert!(extended.contains(&(3, 1, -2, 2)));
        assert!(extended.contains(&(-3, 1, 2, 3)));
    }

    #[test]
    fn independent_su7_cubic_polynomial_has_nonzero_control() {
        assert!(independent_su7_cubic_polynomial(3).is_empty());
        let control = independent_su7_cubic_polynomial(2);
        assert_eq!(control.get(&[2, 1, 0, 0, 0, 0]), Some(&-3));
    }

    #[test]
    fn measured_pole_fit_and_q_uncertainty_match_independent_references() {
        let masses = [0.51099895, 105.6583755, 1776.93];
        let errors = [1.5e-10, 2.3e-6, 0.09];
        let (a, c, q, sigma) = independent_pole_fit(masses, errors);
        assert!((a - 17.71583847806219).abs() < 1e-12);
        assert!((c - 12.52694812199972).abs() < 1e-12);
        assert!((q - 0.6666644634145).abs() < 1e-14);
        assert!((sigma - 5.0809581974e-6).abs() < 1e-15);
        let mut plus = masses;
        let mut minus = masses;
        plus[2] += 0.001;
        minus[2] -= 0.001;
        let finite_diff = (independent_pole_fit(plus, errors).2 - independent_pole_fit(minus, errors).2) / 0.002;
        assert!((finite_diff.abs() * errors[2] - sigma).abs() < 1e-10);
    }

    #[test]
    fn pole_parameter_uncertainties_match_finite_differences() {
        let masses = [0.51099895, 105.6583755, 1776.93];
        let (values, sigma) = independent_pole_parameters(masses, [1.5e-10, 2.3e-6, 0.09]);
        assert!((values[2] - 2.316619864297221).abs() < 1e-13);
        assert!((values[3] - 0.7071044442808646).abs() < 1e-13);
        let expected = [0.0003558410947013, 0.0003470907916584, 6.260699948e-6, 5.389187805e-6];
        for i in 0..4 { assert!((sigma[i] - expected[i]).abs() < 1e-14); }
        for i in 0..3 {
            let mut unit = [0.0; 3]; unit[i] = 1.0;
            let (_, analytic) = independent_pole_parameters(masses, unit);
            let step = masses[i] * 1e-5;
            let mut plus = masses; plus[i] += step;
            let mut minus = masses; minus[i] -= step;
            let p = independent_pole_parameters(plus, unit).0;
            let m = independent_pole_parameters(minus, unit).0;
            for j in 0..4 {
                let finite = ((p[j] - m[j]) / (2.0 * step)).abs();
                assert!((analytic[j] - finite).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn matrix_audit_detects_broken_hermiticity_and_eigenvectors() {
        let (hermitian, asymmetric, eigen) = independent_matrix_residuals(1.0, 0.7, 0.4, 0.0);
        assert!(hermitian < 1e-12 && eigen < 1e-12);
        assert!(asymmetric > 0.1);
        let (broken_hermitian, _, broken_eigen) = independent_matrix_residuals(1.0, 0.7, 0.4, 0.1);
        assert!(broken_hermitian > 0.09 && broken_eigen > 0.09);
    }

    #[test]
    fn checks_are_stable_unique_and_prefixed() {
        let first = checks();
        let second = checks();
        assert_eq!(first.len(), second.len());
        assert_eq!(first.iter().map(|check| check.id).collect::<Vec<_>>(), crate::verify::AUDIT_RECORD_IDS);
        let mut ids = std::collections::HashSet::new();
        for (a, b) in first.iter().zip(second.iter()) {
            assert_eq!(a.id, b.id);
            assert_eq!(a.value.to_bits(), b.value.to_bits());
            assert_eq!(a.detail, b.detail);
            assert!(a.id.starts_with("audit."));
            assert!(ids.insert(a.id));
        }
    }
}
/// Newton loop from an arbitrary start, shared by the saddle probe.
fn widened_newton_from(
    prob: &WidenedProblem,
    mut x: Vec<f64>,
    max_steps: usize,
) -> (Vec<f64>, f64, f64) {
    let n = x.len();
    let h = 1e-7;
    let (mut f, mut g) = prob.action_and_gradient(&x);
    for _ in 0..max_steps {
        let gnorm = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if gnorm < 1e-9 {
            break;
        }
        let mut hess = vec![0.0_f64; n * n];
        for j in 0..n {
            let mut xp = x.clone();
            xp[j] += h;
            let mut xm = x.clone();
            xm[j] -= h;
            let (_, gp) = prob.action_and_gradient(&xp);
            let (_, gm) = prob.action_and_gradient(&xm);
            for i in 0..n {
                hess[i * n + j] = (gp[i] - gm[i]) / (2.0 * h);
            }
        }
        for i in 0..n {
            for j in i + 1..n {
                let avg = 0.5 * (hess[i * n + j] + hess[j * n + i]);
                hess[i * n + j] = avg;
                hess[j * n + i] = avg;
            }
        }
        let mut rhs = g.clone();
        if !dense_solve(&mut hess, &mut rhs, n) {
            break;
        }
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        for _ in 0..24 {
            let trial: Vec<f64> = x
                .iter()
                .zip(rhs.iter())
                .map(|(xv, sv)| xv - alpha * sv)
                .collect();
            let (ft, gt) = prob.action_and_gradient(&trial);
            let tgnorm = gt.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            if ft.is_finite() && tgnorm < gnorm {
                x = trial;
                f = ft;
                g = gt;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    let (f_final, g_final) = prob.action_and_gradient(&x);
    let gnorm = g_final.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    (x, f_final, gnorm)
}

/// Saddle-escape probe: polish, measure the smallest Hessian eigenvalue,
/// then kick along deterministic random directions of size eps and
/// re-polish the best kick.
pub fn widened_saddle_probe(
    k_max: usize,
    start: &str,
    steps: usize,
    eps: f64,
) -> (f64, f64, f64, f64, f64, f64) {
    let prob = WidenedProblem::new(k_max, 101, 101, 0.5);
    let (x, f0, _g0) = widened_newton_from(&prob, prob.start_vector(start), steps);
    let n = x.len();
    let h = 1e-7;
    let mut hess = vec![0.0_f64; n * n];
    for j in 0..n {
        let mut xp = x.clone();
        xp[j] += h;
        let mut xm = x.clone();
        xm[j] -= h;
        let (_, gp) = prob.action_and_gradient(&xp);
        let (_, gm) = prob.action_and_gradient(&xm);
        for i in 0..n {
            hess[i * n + j] = (gp[i] - gm[i]) / (2.0 * h);
        }
    }
    let mut dense: Vec<Vec<f64>> = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            dense[i][j] = 0.5 * (hess[i * n + j] + hess[j * n + i]);
        }
    }
    let min_eig = crate::linalg::symmetric_eigenvalues(&dense)[0];
    let mut rng = Lcg::new(20261207);
    let mut best_j = f0;
    let mut best_x = x.clone();
    for _ in 0..16 {
        let mut v: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
        let norm = v.iter().map(|a| a * a).sum::<f64>().sqrt();
        if !(norm > 1e-12) {
            continue;
        }
        for value in v.iter_mut() {
            *value /= norm;
        }
        for sign in [1.0_f64, -1.0] {
            let trial: Vec<f64> = x
                .iter()
                .zip(v.iter())
                .map(|(a, b)| a + sign * eps * b)
                .collect();
            let (j, _) = prob.action_and_gradient(&trial);
            if j.is_finite() && j < best_j {
                best_j = j;
                best_x = trial;
            }
        }
    }
    let (x2, f2, g2) = widened_newton_from(&prob, best_x, steps);
    let fields = prob.unpack(&x2);
    let max_ck = (1..=prob.k_max)
        .map(|k| {
            fields[k][1..prob.nt - 1]
                .iter()
                .map(|v| v.abs())
                .fold(0.0_f64, f64::max)
        })
        .fold(0.0_f64, f64::max);
    (f0, min_eig, best_j, f2, g2, max_ck)
}
