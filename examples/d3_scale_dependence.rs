//! Scale behaviour of the d=3 Q(n) relation.
//!
//! An earlier version of this example compared the M_Z down-type masses with a
//! 2 GeV set that used m_b(m_b) = 4.18 GeV as the bottom mass. That is a scale
//! mismatch, not a running effect. Running m_b down from m_b to 2 GeV (one
//! loop, nf = 4) gives m_b(2 GeV) ~ 4.85 GeV, and the relation holds at both
//! scales at the same ~0.3% level. At one loop the QCD mass anomalous dimension
//! is flavour-universal, so Q is an exact invariant of that running; only
//! Yukawa and threshold effects move it.

use fluid_universe::mass_convention::{down_masses_mz, q_from_masses, up_masses_mz};

fn main() {
    let pred = [2.0 / 3.0, 3.0 / 4.0, 8.0 / 9.0];
    let lep_pole = q_from_masses([0.00051099895, 0.1056583755, 1.776932]);
    let lep_mz = q_from_masses([0.00048307, 0.101766, 1.72856]);
    let down_mz = q_from_masses(down_masses_mz());
    // One-loop running of m_b from m_b to 2 GeV: gamma0/(2 beta0) = 0.48 with
    // alpha_s(m_b) = 0.22 and alpha_s(2 GeV) = 0.30.
    let m_b_2gev = 4.18 * (0.30_f64 / 0.22).powf(0.48);
    let down_2gev = q_from_masses([0.00467, 0.0934, m_b_2gev]);
    let down_mixed = q_from_masses([0.00467, 0.0934, 4.18]);
    let up_mz = q_from_masses(up_masses_mz());
    println!("lep  pole  Q={lep_pole:.9} rel_vs_rule={:+.3e}", lep_pole / pred[0] - 1.0);
    println!("lep  MZ    Q={lep_mz:.9} rel_vs_rule={:+.3e}", lep_mz / pred[0] - 1.0);
    println!("down MZ    Q={down_mz:.9} rel_vs_rule={:+.3e}", down_mz / pred[1] - 1.0);
    println!(
        "down 2GeV  Q={down_2gev:.9} rel_vs_rule={:+.3e} (m_b(2)={m_b_2gev:.3} GeV)",
        down_2gev / pred[1] - 1.0
    );
    println!(
        "down mixed Q={down_mixed:.9} rel_vs_rule={:+.3e} (m_b(m_b) used at 2 GeV)",
        down_mixed / pred[1] - 1.0
    );
    println!(
        "up   MZ    Q={up_mz:.9} rel_vs_rule={:+.3e} (top not active at 2 GeV)",
        up_mz / pred[2] - 1.0
    );
    println!("scale shift down 2GeV vs MZ = {:+.2e}", down_2gev / down_mz - 1.0);
    println!(
        "lepton MZ vs pole = {:+.2e} (scheme plus scale conversion)",
        lep_mz / lep_pole - 1.0
    );
}
