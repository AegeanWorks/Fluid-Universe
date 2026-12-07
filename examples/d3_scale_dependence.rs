//! Scale dependence of the joint d=3 Q(n) relation.
//! The relation predicts Q = 2/3, 3/4, 8/9 for lepton, down and up.
//! This example evaluates the quark Q values at M_Z (Huang-Zhou masses
//! used elsewhere in the repository) and at 2 GeV (PDG running masses).

use fluid_universe::mass_convention::{down_masses_mz, q_from_masses, up_masses_mz};

fn main() {
    let predicted_lep = 2.0 / 3.0;
    // Full-SM MS-bar lepton Q at M_Z, results/rg_run.json (Q_MZ).
    let lep_mz = 0.6678239941864693_f64;
    let predicted_down = 3.0 / 4.0;
    let predicted_up = 8.0 / 9.0;
    let down_mz = q_from_masses(down_masses_mz());
    let up_mz = q_from_masses(up_masses_mz());
    // PDG 2 GeV running masses in GeV.
    let down_2gev = q_from_masses([0.00467, 0.0934, 4.18]);
    let up_2gev = q_from_masses([0.00216, 1.27, 172.6]);
    println!("MZ   lep  Q={lep_mz:.9} rel_err={:.3e}", lep_mz / predicted_lep - 1.0);
    println!("MZ   down Q={down_mz:.9} rel_err={:.3e}", down_mz / predicted_down - 1.0);
    println!("MZ   up   Q={up_mz:.9} rel_err={:.3e}", up_mz / predicted_up - 1.0);
    println!("2GeV down Q={down_2gev:.9} rel_err={:.3e}", down_2gev / predicted_down - 1.0);
    println!("2GeV up   Q={up_2gev:.9} rel_err={:.3e}", up_2gev / predicted_up - 1.0);
}
