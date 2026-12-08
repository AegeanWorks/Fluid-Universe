//! Two-Higgs-doublet / SUSY completion: does tan(beta) or a partner matrix
//! constrain the Koide shape?
//!
//! 1. In a 2HDM the charged-lepton masses are y_i v cos(beta)/sqrt2, a common
//!    factor, so the Koide quotient Q must be independent of tan(beta). This is
//!    checked by scanning tan(beta).
//! 2. A "partner" matrix related to the charged-lepton matrix by a common factor
//!    (the natural joint constraint in a two-doublet completion) has exactly the
//!    same shape. The only partner available experimentally is the neutrino
//!    sector, whose Q is known from oscillation data; the prediction is compared
//!    with it.

fn q_of(m: [f64; 3]) -> f64 {
    let s: f64 = m.iter().sum();
    let r: f64 = m.iter().map(|v| v.sqrt()).sum();
    s / (r * r)
}

fn main() {
    let lep = [0.00051099895_f64, 0.1056583755, 1.776932];
    let q_ref = q_of(lep);
    println!("# Q(pole leptons) = {:.9}", q_ref);
    println!("# tan(beta) scan (masses scale by cos(beta), a common factor):");
    let mut worst = 0.0_f64;
    for tanb in [1.0_f64, 2.0, 5.0, 10.0, 30.0, 50.0] {
        let cosb = 1.0 / (1.0 + tanb * tanb).sqrt();
        let m = [lep[0] * cosb, lep[1] * cosb, lep[2] * cosb];
        let q = q_of(m);
        worst = worst.max((q - q_ref).abs());
        println!("#   tan(beta)={tanb:5.1}: Q = {q:.12}");
    }
    println!("# max deviation across tan(beta): {:.2e} (Q is tan(beta)-independent)", worst);

    // partner: same shape by construction
    println!("# partner matrix proportional to the charged-lepton matrix:");
    let q_partner = q_ref;
    // neutrino Q from oscillation data (normal ordering, m1 = 0)
    let dm21 = 7.42e-5_f64;
    let dm31 = 2.517e-3_f64;
    let q_nu = {
        let m2 = dm21.sqrt();
        let m3 = dm31.sqrt();
        q_of([0.0, m2, m3])
    };
    println!("#   predicted partner Q = {:.6}", q_partner);
    println!("#   observed neutrino Q (NH, m1=0) = {:.6}", q_nu);
    println!("#   difference = {:.4} (the partner prediction is excluded)", q_partner - q_nu);
    println!("# a 2HDM/SUSY completion therefore neither constrains tan(beta) nor supplies a viable partner");
}
