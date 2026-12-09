//! D4: the acoustic metric - dispersion and a horizon.

use fluid_universe::analog_metric::{Field1, Medium};

fn speed(m: &Medium, right: bool) -> f64 {
    let mut f = m.packet(80.0, 6.0, 1.0, right);
    let x0 = m.centre(&f);
    m.run(&mut f, 20.0, 0.01);
    let mut d = m.centre(&f) - x0;
    if d > m.length / 2.0 {
        d -= m.length;
    } else if d < -m.length / 2.0 {
        d += m.length;
    }
    d / 20.0
}

fn main() {
    let (n, length, c_s) = (512usize, 200.0, 1.0);
    println!("# D4 acoustic metric N={n} L={length} c_s={c_s}");
    for &v in &[0.0f64, 0.3, 0.5] {
        let m = Medium::uniform(n, length, c_s, v);
        let right = speed(&m, true);
        let left = speed(&m, false);
        println!(
            "experiment=D4 version=1 flow={v} speed_right={right:.6} speed_left={left:.6} predicted_right={:.6} predicted_left={:.6}",
            v + c_s,
            v - c_s
        );
    }
    // A ramp whose flow crosses -c_s: the horizon sits where v = -c_s.
    let m = Medium::ramp(n, length, c_s, -0.5, -1.5, 10.0, 100.0);
    let horizon = (0..n).find(|&i| m.v[i] <= -c_s);
    println!(
        "experiment=D4 version=2 ramp=-0.5->-1.5 first_supersonic_site={:?} g_tt_there={:?}",
        horizon,
        horizon.map(|i| m.metric(i)[0])
    );
    println!(
        "chi2_kind=acoustic_metric dispersion_right_v0={:.6} horizon_found={}",
        speed(&Medium::uniform(n, length, c_s, 0.0), true),
        horizon.is_some()
    );
}