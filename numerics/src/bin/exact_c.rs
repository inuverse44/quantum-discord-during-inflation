//! z'/z = −c/η（c = 1 が de Sitter、c = −2 が厳密な ultra-slow-roll、z ∝ η²）で、
//! スクイーズの方程式 (30)–(32) の数値解を厳密解と比べる。g < 0 の場合の検算用。
//!
//! どちらも z''/z = 2/η² なので、Mukhanov–Sasaki のモード関数は同じ Bunch–Davies の解
//!   v_k = e^{−ikη}(1 − i/(kη))/√(2k)
//! 違うのは正準運動量 p = v' − (z'/z) v だけ。x = kη とおくと
//!   u_k  = ½ e^{−ix} [2 − (2 − c) i/x + (c − 1)/x²]
//!   v_k* = ½ e^{−ix} [(1 − c)/x² − i c/x]
//! （|u|² − |v|² = 1 は c に依らない）。u = e^{−iθ} cosh r、v = −e^{iθ+2iφ} sinh r（論文の式 (24)–(25)）から
//!   sinh r = |v|、e^{2iφ} = −u v / (|u||v|)、e^{−iθ} = u/|u|
//! c = 1 では論文の厳密解 (33)–(35) に戻る。
//!
//! 使い方: exact_c <c>（既定 −2）。出力 out/exact_c<c>.csv と標準出力の要約

use squeeze_numerics::{integrate, Ode, Settings};
use std::fs::{self, File};
use std::io::{BufWriter, Write};

#[derive(Clone, Copy)]
struct C(f64, f64);
impl C {
    fn mul(self, o: C) -> C {
        C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn abs(self) -> f64 {
        self.0.hypot(self.1)
    }
    fn conj(self) -> C {
        C(self.0, -self.1)
    }
}

struct Model {
    k: f64,
    c: f64,
}

impl Model {
    /// 厳密な (sinh r, e^{2iφ}, e^{−iθ})
    fn exact(&self, eta: f64) -> (f64, C, C) {
        let (x, c) = (self.k * eta, self.c);
        let ph = C((-x).cos(), (-x).sin());
        let u = ph.mul(C(1.0 + (c - 1.0) / (2.0 * x * x), -(2.0 - c) / (2.0 * x)));
        let vs = ph.mul(C((1.0 - c) / (2.0 * x * x), -c / (2.0 * x)));
        let v = vs.conj();
        let uv = u.mul(v);
        let n = uv.abs();
        (v.abs(), C(-uv.0 / n, -uv.1 / n), C(u.0 / u.abs(), u.1 / u.abs()))
    }
}

impl Ode for Model {
    fn dim(&self) -> usize {
        3
    }
    fn f(&self, eta: f64, y: &[f64]) -> Vec<f64> {
        let hh = -self.c / eta; // z'/z
        let (s2, c2) = (2.0 * y[1]).sin_cos();
        vec![-hh * c2, -self.k + hh * s2 / (2.0 * y[0]).tanh(), self.k - hh * y[0].tanh() * s2]
    }
    fn valid(&self, y: &[f64]) -> bool {
        y[0] > 0.0
    }
}

fn main() -> std::io::Result<()> {
    let c: f64 = std::env::args().nth(1).map(|s| s.parse().unwrap()).unwrap_or(-2.0);
    let m = Model { k: 1.0, c };
    let (eta0, eta1) = (-1.0e2, -1.0e-8);
    let s = Settings { rtol: 1e-10, atol: 1e-12, h0: 1e-3 };
    // 初期値は厳密解から。φ は e^{2iφ} の偏角の半分、θ は e^{−iθ} の偏角の符号を変えたもの
    let (sh, e2p, emt) = m.exact(eta0);
    let y0 = vec![sh.asinh(), e2p.1.atan2(e2p.0) / 2.0, -emt.1.atan2(emt.0)];

    fs::create_dir_all("out")?;
    let mut w = BufWriter::new(File::create(format!("out/exact_c{c}.csv"))?);
    writeln!(w, "minus_k_eta,r,r_exact,err_2phi,err_theta")?;
    let (mut max_rel_r, mut max_e2p, mut max_et) = (0.0f64, 0.0f64, 0.0f64);
    let mut steps = 0usize;
    let (_, y, st) = integrate(&m, eta0, y0, eta1, &s, |t| 0.1 * t.abs(), |_, _| false, |t, y, _, _| {
        let (sh, e2p, emt) = m.exact(t);
        let r_ex = sh.asinh();
        // 角は円の上の差（弦の長さ）で比べる。2π の巻き数に左右されない
        let d2p = C((2.0 * y[1]).cos() - e2p.0, (2.0 * y[1]).sin() - e2p.1).abs();
        let dt = C((-y[2]).cos() - emt.0, (-y[2]).sin() - emt.1).abs();
        max_rel_r = max_rel_r.max(((y[0] - r_ex) / r_ex).abs());
        max_e2p = max_e2p.max(d2p);
        max_et = max_et.max(dt);
        steps += 1;
        writeln!(w, "{:.15e},{:.15e},{:.15e},{:.3e},{:.3e}", -t, y[0], r_ex, d2p, dt).unwrap();
    });
    w.flush()?;
    println!("c = {c}（z'/z = −c/η）、−kη: 1e2 → 1e−8、rtol 1e-10、採用 {} 歩・棄却 {}", st.accepted, st.rejected);
    println!("r の相対誤差の最大 {max_rel_r:.3e}、e^{{2iφ}} の差の最大 {max_e2p:.3e}、e^{{−iθ}} の差の最大 {max_et:.3e}");
    println!("終点 r = {:.10}（厳密 {:.10}）、記録した歩 {steps}", y[0], m.exact(eta1).0.asinh());
    Ok(())
}
