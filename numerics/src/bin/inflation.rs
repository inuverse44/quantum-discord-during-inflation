//! インフレーションのモデルを選んで、背景とスクイーズパラメータ (r, φ_k, θ) を一緒に数値的に解く。
//!
//! 単位は M_pl = 1。独立変数は e-fold 数 N（a = e^N）。下付きの N は N での微分。
//!
//! スクイーズの方程式（論文の式 (30)–(32)）を N で書くと、
//!   r_N   = −g cos 2φ_k
//!   φ_k,N = −q + g coth 2r · sin 2φ_k
//!   θ_N   =  q − g tanh r · sin 2φ_k
//! ここで g ≡ 1 + ε₂/2 − s/2、q ≡ c_s k/(aH)、ε₁ = ε_H = −d ln H/dN、ε₂ = d ln ε₁/dN、
//! s = d ln c_s/dN（c_s は音速。k-inflation でなければ 1）。
//! z = a√(2ε₁)/c_s なので d ln z/dN = 1 + ε₂/2 − s。ハミルトニアンの k² が c_s²k² になり、
//! 生成・消滅演算子を論文の式 (12)–(13) の k でなく c_s k で定義すると、時間で変わる尺度の変換から
//! (z'/z) に c_s'/(2c_s) が足される。合わせて g = 1 + ε₂/2 − s/2。係数は関数 ε₁(N) と c_s(N) で決まる。
//! この式は、Mukhanov–Sasaki 方程式を直接解く経路（check_ms）と比べて確かめる。
//!
//! モデルは 2 つの形で与えられる。
//!   - ポテンシャル V(φ)：背景 φ_NN = −(3 − ε₁)(φ_N + V_φ/V)、H² = V/(3 − ε₁)、ε₁ = φ_N²/2 を解く
//!   - ε₁(N) を直接：状態 (ln H, ln ε₁) を d ln H/dN = −ε₁、d ln ε₁/dN = ε₂(N) で進める
//!
//! 使い方: inflation <model> [rtol]
//!   model: m2phi2 | starobinsky（R²）| starobinsky92 | eps_usr | eps_usr_long | cs_const | cs_step
//! 出力: out/<model>.csv、out/summary_<model>.txt

use squeeze_numerics::{discord, eigen2, integrate, Ode, Settings};
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufWriter, Write};

const Q_START: f64 = 100.0; // スクイーズを解き始める q = k/(aH)

/// 背景のモデル。状態は 2 つ（ポテンシャルなら (φ, φ_N)、ε₁(N) なら (ln H, ln ε₁)）
trait Model {
    fn y0(&self) -> Vec<f64>;
    fn f(&self, n: f64, y: &[f64]) -> Vec<f64>;
    fn hubble(&self, n: f64, y: &[f64]) -> f64;
    fn eps1(&self, n: f64, y: &[f64]) -> f64;
    fn eps2(&self, n: f64, y: &[f64]) -> f64;
    /// ハッブル半径を出る N（k = aH となる所）と、解き終える N
    fn plan(&self, s: &Settings) -> (f64, f64);
    /// 図に印を付ける N（USR の始まりと終わりなど）。無ければ空
    fn marks(&self, _s: &Settings) -> Vec<f64> {
        vec![]
    }
    fn describe(&self) -> String;
    /// ポテンシャルのモデルだけ：[φ, φ_N, V − V0, スローロールの速さ −V_φ/V]
    fn field(&self, _y: &[f64]) -> Option<[f64; 4]> {
        None
    }
    /// 音速 c_s(N) と s = d ln c_s/dN（k-inflation でなければ 1 と 0）
    fn cs(&self, _n: f64) -> (f64, f64) {
        (1.0, 0.0)
    }
}

struct Bg<'a>(&'a dyn Model);

impl Ode for Bg<'_> {
    fn dim(&self) -> usize {
        2
    }
    fn f(&self, n: f64, y: &[f64]) -> Vec<f64> {
        self.0.f(n, y)
    }
}

/// 背景だけを解き、h(N, y) が負から正に変わる N を直線補間で返す
fn crossing(m: &dyn Model, s: &Settings, n_max: f64, h: impl Fn(f64, &[f64]) -> f64) -> f64 {
    let y0 = m.y0();
    let mut prev = (0.0, h(0.0, &y0));
    let mut found = f64::NAN;
    integrate(&Bg(m), 0.0, y0, n_max, s, |_| 0.01, |n, y| h(n, y) >= 0.0, |n, y, _, _| {
        let v = h(n, y);
        if v >= 0.0 && found.is_nan() {
            found = prev.0 + (0.0 - prev.1) * (n - prev.0) / (v - prev.1);
        }
        prev = (n, v);
    });
    assert!(!found.is_nan(), "背景の中で印の所が見つからない");
    found
}

fn bg_at(m: &dyn Model, s: &Settings, n: f64) -> Vec<f64> {
    integrate(&Bg(m), 0.0, m.y0(), n, s, |_| 0.1, |_, _| false, |_, _, _, _| {}).1
}

// ---------- ポテンシャルのモデル ----------

struct Potential {
    name: &'static str,
    v: Box<dyn Fn(f64) -> f64>,
    dv: Box<dyn Fn(f64) -> f64>,
    phi_init: f64,
    v0: f64, // 図で V − V0 を出すための定数（V の形は変えない）
    plan: Box<dyn Fn(&Potential, &Settings) -> (f64, f64)>,
    marks: Box<dyn Fn(&Potential, &Settings) -> Vec<f64>>,
    describe: String,
}

impl Potential {
    fn parts(&self, y: &[f64]) -> (f64, f64, f64) {
        let (phi, dphi) = (y[0], y[1]);
        let eps = dphi * dphi / 2.0;
        let v = (self.v)(phi);
        let ddphi = -(3.0 - eps) * (dphi + (self.dv)(phi) / v);
        (eps, (v / (3.0 - eps)).sqrt(), ddphi)
    }
}

impl Model for Potential {
    fn y0(&self) -> Vec<f64> {
        let phi = self.phi_init;
        vec![phi, -(self.dv)(phi) / (self.v)(phi)] // スローロールの近似 φ_N ≈ −V_φ/V で始める
    }
    fn f(&self, _n: f64, y: &[f64]) -> Vec<f64> {
        vec![y[1], self.parts(y).2]
    }
    fn hubble(&self, _n: f64, y: &[f64]) -> f64 {
        self.parts(y).1
    }
    fn eps1(&self, _n: f64, y: &[f64]) -> f64 {
        self.parts(y).0
    }
    fn field(&self, y: &[f64]) -> Option<[f64; 4]> {
        let phi = y[0];
        Some([phi, y[1], (self.v)(phi) - self.v0, -(self.dv)(phi) / (self.v)(phi)])
    }
    fn eps2(&self, _n: f64, y: &[f64]) -> f64 {
        2.0 * self.parts(y).2 / y[1]
    }
    fn plan(&self, s: &Settings) -> (f64, f64) {
        (self.plan)(self, s)
    }
    fn marks(&self, s: &Settings) -> Vec<f64> {
        (self.marks)(self, s)
    }
    fn describe(&self) -> String {
        format!("{}: {}", self.name, self.describe)
    }
}

/// m²φ²（m は q = k/(aH) に効かないので 1）。終わり（ε₁ = 1）の 50 e-fold 前にハッブル半径を出る k
fn m2phi2() -> Potential {
    Potential {
        name: "m2phi2",
        v: Box::new(|p| p * p / 2.0),
        dv: Box::new(|p| p),
        phi_init: 17.0,
        v0: 0.0,
        plan: Box::new(|m, s| {
            let n_end = crossing(m, s, 200.0, |n, y| m.eps1(n, y) - 1.0);
            (n_end - 50.0, n_end)
        }),
        marks: Box::new(|_, _| vec![]),
        describe: "V = m²φ²/2, φ0 = 17, k は ε₁ = 1 の 50 e-fold 前に出る".into(),
    }
}

/// Starobinsky の R² インフレーション（Einstein フレーム）：V = (1 − e^{−√(2/3)φ})²（全体の大きさは q に効かないので 1）。
/// 終わり（ε₁ = 1）の 50 e-fold 前にハッブル半径を出る k
fn starobinsky_r2() -> Potential {
    let a = (2.0f64 / 3.0).sqrt();
    Potential {
        name: "starobinsky",
        v: Box::new(move |p| (1.0 - (-a * p).exp()).powi(2)),
        dv: Box::new(move |p| 2.0 * a * (-a * p).exp() * (1.0 - (-a * p).exp())),
        phi_init: 6.0,
        v0: 0.0,
        plan: Box::new(|m, s| {
            let n_end = crossing(m, s, 300.0, |n, y| m.eps1(n, y) - 1.0);
            (n_end - 50.0, n_end)
        }),
        marks: Box::new(|_, _| vec![]),
        describe: "V ∝ (1 − e^{−√(2/3)φ})², φ0 = 6, k は ε₁ = 1 の 50 e-fold 前に出る".into(),
    }
}

/// ln(1 + e^x) を桁あふれなく
fn softplus(x: f64) -> f64 {
    x.max(0.0) + (-x.abs()).exp().ln_1p()
}

fn sigmoid(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

// R² の Starobinsky に、V が一定の区間 [φ1, φ1 + L] を挟んだモデル。
// ψ(φ) = φ − R(φ − φ1)、R(x) は x を [0, L] に幅 δ でなめらかに切り詰めたもの。V(φ) = V_R²(ψ(φ))。
// 区間の外では V_R² をずらしただけ、区間の中では ψ = φ1 で一定。場は大きい φ から転がり込み、区間で USR になる。
// 区間の幅 L は、入る時の速さ |φ_N| のほぼ 1/3（摩擦だけで止まりきる距離）より少し短く取る。
const SU_PHI1: f64 = 5.03;
const SU_L: f64 = 0.00962;
const SU_DELTA: f64 = 1e-4;

fn starobinsky_usr() -> Potential {
    let a = (2.0f64 / 3.0).sqrt();
    let clip = |x: f64| SU_DELTA * (softplus(x / SU_DELTA) - softplus((x - SU_L) / SU_DELTA));
    let dclip = |x: f64| sigmoid(x / SU_DELTA) - sigmoid((x - SU_L) / SU_DELTA);
    let psi = move |p: f64| p - clip(p - SU_PHI1);
    Potential {
        name: "starobinsky_usr",
        v: Box::new(move |p| (1.0 - (-a * psi(p)).exp()).powi(2)),
        dv: Box::new(move |p| {
            let e = (-a * psi(p)).exp();
            2.0 * a * e * (1.0 - e) * (1.0 - dclip(p - SU_PHI1))
        }),
        phi_init: 6.0,
        v0: 0.0,
        plan: Box::new(|m, s| {
            let n_end = crossing(m, s, 300.0, |n, y| m.eps1(n, y) - 1.0);
            (n_end - 50.0, n_end)
        }),
        marks: Box::new(|m, s| {
            // ε₂ が −3 を下に越える所と、上に越えて戻る所
            let n0 = crossing(m, s, 300.0, |n, y| -3.0 - m.eps2(n, y));
            let n1 = crossing(m, s, 300.0, |n, y| if n < n0 + 0.1 { -1.0 } else { m.eps2(n, y) + 3.0 });
            vec![n0, n1]
        }),
        describe: format!("V ∝ (1 − e^{{−√(2/3)ψ}})², ψ = φ − clip(φ − φ1), φ1 = {SU_PHI1}, L = {SU_L}, δ = {SU_DELTA}, φ0 = 6, k は ε₁ = 1 の 50 e-fold 前に出る"),
    }
}

/// log cosh x を桁あふれなく
fn log_cosh(x: f64) -> f64 {
    let a = x.abs();
    a + (-2.0 * a).exp().ln_1p() - std::f64::consts::LN_2
}

/// Starobinsky (1992) の折れ線ポテンシャル V = V0 + A(φ)·φ。φ = 0 で傾きが A+ から A− に変わる。
/// 折れ目は幅 Δ の tanh で滑らかにする：V_φ = A− + (A+ − A−)(1 + tanh(φ/Δ))/2
const SB_V0: f64 = 1.0;
const SB_AP: f64 = 1.414_213_562e-2; // ε₁ ≈ (A+/V0)²/2 = 1e-4
const SB_AM: f64 = 1.414_213_562e-5; // A−/A+ = 1e-3（USR は約 ln(A+/A−)/3 ≈ 2.3 e-fold）
const SB_DELTA: f64 = 1e-5;

fn starobinsky92() -> Potential {
    let v = |p: f64| {
        SB_V0 + SB_AM * p + (SB_AP - SB_AM) / 2.0 * (p + SB_DELTA * log_cosh(p / SB_DELTA))
    };
    let dv = |p: f64| SB_AM + (SB_AP - SB_AM) * (1.0 + (p / SB_DELTA).tanh()) / 2.0;
    Potential {
        name: "starobinsky92",
        v: Box::new(v),
        dv: Box::new(dv),
        phi_init: 0.2,
        v0: SB_V0,
        plan: Box::new(|m, s| {
            let n_kink = crossing(m, s, 100.0, |_, y| -y[0]);
            (n_kink - 3.0, n_kink + 12.0)
        }),
        marks: Box::new(|m, s| {
            // 折れ目と、ε₂ が −3 を上に越えて戻る所（USR の終わりの目安）
            let n_kink = crossing(m, s, 100.0, |_, y| -y[0]);
            let n_usr_end = crossing(m, s, n_kink + 30.0, |n, y| if n < n_kink + 0.1 { -1.0 } else { m.eps2(n, y) + 3.0 });
            vec![n_kink, n_usr_end]
        }),
        describe: format!("V0 = {SB_V0}, A+ = {SB_AP:e}, A− = {SB_AM:e}, Δ = {SB_DELTA:e}, φ_init = 0.2, k は折れ目の 3 e-fold 前に出る"),
    }
}

// ---------- ε₁(N) を直接与えるモデル ----------

/// ε₁ と c_s を N の関数で直接与える。
///   ε₂(N) = −6 w(N)：w は N1〜N2 の箱を幅 σ の tanh で滑らかにしたもの（usr が None なら ε₂ = 0）
///   c_s(N) = c1 + (c2 − c1)(1 + tanh((N − Nc)/σc))/2（c1 = c2 なら一定）
struct EpsUsr {
    name: &'static str,
    eps_sr: f64,
    usr: Option<(f64, f64, f64)>,
    cs: (f64, f64, f64, f64), // (c1, c2, Nc, σc)
    exit: f64,
    end: f64,
}

impl Model for EpsUsr {
    fn cs(&self, n: f64) -> (f64, f64) {
        let (c1, c2, nc, sc) = self.cs;
        let t = ((n - nc) / sc).tanh();
        let c = c1 + (c2 - c1) * (1.0 + t) / 2.0;
        (c, (c2 - c1) * (1.0 - t * t) / (2.0 * sc) / c)
    }
    fn y0(&self) -> Vec<f64> {
        vec![0.0, self.eps_sr.ln()] // (ln H, ln ε₁)
    }
    fn f(&self, n: f64, y: &[f64]) -> Vec<f64> {
        vec![-y[1].exp(), self.eps2(n, y)]
    }
    fn hubble(&self, _n: f64, y: &[f64]) -> f64 {
        y[0].exp()
    }
    fn eps1(&self, _n: f64, y: &[f64]) -> f64 {
        y[1].exp()
    }
    fn eps2(&self, n: f64, _y: &[f64]) -> f64 {
        match self.usr {
            Some((n1, n2, sg)) => -6.0 * (((n - n1) / sg).tanh() - ((n - n2) / sg).tanh()) / 2.0,
            None => 0.0,
        }
    }
    fn plan(&self, _s: &Settings) -> (f64, f64) {
        (self.exit, self.end)
    }
    fn marks(&self, _s: &Settings) -> Vec<f64> {
        let mut v = match self.usr {
            Some((n1, n2, _)) => vec![n1, n2],
            None => vec![],
        };
        if self.cs.0 != self.cs.1 {
            v.push(self.cs.2);
        }
        v
    }
    fn describe(&self) -> String {
        format!(
            "{}: ε₁ = {:e}、USR（N1, N2, σ）= {:?}、c_s（c1, c2, Nc, σc）= {:?}、c_s k = aH となる N = {}",
            self.name, self.eps_sr, self.usr, self.cs, self.exit
        )
    }
}

// ---------- 背景とスクイーズを一緒に ----------

struct Full<'a> {
    m: &'a dyn Model,
    k: f64,
}

impl Full<'_> {
    fn q_g(&self, n: f64, y: &[f64]) -> (f64, f64) {
        let (c, s) = self.m.cs(n);
        (c * self.k / (n.exp() * self.m.hubble(n, y)), 1.0 + self.m.eps2(n, y) / 2.0 - s / 2.0)
    }
}

impl Ode for Full<'_> {
    fn dim(&self) -> usize {
        5
    }
    fn f(&self, n: f64, y: &[f64]) -> Vec<f64> {
        let mut out = self.m.f(n, &y[..2]);
        let (q, g) = self.q_g(n, &y[..2]);
        let (r, ph) = (y[2], y[3]);
        let (s2, c2) = (2.0 * ph).sin_cos();
        out.extend([-g * c2, -q + g * s2 / (2.0 * r).tanh(), q - g * r.tanh() * s2]);
        out
    }
    fn valid(&self, y: &[f64]) -> bool {
        y[2] > 0.0
    }
}

/// 検算：スクイーズの方程式を使わず、Mukhanov–Sasaki 方程式を (v, p) の線形の式として直接解く。
/// x = √(2k) v_k、y = √(2/k) p_k、Q = k/(aH)、g_z = (z'/z)/(aH) = 1 + ε₂/2 − s として
///   dx/dN = Q y + g_z x、dy/dN = −c_s² Q x − g_z y
/// （ハミルトニアン H = p p* + (z'/z)(p* v + p v*) + c_s²k² v v*、論文の式 (11) の k² を c_s²k² に）。
/// 演算子を ω = c_s k で定義すると u = (√c_s x + i y/√c_s)/2、v* = (√c_s x − i y/√c_s)/2。
struct Ms<'a> {
    m: &'a dyn Model,
    k: f64,
}

impl Ode for Ms<'_> {
    fn dim(&self) -> usize {
        6
    }
    fn f(&self, n: f64, y: &[f64]) -> Vec<f64> {
        let mut out = self.m.f(n, &y[..2]);
        let (c, s) = self.m.cs(n);
        let qq = self.k / (n.exp() * self.m.hubble(n, &y[..2]));
        let gz = 1.0 + self.m.eps2(n, &y[..2]) / 2.0 - s;
        let (xr, xi, yr, yi) = (y[2], y[3], y[4], y[5]);
        out.extend([qq * yr + gz * xr, qq * yi + gz * xi, -c * c * qq * xr - gz * yr, -c * c * qq * xi - gz * yi]);
        out
    }
}

/// (r, φ, θ) → Ms の (x, y)
fn squeeze_to_ms(c: f64, r: f64, ph: f64, th: f64) -> [f64; 4] {
    let (ur, ui) = (th.cos() * r.cosh(), -th.sin() * r.cosh()); // u = e^{−iθ} cosh r
    let a = th + 2.0 * ph; // v = −e^{ia} sinh r、v* = −e^{−ia} sinh r
    let (vcr, vci) = (-a.cos() * r.sinh(), a.sin() * r.sinh());
    let sc = c.sqrt();
    // x = (u + v*)/√c、y = −i √c (u − v*)
    let (dr, di) = (ur - vcr, ui - vci);
    [(ur + vcr) / sc, (ui + vci) / sc, sc * di, -sc * dr]
}

/// Ms の (x, y) → (r, e^{2iφ})
fn ms_to_squeeze(c: f64, x: [f64; 4]) -> (f64, (f64, f64)) {
    let sc = c.sqrt();
    // i y = (−yi, yr)
    let (ur, ui) = ((sc * x[0] - x[3] / sc) / 2.0, (sc * x[1] + x[2] / sc) / 2.0);
    let (vcr, vci) = ((sc * x[0] + x[3] / sc) / 2.0, (sc * x[1] - x[2] / sc) / 2.0);
    let (vr, vi) = (vcr, -vci); // v = (v*)*
    let (pr, pi) = (ur * vr - ui * vi, ur * vi + ui * vr);
    let nrm = pr.hypot(pi);
    ((vcr.hypot(vci)).asinh(), (-pr / nrm, -pi / nrm))
}

/// ω = k で定義した演算子での r。ω = c_s k の (r, φ, θ) から場と運動量 (v, p) に戻し、ω = k で読み直す（近似なし）
fn r_in_k_basis(c: f64, y: &[f64]) -> f64 {
    ms_to_squeeze(1.0, squeeze_to_ms(c, y[2], y[3], y[4])).0
}

/// 0.25 e-fold ごとに両方の経路を止めて比べる。r の相対差の最大と、e^{2iφ} の差の最大を返す
fn check_ms(m: &dyn Model, k: f64, n0: f64, y0: &[f64], n1: f64, s: &Settings) -> (f64, f64) {
    let full = Full { m, k };
    let ms = Ms { m, k };
    let c0 = m.cs(n0).0;
    let z = squeeze_to_ms(c0, y0[2], y0[3], y0[4]);
    let (mut ya, mut yb) = (y0.to_vec(), vec![y0[0], y0[1], z[0], z[1], z[2], z[3]]);
    let (mut n, mut max_r, mut max_p) = (n0, 0.0f64, 0.0f64);
    while n < n1 - 1e-12 {
        let nn = (n + 0.25).min(n1);
        ya = integrate(&full, n, ya, nn, s, |_| 0.1, |_, _| false, |_, _, _, _| {}).1;
        yb = integrate(&ms, n, yb, nn, s, |_| 0.1, |_, _| false, |_, _, _, _| {}).1;
        n = nn;
        let (r, (er, ei)) = ms_to_squeeze(m.cs(n).0, [yb[2], yb[3], yb[4], yb[5]]);
        max_r = max_r.max(((ya[2] - r) / r).abs());
        max_p = max_p.max(((2.0 * ya[3]).cos() - er).hypot((2.0 * ya[3]).sin() - ei));
    }
    (max_r, max_p)
}

/// de Sitter の厳密解を q = k/(aH)（= −kη）で書いたもの
fn de_sitter(q: f64) -> [f64; 3] {
    let x = -1.0 / (2.0 * q);
    [-x.asinh(), PI / 4.0 - x.atan() / 2.0, -q + x.atan()]
}

fn main() -> std::io::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let name = args.get(1).map(String::as_str).unwrap_or("m2phi2");
    let rtol: f64 = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(1e-10);
    let s = Settings { rtol, atol: 1e-12, h0: 1e-4 };
    let model: Box<dyn Model> = match name {
        "m2phi2" => Box::new(m2phi2()),
        "starobinsky92" => Box::new(starobinsky92()),
        "starobinsky" => Box::new(starobinsky_r2()),
        "starobinsky_usr" => Box::new(starobinsky_usr()),
        "eps_usr" => Box::new(EpsUsr {
            name: "eps_usr", eps_sr: 1e-3, usr: Some((10.0, 12.5, 0.1)), cs: (1.0, 1.0, 0.0, 1.0), exit: 7.0, end: 24.5,
        }),
        // eps_usr と同じで、出てから 50 e-fold 後まで解く（記事の図で quadratic・Starobinsky と横軸をそろえる）
        "eps_usr_long" => Box::new(EpsUsr {
            name: "eps_usr_long", eps_sr: 1e-3, usr: Some((10.0, 12.5, 0.1)), cs: (1.0, 1.0, 0.0, 1.0), exit: 7.0, end: 57.0,
        }),
        // eps_usr と同じ USR で、k は USR に入って 1 e-fold 後に出る（Raveendran ら 2022 の図 1 の赤に当たる）
        "eps_usr_in" => Box::new(EpsUsr {
            name: "eps_usr_in", eps_sr: 1e-3, usr: Some((10.0, 12.5, 0.1)), cs: (1.0, 1.0, 0.0, 1.0), exit: 11.0, end: 24.5,
        }),
        // USR の 8 e-fold 前に出る k（同じ図 1 の青に当たる）。A.5 の「約半分を失う」を確かめる
        "eps_usr_early" => Box::new(EpsUsr {
            name: "eps_usr_early", eps_sr: 1e-3, usr: Some((15.0, 17.5, 0.1)), cs: (1.0, 1.0, 0.0, 1.0), exit: 7.0, end: 29.5,
        }),
        // c_s = 0.1 で一定、ε₁ = 1e−12 でほぼ de Sitter（厳密解 r = −arcsinh(1/(2 c_s k η)) と比べる）
        "cs_const" => Box::new(EpsUsr {
            name: "cs_const", eps_sr: 1e-12, usr: None, cs: (0.1, 0.1, 0.0, 1.0), exit: 7.0, end: 22.0,
        }),
        // ε₁ = 1e−3 のスローロールで、音のホライズンを出た 3 e-fold 後に c_s が 1 → 0.1（幅 0.1 の tanh）
        "cs_step" => Box::new(EpsUsr {
            name: "cs_step", eps_sr: 1e-3, usr: None, cs: (1.0, 0.1, 10.0, 0.1), exit: 7.0, end: 22.0,
        }),
        // cs_step と同じで、c_s = 1 のまま（比べる相手）
        "cs_none" => Box::new(EpsUsr {
            name: "cs_none", eps_sr: 1e-3, usr: None, cs: (1.0, 1.0, 0.0, 1.0), exit: 7.0, end: 22.0,
        }),
        other => panic!("知らないモデル: {other}（m2phi2 | starobinsky | starobinsky92 | eps_usr | eps_usr_long | cs_const | cs_step | cs_none）"),
    };
    let m = model.as_ref();

    // ハッブル半径を出る N で k = aH、そこから ln 100 e-fold 前（q ≈ 100）から解き始める
    let (n_exit, n_final) = m.plan(&s);
    let y_exit = bg_at(m, &s, n_exit);
    let k = n_exit.exp() * m.hubble(n_exit, &y_exit) / m.cs(n_exit).0; // 音のホライズンを出る：c_s k = aH
    let n_start = n_exit - Q_START.ln();
    assert!(n_start > 0.0, "解き始めが背景の始まりより前");
    let y_start = bg_at(m, &s, n_start);
    let full = Full { m, k };
    let (q0, _) = full.q_g(n_start, &y_start);
    let ds0 = de_sitter(q0);
    let y0 = vec![y_start[0], y_start[1], ds0[0], ds0[1], ds0[2]];
    let marks: Vec<f64> = m.marks(&s).into_iter().map(|n| n - n_exit).collect();

    fs::create_dir_all("out")?;
    fs::write(
        format!("out/{name}_marks.txt"),
        marks.iter().map(|v| format!("{v:.10}\n")).collect::<String>(),
    )?;
    let mut rows = vec![String::from(
        "n_after_exit,q,epsilon1,epsilon2,g,r,phi,theta,r_ds,phi_ds,theta_ds,discord,discord_ds,h,newton_iter,lambda1_re,lambda1_im,lambda2_re,lambda2_im,bg1_re,bg1_im,bg2_re,bg2_im,h_abs_lambda_max,field,dfield,potential_minus_v0,dfield_sr,cs,r_k,discord_k,r_k_minus_r,rho",
    )];
    let (mut max_h_lambda, mut max_abs_lambda) = (0.0f64, 0.0f64);
    let mut record = |n: f64, y: &[f64], h: f64, it: usize| {
        let (q, g) = full.q_g(n, &y[..2]);
        let ds = de_sitter(q);
        let fld = m.field(&y[..2]).unwrap_or([f64::NAN; 4]);
        let r_k = r_in_k_basis(m.cs(n).0, y);
        let j = full.jac(n, y);
        // 背景はスクイーズの変数に依らず、θ は右辺に現れないので、5×5 のヤコビアンはブロック下三角。
        // 固有値は、背景の 2×2・(r, φ_k) の 2×2 の固有値と 0 で全部になる
        let ((l1r, l1i), (l2r, l2i)) = eigen2(j[2][2], j[2][3], j[3][2], j[3][3]);
        let ((b1r, b1i), (b2r, b2i)) = eigen2(j[0][0], j[0][1], j[1][0], j[1][1]);
        let lam = [l1r.hypot(l1i), l2r.hypot(l2i), b1r.hypot(b1i), b2r.hypot(b2i)].into_iter().fold(0.0, f64::max);
        if h > 0.0 {
            max_abs_lambda = max_abs_lambda.max(lam);
            max_h_lambda = max_h_lambda.max(h * lam);
        }
        rows.push(format!(
            "{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.6e},{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e},{:.15e}",
            n - n_exit, q, m.eps1(n, y), m.eps2(n, y), g, y[2], y[3], y[4], ds[0], ds[1], ds[2], discord(y[2]), discord(ds[0]),
            h, it, l1r, l1i, l2r, l2i, b1r, b1i, b2r, b2i, h * lam, fld[0], fld[1], fld[2], fld[3], m.cs(n).0, r_k, discord(r_k), r_k - y[2], 0.5 * (1.0 / m.cs(n).0).ln()
        ));
    };
    let (ms_r, ms_p) = check_ms(m, k, n_start, &y0, n_final, &s);
    record(n_start, &y0, 0.0, 0);
    let (n_last, y_last, st) = integrate(&full, n_start, y0, n_final, &s, |_| 0.1, |_, _| false, &mut record);
    let mut w = BufWriter::new(File::create(format!("out/{name}.csv"))?);
    for row in &rows {
        writeln!(w, "{row}")?;
    }
    w.flush()?;

    let (q_last, _) = full.q_g(n_last, &y_last);
    let ds_last = de_sitter(q_last);
    let path = format!("out/summary_{name}.txt");
    let mut o = BufWriter::new(File::create(&path)?);
    writeln!(o, "{}", m.describe())?;
    writeln!(o, "rtol = {:e}, atol = {:e}", s.rtol, s.atol)?;
    writeln!(o, "ハッブル半径を出る N = {n_exit:.6}、解き始め N − N_exit = {:.4}（q = {q0:.4}）、解き終わり N − N_exit = {:.4}", n_start - n_exit, n_final - n_exit)?;
    writeln!(o, "印（N − N_exit）: {:?}", marks.iter().map(|v| format!("{v:.6}")).collect::<Vec<_>>())?;
    writeln!(o, "採用した歩 {}、誤差で棄却 {}、Newton が収束せず刻みを縮めた {}", st.accepted, st.rejected, st.newton_fail)?;
    writeln!(o, "終わりの r = {:.10}（同じ q の de Sitter では {:.10}）", y_last[2], ds_last[0])?;
    writeln!(o, "終わりの φ_k = {:.10}（π/2 = {:.10}）", y_last[3], PI / 2.0)?;
    writeln!(o, "終わりの δ = {:.10}（de Sitter では {:.10}）", discord(y_last[2]), discord(ds_last[0]))?;
    let rk = r_in_k_basis(m.cs(n_last).0, &y_last);
    writeln!(o, "ω = k の基底：終わりの r = {rk:.10}、δ = {:.10}（ω = c_s k との差 Δr = {:.10}、½ln(1/c_s) = {:.10}）", discord(rk), rk - y_last[2], 0.5 * (1.0 / m.cs(n_last).0).ln())?;
    writeln!(o, "終わりの ε₁ = {:.6e}", m.eps1(n_last, &y_last))?;
    writeln!(o, "ヤコビアンの固有値の絶対値の最大: {:.3e}、h·|λ| の最大: {:.3}", max_abs_lambda, max_h_lambda)?;
    writeln!(o, "検算（Mukhanov–Sasaki を直接、0.25 e-fold ごと）: r の相対差の最大 {ms_r:.3e}、e^{{2iφ}} の差の最大 {ms_p:.3e}")?;
    o.flush()?;
    print!("{}", fs::read_to_string(&path)?);
    Ok(())
}
