//! スクイーズパラメータ (r, φ, θ) の方程式を de Sitter 時空で数値的に解く。
//!
//! 方程式（Martin & Vennin, Phys. Rev. D 93, 023505 (2016) の式 (30)–(32)、' は共形時間 η の微分）
//!   r' = −H cos 2φ
//!   φ' = −k + H coth 2r · sin 2φ
//!   θ' =  k − H tanh r · sin 2φ
//! de Sitter 時空では H = z'/z = −1/η。
//!
//! 初期値は厳密解 (33)–(35) の η0 での値。r = 0（η → −∞ の真空）は coth 2r が発散するので、そこからは始めない。
//! 出力：out/desitter.csv（1 行 1 歩）と out/summary_desitter.txt。図は plot_desitter.py が CSV を読むだけで描く。

use squeeze_numerics::{discord, eigen2, integrate, Ode, Settings};
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufWriter, Write};

/// 刻み幅の上限は |η| の 1 割（H = −1/η が 1 歩の中で大きく変わらないように）。
/// 0.5 や 0.9 にすると歩は減るが、誤差で棄却が増え、r の相対誤差が 1 桁大きくなった（6.6e−9）。
const CAP: f64 = 0.1;

struct DeSitter {
    k: f64,
}

impl DeSitter {
    /// 厳密解 (33)–(35)
    fn exact(&self, eta: f64) -> [f64; 3] {
        let x = 1.0 / (2.0 * self.k * eta);
        [-x.asinh(), PI / 4.0 - x.atan() / 2.0, self.k * eta + x.atan()]
    }
}

impl Ode for DeSitter {
    fn dim(&self) -> usize {
        3
    }
    fn f(&self, eta: f64, y: &[f64]) -> Vec<f64> {
        let (r, phi) = (y[0], y[1]);
        let hh = -1.0 / eta;
        let (s2, c2) = (2.0 * phi).sin_cos();
        vec![-hh * c2, -self.k + hh * s2 / (2.0 * r).tanh(), self.k - hh * r.tanh() * s2]
    }
    /// 解析的なヤコビアン（θ は右辺に現れないので 3 列目は 0）
    fn jac(&self, eta: f64, y: &[f64]) -> Vec<Vec<f64>> {
        let (r, phi) = (y[0], y[1]);
        let hh = -1.0 / eta;
        let (s2, c2) = (2.0 * phi).sin_cos();
        let sh2 = (2.0 * r).sinh();
        let sech_r = 1.0 / r.cosh();
        vec![
            vec![0.0, 2.0 * hh * s2, 0.0],
            vec![-2.0 * hh * s2 / (sh2 * sh2), 2.0 * hh * c2 / (2.0 * r).tanh(), 0.0],
            vec![-hh * s2 * sech_r * sech_r, -2.0 * hh * r.tanh() * c2, 0.0],
        ]
    }
    fn valid(&self, y: &[f64]) -> bool {
        y[0] > 0.0
    }
}

fn main() -> std::io::Result<()> {
    let p = DeSitter { k: 1.0 };
    // −kη を 1e2 から 1e−20 まで（論文によると CMB のモードはインフレーションの終わりに r ~ 50）
    let (eta0, eta1) = (-1.0e2 / p.k, -1.0e-20 / p.k);
    let s = Settings { rtol: 1e-10, atol: 1e-12, h0: 1e-3 };

    fs::create_dir_all("out")?;
    let mut w = BufWriter::new(File::create("out/desitter.csv")?);
    writeln!(
        w,
        "minus_k_eta,r,phi,theta,r_exact,phi_exact,theta_exact,discord,discord_exact,h,newton_iter,lambda1_re,lambda1_im,lambda2_re,lambda2_im"
    )?;
    let mut max_err = [0.0f64; 3];
    let (mut max_rel_r, mut max_abs_lambda, mut max_h_lambda) = (0.0f64, 0.0f64, 0.0f64);
    let mut rows = Vec::new();
    let mut record = |t: f64, y: &[f64], h: f64, it: usize| {
        let e = p.exact(t);
        let j = p.jac(t, y);
        let ((l1r, l1i), (l2r, l2i)) = eigen2(j[0][0], j[0][1], j[1][0], j[1][1]);
        if h > 0.0 {
            for n in 0..3 {
                max_err[n] = max_err[n].max((y[n] - e[n]).abs());
            }
            max_rel_r = max_rel_r.max(((y[0] - e[0]) / e[0]).abs());
            let lam = l1r.hypot(l1i).max(l2r.hypot(l2i));
            max_abs_lambda = max_abs_lambda.max(lam);
            max_h_lambda = max_h_lambda.max(h * lam);
        }
        rows.push(format!(
            "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.6e},{},{:.6e},{:.6e},{:.6e},{:.6e}",
            -p.k * t, y[0], y[1], y[2], e[0], e[1], e[2], discord(y[0]), discord(e[0]), h, it, l1r, l1i, l2r, l2i
        ));
    };
    let y0 = p.exact(eta0).to_vec();
    record(eta0, &y0, 0.0, 0);
    let (t, y, st) = integrate(&p, eta0, y0, eta1, &s, |t| CAP * t.abs(), |_, _| false, &mut record);
    for row in &rows {
        writeln!(w, "{row}")?;
    }
    w.flush()?;

    let mut o = BufWriter::new(File::create("out/summary_desitter.txt")?);
    writeln!(o, "k = {}, η: {:e} → {:e}", p.k, eta0, eta1)?;
    writeln!(o, "rtol = {:e}, atol = {:e}", s.rtol, s.atol)?;
    writeln!(o, "採用した歩 {}、誤差で棄却 {}、Newton が収束せず刻みを縮めた {}", st.accepted, st.rejected, st.newton_fail)?;
    writeln!(o, "厳密解との差の最大（絶対値）: r {:.3e}, φ {:.3e}, θ {:.3e}", max_err[0], max_err[1], max_err[2])?;
    writeln!(o, "r の相対誤差の最大: {:.3e}", max_rel_r)?;
    writeln!(o, "終点: r = {:.6}, 厳密 r = {:.6}, δ = {:.6}", y[0], p.exact(t)[0], discord(y[0]))?;
    writeln!(o, "(r, φ) のヤコビアンの固有値の絶対値の最大: {:.3e}", max_abs_lambda)?;
    writeln!(o, "h·|λ| の最大: {:.3}", max_h_lambda)?;
    o.flush()?;
    print!("{}", fs::read_to_string("out/summary_desitter.txt")?);
    Ok(())
}
