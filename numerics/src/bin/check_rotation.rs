//! USR に入って φ_k が π/2 から 0 へ回る間の r_k の減少を、解析の予想と比べる。
//!
//! 超ホライズン（q を無視、coth 2r ≈ 1）では dr/dφ = −cot 2φ となり、
//! e^{2r} sin 2φ が g(N) によらず保たれる。したがって φ = π/4 に達したときの r は
//!   r(π/4) = r_0 + ½ ln sin 2φ_0
//! となる（添字 0 は USR の始まり）。さらに USR の前の g ≈ 1 の区間では φ ≈ π/2 − q/(2g−1) なので
//!   r(π/4) ≈ r_0 + ½ ln(2 q_0/(2 g_0 − 1))
//! と予想できる。
//!
//! 使い方：cargo run --release --bin check_rotation -- out/starobinsky92.csv 3.0
use std::env;
use std::fs;

fn main() {
    let args: Vec<String> = env::args().collect();
    let path = &args[1];
    let n_start: f64 = args[2].parse().expect("USR の始まりの N − N_exit");
    let text = fs::read_to_string(path).expect("CSV が読めない");
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split(',').collect();
    let col = |name: &str| head.iter().position(|h| *h == name).unwrap();
    let (cn, cq, cg, cr, cp) = (col("n_after_exit"), col("q"), col("g"), col("r"), col("phi"));
    let rows: Vec<[f64; 5]> = lines
        .map(|l| {
            let v: Vec<f64> = l.split(',').map(|x| x.trim().parse().unwrap()).collect();
            [v[cn], v[cq], v[cg], v[cr], v[cp]]
        })
        .collect();

    // USR の始まりの直前の行（g がまだ 1 に近い）
    let i0 = rows.iter().rposition(|w| w[0] <= n_start - 0.3).unwrap();
    let [n0, q0, g0, r0, p0] = rows[i0];
    let s0 = (2.0 * p0).sin();
    let c0 = (2.0 * r0).exp() * s0;

    // その後に cos 2φ が負から正へ変わる最初の点（φ = π/4 を通る点）を線形補間で求める
    let mut cross = None;
    for i in i0..rows.len() - 1 {
        let (a, b) = ((2.0 * rows[i][4]).cos(), (2.0 * rows[i + 1][4]).cos());
        if a < 0.0 && b >= 0.0 {
            let t = -a / (b - a);
            let lerp = |j: usize| rows[i][j] + t * (rows[i + 1][j] - rows[i][j]);
            cross = Some((lerp(0), lerp(3), lerp(1)));
            break;
        }
    }
    let (nx, rx, qx) = cross.expect("φ = π/4 を通らなかった");

    println!("ファイル: {path}");
    println!("始まり: N−N_exit = {n0:.4}, q = {q0:.6e}, g = {g0:.6}, r = {r0:.6}, sin2φ = {s0:.6e}");
    println!("  e^(2r) sin2φ = {c0:.6}");
    println!("  φ の近似 π/2 − q/(2g−1) から sin2φ ≈ 2q/(2g−1) = {:.6e}", 2.0 * q0 / (2.0 * g0 - 1.0));
    println!("φ = π/4 を通る点: N−N_exit = {nx:.4}, q = {qx:.3e}, r = {rx:.6}");
    println!("  e^(2r) sin2φ = {:.6}", (2.0 * rx).exp());
    println!("予想 r_0 + ½ ln sin2φ_0           = {:.6}", r0 + 0.5 * s0.ln());
    println!("予想 r_0 + ½ ln(2q_0/(2g_0−1))    = {:.6}", r0 + 0.5 * (2.0 * q0 / (2.0 * g0 - 1.0)).ln());
    println!("数値 r(π/4)                       = {rx:.6}");

    // 近似のどれがずれを生むかを分ける：CSV の g(N)・q(N) を線形補間し、(r, φ) の式を RK4 で解き直す
    // keep_q：φ の式の −q を残すか、exact_coth：coth 2r をそのまま使うか（偽なら 1）
    let interp = |n: f64, j: usize| -> f64 {
        let i = rows.partition_point(|w| w[0] <= n).clamp(1, rows.len() - 1);
        let (a, b) = (rows[i - 1], rows[i]);
        a[j] + (n - a[0]) / (b[0] - a[0]) * (b[j] - a[j])
    };
    for (keep_q, exact_coth) in [(false, false), (false, true), (true, false), (true, true)] {
        let f = |n: f64, r: f64, p: f64| -> (f64, f64) {
            let g = interp(n, 2);
            let q = if keep_q { interp(n, 1) } else { 0.0 };
            let ct = if exact_coth { 1.0 / (2.0 * r).tanh() } else { 1.0 };
            (-g * (2.0 * p).cos(), -q + g * ct * (2.0 * p).sin())
        };
        let (mut n, mut r, mut p, h) = (n0, r0, p0, 1e-4);
        let mut out = f64::NAN;
        while n < rows.last().unwrap()[0] - h {
            let k1 = f(n, r, p);
            let k2 = f(n + h / 2.0, r + h / 2.0 * k1.0, p + h / 2.0 * k1.1);
            let k3 = f(n + h / 2.0, r + h / 2.0 * k2.0, p + h / 2.0 * k2.1);
            let k4 = f(n + h, r + h * k3.0, p + h * k3.1);
            let (rn, pn) = (r + h / 6.0 * (k1.0 + 2.0 * k2.0 + 2.0 * k3.0 + k4.0), p + h / 6.0 * (k1.1 + 2.0 * k2.1 + 2.0 * k3.1 + k4.1));
            if (2.0 * p).cos() < 0.0 && (2.0 * pn).cos() >= 0.0 {
                let t = -(2.0 * p).cos() / ((2.0 * pn).cos() - (2.0 * p).cos());
                out = r + t * (rn - r);
                break;
            }
            (n, r, p) = (n + h, rn, pn);
        }
        println!("解き直し −q を残す={keep_q:<5} coth そのまま={exact_coth:<5} → r(π/4) = {out:.6}");
    }
}
