"""out/<model>.csv（Rust の inflation が書いたもの）を読んで、見せ方の違う図を描く。ここでは計算をしない。

使い方: uv run -q --with matplotlib python -I plot_figures.py
出力（fig/、dpi 200）
  rpt_<model>.png       モデルごとに r, φ_k, θ_k を横に並べる
  discord_models.png    ディスコードをモデルごとに横に並べる
  compare_models.png    r とディスコードを、全モデル 1 枚ずつに重ねる

色（図の決まり、CUD 推奨配色セット ver.4、白地の比）：m²φ²＝青 #005AFF（5.38）、
Starobinsky＝赤 #FF4B00（3.36）、ε_H(N)＝紫 #990099（7.46）。モデルの色はどの図でも同じ。
同じ k/(aH) の de Sitter＝黒の点線、USR の始まりと終わり＝灰の破線 #84919E（3.22）。
重ねる図では色に加えて線の種類も変える（色覚の型に依らず見分けられるように）。
"""
from math import pi
from pathlib import Path
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = Path(__file__).parent
plt.rcParams["mathtext.fontset"] = "cm"
plt.rcParams["font.size"] = 13
BLACK, GRAY, GRID = "#000000", "#84919E", "#C8C8CB"
DS = dict(color=BLACK, lw=1.6, ls=(0, (2, 2)))
XLABEL = r"$N - N_{\rm exit}$"

MODELS = [  # (名前, 見出し, 色, 重ねる図の線の種類)
    ("m2phi2", r"$m^2\phi^2$", "#005AFF", "-"),
    ("starobinsky92", r"Starobinsky (1992)", "#FF4B00", (0, (8, 3))),
    ("eps_usr", r"prescribed $\epsilon_H(N)$", "#990099", (0, (8, 3, 2, 3))),
]


def load(name):
    rows = list(csv.DictReader(open(here / "out" / f"{name}.csv")))
    data = {k: [float(r[k]) for r in rows] for k in rows[0]}
    marks_file = here / "out" / f"{name}_marks.txt"
    marks = [float(v) for v in marks_file.read_text().split()] if marks_file.exists() else []
    return data, marks


def phi_ticks(ax, values):
    lo, hi = min(values), max(values)
    names = {-2: r"$-\pi/2$", -1: r"$-\pi/4$", 0: r"$0$", 1: r"$\pi/4$", 2: r"$\pi/2$"}
    ticks = [t for t in range(-2, 3) if lo - 0.3 <= t * pi / 4 <= hi + 0.3]
    ax.set_yticks([t * pi / 4 for t in ticks], [names[t] for t in ticks])


def finish(ax, marks):
    for m in marks:
        ax.axvline(m, color=GRAY, lw=1.2, ls=(0, (6, 3)), zorder=0)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_xlabel(XLABEL)


def save(fig, file):
    (here / "fig").mkdir(exist_ok=True)
    fig.savefig(here / "fig" / file, dpi=200, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"fig/{file}")


loaded = {name: load(name) for name, *_ in MODELS}

# 1. モデルごとに r, φ_k, θ_k を横に並べる
for name, title, color, _ in MODELS:
    d, marks = loaded[name]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    for ax, (key, label, yscale) in zip(
        axes, [("r", r"$r_k$", "log"), ("phi", r"$\varphi_k$", "linear"), ("theta", r"$\theta_k$", "linear")]
    ):
        ax.plot(d["n_after_exit"], d[key], color=color, lw=3.0, label=f"{title} (numerical)")
        ax.plot(d["n_after_exit"], d[key + "_ds"], **DS, label=r"de Sitter at the same $k/(aH)$")
        ax.set_yscale(yscale)
        ax.set_title(label)
        if key == "phi":
            phi_ticks(ax, d[key] + d[key + "_ds"])
        finish(ax, marks)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.06))
    fig.tight_layout()
    save(fig, f"rpt_{name}.png")

# 2. ディスコードをモデルごとに横に並べる（縦軸はそろえる）
fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), sharey=True)
for ax, (name, title, color, _) in zip(axes, MODELS):
    d, marks = loaded[name]
    ax.plot(d["n_after_exit"], d["discord"], color=color, lw=3.0, label="numerical")
    ax.plot(d["n_after_exit"], d["discord_ds"], **DS, label=r"de Sitter at the same $k/(aH)$")
    ax.set_yscale("log")
    ax.set_title(title)
    finish(ax, marks)
axes[0].set_ylabel(r"quantum discord $\delta$")
# 凡例は図の上に 1 つ（枠の中に置くと、どこに置いても曲線か USR の印と重なった）
fig.legend(
    [plt.Line2D([], [], color=c, lw=3.0) for _, _, c, _ in MODELS] + [plt.Line2D([], [], **DS)],
    [t + " (numerical)" for _, t, _, _ in MODELS] + [r"de Sitter at the same $k/(aH)$"],
    loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 1.1),
)
fig.tight_layout()
save(fig, "discord_models.png")

# 3. r とディスコードを、全モデル重ねて 1 枚ずつ
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
for ax, (key, label) in zip(axes, [("r", r"$r_k$"), ("discord", r"quantum discord $\delta$")]):
    for name, title, color, ls in MODELS:
        d, _ = loaded[name]
        ax.plot(d["n_after_exit"], d[key], color=color, lw=2.6, ls=ls, label=title)
    d, _ = loaded["m2phi2"]  # de Sitter は q だけで決まるので、いちばん長い m²φ² の分を描く
    ax.plot(d["n_after_exit"], d[key + "_ds"], **DS, label="de Sitter")
    ax.set_yscale("log")
    ax.set_ylabel(label)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_xlabel(XLABEL)
    # USR の 2 モデルが解いた範囲に絞る（m²φ² は 50 e-fold まであるが、そこまで描くと USR の所が潰れる）
    ax.set_xlim(-5, max(max(loaded[n][0]["n_after_exit"]) for n in ("starobinsky92", "eps_usr")) + 0.5)
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 1.07))
fig.tight_layout()
save(fig, "compare_models.png")

# 4. ε_H と、方程式に入る g = (z'/z)/(aH) = 1 + ε₂/2 を、全モデル重ねて（横軸は 3 と同じ範囲・同じ幅で、上下に並べて読めるように）
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
for ax, (key, label, yscale) in zip(
    axes,
    [("epsilon1", r"$\epsilon_H$", "log"), ("g", r"$\dfrac{z'/z}{aH} = 1 + \dfrac{\epsilon_2}{2}$", "linear")],
):
    for name, title, color, ls in MODELS:
        d, _ = loaded[name]
        ax.plot(d["n_after_exit"], d[key], color=color, lw=2.6, ls=ls, label=title)
    if key == "g":
        ax.axhline(1.0, **DS, label="de Sitter")
    ax.set_yscale(yscale)
    ax.set_ylabel(label)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_xlabel(XLABEL)
    ax.set_xlim(-5, max(max(loaded[n][0]["n_after_exit"]) for n in ("starobinsky92", "eps_usr")) + 0.5)
handles, labels = axes[1].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 1.07))
fig.tight_layout()
save(fig, "epsilon_models.png")

# 5. ポテンシャルのモデルだけ：V(φ)（通った所）と、場の速さ |φ_N| とスローロールの速さ |V_φ/V|
for name, title, color, _ in MODELS:
    d, marks = loaded[name]
    if d["field"][0] != d["field"][0]:  # NaN：ε_H(N) を直接与えたモデルにはポテンシャルが無い
        continue
    x = d["n_after_exit"]
    # 印（USR の始まりと終わり）での φ は、印にいちばん近い歩の値を引く
    marks_phi = [d["field"][min(range(len(x)), key=lambda i: abs(x[i] - m))] for m in marks]
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.0))
    ax = axes[0]
    for p in marks_phi:
        ax.axvline(p, color=GRAY, lw=1.2, ls=(0, (6, 3)), zorder=0)
    ax.plot(d["field"], d["potential_minus_v0"], color=color, lw=3.0)
    ax.set_xlabel(r"$\phi\ [M_{\rm pl}]$")
    ax.set_ylabel(r"$V - V_0$" if name == "starobinsky92" else r"$V$")
    ax.grid(True, color=GRID, lw=0.6)
    ax = axes[1]
    ax.plot(x, [abs(v) for v in d["dfield"]], color=color, lw=3.0, label=title + r": $|\phi_N|$ (numerical)")
    ax.plot(x, [abs(v) for v in d["dfield_sr"]], **DS, label=r"slow-roll $|V_\phi/V|$")
    ax.set_yscale("log")
    ax.set_ylabel(r"$|d\phi/dN|$")
    finish(ax, marks)
    handles, labels = axes[1].get_legend_handles_labels()
    fig.tight_layout()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.99))
    save(fig, f"potential_{name}.png")

# 6. 音速 c_s：一定のときは厳密解（k を c_s k に替えた de Sitter の解）と、段差のときは c_s = 1 のままの解と比べる
CS_COLOR = "#990099"
d, _ = load("cs_const")
fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
for ax, (key, label, yscale) in zip(
    axes, [("r", r"$r_k$", "log"), ("phi", r"$\varphi_k$", "linear"), ("theta", r"$\theta_k$", "linear")]
):
    ax.plot(d["n_after_exit"], d[key], color=CS_COLOR, lw=3.0, label=r"$c_s = 0.1$ (numerical)")
    ax.plot(d["n_after_exit"], d[key + "_ds"], **DS, label=r"exact: de Sitter with $k \to c_s k$")
    ax.set_yscale(yscale)
    ax.set_title(label)
    if key == "phi":
        phi_ticks(ax, d[key] + d[key + "_ds"])
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_xlabel(r"$N - N_{\rm exit}$  ($c_s k = aH$ at $N_{\rm exit}$)")
handles, labels = axes[0].get_legend_handles_labels()
fig.tight_layout()
fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.99))
save(fig, "rpt_cs_const.png")

d, marks = load("cs_step")
ref, _ = load("cs_none")
fig, axes = plt.subplots(2, 2, figsize=(12, 8.4), sharex=True)
panels = [
    ("cs", r"$c_s$", "log", False),
    ("g", r"$g = 1 + \dfrac{\epsilon_2}{2} - \dfrac{s}{2}$", "linear", False),
    ("r", r"$r_k$", "log", True),
    ("discord", r"quantum discord $\delta$", "log", True),
]
for ax, (key, label, yscale, with_ref) in zip(axes.flat, panels):
    ax.plot(d["n_after_exit"], d[key], color=CS_COLOR, lw=3.0, label=r"$c_s$: $1 \to 0.1$ (numerical)")
    if with_ref:
        ax.plot(ref["n_after_exit"], ref[key], **DS, label=r"$c_s = 1$ (numerical)")
    ax.set_yscale(yscale)
    ax.set_ylabel(label)
    finish(ax, marks)
for ax in axes[0]:
    ax.set_xlabel("")
handles, labels = axes[1][0].get_legend_handles_labels()
fig.tight_layout()
fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.99))
save(fig, "cs_step.png")

# 7. 演算子の基底：ω = c_s k（上の図すべて）と ω = k で、同じ状態の r を比べる。差は超ホライズンで ρ = ½ln(1/c_s)
K_COLOR = "#005AFF"
fig, axes = plt.subplots(2, 2, figsize=(12, 8.4))
for row, (name, title) in enumerate([("cs_const", r"$c_s = 0.1$"), ("cs_step", r"$c_s$: $1 \to 0.1$")]):
    d, marks = load(name)
    ax = axes[row][0]
    ax.plot(d["n_after_exit"], d["r"], color=CS_COLOR, lw=3.0, label=r"operators with $\omega = c_s k$")
    ax.plot(d["n_after_exit"], d["r_k"], color=K_COLOR, lw=3.0, ls=(0, (8, 3)), label=r"operators with $\omega = k$")
    ax.set_yscale("log")
    ax.set_ylabel(r"$r$")
    ax.set_title(title)
    finish(ax, marks)
    ax = axes[row][1]
    ax.plot(d["n_after_exit"], d["r_k_minus_r"], color=CS_COLOR, lw=3.0, label=r"$r_{(\omega = k)} - r_{(\omega = c_s k)}$")
    ax.plot(d["n_after_exit"], d["rho"], **DS, label=r"$\rho = \frac{1}{2}\ln(1/c_s)$")
    ax.set_ylim(-0.05, 1.3)
    ax.set_ylabel(r"difference in $r$")
    ax.set_title(title)
    finish(ax, marks)
    ax.legend(loc="lower right", frameon=False)
handles, labels = axes[0][0].get_legend_handles_labels()
fig.tight_layout()
fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.99))
save(fig, "cs_basis.png")
