"""記事に載せる 1 枚：3 つのインフレーションのモデルを重ね、スローロール・パラメータ ε_H・ε_2 と
量子ディスコード δ を縦に 3 段並べる。δ は同じ k/(aH) の de Sitter と比べる。
out/<model>.csv（Rust の inflation が書いたもの）を読むだけで、計算はしない。

使い方: uv run -q --with matplotlib python -I plot_article.py
出力（dpi 200）: fig/article_models.png（ε_H・ε_2・δ）、fig/article_potentials.png（ポテンシャル）

モデル：quadratic（m2phi2）・Starobinsky の R²（starobinsky）・R² に V 一定の区間を挟んだもの（starobinsky_usr）。
色は CUD 推奨配色セット ver.4（青 #005AFF、赤 #FF4B00、紫 #990099）で、重ねるので線の種類も変える。
de Sitter＝黒の点線（3 モデルの分をそれぞれ細く）、USR の区間＝灰の面（out/starobinsky_usr_marks.txt、ε₂ < −3 の間）。
"""
from pathlib import Path
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = Path(__file__).parent
plt.rcParams["mathtext.fontset"] = "cm"
plt.rcParams["font.size"] = 13
BLACK, GRID, BAND = "#000000", "#C8C8CB", "#E8ECF1"
DS = dict(color=BLACK, lw=1.2, ls=(0, (2, 2)))

MODELS = [  # (CSV の名前, 凡例, 色, 線の種類)
    ("m2phi2", r"quadratic ($\phi^2$)", "#005AFF", "-"),
    ("starobinsky", r"Starobinsky ($R^2$)", "#FF4B00", (0, (8, 3))),
    ("starobinsky_usr", r"Starobinsky ($R^2$) + flat segment (USR)", "#990099", (0, (8, 3, 2, 3))),
]
ROWS = [  # (CSV の列, 縦軸, 目盛り, de Sitter を重ねるか)
    ("epsilon1", r"$\epsilon_H$", "log", False),
    ("epsilon2", r"$\epsilon_2 = d\ln\epsilon_H/dN$", "linear", False),
    ("discord", r"quantum discord $\delta$", "log", True),
]


def load(name):
    rows = list(csv.DictReader(open(here / "out" / f"{name}.csv")))
    keys = ("n_after_exit", "epsilon1", "epsilon2", "discord", "discord_ds")
    return {k: [float(r[k]) for r in rows] for k in keys}


data = {name: load(name) for name, *_ in MODELS}
usr = [float(v) for v in (here / "out" / "starobinsky_usr_marks.txt").read_text().split()]

fig, axes = plt.subplots(3, 1, figsize=(10, 11), sharex=True)
for ax, (key, label, yscale, with_ds) in zip(axes, ROWS):
    ax.axvspan(usr[0], usr[1], color=BAND, zorder=0)
    for name, title, color, ls in MODELS:
        d = data[name]
        if with_ds:
            ax.plot(d["n_after_exit"], d[key + "_ds"], **DS, zorder=3)
        ax.plot(d["n_after_exit"], d[key], color=color, lw=2.6, ls=ls, zorder=2)
    ax.set_yscale(yscale)
    ax.set_ylabel(label)
    ax.grid(True, color=GRID, lw=0.6)
axes[-1].set_xlabel(r"$N - N_{\rm exit}$")
axes[-1].set_xlim(-5, 51)

fig.legend(
    [plt.Line2D([], [], color=c, lw=2.6, ls=ls) for _, _, c, ls in MODELS]
    + [plt.Line2D([], [], **DS), plt.Rectangle((0, 0), 1, 1, color=BAND)],
    [t for _, t, _, _ in MODELS] + [r"de Sitter at the same $k/(aH)$", "USR phase"],
    loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.08),
)
fig.tight_layout()
(here / "fig").mkdir(exist_ok=True)
fig.savefig(here / "fig" / "article_models.png", dpi=200, facecolor="white", bbox_inches="tight")
print("fig/article_models.png")

# ポテンシャルの図：左に quadratic、右に R² と R² + 平らな区間（右上に区間の拡大）。
# 線は解いた範囲（解き始めから ε_H = 1 まで）。○＝ハッブル半径を出る所、■＝インフレーションの終わり
fig, (axl, axr) = plt.subplots(1, 2, figsize=(13, 4.8))
for ax, names in ((axl, ["m2phi2"]), (axr, ["starobinsky", "starobinsky_usr"])):
    for name, title, color, ls in MODELS:
        if name not in names:
            continue
        rows = list(csv.DictReader(open(here / "out" / f"{name}.csv")))
        phi = [float(r["field"]) for r in rows]
        v = [float(r["potential_minus_v0"]) for r in rows]
        n = [float(r["n_after_exit"]) for r in rows]
        i0 = min(range(len(n)), key=lambda i: abs(n[i]))
        ax.plot(phi, v, color=color, lw=2.6, ls=ls, label=title)
        ax.plot(phi[i0], v[i0], "o", color=color, ms=9, mec=BLACK, mew=0.8, zorder=4)
        ax.plot(phi[-1], v[-1], "s", color=color, ms=8, mec=BLACK, mew=0.8, zorder=4)
    ax.set_xlabel(r"$\phi\ [M_{\rm pl}]$")
    ax.grid(True, color=GRID, lw=0.6)
axl.set_ylabel(r"$V\ [m^2 M_{\rm pl}^2]$")
axr.set_ylabel(r"$V / V_0$")
axl.set_title(MODELS[0][1])
axr.set_title(r"Starobinsky ($R^2$)")

# 平らな区間の拡大
d = [r for r in csv.DictReader(open(here / "out" / "starobinsky_usr.csv"))]
phi = [float(r["field"]) for r in d]
v = [float(r["potential_minus_v0"]) for r in d]
lo, hi = 4.99, 5.06
sel = [i for i in range(len(phi)) if lo <= phi[i] <= hi]
ins = axr.inset_axes([0.42, 0.12, 0.5, 0.45])
ins.plot([phi[i] for i in sel], [v[i] for i in sel], color=MODELS[2][2], lw=2.4, ls=MODELS[2][3])
r2 = [r for r in csv.DictReader(open(here / "out" / "starobinsky.csv"))]
p2 = [float(r["field"]) for r in r2]
v2 = [float(r["potential_minus_v0"]) for r in r2]
sel2 = [i for i in range(len(p2)) if lo <= p2[i] <= hi]
ins.plot([p2[i] for i in sel2], [v2[i] for i in sel2], color=MODELS[1][2], lw=2.0, ls=MODELS[1][3])
ins.set_xlim(lo, hi)
ins.tick_params(labelsize=10)
ins.grid(True, color=GRID, lw=0.5)
axr.indicate_inset_zoom(ins, edgecolor=BLACK)

fig.legend(
    [plt.Line2D([], [], color=c, lw=2.6, ls=ls) for _, _, c, ls in MODELS]
    + [plt.Line2D([], [], marker="o", ls="", color="#4D4D4D", ms=9), plt.Line2D([], [], marker="s", ls="", color="#4D4D4D", ms=8)],
    [t for _, t, _, _ in MODELS] + ["horizon exit of $k$", r"end of inflation ($\epsilon_H = 1$)"],
    loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.12),
)
fig.tight_layout()
fig.savefig(here / "fig" / "article_potentials.png", dpi=200, facecolor="white", bbox_inches="tight")
print("fig/article_potentials.png")
