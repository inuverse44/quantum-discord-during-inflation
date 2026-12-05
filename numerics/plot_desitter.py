"""out/desitter.csv（Rust の squeeze-numerics が書いたもの）を読んで図にする。ここでは計算をしない。

使い方: uv run --with matplotlib python -I plot_desitter.py
出力: fig/desitter.png（2 倍の解像度）

色（図の決まり、CUD 推奨配色セット ver.4）：数値解＝青 #005AFF（白地 5.38:1）の実線、厳密解＝黒の点線。
"""
import csv
from math import pi
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = Path(__file__).parent
rows = list(csv.DictReader(open(here / "out" / "desitter.csv")))
col = lambda name: [float(r[name]) for r in rows]
x = col("minus_k_eta")

plt.rcParams["mathtext.fontset"] = "cm"
plt.rcParams["font.size"] = 13

BLUE, BLACK, GRID = "#005AFF", "#000000", "#C8C8CB"
panels = [
    ("r", r"$r_k$", "log"),
    ("phi", r"$\varphi_k$", "linear"),
    ("theta", r"$\theta_k$", "linear"),
    ("discord", r"quantum discord $\delta$", "log"),
]

fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
for ax, (key, label, yscale) in zip(axes.flat, panels):
    exact_key = key + "_exact" if key != "discord" else "discord_exact"
    ax.plot(x, col(key), color=BLUE, lw=3.0, label="numerical (Radau IIA)")
    ax.plot(x, col(exact_key), color=BLACK, lw=1.6, ls=(0, (2, 2)), label="exact solution")
    ax.set_xscale("log")
    ax.set_yscale(yscale)
    ax.set_ylabel(label)
    ax.grid(True, color=GRID, lw=0.6)
    if key == "phi":
        ax.set_yticks([pi / 4, 3 * pi / 8, pi / 2], [r"$\pi/4$", r"$3\pi/8$", r"$\pi/2$"])
for ax in axes[1]:
    ax.set_xlabel(r"$-k\eta$")
axes[0][0].invert_xaxis()  # x 軸は 4 枚で共有なので 1 回だけ反転する（左から右へ時間が進む）
handles, labels = axes[0][0].get_legend_handles_labels()
fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False)
fig.tight_layout(rect=(0, 0, 1, 0.95))
(here / "fig").mkdir(exist_ok=True)
fig.savefig(here / "fig" / "desitter.png", dpi=200, facecolor="white")
print("fig/desitter.png")
