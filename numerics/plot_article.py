"""記事に載せる 1 枚：3 つのインフレーションのモデルを重ね、スローロール・パラメータ ε_H・ε_2 と
量子ディスコード δ を縦に 3 段並べる。δ は同じ k/(aH) の de Sitter と比べる。
out/<model>.csv（Rust の inflation が書いたもの）を読むだけで、計算はしない。

使い方: uv run -q --with matplotlib python -I plot_article.py
出力: fig/article_models.png（dpi 200）

モデル：quadratic（m2phi2）・Starobinsky の R²（starobinsky）・USR（eps_usr_long。eps_usr を出てから 50 e-fold 後まで）。
色は CUD 推奨配色セット ver.4（青 #005AFF、赤 #FF4B00、紫 #990099）で、重ねるので線の種類も変える。
de Sitter＝黒の点線（3 モデルの分をそれぞれ細く）、USR の区間＝灰の面（out/eps_usr_long_marks.txt）。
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
    ("eps_usr_long", r"USR ($\epsilon_2 = -6$)", "#990099", (0, (8, 3, 2, 3))),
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
usr = [float(v) for v in (here / "out" / "eps_usr_long_marks.txt").read_text().split()]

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
    loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.06),
)
fig.tight_layout()
(here / "fig").mkdir(exist_ok=True)
fig.savefig(here / "fig" / "article_models.png", dpi=200, facecolor="white", bbox_inches="tight")
print("fig/article_models.png")
