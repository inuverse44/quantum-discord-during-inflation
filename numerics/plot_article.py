"""記事に載せる 1 枚：3 つのインフレーションのモデルで、スローロール・パラメータ ε_H・ε_2 と
量子ディスコード δ を並べる。δ は同じ k/(aH) の de Sitter と比べる。
out/<model>.csv（Rust の inflation が書いたもの）を読むだけで、計算はしない。

使い方: uv run -q --with matplotlib python -I plot_article.py
出力: fig/article_models.png（dpi 200）

段は上から ε_H（対数）・ε_2 = d ln ε_H/dN・δ（対数）、列は quadratic・Starobinsky (1992)・USR。
色は plot_figures.py と同じ（CUD 推奨配色セット ver.4：青 #005AFF、赤 #FF4B00、紫 #990099）。
de Sitter＝黒の点線、USR の区間＝灰の面（out/<model>_marks.txt の始まりと終わり）。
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
DS = dict(color=BLACK, lw=1.6, ls=(0, (2, 2)))

MODELS = [  # (CSV の名前, 見出し, 色)
    ("m2phi2", r"quadratic  $V = m^2\phi^2/2$", "#005AFF"),
    ("starobinsky92", "Starobinsky (1992)", "#FF4B00"),
    ("eps_usr", r"USR  ($\epsilon_2 = -6$)", "#990099"),
]
ROWS = [  # (CSV の列, 縦軸, 目盛り, de Sitter を重ねるか)
    ("epsilon1", r"$\epsilon_H$", "log", False),
    ("epsilon2", r"$\epsilon_2 = d\ln\epsilon_H/dN$", "linear", False),
    ("discord", r"quantum discord $\delta$", "log", True),
]


def load(name):
    rows = list(csv.DictReader(open(here / "out" / f"{name}.csv")))
    keys = ("n_after_exit", "epsilon1", "epsilon2", "discord", "discord_ds")
    data = {k: [float(r[k]) for r in rows] for k in keys}
    marks_file = here / "out" / f"{name}_marks.txt"
    marks = [float(v) for v in marks_file.read_text().split()] if marks_file.exists() else []
    return data, marks


fig, axes = plt.subplots(3, 3, figsize=(15, 10.5), sharex="col", sharey="row")
for col, (name, title, color) in enumerate(MODELS):
    d, marks = load(name)
    for row, (key, label, yscale, with_ds) in enumerate(ROWS):
        ax = axes[row, col]
        if len(marks) >= 2:
            ax.axvspan(marks[0], marks[1], color=BAND, zorder=0)
        ax.plot(d["n_after_exit"], d[key], color=color, lw=3.0)
        if with_ds:
            ax.plot(d["n_after_exit"], d[key + "_ds"], **DS)
        ax.set_yscale(yscale)
        ax.grid(True, color=GRID, lw=0.6)
        if col == 0:
            ax.set_ylabel(label)
        if row == 0:
            ax.set_title(title)
        if row == len(ROWS) - 1:
            ax.set_xlabel(r"$N - N_{\rm exit}$")

fig.legend(
    [plt.Line2D([], [], color="#4D4D4D", lw=3.0), plt.Line2D([], [], **DS),
     plt.Rectangle((0, 0), 1, 1, color=BAND)],
    ["numerical", r"de Sitter at the same $k/(aH)$", "USR phase"],
    loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.04),
)
fig.tight_layout()
(here / "fig").mkdir(exist_ok=True)
fig.savefig(here / "fig" / "article_models.png", dpi=200, facecolor="white", bbox_inches="tight")
print("fig/article_models.png")
