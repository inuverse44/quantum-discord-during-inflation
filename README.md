# squeezing-inflation

インフレーション中の曲率ゆらぎのスクイーズパラメータ (r, φ, θ) と量子ディスコードを、Martin & Vennin (2016) の方程式 (30)–(32) で数値的に解く計算と、その整理の文書。

| フォルダ | 中身 |
|---|---|
| `numerics/` | Rust の数値計算（Radau IIA）と、CSV から図を描く matplotlib のスクリプト。使い方と結果は `numerics/README.md` |
| `tex/` | 模型の整理と導出の文書 `models.tex`（LuaLaTeX。図は `numerics/fig/` を読む） |

## 組み方

```bash
cd numerics && cargo build --release
cd tex && lualatex models.tex && lualatex models.tex
```
