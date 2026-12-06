# numerics

Martin & Vennin (2016) のスクイーズパラメータの方程式 (30)–(32) を、de Sitter 時空と m²φ² のインフレーションで数値的に解く。計算は Rust、図は matplotlib（CSV を読むだけ）。

## すぐ動かす

```bash
cargo build --release
./target/release/desitter                                # out/desitter.csv、out/summary_desitter.txt
./target/release/inflation m2phi2 1e-10                  # out/<model>.csv、out/summary_<model>.txt（model: m2phi2 | starobinsky（R²）| starobinsky92 | eps_usr | eps_usr_long（eps_usr を出てから 50 e-fold 後まで）| starobinsky_usr（R² に V 一定の区間）| eps_usr_in（USR の間に出る k）| eps_usr_early（USR の 8 e-fold 前に出る k）| cs_const | cs_step | cs_none、引数 2 は rtol。eps_usr_in・eps_usr_early は Raveendran ら 2022 との比較用、tex/models.tex の 6.2 節）
./target/release/exact_c -2                              # z'/z = −c/η の厳密解との比べ（c = 1 が de Sitter、−2 が厳密な USR）
uv run -q --with matplotlib python -I plot_desitter.py   # fig/desitter.png
uv run -q --with matplotlib python -I plot_figures.py      # fig/rpt_<model>.png・discord_models.png・compare_models.png
uv run -q --with matplotlib python -I plot_article.py      # fig/article_models.png（記事の図：article_models.png に ε_H・ε_2・δ、article_potentials.png にポテンシャル）
```

## 中身

| ファイル | 役割 |
|---|---|
| `src/lib.rs` | 3 段 Radau IIA（Newton 法、刻みは半歩 2 歩との差で）、積分の繰り返し、ディスコード（論文の式 (44)）、2×2 の固有値 |
| `src/bin/desitter.rs` | de Sitter の方程式・解析的ヤコビアン・厳密解 (33)–(35) |
| `src/bin/inflation.rs` | モデルを V(φ) か ε_H(N) で与え、背景とスクイーズを N で一緒に解く。ヤコビアンは中心差分 |
| `src/bin/exact_c.rs` | g < 0 の検算。厳密な USR（z ∝ η²）の解析解と比べる |
| `src/bin/check_rotation.rs` | USR で φ が π/2 から π/4 へ回る間の r の減少を、保存量 e^{2r} sin2φ による予想と比べる。`./target/release/check_rotation out/starobinsky92.csv 3.3`（2 つ目の引数は USR の始まりの N − N_exit。その 0.3 e-fold 前の行を USR 直前の値として使う）。tex/models.tex の付録 A.5 の表の数値 |
| `plot_desitter.py`・`plot_figures.py` | CSV を読み、数値解（青の実線）と比べる相手（黒の点線）を重ねて描く |

## 結果（2026-12-03、k = 1、−kη = 10² → 10⁻²⁰）

- 591 歩、棄却 0。r の相対誤差の最大 6.8e−10、φ・θ の差の最大 2.8e−10・3.3e−10
- 初期値は厳密解の η0 での値。r = 0（真空）は coth 2r が発散するので、そこからは始められない
- (r, φ) のヤコビアンの固有値：初めは ≈ −r ± 2ik（波数 k の振動）、後は実数の 2 つ（≈ 0 と ≈ −2/|η|）。固有値の比は終点で 10²⁰ を超えるが、刻み幅は精度で決まっていて、h·|λ| は最大 0.22（上限 0.1|η| のとき）・0.41（上限 0.9|η| のとき）。この範囲では、陽的な方法でも安定性で刻みを縮める必要はない
- 解き始めのホライズンの内側で解が振動する区間では |λ| ≈ 2k で、h·|λ| は最大 3.3（`summary_desitter.txt`）

## 結果：m²φ²（2026-12-03）

- M_pl = 1、V = m²φ²/2、φ0 = 17。N_end（ε = 1）の 50 e-fold 前にハッブル半径を出る k。q = k/(aH) ≈ 96 から N_end まで
- z = aφ_N なので z'/z = aH(1 + φ_NN/φ_N)。式 (30)–(32) を N で書き、背景と一緒に解く。スクイーズの初期値はその q での de Sitter の厳密解
- 終点の r は rtol 1e-8・1e-10・1e-12 で 52.30541348・52.30541350・52.30541350（958 歩、rtol 1e-10）。同じ q の de Sitter では 47.566。δ は 150.36（de Sitter 136.69）
- 差 4.74 の内訳（CSV の値から）：ハッブル半径を出た時（ε = 0.01004、φ = 14.07）から終わり（ε = 0.99996、φ = 1.009）までに、|φ_N| = √(2ε) が 9.98 倍（z が a より余分に伸びる、ln = 2.30）、H ∝ φ/√(3 − ε) が 0.0877 倍（1/q の伸びが a より小さい、ln = 2.43）。合わせて 4.73
- ヤコビアンはブロック下三角（背景はスクイーズに依らない）で、固有値は背景の 2×2・(r, φ_k) の 2×2 と 0。絶対値の最大は 193（初めの振動 ≈ 2q）、h·|λ| は最大 0.56。この範囲でも刻みは安定性でなく精度で決まった

## 結果：モデルを替える（2026-12-03、inflation）

- 係数は g = (z'/z)/(aH) = 1 + ε₂/2 と q = k/(aH) だけで、どちらも関数 ε_H(N) で決まる（d ln H/dN = −ε_H、ε₂ = d ln ε_H/dN）
- m2phi2：前の slowroll と同じ結果（終点 r = 52.3054134968、958 歩）
- starobinsky92：V = V0 + A(φ)φ の折れ線、A+/V0 = √2·1e−2（ε ≈ 1e−4）、A−/A+ = 1e−3、折れ目は幅 1e−5 の tanh。パラメータは図のために選んだ値で、論文の値ではない。k は折れ目の 3 e-fold 前に出る
  - 終点（出てから 15 e-fold）の r = 4.9305417（de Sitter 15.0）。rtol 1e−8・1e−10・1e−12 で 4.93054140・4.93054170・4.93054177
  - USR で g ≈ −2 になると、φ_k が π/2 から 0 へ回るまで r が減る。USR の後は φ_k ≈ 0 のまま g = 1 に戻るので r がまた減り、最小 0.104（出てから 10.1 e-fold）で φ_k が π/2 へ戻って、また増える
- eps_usr：ε_H = 1e−3 の SR、出てから 3〜5.5 e-fold で ε₂ = −6（幅 0.1 の tanh）。終点 r = 10.89014428（de Sitter 17.50）、rtol 間で 6e−9 以内。φ_k は −π/2 に落ち着く（π を法として π/2 と同じ）
- exact_c：c = −2（厳密な USR）で r の相対誤差 6.5e−10、e^{2iφ}・e^{−iθ} の差 2.7e−10・3.1e−10。USR だけなら r は 1 e-fold に 2 増える（終点 37.94、de Sitter 18.42）。上の r の減少は φ_k が回るまでの途中の動き
- 硬さ：|λ| の最大は 3 モデルとも ≈ 2q ≈ 200、h·|λ| は rtol 1e−10 で最大 1.0（starobinsky92）・1.7（eps_usr）。r → 0 に近づく所でも Newton の失敗は 0。刻みは精度で決まっている

## 結果：音速 c_s（k-inflation、2026-12-03）

- 式：ハミルトニアンの k² を c_s²k² に、z = a√(2ε)/c_s。演算子を c_s k で定義すると q = c_s k/(aH)、g = 1 + ε₂/2 − s/2（s = d ln c_s/dN）。k は c_s k = aH で出る
- 検算 1（cs_const、c_s = 0.1、ε = 1e−12）：厳密解 r = −arcsinh(1/(2c_s kη)) との相対誤差の最大 1.2e−10、φ の差 9e−11
- 検算 2（全モデル）：スクイーズの方程式を使わず Mukhanov–Sasaki 方程式を (v, p) で直接解き、0.25 e-fold ごとに比べた。r の相対差の最大は 3e−8〜1.6e−7（starobinsky92）
- cs_step（ε = 1e−3、出てから 3 e-fold で c_s が 1 → 0.1、幅 0.1）：段差の間 g が最大 6 になり、r が一度に増える。終点 r = 16.15238 で、c_s = 1 のまま（cs_none）の 14.99973 より 1.1527 大きい。予想 −Δln c_s/2 = ln10/2 = 1.1513 と 0.1% で合う。rtol 1e−8・1e−12 で 4e−8 以内
- 前の 3 モデルの終点 r は変わらない

### 演算子の基底：ω = c_s k と ω = k（2026-12-04）

- `inflation` の CSV に `r_k`・`discord_k` を足した。ω = c_s k の (r, φ, θ) から (v, p) に戻し、ω = k で読み直す（`r_in_k_basis`、近似なし）。summary に「ω = k の基底」の行
- 2 つの基底は ρ = ½ln(1/c_s) の Bogoliubov 変換でつながる。超ホライズンでは向きがそろい、r_k = r + ρ
- cs_const：ω = k では解き始め（q = 100）から r_k = 1.1513（真空がスクイーズされて見える）。出る前後で差が 1.02 まで減り、2 e-fold 後から 1.15129 に戻る。終点 r_k = 16.15129（ω = c_s k は 15.00000）
- cs_step：段差の前は差 0、後は 1.15129。終点 r_k = 17.30367 で、cs_none（14.99973）との差は 2.30394（見積もり ln10 = 2.30259）。rtol 1e−8・1e−12 で 4e−8 以内
- δ は 2 つの基底で 3.32 bit 違う（≈ 2ρ/ln2）。c_s = 1 のモデルでは差 0
- 図 `fig/cs_basis.png`：上が cs_const、下が cs_step。左は 2 つの基底の r、右はその差（CSV の r_k_minus_r）と ρ = ½ln(1/c_s)（CSV の rho、黒の点線）

## 結果：Starobinsky の R²（2026-12-05、inflation starobinsky）

- V ∝ (1 − e^{−√(2/3)φ})²、φ0 = 6。k は ε₁ = 1 の 50 e-fold 前に出る（ε₁ ≈ 2e−4）
- 終わりの r = 54.1160847144（同じ q の de Sitter では 49.287）、δ = 155.59（de Sitter 141.66）。rtol 1e−8・1e−10・1e−12 で 3e−10 以内。Mukhanov–Sasaki を直接解いた結果との r の相対差は最大 3.7e−8
- eps_usr_long（USR を出てから 50 e-fold 後まで）：終わりの r = 43.390、de Sitter 49.997 との差 −6.61 は eps_usr と同じ
- starobinsky_usr：R² の V に、V が一定の区間 [φ1, φ1 + L] を挟む（ψ = φ − clip(φ − φ1)、V = V_R²(ψ)、端は幅 1e−4 でなめらかに）。φ1 = 5.03、L = 0.00962（入る時の |φ_N|/3 ≈ 0.0096 のすぐ手前）。USR（ε₂ < −3）は出てから 3.11〜4.98 e-fold、ε_H の最小 5.6e−9
  - 区間を出ると ε_H がスローロールの値に戻り、そのとき ε₂ が最大 +23 になる。終わりの r = 53.660（de Sitter 49.288、区間なしの R² 54.116）。rtol 1e−8・1e−10・1e−12 で 2e−7 以内、Mukhanov–Sasaki 直接との r の相対差 4e−8
  - L のわずかな違いで結果が大きく変わる：0.0094→USR 2.0 e-fold、0.0096 を越えると場がほぼ止まり、USR の後に数十 e-fold 余分にかかる
