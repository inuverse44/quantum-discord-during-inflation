import Mathlib

/-!
# de Sitter 時空のスクイーズパラメータの厳密解

Martin & Vennin, *Quantum Discord of Cosmic Inflation*, Phys. Rev. D 93, 023505 (2016)
（arXiv:1510.04038v8）の式 (30)–(35)。

方程式（`'` は共形時間 η の微分、z'/z は de Sitter では −1/η）

* r' = −(z'/z) cos 2φ
* φ' = −k + (z'/z) coth 2r · sin 2φ
* θ' = k − (z'/z) tanh r · sin 2φ

厳密解（η < 0）

* r = −arsinh (1/2kη)
* φ = π/4 − arctan (1/2kη) / 2
* θ = kη + arctan (1/2kη)

ここでは、厳密解を方程式の左辺と右辺に入れて、等しいことを示す。
-/

open Real

noncomputable section

namespace Squeeze

variable (k : ℝ)

/-- 補助の変数 x = 1/(2kη) -/
def x (η : ℝ) : ℝ := 1 / (2 * k * η)

/-- スクイーズパラメータ r -/
def r (η : ℝ) : ℝ := -arsinh (x k η)

/-- スクイーズ角 φ -/
def φ (η : ℝ) : ℝ := π / 4 - arctan (x k η) / 2

/-- 回転角 θ -/
def θ (η : ℝ) : ℝ := k * η + arctan (x k η)

/-- de Sitter での z'/z = −1/η -/
def zz (η : ℝ) : ℝ := -1 / η

lemma hasDerivAt_x {η : ℝ} (hk : k ≠ 0) (hη : η ≠ 0) :
    HasDerivAt (x k) (-(1 / (2 * k * η ^ 2))) η := by
  have h : x k = fun η => (2 * k)⁻¹ * η⁻¹ := by
    funext η; simp [x, mul_comm]
  rw [h]
  have := (hasDerivAt_inv hη).const_mul (2 * k)⁻¹
  convert this using 1
  field_simp

/-- cos 2φ = x / √(1+x²) -/
lemma cos_two_φ (η : ℝ) : cos (2 * φ k η) = x k η / √(1 + x k η ^ 2) := by
  have : 2 * φ k η = π / 2 - arctan (x k η) := by simp only [φ]; ring
  rw [this, cos_pi_div_two_sub, sin_arctan]

/-- sin 2φ = 1 / √(1+x²) -/
lemma sin_two_φ (η : ℝ) : sin (2 * φ k η) = 1 / √(1 + x k η ^ 2) := by
  have : 2 * φ k η = π / 2 - arctan (x k η) := by simp only [φ]; ring
  rw [this, sin_pi_div_two_sub, cos_arctan]

/-- 式 (30)：r' = −(z'/z) cos 2φ -/
theorem r_eq {η : ℝ} (hk : 0 < k) (hη : η < 0) :
    HasDerivAt (r k) (-(zz η) * cos (2 * φ k η)) η := by
  have hx := hasDerivAt_x k hk.ne' hη.ne
  have h := ((hasDerivAt_arsinh (x k η)).comp η hx).neg
  convert h using 1
  · funext y; simp [r]
  rw [cos_two_φ]
  have hs : 0 < √(1 + x k η ^ 2) := by positivity
  simp only [zz, x]
  field_simp

/-- 式 (31)：φ' = −k + (z'/z) coth 2r · sin 2φ。coth 2r = cosh 2r / sinh 2r と書く -/
theorem φ_eq {η : ℝ} (hk : 0 < k) (hη : η < 0) :
    HasDerivAt (φ k)
      (-k + zz η * (cosh (2 * r k η) / sinh (2 * r k η)) * sin (2 * φ k η)) η := by
  have hx := hasDerivAt_x k hk.ne' hη.ne
  have h := ((hasDerivAt_arctan (x k η)).comp η hx).div_const 2 |>.const_sub (π / 4)
  convert h using 1
  · funext y; simp [φ]
  rw [sin_two_φ]
  have hc : cosh (2 * r k η) = 1 + 2 * x k η ^ 2 := by
    rw [cosh_two_mul, r, sinh_neg, cosh_neg, sinh_arsinh, cosh_arsinh,
      sq_sqrt (by positivity)]
    ring
  have hsh : sinh (2 * r k η) = -(2 * x k η * √(1 + x k η ^ 2)) := by
    rw [sinh_two_mul, r, sinh_neg, cosh_neg, sinh_arsinh, cosh_arsinh]
    ring
  rw [hc, hsh]
  have hs2 : √(1 + x k η ^ 2) ^ 2 = 1 + x k η ^ 2 := sq_sqrt (by positivity)
  have hxne : x k η ≠ 0 := one_div_ne_zero (mul_ne_zero (mul_ne_zero two_ne_zero hk.ne') hη.ne)
  have hηX : η = 1 / (2 * k * x k η) := by simp only [x]; field_simp
  clear h hx hc hsh
  generalize √(1 + x k η ^ 2) = s at *
  generalize x k η = X at *
  subst hηX
  have hs : s ≠ 0 := by rintro rfl; nlinarith
  have key : (1 + 2 * X ^ 2) / -(2 * X * s) * (1 / s) = -(1 + 2 * X ^ 2) / (2 * X * (1 + X ^ 2)) := by
    rw [← hs2]; field_simp
  simp only [zz]
  rw [mul_assoc, key]
  field_simp
  ring

/-- 式 (32)：θ' = k − (z'/z) tanh r · sin 2φ -/
theorem θ_eq {η : ℝ} (hk : 0 < k) (hη : η < 0) :
    HasDerivAt (θ k) (k - zz η * tanh (r k η) * sin (2 * φ k η)) η := by
  have hx := hasDerivAt_x k hk.ne' hη.ne
  have h := ((hasDerivAt_id η).const_mul k).add ((hasDerivAt_arctan (x k η)).comp η hx)
  convert h using 1
  · funext y; simp [θ]
  rw [sin_two_φ, tanh_eq_sinh_div_cosh, r, sinh_neg, cosh_neg, sinh_arsinh, cosh_arsinh]
  have hs2 : √(1 + x k η ^ 2) ^ 2 = 1 + x k η ^ 2 := sq_sqrt (by positivity)
  have hxne : x k η ≠ 0 := one_div_ne_zero (mul_ne_zero (mul_ne_zero two_ne_zero hk.ne') hη.ne)
  have hηX : η = 1 / (2 * k * x k η) := by simp only [x]; field_simp
  clear h hx
  generalize √(1 + x k η ^ 2) = s at *
  generalize x k η = X at *
  subst hηX
  have hs : s ≠ 0 := by rintro rfl; nlinarith
  have key : -X / s * (1 / s) = -X / (1 + X ^ 2) := by
    rw [← hs2]; field_simp
  simp only [zz]
  rw [mul_assoc, key]
  field_simp
  ring

end Squeeze
