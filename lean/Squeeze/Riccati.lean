import Mathlib
import Squeeze.DeSitter

/-!
# 非線形の方程式を Riccati 方程式 1 本で解く

r と φ を複素数 ρ = −e^{2iφ} tanh r にまとめると、論文の式 (30)–(31) は
複素 Riccati 方程式

  ρ' = (z'/z)(1 − ρ²) − 2ikρ

になる。de Sitter（z'/z = −1/η）では ρ = i/(2kη + i) が解である。

ここでは次の 2 つを示す。

* `ρ_eq`：ρ = i/(2kη + i) が Riccati 方程式を満たす
* `ρ_of_rφ`：論文の解 (33)–(34) の r, φ から作った −e^{2iφ} tanh r は ρ に等しい
-/

open Complex

noncomputable section

namespace Squeeze

/-- Riccati 方程式の de Sitter での解 ρ = i/(2kη + i) -/
def ρ (k η : ℝ) : ℂ := I / (2 * k * η + I)

lemma den_ne_zero (k η : ℝ) : (2 * k * η + I : ℂ) ≠ 0 := by
  intro h
  have := congrArg Complex.im h
  simp at this

/-- Riccati 方程式：ρ' = (z'/z)(1 − ρ²) − 2ikρ -/
theorem ρ_eq (k : ℝ) {η : ℝ} (hη : η ≠ 0) :
    HasDerivAt (fun t : ℝ => ρ k t)
      ((zz η : ℂ) * (1 - ρ k η ^ 2) - 2 * I * k * ρ k η) η := by
  have hD := den_ne_zero k η
  have hc : HasDerivAt (fun z : ℂ => 2 * k * z + I) (2 * k) (η : ℂ) := by
    simpa using ((hasDerivAt_id (η : ℂ)).const_mul (2 * (k : ℂ))).add_const I
  have he := (hc.inv (by simpa using hD)).const_mul I
  have h := he.comp_ofReal
  convert h using 1
  · funext t; simp [ρ, div_eq_mul_inv]
  have hηc : (η : ℂ) ≠ 0 := by exact_mod_cast hη
  simp only [ρ, zz]
  push_cast
  have hD' : (η * 2 * k + I : ℂ) ≠ 0 := by
    rw [show (η * 2 * k + I : ℂ) = 2 * k * η + I by ring]; exact hD
  field_simp
  linear_combination (-4 * (η : ℂ) ^ 2 * k ^ 2 - 2 * η * k * I) * I_sq

/-- 論文の解 (33)–(34) から作った −e^{2iφ} tanh r は ρ = i/(2kη + i) に等しい -/
theorem ρ_of_rφ {k η : ℝ} (hk : 0 < k) (hη : η < 0) :
    -cexp (↑(2 * φ k η) * I) * ↑(Real.tanh (r k η)) = ρ k η := by
  rw [exp_mul_I, ← ofReal_cos, ← ofReal_sin, cos_two_φ, sin_two_φ,
    Real.tanh_eq_sinh_div_cosh, r, Real.sinh_neg, Real.cosh_neg,
    Real.sinh_arsinh, Real.cosh_arsinh]
  have hs2 : √(1 + x k η ^ 2) ^ 2 = 1 + x k η ^ 2 := Real.sq_sqrt (by positivity)
  have hxne : x k η ≠ 0 :=
    one_div_ne_zero (mul_ne_zero (mul_ne_zero two_ne_zero hk.ne') hη.ne)
  have hkη : 2 * k * η = 1 / x k η := by simp only [x]; field_simp
  have hD := den_ne_zero k η
  simp only [ρ]
  have hkηc : (2 * k * η : ℂ) = 1 / (x k η : ℂ) := by exact_mod_cast hkη
  rw [hkηc] at hD ⊢
  generalize √(1 + x k η ^ 2) = s at *
  generalize x k η = X at *
  have hs : s ≠ 0 := by rintro rfl; nlinarith
  have hsc : (s : ℂ) ≠ 0 := by exact_mod_cast hs
  have hXc : (X : ℂ) ≠ 0 := by exact_mod_cast hxne
  have hs2c : (s : ℂ) ^ 2 = 1 + (X : ℂ) ^ 2 := by exact_mod_cast hs2
  push_cast
  field_simp
  have h1 : (1 + X * I : ℂ) ≠ 0 := by
    intro h; have := congrArg Complex.re h; simp at this
  rw [hs2c, eq_div_iff h1]
  linear_combination (X : ℂ) * I_sq

end Squeeze
