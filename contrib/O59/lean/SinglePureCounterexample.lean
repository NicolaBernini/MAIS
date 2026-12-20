import NoPureSeparator
import Mathlib.Tactic.FinCases

/-! A rationally perturbed witness for sharpness of the two-pure-readout hypothesis. -/

namespace MAIS.O59
namespace Sharpness

private noncomputable def θ := frequencyStep .one
private noncomputable def C := Real.cos θ
private noncomputable def S := Real.sin θ

private lemma θ_eq : θ = 2 * Real.pi / 5 := rfl
private lemma C_pos : 0 < C := by
  apply Real.cos_pos_of_mem_Ioo
  rw [θ_eq]
  constructor <;> linarith [Real.pi_pos]

private lemma S_pos : 0 < S := by
  apply Real.sin_pos_of_pos_of_lt_pi <;> rw [θ_eq] <;> linarith [Real.pi_pos]

private lemma circle : S^2 + C^2 = 1 := Real.sin_sq_add_cos_sq θ

private lemma cos_three : Real.cos (3*θ) = Real.cos (2*θ) := by
  rw [show 3*θ = 2*Real.pi - 2*θ by rw [θ_eq]; ring, Real.cos_sub]
  simp

private lemma C_poly : 4*C^2 + 2*C = 1 := by
  have H := cos_three
  rw [show 3*θ = 2*θ + θ by ring, Real.cos_add, Real.cos_two_mul, Real.sin_two_mul] at H
  change (2*C^2-1)*C - (2*S*C)*S = 2*C^2-1 at H
  have hCircle := circle
  have h : (C-1)*(4*C^2+2*C-1) = 0 := by
    linear_combination H + 2*C*hCircle
  have hn : C - 1 ≠ 0 := by
    intro he
    have hh : C = 1 := by linarith
    have hs := sq_pos_of_pos S_pos
    rw [hh] at hCircle
    linarith
  linarith [(mul_eq_zero.mp h).resolve_left hn]

private lemma C_bounds : 30901699/10^8 < C ∧ C < 30901700/10^8 := by
  constructor
  · by_contra! h
    have h' := mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ 30901699/10^8 + C by linarith [C_pos])
    nlinarith only [h, h', C_poly]
  · by_contra! h
    have h' := mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ C + 30901700/10^8 by linarith [C_pos])
    nlinarith only [h, h', C_poly]

private lemma S_bounds : 95105650/10^8 < S ∧ S < 95105653/10^8 := by
  have c₁ := mul_nonneg (sub_nonneg.mpr C_bounds.1.le)
    (show 0 ≤ C + 30901699/10^8 by linarith [C_pos])
  have c₂ := mul_nonneg (sub_nonneg.mpr C_bounds.2.le)
    (show 0 ≤ 30901700/10^8 + C by linarith [C_pos])
  constructor
  · by_contra! h
    have h' := mul_nonneg (sub_nonneg.mpr h)
      (show 0 ≤ 95105650/10^8 + S by linarith [S_pos])
    nlinarith only [h', c₂, circle]
  · by_contra! h
    have h' := mul_nonneg (sub_nonneg.mpr h)
      (show 0 ≤ S + 95105653/10^8 by linarith [S_pos])
    nlinarith only [h', c₁, circle]

private lemma CS_bounds : 29389260/10^8 < C*S ∧ C*S < 29389266/10^8 := by
  constructor
  · have h₁ := mul_le_mul_of_nonneg_right C_bounds.1.le S_pos.le
    have h₂ := mul_le_mul_of_nonneg_left S_bounds.1.le (by norm_num : 0 ≤ (30901699/10^8:ℝ))
    linarith
  · have h₁ := mul_le_mul_of_nonneg_right C_bounds.2.le S_pos.le
    have h₂ := mul_le_mul_of_nonneg_left S_bounds.2.le (by norm_num : 0 ≤ (30901700/10^8:ℝ))
    linarith

private lemma cos_two : Real.cos (2*θ) = -C - 1/2 := by
  rw [Real.cos_two_mul]
  change 2*C^2 - 1 = _
  linarith [C_poly]

private lemma sin_two : Real.sin (2*θ) = 2*(C*S) := by
  rw [Real.sin_two_mul]
  change 2*S*C = _
  ring

private lemma cos_four : Real.cos (4*θ) = C := by
  rw [show 4*θ = 2*Real.pi - θ by rw [θ_eq]; ring, Real.cos_sub]
  simp [C]

private lemma sin_three : Real.sin (3*θ) = -(2*(C*S)) := by
  rw [show 3*θ = 2*Real.pi - 2*θ by rw [θ_eq]; ring, Real.sin_sub]
  simp only [Real.sin_two_pi, Real.cos_two_pi, zero_mul, one_mul, zero_sub, sin_two]

private lemma sin_four : Real.sin (4*θ) = -S := by
  rw [show 4*θ = 2*Real.pi - θ by rw [θ_eq]; ring, Real.sin_sub]
  simp [S]

private def A : Fin 5 → ℤ := ![987688,156434,-891007,-707107,453990]
private def B : Fin 5 → ℤ := ![156434,987688,453990,-707107,-891007]
private def P : Fin 5 → ℤ := ![951057,0,-951057,-587786,587785]
private def Q : Fin 5 → ℤ := ![-5083122,0,385686,336895,-1184636]

private noncomputable def scaled (z : ℤ) : ℝ := (z : ℝ)/1000000

/-- First readout: an exact real first-frequency sine/cosine combination. -/
noncomputable def firstReadout (i : Fin 5) : ℝ :=
  (951057/1000000)*Real.cos ((i.val : ℝ)*θ) -
  (309017/1000000)*Real.sin ((i.val : ℝ)*θ)

/-- Second readout: exact rational samples. Non-purity is proved, not assumed. -/
noncomputable def secondReadout (i : Fin 5) : ℝ := scaled (Q i)

/-- The hidden input vectors, used for both summands of each neuron. -/
noncomputable def firstHidden (i : Fin 5) : ℝ := scaled (A i)
noncomputable def secondHidden (i : Fin 5) : ℝ := scaled (B i)

theorem firstReadout_pure : PureReadout firstReadout := by
  convert pureReadout_wave .one (951057/1000000) (-309017/1000000) using 1
  funext i
  simp only [firstReadout, θ]
  ring

-- First bound the one non-rational readout, then check all discrete margins
-- with integer arithmetic. The approximant is not itself used as a model readout.
private lemma readout_error (i : Fin 5) :
    -(1/100000:ℝ) ≤ firstReadout i - scaled (P i) ∧
    firstReadout i - scaled (P i) ≤ (1/100000:ℝ) := by
  have hC := C_bounds
  have hS := S_bounds
  have hCS := CS_bounds
  fin_cases i <;>
    norm_num [firstReadout, scaled, P, cos_two, sin_two, cos_three, sin_three,
      cos_four, sin_four,
      show Real.cos θ = C from rfl, show Real.sin θ = S from rfl] <;>
    constructor <;> linarith only [hC.1, hC.2, hS.1, hS.2, hCS.1, hCS.2]

private def integerLogit (a b c : Fin 5) : ℤ :=
  (A a + A b)^2 * P c + (B a + B b)^2 * Q c

set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
private theorem integer_certificate :
    ∀ a b c : Fin 5, c ≠ a+b →
      13700000000000000 ≤ integerLogit a b (a+b) - integerLogit a b c := by decide

private lemma integer_to_real (a b c : Fin 5) :
    ((integerLogit a b c : ℤ) : ℝ) / 10^18 =
      logit firstHidden firstHidden (fun i => scaled (P i))
        secondHidden secondHidden secondReadout a b c := by
  simp only [integerLogit, Int.cast_add, Int.cast_mul, Int.cast_pow, logit,
    firstHidden, secondHidden, secondReadout, scaled]
  ring

private lemma rational_margin (a b c : Fin 5) (hc : c ≠ a+b) :
    (137/10000:ℝ) ≤
      logit firstHidden firstHidden (fun i => scaled (P i))
        secondHidden secondHidden secondReadout a b (a+b) -
      logit firstHidden firstHidden (fun i => scaled (P i))
        secondHidden secondHidden secondReadout a b c := by
  have H : ((13700000000000000:ℤ):ℝ) ≤
      ((integerLogit a b (a+b) - integerLogit a b c : ℤ):ℝ) := by
    exact_mod_cast integer_certificate a b c hc
  have h := div_le_div_of_nonneg_right H (by positivity : 0 ≤ (10:ℝ)^18)
  rw [Int.cast_sub, sub_div, integer_to_real, integer_to_real] at h
  norm_num at h
  exact h

private lemma firstHidden_bound (i : Fin 5) : -(1:ℝ) ≤ firstHidden i ∧ firstHidden i ≤ 1 := by
  fin_cases i <;> norm_num [firstHidden, scaled, A]

/-- Every wrong label is beaten by at least 0.0136. -/
theorem witness_margin (a b c : Fin 5) (hc : c ≠ a+b) :
    (136/10000:ℝ) ≤ logit firstHidden firstHidden firstReadout
      secondHidden secondHidden secondReadout a b (a+b) -
      logit firstHidden firstHidden firstReadout secondHidden secondHidden secondReadout a b c := by
  let g := (firstHidden a + firstHidden b)^2
  let δ := (firstReadout (a+b) - scaled (P (a+b))) - (firstReadout c - scaled (P c))
  have hg : 0 ≤ g := sq_nonneg _
  have Hg : g ≤ 4 := by
    have ha := firstHidden_bound a
    have hb := firstHidden_bound b
    have hh : 0 ≤ (2 - (firstHidden a + firstHidden b)) *
        (2 + (firstHidden a + firstHidden b)) := mul_nonneg (by linarith [ha.2,hb.2])
      (by linarith [ha.1,hb.1])
    dsimp [g]
    nlinarith only [hh]
  have hδ : -(1/50000:ℝ) ≤ δ := by
    dsimp [δ]
    linarith [(readout_error (a+b)).1, (readout_error c).2]
  have hErr : -(8/100000:ℝ) ≤ g*δ := calc
    -(8/100000:ℝ) = 4 * (-(1/50000:ℝ)) := by norm_num
    _ ≤ g * (-(1/50000:ℝ)) := mul_le_mul_of_nonpos_right Hg (by norm_num)
    _ ≤ g * δ := mul_le_mul_of_nonneg_left hδ hg
  have he :
      logit firstHidden firstHidden firstReadout secondHidden secondHidden secondReadout a b (a+b) -
      logit firstHidden firstHidden firstReadout secondHidden secondHidden secondReadout a b c =
      (logit firstHidden firstHidden (fun i => scaled (P i)) secondHidden secondHidden secondReadout a b (a+b) -
      logit firstHidden firstHidden (fun i => scaled (P i)) secondHidden secondHidden secondReadout a b c) + g*δ := by
    dsimp only [logit, g, δ]
    ring
  rw [he]
  linarith only [rational_margin a b c hc, hErr]

/-- Certified lower bound on the actual minimum margin of the witness. -/
theorem witness_minMargin : (136/10000:ℝ) ≤
    minMargin firstHidden firstHidden firstReadout secondHidden secondHidden secondReadout :=
  le_minMargin_of _ _ _ _ _ _ witness_margin

theorem secondReadout_not_pure : ¬ PureReadout secondReadout := by
  intro h
  have H := minMargin_nonpos firstHidden firstHidden firstReadout
    secondHidden secondHidden secondReadout firstReadout_pure h
  linarith only [witness_minMargin, H]

/-- The purity condition on both readouts in §4.2 is sharp. -/
theorem exists_single_pure_separator :
    ∃ u₁ v₁ w₁ u₂ v₂ w₂ : Fin 5 → ℝ, PureReadout w₁ ∧ ¬ PureReadout w₂ ∧
      (136/10000:ℝ) ≤ minMargin u₁ v₁ w₁ u₂ v₂ w₂ :=
  ⟨firstHidden, firstHidden, firstReadout, secondHidden, secondHidden, secondReadout,
    firstReadout_pure, secondReadout_not_pure, witness_minMargin⟩

#print axioms exists_single_pure_separator
end Sharpness
end MAIS.O59

