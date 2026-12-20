import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Fin.Tuple.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Push
import Mathlib.Tactic.FinCases

/-! MAIS-O59(i), §4.2: exactly pure centred readouts cannot give positive margin. -/

namespace MAIS.O59
open Finset
open scoped BigOperators

inductive Frequency where
  | one | two
  deriving DecidableEq

/-- Angle increment for the two nontrivial real Fourier classes on C₅. -/
noncomputable def frequencyStep : Frequency → ℝ
  | .one => 2 * Real.pi / 5
  | .two => 4 * Real.pi / 5

private noncomputable def wave (k : Frequency) (a b : ℝ) (j : ℤ) : ℝ :=
  a * Real.cos ((j : ℝ) * frequencyStep k) + b * Real.sin ((j : ℝ) * frequencyStep k)

private lemma wave_period (k : Frequency) (a b : ℝ) (j : ℤ) :
    wave k a b (j + 5) = wave k a b j := by
  unfold wave
  push_cast
  cases k
  · have hh : ((j : ℝ) + 5) * frequencyStep .one = (j : ℝ) * frequencyStep .one + 2 * Real.pi := by
      simp only [frequencyStep]; ring
    rw [hh, Real.cos_add_two_pi, Real.sin_add_two_pi]
  · have hh : ((j : ℝ) + 5) * frequencyStep .two =
        ((j : ℝ) * frequencyStep .two + 2 * Real.pi) + 2 * Real.pi := by
      simp only [frequencyStep]; ring
    rw [hh, Real.cos_add_two_pi, Real.cos_add_two_pi,
      Real.sin_add_two_pi, Real.sin_add_two_pi]

private lemma wave_neighbors (k : Frequency) (a b : ℝ) (j : ℤ) :
    wave k a b (j - 1) + wave k a b (j + 1) =
      2 * Real.cos (frequencyStep k) * wave k a b j := by
  unfold wave
  push_cast
  rw [sub_mul, add_mul, one_mul, Real.cos_add, Real.cos_sub, Real.sin_add, Real.sin_sub]
  ring

private noncomputable def total (f : ℤ → ℝ) : ℝ := f 0 + f 1 + f 2 + f 3 + f 4

private lemma sum_wave (k : Frequency) (a b : ℝ) : total (wave k a b) = 0 := by
  have p := wave_period k a b (-1)
  have q := wave_period k a b 0
  norm_num at p q
  have h0 := wave_neighbors k a b 0
  have h1 := wave_neighbors k a b 1
  have h2 := wave_neighbors k a b 2
  have h3 := wave_neighbors k a b 3
  have h4 := wave_neighbors k a b 4
  norm_num at h0 h1 h2 h3 h4
  rw [← p] at h0
  rw [q] at h4
  have hc : Real.cos (frequencyStep k) < 1 := by
    have H := Real.cos_lt_cos_of_nonneg_of_le_pi (by positivity : 0 ≤ (0:ℝ))
      (show frequencyStep k ≤ Real.pi by cases k <;> simp only [frequencyStep] <;> linarith [Real.pi_pos])
      (show 0 < frequencyStep k by cases k <;> simp only [frequencyStep] <;> positivity)
    simpa using H
  have he : (2 * Real.cos (frequencyStep k) - 2) * total (wave k a b) = 0 := by
    unfold total
    linear_combination -(h0 + h1 + h2 + h3 + h4)
  exact (mul_eq_zero.mp he).resolve_left (by linarith)

-- Cyclic adjacency is self-adjoint, and the two waves have different eigenvalues.
private lemma orthogonal (a b d e : ℝ) :
    total (fun j => wave .one a b j * wave .two d e j) = 0 := by
  let f := wave .one a b
  let g := wave .two d e
  have p := wave_period .one a b (-1)
  have q := wave_period .one a b 0
  have r := wave_period .two d e (-1)
  have s := wave_period .two d e 0
  norm_num at p q r s
  change f 4 = f (-1) at p
  change f 5 = f 0 at q
  change g 4 = g (-1) at r
  change g 5 = g 0 at s
  have F (j : ℤ) : f (j-1) + f (j+1) = 2 * Real.cos (frequencyStep .one) * f j :=
    wave_neighbors .one a b j
  have G (j : ℤ) : g (j-1) + g (j+1) = 2 * Real.cos (frequencyStep .two) * g j :=
    wave_neighbors .two d e j
  have H (j : ℤ) : (f (j-1) + f (j+1)) * g j - f j * (g (j-1) + g (j+1)) =
      (2 * Real.cos (frequencyStep .one) - 2 * Real.cos (frequencyStep .two)) * (f j * g j) := by
    rw [F, G]; ring
  have h0 := H 0
  have h1 := H 1
  have h2 := H 2
  have h3 := H 3
  have h4 := H 4
  norm_num at h0 h1 h2 h3 h4
  rw [← p, ← r] at h0
  rw [q, s] at h4
  have hc : Real.cos (frequencyStep .two) < Real.cos (frequencyStep .one) := by
    apply Real.cos_lt_cos_of_nonneg_of_le_pi <;> simp only [frequencyStep] <;> linarith [Real.pi_pos]
  have he : (2 * Real.cos (frequencyStep .one) - 2 * Real.cos (frequencyStep .two)) *
      total (fun j => f j * g j) = 0 := by
    unfold total
    linear_combination -(h0 + h1 + h2 + h3 + h4)
  exact (mul_eq_zero.mp he).resolve_left (by linarith)

private lemma total_fin (f : ℤ → ℝ) :
    (∑ i : Fin 5, f (i.val : ℤ)) = total f := by
  simp [Fin.sum_univ_succ, total, add_assoc]

private def Opposite (f g : Fin 5 → ℝ) : Prop :=
  ∀ i j, i ≠ j → (f i - f j) * (g i - g j) < 0

private def AllWin (f g : Fin 5 → ℝ) : Prop :=
  ∀ i, ∃ a b : ℝ, 0 ≤ a ∧ 0 ≤ b ∧
    ∀ j, j ≠ i → a * f j + b * g j < a * f i + b * g i

private lemma opposite_of_allWin {f g : Fin 5 → ℝ} (h : AllWin f g) : Opposite f g := by
  intro i j hij
  obtain ⟨a,b,ha,hb,hi⟩ := h i
  obtain ⟨c,d,hc,hd,hj⟩ := h j
  have hi' : 0 < a * (f i - f j) + b * (g i - g j) := by
    linarith [hi j hij.symm]
  have hj' : c * (f i - f j) + d * (g i - g j) < 0 := by
    linarith [hj i hij]
  by_contra! hprod
  rcases le_or_gt 0 (f i - f j) with hf | hf
  · rcases eq_or_lt_of_le hf with hz | hp
    · rcases le_or_gt 0 (g i - g j) with hg | hg
      · rw [← hz, mul_zero, zero_add] at hj'
        exact (not_lt_of_ge (mul_nonneg hd hg)) hj'
      · rw [← hz, mul_zero, zero_add] at hi'
        exact (not_lt_of_ge (mul_nonpos_of_nonneg_of_nonpos hb hg.le)) hi'
    · have hg := nonneg_of_mul_nonneg_right hprod hp
      exact (not_lt_of_ge (add_nonneg (mul_nonneg hc hf) (mul_nonneg hd hg))) hj'
  · have hg := nonpos_of_mul_nonneg_right hprod hf
    exact (not_lt_of_ge (add_nonpos (mul_nonpos_of_nonneg_of_nonpos ha hf.le)
      (mul_nonpos_of_nonneg_of_nonpos hb hg))) hi'

-- Opposite strict ranking would give a negative centred cross-product sum.
private lemma not_allWin_different (a b d e : ℝ) :
    ¬ AllWin (fun i => wave .one a b i.val) (fun i => wave .two d e i.val) := by
  intro h
  let f : Fin 5 → ℝ := fun i => wave .one a b i.val
  let g : Fin 5 → ℝ := fun i => wave .two d e i.val
  have ho : Opposite f g := opposite_of_allWin h
  have hf : ∑ i, f i = 0 := (total_fin _).trans (sum_wave .one a b)
  have hg : ∑ i, g i = 0 := (total_fin _).trans (sum_wave .two d e)
  have hfg : ∑ i, f i * g i = 0 := (total_fin _).trans (orthogonal a b d e)
  let D := fun i j : Fin 5 => (f i - f j) * (g i - g j)
  have hD (i j : Fin 5) : D i j ≤ 0 := by
    by_cases h : i = j
    · simp [D,h]
    · exact (ho i j h).le
  have hneg : ∑ i, ∑ j, D i j < 0 := by
    apply Finset.sum_neg'
    · exact fun i _ => Finset.sum_nonpos (fun j _ => hD i j)
    · refine ⟨0, mem_univ _, ?_⟩
      exact Finset.sum_neg' (fun j _ => hD 0 j)
        ⟨1, mem_univ _, ho 0 1 (by decide)⟩
  have he : ∑ i, ∑ j, D i j = 0 := by
    have H (i : Fin 5) : ∑ j, D i j = 5 * (f i * g i) := by
      simp only [D, sub_mul, mul_sub, Finset.sum_sub_distrib,
        ← Finset.mul_sum, ← Finset.sum_mul, hg, hf, hfg]
      simp
      ring
    simp only [H, ← Finset.mul_sum, hfg, mul_zero]
  linarith

private lemma common_halfplane (a b d e : ℝ) :
    ∃ x y : ℝ, (x ≠ 0 ∨ y ≠ 0) ∧ x*a+y*b ≤ 0 ∧ x*d+y*e ≤ 0 := by
  by_cases h : a = 0 ∧ b = 0
  · rcases h with ⟨rfl,rfl⟩
    by_cases hd : d = 0 ∧ e = 0
    · rcases hd with ⟨rfl,rfl⟩
      exact ⟨1,0,Or.inl one_ne_zero,by norm_num,by norm_num⟩
    · exact ⟨-e,d,by
        by_contra! hh
        exact hd ⟨hh.2, by linarith [hh.1]⟩,by ring_nf; exact le_rfl,
        by ring_nf; exact le_rfl⟩
  · rcases le_or_gt (-b*d + a*e) 0 with he | he
    · exact ⟨-b,a,by
        by_contra! hh
        exact h ⟨hh.2, by linarith [hh.1]⟩,by ring_nf; exact le_rfl,he⟩
    · exact ⟨b,-a,by
        by_contra! hh
        exact h ⟨by linarith [hh.2],hh.1⟩,by ring_nf; exact le_rfl,by linarith⟩

private lemma wave_mod (k : Frequency) (a b : ℝ) (j : ℤ)
    (h₁ : -1 ≤ j) (h₂ : j ≤ 8) :
    wave k a b (j % 5) = wave k a b j := by
  interval_cases j <;> norm_num
  · simpa using wave_period k a b (-1)
  · simpa using (wave_period k a b 0).symm
  · simpa using (wave_period k a b 1).symm
  · simpa using (wave_period k a b 2).symm
  · simpa using (wave_period k a b 3).symm

private def label (j : ℤ) : Fin 5 :=
  ⟨(j % 5).toNat, by omega⟩

private lemma label_val (j : ℤ) : ((label j).val : ℤ) = j % 5 := by
  simp [label, Int.toNat_of_nonneg (Int.emod_nonneg _ (by decide : (5:ℤ) ≠ 0))]

private lemma winsNeighbors (k : Frequency) (a b : ℝ) (i : Fin 5)
    (h : ∀ j : Fin 5, wave k a b j.val ≤ wave k a b i.val) :
    wave k a b ((i.val : ℤ) - 1) ≤ wave k a b i.val ∧
    wave k a b ((i.val : ℤ) + 1) ≤ wave k a b i.val := by
  have H (j : ℤ) (h₁ : -1 ≤ j) (h₂ : j ≤ 8) := h (label j)
  constructor
  · have hh := H ((i.val : ℤ) - 1) (by omega) (by omega)
    rw [label_val, wave_mod k a b _ (by omega) (by omega)] at hh
    exact hh
  · have hh := H ((i.val : ℤ) + 1) (by omega) (by omega)
    rw [label_val, wave_mod k a b _ (by omega) (by omega)] at hh
    exact hh

private noncomputable def radial (k : Frequency) (a b : ℝ) (j : ℤ) : ℝ :=
  wave k a b j

private noncomputable def tangent (k : Frequency) (a b : ℝ) (j : ℤ) : ℝ :=
  -a * Real.sin ((j : ℝ)*frequencyStep k) + b * Real.cos ((j : ℝ)*frequencyStep k)

private lemma wave_sub_one (k : Frequency) (a b : ℝ) (j : ℤ) :
    wave k a b (j-1) =
      Real.cos (frequencyStep k) * radial k a b j - Real.sin (frequencyStep k) * tangent k a b j := by
  simp only [wave, radial, tangent, Int.cast_sub, Int.cast_one, sub_mul, one_mul,
    Real.cos_sub, Real.sin_sub]
  ring

private lemma wave_add_one (k : Frequency) (a b : ℝ) (j : ℤ) :
    wave k a b (j+1) =
      Real.cos (frequencyStep k) * radial k a b j + Real.sin (frequencyStep k) * tangent k a b j := by
  simp only [wave, radial, tangent, Int.cast_add, Int.cast_one, add_mul, one_mul,
    Real.cos_add, Real.sin_add]
  ring

private lemma dot_rotate (k : Frequency) (a b d e : ℝ) (j : ℤ) :
    radial k a b j * radial k d e j + tangent k a b j * tangent k d e j =
      a*d + b*e := by
  unfold radial wave tangent
  linear_combination (a*d+b*e) * Real.sin_sq_add_cos_sq ((j : ℝ)*frequencyStep k)

private lemma one_angle :
    0 < 1 - Real.cos (frequencyStep .one) ∧
    1 - Real.cos (frequencyStep .one) < Real.sin (frequencyStep .one) := by
  have hp := Real.pi_pos
  have hC : 0 < Real.cos (frequencyStep .one) :=
    Real.cos_pos_of_mem_Ioo ⟨by simp [frequencyStep]; linarith, by simp [frequencyStep]; linarith⟩
  have hS : 0 < Real.sin (frequencyStep .one) :=
    Real.sin_pos_of_pos_of_lt_pi (by simp [frequencyStep]; linarith) (by simp [frequencyStep]; linarith)
  have hc : Real.cos (frequencyStep .one) < 1 := by
    have H := Real.cos_lt_cos_of_nonneg_of_le_pi (by norm_num : 0 ≤ (0:ℝ))
      (show frequencyStep .one ≤ Real.pi by simp [frequencyStep]; linarith)
      (show 0 < frequencyStep .one by simp [frequencyStep]; linarith)
    simpa using H
  refine ⟨by linarith, ?_⟩
  have h : 0 < Real.cos (frequencyStep .one) * (1 - Real.cos (frequencyStep .one)) :=
    mul_pos hC (by linarith)
  have hs := Real.sin_sq_add_cos_sq (frequencyStep .one)
  by_contra! hh
  have z := mul_nonneg (sub_nonneg.mpr hh) (show 0 ≤ 1 - Real.cos (frequencyStep .one) + Real.sin (frequencyStep .one) by linarith)
  nlinarith

private lemma narrow {r s x y : ℝ} (hr : 0 < r) (hs : r < s)
    (hl : -(r*x) ≤ s*y) (hu : s*y ≤ r*x)
    (hne : x ≠ 0 ∨ y ≠ 0) : 0 < x ∧ |y| < x := by
  have hx : 0 ≤ x := by
    by_contra! hh
    linarith [mul_neg_of_pos_of_neg hr hh]
  have hy : s * |y| ≤ r*x := by
    rcases le_or_gt 0 y with t | t
    · rwa [abs_of_nonneg t]
    · rw [abs_of_neg t]
      linarith
  have xpos : 0 < x := by
    by_contra! h
    have h₀ : x = 0 := le_antisymm h hx
    have y₀ : y = 0 := by
      by_contra hh
      have hh' := mul_pos (hr.trans hs) (abs_pos.mpr hh)
      rw [h₀, mul_zero] at hy
      linarith
    exact hne.elim (fun h => h h₀) (fun h => h y₀)
  exact ⟨xpos, by
    by_contra! h
    have h₁ := mul_le_mul_of_nonneg_left h (hr.trans hs).le
    have h₂ := mul_lt_mul_of_pos_right hs xpos
    linarith⟩

-- Two nonzero directions in one vertex's closed normal cone have positive dot product.
private lemma positive_dot_of_same_cone (j : ℤ) (a b d e : ℝ)
    (hab : a ≠ 0 ∨ b ≠ 0) (hde : d ≠ 0 ∨ e ≠ 0)
    (ha₁ : wave .one a b (j-1) ≤ wave .one a b j)
    (ha₂ : wave .one a b (j+1) ≤ wave .one a b j)
    (hd₁ : wave .one d e (j-1) ≤ wave .one d e j)
    (hd₂ : wave .one d e (j+1) ≤ wave .one d e j) :
    0 < a*d + b*e := by
  have H (u v : ℝ) (hne : u ≠ 0 ∨ v ≠ 0)
      (hl : wave .one u v (j-1) ≤ wave .one u v j)
      (hr : wave .one u v (j+1) ≤ wave .one u v j) :
      0 < radial .one u v j ∧ |tangent .one u v j| < radial .one u v j := by
    rw [wave_sub_one, show wave .one u v j = radial .one u v j from rfl] at hl
    rw [wave_add_one, show wave .one u v j = radial .one u v j from rfl] at hr
    apply narrow one_angle.1 one_angle.2
    · linarith
    · linarith
    · by_contra! h
      have hh := dot_rotate .one u v u v j
      rw [h.1, h.2] at hh
      rcases hne with hn | hn
      · nlinarith [sq_pos_of_ne_zero hn, sq_nonneg v]
      · nlinarith [sq_pos_of_ne_zero hn, sq_nonneg u]
  have q₁ := H a b hab ha₁ ha₂
  have q₂ := H d e hde hd₁ hd₂
  rw [← dot_rotate .one a b d e j]
  have h := mul_lt_mul'' q₁.2 q₂.2 (abs_nonneg _) (abs_nonneg _)
  rw [← abs_mul] at h
  linarith [neg_abs_le (tangent .one a b j * tangent .one d e j)]

private lemma not_allWin_one (a b d e : ℝ) :
    ¬ AllWin (fun i => wave .one a b i.val) (fun i => wave .one d e i.val) := by
  intro h
  obtain ⟨x,y,hne,hx,hy⟩ := common_halfplane a b d e
  obtain ⟨i,_,hi⟩ := Finset.exists_max_image (Finset.univ : Finset (Fin 5))
    (fun i => wave .one x y i.val) Finset.univ_nonempty
  have hmax := winsNeighbors .one x y i (fun j => hi j (mem_univ j))
  obtain ⟨u,v,hu,hv,hw⟩ := h i
  let A := u*a+v*d
  let B := u*b+v*e
  have he (j : Fin 5) : wave .one A B j.val =
      u * wave .one a b j.val + v * wave .one d e j.val := by
    unfold A B wave
    ring
  have hs (j : Fin 5) (hj : j ≠ i) : wave .one A B j.val < wave .one A B i.val := by
    simpa only [he] using hw j hj
  have hn : A ≠ 0 ∨ B ≠ 0 := by
    by_contra! hh
    have hj : label ((i.val : ℤ)+1) ≠ i := by
      intro hj
      have hh := label_val ((i.val : ℤ)+1)
      rw [hj] at hh
      omega
    have hc := hs _ hj
    unfold wave at hc
    simp [hh] at hc
  have hN := winsNeighbors .one A B i (fun j => by
    by_cases hj : j = i
    · simp [hj]
    · exact (hs j hj).le)
  have hp := positive_dot_of_same_cone i.val x y A B hne hn hmax.1 hmax.2 hN.1 hN.2
  have hz : x*A+y*B = u*(x*a+y*b)+v*(x*d+y*e) := by unfold A B; ring
  rw [hz] at hp
  exact (not_lt_of_ge (add_nonpos (mul_nonpos_of_nonneg_of_nonpos hu hx)
    (mul_nonpos_of_nonneg_of_nonpos hv hy))) hp

private def doubleLabel (i : Fin 5) : Fin 5 := label (2 * (i.val : ℤ))

private lemma doubleLabel_bijective : Function.Bijective doubleLabel := by decide

private lemma at_doubleLabel (a b : ℝ) (i : Fin 5) :
    wave .two a b i.val = wave .one a b (doubleLabel i).val := by
  unfold doubleLabel
  rw [label_val, wave_mod .one _ _ _ (by omega) (by omega)]
  unfold wave
  push_cast
  have hh : (i.val : ℝ) * frequencyStep .two = 2 * (i.val : ℝ) * frequencyStep .one := by
    simp only [frequencyStep]; ring
  rw [hh]

private lemma allWin_swap {f g : Fin 5 → ℝ} (h : AllWin f g) : AllWin g f := by
  intro i
  obtain ⟨a,b,ha,hb,hh⟩ := h i
  refine ⟨b,a,hb,ha,fun j hj => ?_⟩
  simpa only [add_comm] using hh j hj

private lemma allWin_relabel {f g : Fin 5 → ℝ} {p : Fin 5 → Fin 5}
    (hp : Function.Bijective p) (h : AllWin (f ∘ p) (g ∘ p)) : AllWin f g := by
  intro i
  obtain ⟨i',rfl⟩ := hp.surjective i
  obtain ⟨a,b,ha,hb,hh⟩ := h i'
  refine ⟨a,b,ha,hb,fun j hj => ?_⟩
  obtain ⟨j',rfl⟩ := hp.surjective j
  exact hh j' (fun h => hj (congrArg p h))

/-- The arithmetic mean of the five output coefficients. -/
noncomputable def readoutMean (w : Fin 5 → ℝ) : ℝ := (∑ i, w i) / 5

/-- After centring, the readout is supported on just one nontrivial real Fourier class.
The cosine and sine coefficients may vanish, and their normalization is immaterial. -/
def PureReadout (w : Fin 5 → ℝ) : Prop :=
  ∃ (k : Frequency) (a b : ℝ), ∀ i : Fin 5,
    w i - readoutMean w = a * Real.cos ((i.val : ℝ) * frequencyStep k) +
      b * Real.sin ((i.val : ℝ) * frequencyStep k)

/-- A sine/cosine linear combination at a nontrivial frequency is already centred. -/
theorem pureReadout_wave (k : Frequency) (a b : ℝ) :
    PureReadout (fun i => a * Real.cos ((i.val : ℝ) * frequencyStep k) +
      b * Real.sin ((i.val : ℝ) * frequencyStep k)) := by
  have H := (total_fin (wave k a b)).trans (sum_wave k a b)
  simp only [wave, Int.cast_natCast] at H
  refine ⟨k, a, b, fun i => ?_⟩
  rw [readoutMean, H, zero_div, sub_zero]

/-- Width-two quadratic logits on cyclic addition; Fin 5 addition is modulo five. -/
noncomputable def logit (u₁ v₁ w₁ u₂ v₂ w₂ : Fin 5 → ℝ) (a b c : Fin 5) : ℝ :=
  (u₁ a + v₁ b)^2 * w₁ c + (u₂ a + v₂ b)^2 * w₂ c

/-- §4.2, in witness form: some wrong label ties or beats the correct one.
Equivalently, the minimum of the 100 margins is nonpositive. -/
theorem no_pure_separator (u₁ v₁ w₁ u₂ v₂ w₂ : Fin 5 → ℝ)
    (h₁ : PureReadout w₁) (h₂ : PureReadout w₂) :
    ∃ a b c : Fin 5, c ≠ a + b ∧
      logit u₁ v₁ w₁ u₂ v₂ w₂ a b (a+b) ≤ logit u₁ v₁ w₁ u₂ v₂ w₂ a b c := by
  obtain ⟨k,a,b,h₁⟩ := h₁
  obtain ⟨l,d,e,h₂⟩ := h₂
  by_contra! h
  have H : AllWin (fun i => wave k a b i.val) (fun i => wave l d e i.val) := by
    intro i
    refine ⟨(u₁ i + v₁ 0)^2, (u₂ i + v₂ 0)^2, sq_nonneg _, sq_nonneg _, ?_⟩
    intro j hj
    have hh := h i 0 j
    rw [add_zero] at hh
    specialize hh hj
    unfold logit at hh
    have he₁ (t : Fin 5) : w₁ t = wave k a b t.val + readoutMean w₁ := by
      have H := h₁ t
      simp only [wave, Int.cast_natCast]
      linarith
    have he₂ (t : Fin 5) : w₂ t = wave l d e t.val + readoutMean w₂ := by
      have H := h₂ t
      simp only [wave, Int.cast_natCast]
      linarith
    rw [he₁, he₁, he₂, he₂] at hh
    linarith
  cases k <;> cases l
  · exact not_allWin_one a b d e H
  · exact not_allWin_different a b d e H
  · exact not_allWin_different d e a b (allWin_swap H)
  · apply not_allWin_one a b d e
    apply allWin_relabel doubleLabel_bijective
    change AllWin (fun i => wave .one a b (doubleLabel i).val)
      (fun i => wave .one d e (doubleLabel i).val)
    simpa only [at_doubleLabel] using H

/-- Index set of all input pairs and incorrect outputs. -/
def wrongLabels : Finset (Fin 5 × Fin 5 × Fin 5) :=
  Finset.univ.filter (fun t => t.2.2 ≠ t.1 + t.2.1)

theorem wrongLabels_card : wrongLabels.card = 100 := by decide

private noncomputable def margins (u₁ v₁ w₁ u₂ v₂ w₂ : Fin 5 → ℝ) : Finset ℝ := by
  classical
  exact wrongLabels.image (fun (a,b,c) =>
    logit u₁ v₁ w₁ u₂ v₂ w₂ a b (a+b) - logit u₁ v₁ w₁ u₂ v₂ w₂ a b c)

private lemma margins_nonempty (u₁ v₁ w₁ u₂ v₂ w₂ : Fin 5 → ℝ) :
    (margins u₁ v₁ w₁ u₂ v₂ w₂).Nonempty := by
  unfold margins
  exact (show wrongLabels.Nonempty from ⟨(0,0,1), by decide⟩).image _

/-- Minimum correct-minus-incorrect logit gap over all 100 comparisons. -/
noncomputable def minMargin (u₁ v₁ w₁ u₂ v₂ w₂ : Fin 5 → ℝ) : ℝ :=
  (margins u₁ v₁ w₁ u₂ v₂ w₂).min' (margins_nonempty u₁ v₁ w₁ u₂ v₂ w₂)

/-- A lower bound on each correct-versus-wrong margin bounds their minimum. -/
theorem le_minMargin_of (u₁ v₁ w₁ u₂ v₂ w₂ : Fin 5 → ℝ) {m : ℝ}
    (h : ∀ a b c, c ≠ a + b → m ≤
      logit u₁ v₁ w₁ u₂ v₂ w₂ a b (a+b) - logit u₁ v₁ w₁ u₂ v₂ w₂ a b c) :
    m ≤ minMargin u₁ v₁ w₁ u₂ v₂ w₂ := by
  classical
  unfold minMargin
  apply Finset.le_min'
  intro x hx
  obtain ⟨⟨a,b,c⟩,hc,rfl⟩ := Finset.mem_image.mp (show x ∈ margins u₁ v₁ w₁ u₂ v₂ w₂ from hx)
  exact h a b c (Finset.mem_filter.mp hc).2

/-- §4.2 phrased in terms of the minimum margin. -/
theorem minMargin_nonpos (u₁ v₁ w₁ u₂ v₂ w₂ : Fin 5 → ℝ)
    (h₁ : PureReadout w₁) (h₂ : PureReadout w₂) :
    minMargin u₁ v₁ w₁ u₂ v₂ w₂ ≤ 0 := by
  classical
  obtain ⟨a,b,c,hc,h⟩ := no_pure_separator u₁ v₁ w₁ u₂ v₂ w₂ h₁ h₂
  let m := logit u₁ v₁ w₁ u₂ v₂ w₂ a b (a+b) - logit u₁ v₁ w₁ u₂ v₂ w₂ a b c
  have hm : m ∈ margins u₁ v₁ w₁ u₂ v₂ w₂ := by
    unfold margins
    exact Finset.mem_image.mpr ⟨(a,b,c), by simp [wrongLabels, hc], rfl⟩
  exact (Finset.min'_le _ _ hm).trans (sub_nonpos.mpr h)

#print axioms wrongLabels_card
#print axioms no_pure_separator
#print axioms minMargin_nonpos
end MAIS.O59

