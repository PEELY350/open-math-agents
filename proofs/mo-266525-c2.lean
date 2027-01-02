import OMAStatements.S_mo_266525_c2
import Mathlib.Analysis.SpecialFunctions.Gamma.BohrMollerup
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
-- Source: https://mathoverflow.net/questions/266525 (#429359, #429368)
open Real Filter Topology Finset OMA.S_mo_266525_c2
namespace P
lemma st {x : ℝ} (h : 0 < x) : fourth (x + 1) = x^4 / (x + 1/2)^4 * fourth x := by
  rw [fourth, fourth, add_right_comm x, Gamma_add_one h.ne', Gamma_add_one (by positivity), mul_div_mul_comm, mul_pow, div_pow]
open Complex in
lemma sr (n : ℕ) : (correction (n + 1 : ℝ) : ℂ) = 9/64 * Complex.Gamma (9/7) * regularizedHGFunCoeff uppers lowers n := by
  induction n with
  | zero =>
    simp [regularizedHGFunCoeff, uppers, lowers, correction, fourth, ← Gamma_ofReal]
    have h : Complex.Gamma (9/7) ≠ 0 := Gamma_ne_zero_of_re_pos (by norm_num)
    rw [show (5/2 : ℂ) = 1 + 2⁻¹ + 1 by norm_num, Complex.Gamma_add_one _ (by norm_num)]; field_simp; norm_num
  | succ n ih =>
    rw [regularizedHGFunCoeff_add_one, ← mul_assoc, ← ih, Nat.cast_succ, correction, correction, st (by positivity)]
    · simp [uppers, lowers]
      have hn : (n : ℂ) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero n
      have h : 9 + 7 * (n : ℂ) ≠ 0 := by exact_mod_cast (show 9 + 7 * n ≠ 0 by omega)
      field_simp; ring
    simp [lowers]; refine ⟨fun h => ?_, fun h => ?_, fun h => ?_⟩
    all_goals (have e := congrArg re h; norm_num at e; linarith [Nat.cast_nonneg (α := ℝ) n])
lemma mp {x : ℝ} (h : 0 < x) : Gamma (x + 1/2)^4 ≤ x^2 * Gamma x^4 := by
  have m := convexOn_log_Gamma.2 (Set.mem_Ioi.mpr h) (Set.mem_Ioi.mpr (show 0 < x + 1 by positivity)) (show (0 : ℝ) ≤ 1/2 by norm_num) (show (0 : ℝ) ≤ 1/2 by norm_num) (by norm_num)
  have g := Gamma_pos_of_pos h
  have j := Gamma_pos_of_pos (show 0 < x + 1/2 by positivity)
  rw [← log_le_log_iff (by positivity) (by positivity)]
  simp only [smul_eq_mul, Function.comp_apply, show 1/2 * x + 1/2 * (x + 1) = x + 1/2 by ring, Gamma_add_one h.ne', log_mul h.ne' g.ne'] at m
  rw [log_mul (by positivity) (by positivity), log_pow, log_pow, log_pow]; linarith
lemma bd {x : ℝ} (h : 0 ≤ x) : 1 ≤ (x + 1)^2 * fourth (x + 1) ∧ (x + 1/2)^2 * fourth (x + 1) ≤ 1 := by
  have a := mp (show 0 < x + 1/2 by positivity); rw [show x + 1/2 + 1/2 = x + 1 by ring] at a
  have g := Gamma_pos_of_pos (show 0 < x + 1 + 1/2 by positivity)
  rw [fourth, div_pow, ← mul_div_assoc, ← mul_div_assoc, one_le_div (by positivity), div_le_one (by positivity)]
  refine ⟨mp (by positivity), ?_⟩
  rw [add_right_comm x, Gamma_add_one (s := x + 1/2) (by positivity), mul_pow]
  linarith [mul_le_mul_of_nonneg_left a (sq_nonneg (x + 1/2))]
noncomputable def E (x : ℝ) := 9 / (320 * x^5)
lemma dl {x : ℝ} (h : 0 < x) : correction (x + 1) ≤ E x - E (x + 1) := by
  have a := (le_div_iff₀' (by positivity)).mpr (bd h.le).2
  rw [correction, E, E]
  apply le_trans (div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left a (by positivity)) (by positivity))
  field_simp; rw [← sub_nonneg]; ring_nf; positivity
noncomputable def c (n : ℕ) := correction (n + 1 : ℝ)
lemma tl (n : ℕ) (h : 1 ≤ n) : HasSum c (∑' k, c k) ∧ ∑' k, c k - ∑ k ∈ range n, c k ∈ Set.Icc 0 (E n) := by
  have a (i : ℕ) : 0 ≤ c i := by unfold c correction fourth; positivity
  have b (m : ℕ) : ∑ i ∈ range m, c (i + n) ≤ E n := by
    refine (sum_le_sum fun i _ => dl (x := (↑(i + n) : ℝ)) (by exact_mod_cast (show 0 < i + n by omega))).trans ?_
    have z := sum_range_sub' (fun i => E (↑(i + n))) m
    simp only [add_right_comm _ 1 n, Nat.cast_succ, zero_add] at z; rw [z]
    exact sub_le_self _ (by unfold E; positivity)
  have s := ((summable_nat_add_iff (f := c) n).mp (summable_of_sum_range_le (fun i => a _) b)).hasSum
  have l := ((hasSum_nat_add_iff' n).mpr s).tendsto_sum_nat
  exact ⟨s, ge_of_tendsto' l fun _ => sum_nonneg fun _ _ => a _, le_of_tendsto' l b⟩
noncomputable def R (x : ℝ) := (10 * (x + 1)^2 - 6 * (x + 1) + 5/4) * fourth (x + 1)
lemma bn : Tendsto (fun n : ℕ => R n) atTop (𝓝 10) := by
  have h := (tendsto_atTop_add_const_right _ 1 (tendsto_natCast_atTop_atTop (R := ℝ))).const_div_atTop 11
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le (by simpa using h.const_sub 10) (by simpa using h.const_add 10)
  all_goals
    intro n; obtain ⟨a, b⟩ := bd (Nat.cast_nonneg (α := ℝ) n); simp only [R]
    have j : 0 ≤ 10 * ((n : ℝ) + 1)^2 - 6 * (n + 1) + 5/4 := by ring_nf; positivity
  refine le_trans ?_ (mul_le_mul_of_nonneg_left ((div_le_iff₀' (by positivity)).mpr a) j)
  swap
  refine le_trans (mul_le_mul_of_nonneg_left ((le_div_iff₀' (by positivity)).mpr b) j) ?_
  all_goals (field_simp; rw [← sub_nonneg]; ring_nf; positivity)
end P
open P
theorem OMA.solution : type_of% @OMA.S_mo_266525_c2.main := by
  have u : value = 10 - 84/π^2 - ∑' k, c k := by
    rw [value, Complex.regularizedHGFun, FormalMultilinearSeries.sum, ← tsum_mul_left]
    simp [c, Complex.regularizedHGFunSeries_coeff, ← sr, ← Complex.ofReal_tsum]
  rw [u]; refine ⟨?_, fun n h => ?_⟩
  swap
  · obtain ⟨a, b⟩ := (tl n h).2; unfold E at b; unfold c at a b ⊢; unfold approxSum; constructor <;> linarith
  apply (hasSum_iff_tendsto_nat_of_nonneg (fun i => by
    have : 0 ≤ (i : ℝ) + 1 - 1/2 := by linarith [Nat.cast_nonneg (α := ℝ) i]
    positivity) _).mpr
  refine ((bn.sub_const _).sub (tl 1 le_rfl).1.tendsto_sum_nat).congr fun n => ?_
  have r : R 0 = 84/π^2 := by
    simp only [R, fourth, zero_add, Gamma_one, add_comm (1 : ℝ) (1/2), Gamma_add_one (s := 1/2) (by norm_num),
      Gamma_one_half_eq, div_pow, mul_pow, show √π^4 = π^2 by rw [show 4 = 2 * 2 by rfl, pow_mul, sq_sqrt pi_pos.le]]
    ring
  have w := sum_range_sub (fun i => R i) n; rw [Nat.cast_zero, r] at w
  rw [← w, ← sum_sub_distrib]
  refine sum_congr rfl fun i _ => ?_
  rw [Nat.cast_succ, R, R, c, correction, st (by positivity), fourth]; field_simp; ring
