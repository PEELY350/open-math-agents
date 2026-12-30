import OMAStatements.S_mo_47076

open scoped Matrix.Norms.L2Operator
open Matrix Complex OMA.S_mo_47076

private noncomputable def ma : Matrix (Fin 3) (Fin 3) ℂ :=
  !![0, 2 * I, 0; -2 * I, 0, I; 0, -I, 0]
private noncomputable def mb : Matrix (Fin 3) (Fin 3) ℂ :=
  !![0, 2 * I, 0; -2 * I, 0, -1 - I; 0, -1 + I, 0]
private noncomputable def E0 : Matrix (Fin 3) (Fin 3) ℂ :=
  !![(58/13 : ℂ), 0, ⟨-15/26, -59/26⟩; 0, (469/52 : ℂ), 0;
     ⟨-15/26, 59/26⟩, 0, (297/52 : ℂ)]

private lemma expr_E0 : expression ma mb (Real.log 2) ⟨-12/13, -5/13⟩ = E0 := by
  have hc : Real.cosh (Real.log 2) = 5/4 := by
    rw [Real.cosh_eq, Real.exp_neg, Real.exp_log (by norm_num)]; norm_num
  have hs : Real.sinh (Real.log 2) = 3/4 := by
    rw [Real.sinh_eq, Real.exp_neg, Real.exp_log (by norm_num)]; norm_num
  rw [expression, hc, hs]
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [ma, mb, E0, Matrix.mul_apply, Fin.sum_univ_three, Complex.ext_iff] <;> norm_num

private lemma E0_bound : ‖E0‖ ≤ 14641/1600 := by
  rw [Matrix.cstar_norm_def]
  refine ContinuousLinearMap.opNorm_le_bound _ (by norm_num) fun x => ?_
  set y := WithLp.ofLp x
  have h1 : ∑ i, ‖(E0 *ᵥ y) i‖ ^ 2 ≤ (14641/1600 : ℝ) ^ 2 * ∑ i, ‖y i‖ ^ 2 := by
    simp only [Fin.sum_univ_three, Matrix.mulVec, dotProduct, E0, Complex.sq_norm, Complex.normSq_apply]
    simp [Matrix.cons_val', Complex.mul_re, Complex.mul_im]
    set a := (y 0).re; set b := (y 0).im; set c := (y 2).re; set d := (y 2).im
    nlinarith [sq_nonneg (a - c), sq_nonneg (a + c), sq_nonneg (b - d), sq_nonneg (b + d),
      sq_nonneg (a - d), sq_nonneg (a + d), sq_nonneg (b - c), sq_nonneg (b + c),
      sq_nonneg (y 1).re, sq_nonneg (y 1).im]
  have h2 : ‖Matrix.toEuclideanCLM (n := Fin 3) (𝕜 := ℂ) E0 x‖ ^ 2 ≤ (14641/1600 * ‖x‖) ^ 2 := by
    rw [EuclideanSpace.norm_sq_eq, mul_pow, EuclideanSpace.norm_sq_eq]; simpa [y] using h1
  exact (pow_le_pow_iff_left₀ (norm_nonneg _) (by positivity) (by norm_num)).mp h2

private lemma scale {A : Type} [NonUnitalCStarAlgebra A] (c : ℂ) (a b : A) (t : ℝ) (w : ℂ) :
    expression (c • a) (c • b) t w = (c ^ 2) • expression a b t w := by
  simp only [expression, smul_mul_smul_comm, smul_add, smul_smul]
  congr 1 <;> [ring_nf; (congr 1 <;> ring_nf)]

private lemma lower (t σ : ℝ) (hσ : σ = 1 ∨ σ = -1) :
    14641 / 1600 < ‖expression ma mb t (σ : ℂ)‖ := by
  have h3 : |Real.sinh t| < Real.cosh t := by
    rw [abs_lt]; constructor <;> nlinarith [Real.sinh_lt_cosh t, Real.cosh_pos t, Real.cosh_sq t]
  have hpos : 0 < 11 * Real.cosh t + σ * 6 * Real.sinh t := by
    rcases hσ with rfl | rfl <;> rw [abs_lt] at h3 <;> nlinarith
  have hs2 : σ ^ 2 = 1 := by rcases hσ with rfl | rfl <;> norm_num
  have hlt : 14641 / 1600 < |11 * Real.cosh t + σ * 6 * Real.sinh t| := by
    rw [abs_of_pos hpos]; nlinarith [Real.cosh_sq t, sq_nonneg (6 * Real.cosh t + σ * 11 * Real.sinh t)]
  have h11 : (expression ma mb t (σ : ℂ)) 1 1 = ((11 * Real.cosh t + σ * 6 * Real.sinh t : ℝ) : ℂ) := by
    simp [expression, ma, mb, Matrix.mul_apply, Fin.sum_univ_three, Complex.conj_ofReal]
    ring_nf; simp [Complex.I_sq]; ring
  have hle : ‖(expression ma mb t (σ : ℂ)) 1 1‖ ≤ ‖expression ma mb t (σ : ℂ)‖ := by
    have h := Matrix.l2_opNorm_mulVec (expression ma mb t (σ : ℂ)) (EuclideanSpace.single 1 1)
    rw [EuclideanSpace.norm_single, norm_one, mul_one] at h
    exact (le_of_eq (by simp)).trans ((PiLp.norm_apply_le _ 1).trans h)
  rw [h11, Complex.norm_real, Real.norm_eq_abs] at hle
  exact hlt.trans_le hle

theorem OMA.disproof : ¬ (type_of% @OMA.S_mo_47076.main) := by
  intro h
  have hw0 : ‖(⟨-12/13, -5/13⟩ : ℂ)‖ = 1 := by
    have : ‖(⟨-12/13, -5/13⟩ : ℂ)‖ ^ 2 = 1 := by rw [Complex.sq_norm, Complex.normSq_apply]; norm_num
    nlinarith [norm_nonneg (⟨-12/13, -5/13⟩ : ℂ)]
  have hc : ‖((40/121 : ℝ) : ℂ) ^ 2‖ = 1600/14641 := by
    rw [norm_pow, Complex.norm_real, Real.norm_eq_abs]; norm_num
  have hsc : IsSelfAdjoint ((40/121 : ℝ) : ℂ) := by
    rw [IsSelfAdjoint, Complex.star_def, Complex.conj_ofReal]
  have hsa : IsSelfAdjoint ma := by
    rw [IsSelfAdjoint, Matrix.star_eq_conjTranspose]; ext i j; fin_cases i <;> fin_cases j <;> simp [ma]
  have hsb : IsSelfAdjoint mb := by
    rw [IsSelfAdjoint, Matrix.star_eq_conjTranspose]; ext i j; fin_cases i <;> fin_cases j <;> simp [mb] <;> ring
  obtain ⟨t, w, hw, hle⟩ := h (Matrix (Fin 3) (Fin 3) ℂ) _ _ (hsc.smul hsa) (hsc.smul hsb)
    ⟨Real.log 2, ⟨-12/13, -5/13⟩, hw0, by rw [scale, norm_smul, hc, expr_E0]; nlinarith [E0_bound]⟩
  rw [scale, norm_smul, hc] at hle
  rcases hw with rfl | rfl
  · have := lower t 1 (Or.inl rfl); push_cast at this; nlinarith
  · have := lower t (-1) (Or.inr rfl); push_cast at this; nlinarith
