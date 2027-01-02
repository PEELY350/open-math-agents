import OMAStatements.S_mo_392310_c2

namespace OMA.S_mo_392310_c2

private lemma empty_of_blocked {I : Instance} (h : blocked I) : lattice I = ∅ := by
  obtain ⟨i, hi, hb⟩ := h
  exact Set.eq_empty_iff_forall_notMem.mpr fun _ hx => hb.not_ge (by simpa [hi] using hx i)

private lemma parity_iff {I : Instance} (ha : ∀ i j, I.A i j = 0 ∨ I.A i j = 1) (v : Bool) :
    correct I v ↔ (blocked I ∧ v = false) ∨ (I.n = 0 ∧ ¬ blocked I ∧ v = true) := by
  have ec (s : Finset (Fin I.n → ℤ)) (hs : lattice I = ↑s) :
      correct I v ↔ s.card % 2 = v.toNat :=
    ⟨fun ⟨_, ht, hv⟩ => Finset.coe_injective (ht.trans hs) ▸ hv, fun hv => ⟨s, hs.symm, hv⟩⟩
  by_cases h : blocked I
  · rw [ec ∅ (by simpa using empty_of_blocked h)]; cases v <;> simp [h]
  by_cases hn : I.n = 0
  · have : IsEmpty (Fin I.n) := hn ▸ inferInstance
    rw [ec {0} (by
      ext x; simp only [Finset.coe_singleton, Set.mem_singleton_iff]
      exact ⟨fun _ => Subsingleton.elim _ _, fun _ i => by
        simpa using le_of_not_gt fun hi => h ⟨i, isEmptyElim, hi⟩⟩)]
    cases v <;> simp [h, hn]
  · let B := ∑ i, ⌈I.b i⌉₊
    let f : ℕ → Fin I.n → ℤ := fun k _ => ↑(B + k)
    have hinf : (lattice I).Infinite :=
      (Set.infinite_range_of_injective fun _ _ he => by
        simpa [f] using congrFun he ⟨0, Nat.pos_of_ne_zero hn⟩).mono fun _ ⟨k, hk⟩ => hk ▸ fun i => by
        have hnn (j) : 0 ≤ (I.A i j : ℝ) * (f k j : ℝ) := by
          rcases ha i j with hj | hj <;> simp [hj, f]; positivity
        by_cases hi : 0 < I.b i
        · obtain ⟨j, hj⟩ : ∃ j, I.A i j ≠ 0 := by by_contra! hz; exact h ⟨i, hz, hi⟩
          refine le_trans ?_ (Finset.single_le_sum (fun l _ => hnn l) (Finset.mem_univ j))
          rw [(ha i j).resolve_left hj, Int.cast_one, one_mul]
          exact (Nat.le_ceil _).trans (by
            change (⌈I.b i⌉₊ : ℝ) ≤ (((B + k : ℕ) : ℤ) : ℝ)
            exact_mod_cast (Finset.single_le_sum (f := fun l => ⌈I.b l⌉₊)
              (fun _ _ => Nat.zero_le _) (Finset.mem_univ i)).trans (Nat.le_add_right B k))
        · exact (le_of_not_gt hi).trans (Finset.sum_nonneg fun j _ => hnn j)
    simp only [h, hn, false_and, or_self, iff_false]
    rintro ⟨s, hs, _⟩; exact hinf (hs ▸ s.finite_toSet)

private def rows (m : ℕ) : Instance := ⟨m, 1, Matrix.of fun _ _ => 1, fun _ => 1⟩

private lemma rows_region (m : ℕ) (x : Fin 1 → ℝ) :
    x ∈ region (rows m) ↔ ∀ _ : Fin m, 1 ≤ x 0 := by
  change (∀ _ : Fin m, 1 ≤ ∑ k : Fin 1, ((1 : ℤ) : ℝ) * x k) ↔ _
  simp

private lemma rows_integral (m : ℕ) : integralPolyhedron (rows m) := by
  apply Set.Subset.antisymm
  · intro x hx
    have h := (rows_region m x).mp hx
    have hmem (a : ℤ) (ha : ∀ _ : Fin m, 1 ≤ a) : (fun _ : Fin 1 => (a : ℝ)) ∈
        (fun z : Fin 1 → ℤ => fun k => (z k : ℝ)) '' lattice (rows m) :=
      ⟨fun _ => a, fun i => by simpa [rows] using ha i, rfl⟩
    have hf := hmem ⌊x 0⌋ fun i => Int.le_floor.mpr (by simpa using h i)
    have hc := hmem ⌈x 0⌉ fun i => by exact_mod_cast (h i).trans (Int.le_ceil _)
    have hx_eq : x = fun _ => x 0 := funext fun i => congrArg x (Subsingleton.elim i 0)
    rw [hx_eq]
    apply segment_subset_convexHull hf hc
    by_cases hfl : (⌊x 0⌋ : ℝ) = ⌈x 0⌉
    · have : x 0 = ⌊x 0⌋ := le_antisymm ((Int.le_ceil _).trans_eq hfl.symm) (Int.floor_le _)
      exact ⟨1, 0, by norm_num, by norm_num, by norm_num, by ext; simp [this]⟩
    · have hd : 0 < (⌈x 0⌉ : ℝ) - ⌊x 0⌋ :=
        sub_pos.mpr (lt_of_le_of_ne ((Int.floor_le _).trans (Int.le_ceil _)) hfl)
      exact ⟨(⌈x 0⌉ - x 0) / (⌈x 0⌉ - ⌊x 0⌋), (x 0 - ⌊x 0⌋) / (⌈x 0⌉ - ⌊x 0⌋),
        div_nonneg (sub_nonneg.mpr (Int.le_ceil _)) hd.le,
        div_nonneg (sub_nonneg.mpr (Int.floor_le _)) hd.le,
        by field_simp; ring, by ext; field_simp; ring⟩
  · exact convexHull_min (fun _ ⟨_, hz, rfl⟩ => hz) fun x hx y hy a b ha hb hab =>
      (rows_region m _).mpr fun i => by
        calc (1 : ℝ) = a * 1 + b * 1 := by simpa using hab.symm
          _ ≤ a * x 0 + b * y 0 :=
            add_le_add (mul_le_mul_of_nonneg_left ((rows_region m x).mp hx i) ha)
              (mul_le_mul_of_nonneg_left ((rows_region m y).mp hy i) hb)

private lemma rows_tu (m : ℕ) : (rows m).A.IsTotallyUnimodular := by
  intro k f g _ _
  match k with
  | 0 => exact ⟨1, by simp⟩
  | 1 => exact ⟨1, by rw [Matrix.det_fin_one]; rfl⟩
  | _ + 2 =>
    exact ⟨0, by
      rw [SignType.coe_zero, eq_comm]
      exact Matrix.det_zero_of_row_eq (show (0 : Fin _) ≠ 1 by simp) rfl⟩

end OMA.S_mo_392310_c2

open OMA.S_mo_392310_c2 Turing

theorem OMA.solution : type_of% @OMA.S_mo_392310_c2.main := by
  intro p literal integral tu e _
  let I := rows (p.eval 1)
  have hi : I ∈ inputs p literal integral tu :=
    ⟨le_rfl, fun _ _ => Or.inr rfl, by simp [I, rows],
      fun _ => (Finset.card_filter_le _ _).trans (by decide),
      fun _ => rows_integral _, fun _ => rows_tu _⟩
  have bad (v : Bool) (hv : correct I v) : False := by
    rcases (parity_iff (fun _ _ => Or.inr rfl) v).mp hv with ⟨⟨_, hz, _⟩, _⟩ | h
    · exact one_ne_zero (hz 0)
    · exact one_ne_zero h.1
  refine ⟨?_, ?_, fun _ hj => parity_iff hj.2.1, fun D hd hn => ?_⟩
  · rintro ⟨_, _, _, run⟩
    obtain ⟨_, _, _, _, _, v, _, hv⟩ := run I hi
    exact bad v hv
  · rintro ⟨_, _, _, run⟩
    exact bad _ (run I hi)
  · have need (J) (hj : J ∈ D) (v) (hv : correct J v) : blocked J :=
      ((parity_iff (hd hj).2.1 v).mp hv).elim And.left fun b => ((hn J hj).ne' b.1).elim
    refine ⟨⟨fun ⟨_, _, _, run⟩ J hj => by
        obtain ⟨_, _, _, _, _, v, _, hv⟩ := run J hj; exact need J hj v hv,
      fun hb => ⟨1, fun q _ => if q = 0 then some (1, .write (some false)) else none, 1,
        fun J hj => ⟨1, by simp, ⟨1, (Tape.mk₁ ((e J).map some)).write (some false)⟩,
          rfl, rfl, false, rfl, ∅, by simp [empty_of_blocked (hb J hj)], rfl⟩⟩⟩,
      ⟨fun ⟨_, _, _, run⟩ J hj => need J hj _ (run J hj),
      fun hb => ⟨fun _ => .const false, 1, fun _ => Nat.zero_le _,
        fun J hj => ⟨∅, by simp [empty_of_blocked (hb J hj)], rfl⟩⟩⟩⟩
