import OMAReductions.R_oeis_a067730_R1_H2_R1

-- Step oeis-a067730.R1.H2.R1.H1: hypothesis H1 of reduction oeis-a067730.R1.H2.R1
-- Credit: @PEELY350 (Vihaan Naik)
-- H1 is exactly the reduction's own lemma `sparse`.

theorem OMA.solution : OMA.R_oeis_a067730_R1_H2_R1.H1 :=
  fun _ _ hm h => OMA.R_oeis_a067730_R1_H2_R1.sparse hm h
