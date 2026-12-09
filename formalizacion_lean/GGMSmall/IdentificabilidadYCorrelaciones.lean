-- Formalización complementaria en Lean 4.28.0: Identificabilidad y dominancia diagonal 2x2
-- Proyecto: GGM Small-N TUS (GGM SMALL)
-- Sin pruebas incompletas ni axiomas adicionales declarados (núcleo Lean 4.28.0 puro).

def isIdentifiable (n p : Nat) : Prop :=
  p + 1 < n

theorem df_ident_nonpos_when_n_le_p (n p : Nat) (h : n ≤ p) :
    ¬ isIdentifiable n p := by
  simp [isIdentifiable]
  omega

def aiccValid (n p k : Nat) : Prop :=
  p + k + 1 < n

theorem aicc_invalid_of_n_le_p_add_k_add_1 (n p k : Nat) (h : n ≤ p + k + 1) :
    ¬ aiccValid n p k := by
  simp [aiccValid]
  omega

private theorem sq_lt_mul_of_nonneg {b a c : Int} (hb : 0 ≤ b) (hba : b < a) (hbc : b < c) :
    b * b < a * c := by
  have h1 : b * b ≤ b * c := Int.mul_le_mul_of_nonneg_left (Int.le_of_lt hbc) hb
  have h2 : b * c < a * c := Int.mul_lt_mul_of_pos_right hba (Int.lt_of_le_of_lt hb hbc)
  exact Int.lt_of_le_of_lt h1 h2

/-- Condición suficiente de dominancia diagonal estricta para una matriz
    simétrica 2x2 `[[a, b], [b, c]]` en enteros. -/
theorem diag_dominance_2x2_spd (a b c : Int)
    (h1 : b < a) (h2 : -b < a)
    (h3 : b < c) (h4 : -b < c) :
    a * c - b * b > 0 := by
  have hlt : b * b < a * c := by
    by_cases hb : 0 ≤ b
    · exact sq_lt_mul_of_nonneg hb h1 h3
    · have hnb : 0 ≤ -b := by omega
      have hsq := sq_lt_mul_of_nonneg hnb h2 h4
      have hneg : (-b) * (-b) = b * b := Int.neg_mul_neg b b
      rw [hneg] at hsq
      exact hsq
  exact Int.sub_pos.mpr hlt

#print axioms df_ident_nonpos_when_n_le_p
#print axioms aicc_invalid_of_n_le_p_add_k_add_1
#print axioms diag_dominance_2x2_spd
