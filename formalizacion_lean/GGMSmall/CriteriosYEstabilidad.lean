-- Formalización en Lean 4.28.0: Criterios AICc/EBIC y estabilidad StARS

def aiccDenomValid (n p k : Nat) : Prop :=
  p + k + 1 < n

theorem aicc_invalid_when_p_ge_n (n p k : Nat) (h : n ≤ p) :
    ¬ aiccDenomValid n p k := by
  simp [aiccDenomValid]
  omega

theorem ebic_penalty_monotone (k logP g1 g2 : Nat) (hg : g1 ≤ g2) :
    4 * g1 * k * logP ≤ 4 * g2 * k * logP :=
  Nat.mul_le_mul_right logP (Nat.mul_le_mul_right k (Nat.mul_le_mul_left 4 hg))

theorem sq_nonneg_int (z : Int) : 0 ≤ z * z := by
  by_cases hz : 0 ≤ z
  · exact Int.mul_nonneg hz hz
  · have hzn : z ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos hzn hzn

theorem four_mul_le_sq_add_int (x y : Int) : 4 * x * y ≤ (x + y) * (x + y) := by
  have hsq : 0 ≤ (x - y) * (x - y) := sq_nonneg_int (x - y)
  have hxy : y * x = x * y := Int.mul_comm y x
  have h4 : 4 * x * y = 4 * (x * y) := Int.mul_assoc 4 x y
  have hid : (x + y) * (x + y) - 4 * x * y = (x - y) * (x - y) := by
    rw [h4, Int.add_mul, Int.mul_add, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_sub, hxy]
    omega
  omega

theorem stars_instability_bound (c B : Int) :
    4 * c * (B - c) ≤ B * B := by
  have h := four_mul_le_sq_add_int c (B - c)
  have hsum : c + (B - c) = B := by omega
  rw [hsum] at h
  exact h
