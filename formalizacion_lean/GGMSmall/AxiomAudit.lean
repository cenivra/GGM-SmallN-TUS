-- Formalización en Lean 4.28.0: Grafos no dirigidos simples y matrices simétricas
-- Proyecto: GGM Small-N TUS

structure SimpleGraphFin (p : Nat) where
  adj : Fin p → Fin p → Bool
  symm : ∀ i j : Fin p, adj i j = adj j i
  loopless : ∀ i : Fin p, adj i i = false

def emptyGraph (p : Nat) : SimpleGraphFin p where
  adj := fun _ _ => false
  symm := fun _ _ => rfl
  loopless := fun _ => rfl

def completeGraph (p : Nat) : SimpleGraphFin p where
  adj := fun i j => i != j
  symm := fun i j => by
    simp [bne, BEq.beq]
    exact eq_comm
  loopless := fun i => by simp

theorem emptyGraph_no_edges (p : Nat) (i j : Fin p) :
    (emptyGraph p).adj i j = false := rfl

theorem completeGraph_off_diag (p : Nat) {i j : Fin p} (h : i ≠ j) :
    (completeGraph p).adj i j = true := by
  simp [completeGraph, h]

structure Precision2x2 where
  a : Int
  b : Int

def isPosDef2x2 (K : Precision2x2) : Prop :=
  K.a > 0 ∧ K.a * K.a - K.b * K.b > 0

theorem posDef2x2_diag_pos (K : Precision2x2) (h : isPosDef2x2 K) : K.a > 0 := h.1

theorem posDef2x2_det_pos (K : Precision2x2) (h : isPosDef2x2 K) : K.a * K.a > K.b * K.b :=
  Int.lt_of_sub_pos h.2

/-
  Formalización en Lean 4.28.0: Métricas de recuperación y casos límite
  Correspondencia con `evaluar_red` en EXP-024 / EXP-025
-/

structure ConfusionCounts where
  tp : Nat
  fp : Nat
  fn : Nat
  tn : Nat

def totalPairs (c : ConfusionCounts) : Nat :=
  c.tp + c.fp + c.fn + c.tn

theorem tp_le_actual_pos (c : ConfusionCounts) : c.tp ≤ c.tp + c.fn :=
  Nat.le_add_right c.tp c.fn

theorem tn_le_actual_neg (c : ConfusionCounts) : c.tn ≤ c.tn + c.fp :=
  Nat.le_add_right c.tn c.fp

/-- F1 multiplicado por denominador: F1 = 2*TP / (2*TP + FP + FN) cuando 2*TP + FP + FN > 0 -/
def f1Num (c : ConfusionCounts) : Nat := 2 * c.tp
def f1Den (c : ConfusionCounts) : Nat := 2 * c.tp + c.fp + c.fn

theorem f1_empty_est (c : ConfusionCounts) (htp : c.tp = 0) :
    f1Num c = 0 := by
  simp [f1Num, htp]

theorem f1_le_one (c : ConfusionCounts) : f1Num c ≤ f1Den c := by
  simp [f1Num, f1Den]
  omega

theorem f1_perfect (c : ConfusionCounts) (hfp : c.fp = 0) (hfn : c.fn = 0) :
    f1Num c = f1Den c := by
  simp [f1Num, f1Den, hfp, hfn]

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


#print axioms emptyGraph_no_edges
#print axioms completeGraph_off_diag
#print axioms posDef2x2_diag_pos
#print axioms posDef2x2_det_pos
#print axioms tp_le_actual_pos
#print axioms tn_le_actual_neg
#print axioms f1_empty_est
#print axioms f1_le_one
#print axioms f1_perfect
#print axioms aicc_invalid_when_p_ge_n
#print axioms ebic_penalty_monotone
#print axioms sq_nonneg_int
#print axioms four_mul_le_sq_add_int
#print axioms stars_instability_bound
