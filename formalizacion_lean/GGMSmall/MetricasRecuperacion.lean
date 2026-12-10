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
