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
