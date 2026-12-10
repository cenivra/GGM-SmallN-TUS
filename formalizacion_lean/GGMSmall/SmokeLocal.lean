theorem add_zero_local (n : Nat) : n + 0 = n := Nat.add_zero n
theorem symm_eq_local {A : Type} {x y : A} (h : x = y) : y = x := h.symm
