import Mathlib

/-!
# SatCasimirTeeth: control for SatCasimir.lean. This file MUST FAIL `lab.py lean`.
The statement drops the second solution (p,q) = (1,4) of p^2 + q^2 + pq + 3p + 3q = 36, so it is false.
-/

theorem sat_cp2_level_wrong (p q : ℕ) (h : p ^ 2 + q ^ 2 + p * q + 3 * p + 3 * q = 36) :
    p = 4 ∧ q = 1 := by
  have hp : p ≤ 5 := by nlinarith
  have hq : q ≤ 5 := by nlinarith
  interval_cases p <;> interval_cases q <;> first | omega | simp_all
