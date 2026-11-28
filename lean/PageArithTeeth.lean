import Mathlib

/-!
# PageArithTeeth: control for PageArith.lean. This file MUST FAIL `lab.py lean`.

The statement moves the start of the closed-form tail from spin 4 to spin 7/2. It is false: with the printed
certified bounds, 0.535788318 * (7/2) * (9/2) - 8.698550677 is negative (about -0.26), which is why the proof treats
the cells of spin 7/2 one by one. The proof script of the true statement must not close this one.
-/

theorem page_tail_closed_form_wrong (a c j : ℝ) (ha : 0.535788318 ≤ a) (hc : c ≤ 8.698550677) (hj : 7 / 2 ≤ j) :
    0 < a * (j * (j + 1)) - c := by
  have hjj : 63 / 4 ≤ j * (j + 1) := by nlinarith
  have ha0 : 0 ≤ a - 0.535788318 := by linarith
  have h20 : 0 ≤ j * (j + 1) - 63 / 4 := by linarith
  nlinarith [mul_nonneg ha0 h20]
