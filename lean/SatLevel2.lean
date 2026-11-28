import Mathlib

/-!
# SatCasimir: the finite arithmetic behind the 2n Lambda level (PAGE lane K, v18_saturation)

Source: <LAB>/vectors/v18_saturation/PROOF-SAT.md, Section 2 ("which irreducibles sit at 2n Lambda").
On a symmetric space Delta_L / Lambda = 2 Cas_B(lambda). The statements below are the Diophantine steps that
single out the irreducibles at the level 2n Lambda:

* CP^2 (n = 4): for SU(3) highest weight (p,q), 2 Cas_B = 2 (p^2 + q^2 + pq + 3p + 3q)/9, so the level 8 Lambda is
  p^2 + q^2 + pq + 3p + 3q = 36.
* S^n: TT harmonics of level k have Delta_L / Lambda = (k (k + n - 1) + 2 (n - 1))/(n - 1); with m = n - 1 the level
  2n Lambda is k (k + m) + 2 m = 2 (m + 1) m.
* S^2 x S^2 (n = 4): l1 (l1 + 1) + l2 (l2 + 1) = 8.
-/

theorem sat_cp2_level (p q : ℕ) (h : p ^ 2 + q ^ 2 + p * q + 3 * p + 3 * q = 36) :
    (p = 4 ∧ q = 1) ∨ (p = 1 ∧ q = 4) := by
  have hp : p ≤ 5 := by nlinarith
  have hq : q ≤ 5 := by nlinarith
  interval_cases p <;> interval_cases q <;> first | omega | simp_all

theorem sat_sphere_level (m k : ℕ) (h : k * (k + m) + 2 * m = 2 * (m + 1) * m) : k = m := by
  rcases lt_trichotomy k m with hlt | heq | hgt
  · obtain ⟨d, rfl⟩ : ∃ d, m = k + d + 1 := ⟨m - k - 1, by omega⟩
    exfalso
    nlinarith [Nat.zero_le (k * d), Nat.zero_le (d * d), Nat.zero_le (k * k)]
  · exact heq
  · obtain ⟨d, rfl⟩ : ∃ d, k = m + d + 1 := ⟨k - m - 1, by omega⟩
    exfalso
    nlinarith [Nat.zero_le (m * d), Nat.zero_le (d * d), Nat.zero_le (m * m)]

theorem sat_s2s2_level (a b : ℕ) (h : a * (a + 1) + b * (b + 1) = 8) :
    (a = 1 ∧ b = 2) ∨ (a = 2 ∧ b = 1) := by
  have ha : a ≤ 2 := by nlinarith
  have hb : b ≤ 2 := by nlinarith
  interval_cases a <;> interval_cases b <;> first | omega | simp_all
