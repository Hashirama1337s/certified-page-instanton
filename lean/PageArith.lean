import Mathlib

/-!
# PageArith: the finite arithmetic steps in the proof that the Page instanton has exactly one negative TT mode

Source: `paper.md` of the certified-page-instanton package (Sections 2, 3.1, 3.2, 3.3, 4.2, 4.3) and the lab proof
note `proofs/PROOF-PAGE.md` (ingredient A1, Lemma G, Lemma S, Section 3). Units: Lambda = 1.

What is checked here: only the steps of that proof that are statements about finitely many rational or real
numbers. What is NOT checked here: the interval (ball-arithmetic) certificates, the cell decomposition, and the
analytic lemmas. Those stay computer-assisted certificates and written proofs.

* `page_nu_bracket`: the quartic nu^4 + 4 nu^3 - 6 nu^2 + 12 nu - 3 changes sign between the two rationals printed by
  `rq_x.py` (5634031/20000000 = 0.28170155 and 7042539/25000000 = 0.28170156).
* `page_quartic_increasing`: the quartic is strictly increasing on x >= 0, so its root in (0,1) is unique.
* `page_lemmaS_closed_form_lt_two`: the closed form of the Rayleigh quotient of x in Lemma S is below 2 for every
  nu in (0,1).
* `page_lemmaS_bounds`: the printed rational bounds of that quotient lie strictly between 4/3 and 2.
* `page_gauge_window`: a scalar eigenvalue lambda in (4/3, 2) gives a gauge eigenvalue lambda - 2 in (-2/3, 0).
* `page_thresholds`: the order of the exact thresholds used in Section 3.3.
* `page_tight_window`: the tight enclosure of the second certificate lies inside (-33/20, -13/8).
* `page_tail_closed_form`: with alpha >= 0.535788318 and c0 <= 8.698550677 (the printed certified bounds), the
  closed form alpha j (j+1) - c0 is positive for every real j >= 4.
* `page_low_cells`, `page_cells_upto_four`, `page_cells_below_four`: spin j = n/2 has n + 5 cells (q runs from
  -j-2 to j+2); spins 0, 1/2, 1 give 18 cells, spins up to 4 give 81, spins below 4 give 68.
* `page_count`: the final sum (2*0 + 1) * 1 = 1.
-/

theorem page_nu_bracket :
    ((5634031 / 20000000 : ℝ) ^ 4 + 4 * (5634031 / 20000000 : ℝ) ^ 3 - 6 * (5634031 / 20000000 : ℝ) ^ 2
        + 12 * (5634031 / 20000000 : ℝ) - 3 < 0) ∧
    (0 < (7042539 / 25000000 : ℝ) ^ 4 + 4 * (7042539 / 25000000 : ℝ) ^ 3 - 6 * (7042539 / 25000000 : ℝ) ^ 2
        + 12 * (7042539 / 25000000 : ℝ) - 3) := by
  constructor <;> norm_num

theorem page_quartic_increasing (x y : ℝ) (hx : 0 ≤ x) (hxy : x < y) :
    x ^ 4 + 4 * x ^ 3 - 6 * x ^ 2 + 12 * x - 3 < y ^ 4 + 4 * y ^ 3 - 6 * y ^ 2 + 12 * y - 3 := by
  have hy : 0 < y := lt_of_le_of_lt hx hxy
  have hd : 0 < y - x := sub_pos.mpr hxy
  have hB : 0 < y ^ 3 + y ^ 2 * x + y * x ^ 2 + x ^ 3 + 4 * (y ^ 2 + y * x + x ^ 2) - 6 * (y + x) + 12 := by
    have h1 : 0 ≤ y ^ 3 := by positivity
    have h2 : 0 ≤ y ^ 2 * x := by positivity
    have h3 : 0 ≤ y * x ^ 2 := by positivity
    have h4 : 0 ≤ x ^ 3 := by positivity
    nlinarith [sq_nonneg (y - 1), sq_nonneg (x - 1), sq_nonneg (y + x - 1), mul_nonneg hx hy.le]
  nlinarith [mul_pos hd hB]

theorem page_lemmaS_closed_form_lt_two (x : ℝ) (h0 : 0 < x) (h1 : x < 1) :
    2 * (x ^ 4 + 6 * x ^ 2 - 15) / (3 * (x ^ 2 + 1) * (3 * x ^ 2 - 5)) < 2 := by
  have hx2 : x ^ 2 < 1 := by nlinarith
  have hx2p : 0 < x ^ 2 := by positivity
  have hd : 3 * (x ^ 2 + 1) * (3 * x ^ 2 - 5) < 0 := by nlinarith
  rw [div_lt_iff_of_neg hd]
  nlinarith [mul_pos hx2p hx2p]

theorem page_lemmaS_bounds : (4 / 3 : ℝ) < 1.883019097 ∧ (1.883019253 : ℝ) < 2 := by
  constructor <;> norm_num

theorem page_gauge_window (lam : ℝ) (h1 : 4 / 3 < lam) (h2 : lam < 2) : -2 / 3 < lam - 2 ∧ lam - 2 < 0 := by
  constructor <;> linarith

theorem page_thresholds :
    (-33 / 20 : ℝ) < -13 / 8 ∧ (-13 / 8 : ℝ) < -2 / 3 ∧ (-2 / 3 : ℝ) < -7 / 20 ∧ (-7 / 20 : ℝ) < -11 / 100 ∧
    (-11 / 100 : ℝ) < 0 ∧ (0 : ℝ) < 1 / 10 ∧ (1 / 10 : ℝ) < 3 / 10 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> norm_num

theorem page_tight_window :
    (-33 / 20 : ℝ) < -1.6299009178729902 ∧ (-1.6299009178729897 : ℝ) < -13 / 8 := by
  constructor <;> norm_num

theorem page_tail_closed_form (a c j : ℝ) (ha : 0.535788318 ≤ a) (hc : c ≤ 8.698550677) (hj : 4 ≤ j) :
    0 < a * (j * (j + 1)) - c := by
  have hjj : 20 ≤ j * (j + 1) := by nlinarith
  have ha0 : 0 ≤ a - 0.535788318 := by linarith
  have h20 : 0 ≤ j * (j + 1) - 20 := by linarith
  nlinarith [mul_nonneg ha0 h20]

theorem page_low_cells : (∑ n ∈ Finset.range 3, (n + 5)) = 18 := by
  decide

theorem page_cells_upto_four : (∑ n ∈ Finset.range 9, (n + 5)) = 81 := by
  decide

theorem page_cells_below_four : (∑ n ∈ Finset.range 8, (n + 5)) = 68 := by
  decide

theorem page_count : (2 * 0 + 1) * 1 = 1 := by
  norm_num
