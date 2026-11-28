# BAR-T0 — can two Biquard-Ozuch tensors both point downhill? (sealed before any run)

## In plain words
Biquard and Ozuch built one explicit tensor h1 on the Page metric that points downhill. The metric has a mirror symmetry
(x -> -x in the cohomogeneity coordinate, swapping the two ends), which gives a second tensor h2 = mirror(h1). If some
combination of h1 and h2 points downhill in BOTH independent directions, the Page instanton has at least two negative
modes, and the "exactly one" conjecture is FALSE. This is where the conjecture could break, so we test it first. It costs
minutes. Prediction (sealed): it does NOT break (inconclusive), because we expect exactly one negative mode.

## Fixed inputs
- Metric and nu as in BAR-C (sources/0912.4922v1.txt eqs. 12-15; nu = 0.28170155790877400592).
- h_BO: the tensor of 2310.10109 eq. (23) (h := -omega_-∘J~ from a closed anti-self-dual 2-form omega_- and the conformal
  Kähler structure), projected to divergence-free: h_i0 = TT projection of h_i. The seat derives the closed ASD form and the
  conformal factor f from the metric and cites BO's equations for each step (rendered pages, not the garbled txt).
- Operator L = Delta_L - 2 Lambda (BAR-C convention). m_ij = <L h_i0, h_j0>, G_ij = <h_i0, h_j0> (L^2 inner products with the
  Riemannian volume form).

## Items (scored by verdict_T0.py; FAILED otherwise)
- **T0-ctrl (positive control):** m_11 < 0 with a certified margin (reproduces BO Theorem 7: h_1 destabilises). If m_11 >= 0 the
  instrument is wrong: VOID.
- **T0-null (null):** the same code with f replaced by a constant (the Kähler-Einstein case) must reduce to BO Example 8's formula
  (the seat states which closed form and shows agreement to 1e-20). If not: VOID.
- **T0-indep:** det G > 0 with a certified margin (h_10, h_20 independent). If det G <= 0 at the certified level: INCONCLUSIVE, not a result.
- **T0-main:** the 2x2 generalized problem m v = mu G v has two negative eigenvalues (both certified < 0)
  -> N_TT >= 2: COUNTEREXAMPLE to Shi-Turiaci's conjecture (then BAR-C C2 must also show >= 2, or an instrument is wrong).
  Otherwise -> INCONCLUSIVE; record the certified eigenvalues of the 2x2 problem.
  - Prediction (sealed): INCONCLUSIVE (exactly one certified negative eigenvalue of the 2x2 problem). The prediction FAILS if two are negative.
- Every certified number: interval arithmetic, quadrature with a rigorous error bound (or exact symbolic integration),
  threshold = the stated sign with margin > 1e-15 relative to the enclosure width.

## What counts as new content
T0-main (no one has tested a second destabilising direction; PRIOR-ART-B1). T0-ctrl and T0-null are instrument controls.

## Seats and fences
Seat A builds T0 together with BAR-C (A). Same fences as BAR-C. Output: results/T0.json with the fields named in verdict_T0.py.
