# BAR-H5 — does the hidden symmetry climb dimensions? mu = 2n Lambda (sealed before any new run)

## In plain words
T1 (PROOF-K, two referees): in 4D, two commuting Killing fields build K with Delta_L K = 8 Lambda K. REFEREE-K2's UNSEALED side run
(refereeK2/, labelled after the fact) found on Kerr-AdS5, among the 27 quartic terms tf[U (.) i_W i_V *dX] in three commuting Killing
fields, a >= 3-dim space of TT tensors with Delta_L = 10 Lambda. This bar seals the general prediction: in dimension n with
n - 2 commuting Killing fields, the analogous tensors (one Killing one-form times i_{V_1}...i_{V_{n-3}} *dW, trace-free) contain
TT eigentensors with Delta_L = 2n Lambda, and this holds on EVERY Einstein n-manifold with such a torus, not only Kerr-AdS.

## Items (scored by the lead from seatH/H5.json; FAILED otherwise)
- **H5-ctrl:** the same scan code in 4D (2 commuting fields, 8 cubic terms) finds exactly a 1-dim TT eigenspace at 8 Lambda
  (= K(A;B) up to scale and the A<->B relation) on Kerr-dS at two points.
- **H5-null:** at mu = (2n - 1) Lambda and (2n + 1) Lambda the scan finds NO TT solution in 5D (residual > 1e-6 relative).
- **H5a (exact 5D family):** on Kerr-AdS5 (two independent rotations, Lambda < 0), the 10 Lambda solution space is computed exactly
  modulo the linear relations among the 27 terms; coefficients rational (or in a stated simple field); dimension reported.
  Holds at >= 3 holdout points to 1e-20 relative (40-digit arithmetic).
- **H5b (universality, 5D):** the SAME rational combinations are TT with Delta_L = 10 Lambda on a second, structurally different
  Einstein 5-manifold with three commuting Killing fields: S^2 x S^3 with radii giving Ric = Lambda g (Lambda > 0; commuting fields:
  one rotation of S^2, two of S^3), checked at >= 3 points, and nonzero there. Prediction: HOLDS.
- **H5c (6D):** the analogue in 6D with 4 commuting Killing fields on S^3 x S^3 (Einstein, equal radii) and on one more 6D Einstein
  metric of the seat's choice (e.g. Kerr-AdS6 or S^2 x S^2 x S^2 if it has enough commuting fields) has TT eigentensors at 12 Lambda.
  Prediction: HOLDS.
- **H5-x (descriptive):** a closed formula for the n-dimensional tensor (the analogue of K's (1, -2, 1) pattern), and whether the
  "only non-gauge direction" mechanism (PROOF-K Sec 3) explains 2n Lambda.

## Output
seatH/H5.json: {"ctrl": {...}, "null": {"9": f, "11": f}, "H5a": {"dim": int, "basis": [...], "holdout_resid": f},
"H5b": {"resid": f, "norm": f}, "H5c": {...}, "x": {...}}
