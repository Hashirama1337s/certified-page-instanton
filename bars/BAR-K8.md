# BAR-K8 — is the exact Delta_L = 8 Lambda double eigenvalue on CLW our hidden symmetry K(A;B)? (sealed before any run)

## In plain words
Seat W found, unprompted, a double TT eigenvalue at Delta_L / Lambda = 8.000000 in CLW's torus-invariant sector (seatW report,
oddity 5). In the PAGE raid we found K(A;B) = tf[A (.) i_A dB] - 2 tf[A (.) i_B dA] + tf[B (.) i_A dA] (A, B commuting Killing
one-forms) is TT with Delta_L K = 8 Lambda K on every Einstein metric tested (Page, Bianchi IX family, SdS, Kerr-dS). LOOT-PAGE
listed CLW as a "where else" target. On CLW the torus gives two commuting Killing fields xi_1, xi_2; K(A;A) = 0 identically, so
the prediction is exactly two tensors, K(xi_1; xi_2) and K(xi_2; xi_1): a double eigenvalue. CLW is not explicit and not
cohomogeneity one, so this is the first test of K on a metric known only numerically and with no extra symmetry.

## Items (scored by the lead from seatW/K8.json; FAILED otherwise)
- **K8-ctrl:** the same K code on S^2 x S^2 (product of round spheres, Lambda = 1 normalisation as used) returns tensors with
  || Delta_L K - 8 Lambda K || / || K || < 1e-8 or K = 0 identically (report which); on CP^2 (Fubini-Study, toric) the same.
- **K8-null:** K built from A = xi_1 and B = f * xi_2 with f a non-constant smooth invariant function (e.g. f = x1 in moment
  coordinates) is NOT an 8 Lambda eigentensor: relative residual > 1e-2.
- **K8a (identity on CLW, pointwise):** on seat W's M = 30 Bach-class metric, K(xi_1; xi_2) and K(xi_2; xi_1) are nonzero,
  trace-free and divergence-free, and || Delta_L K - 8 Lambda K ||_{L2} / || K ||_{L2} < 1e-4 (background residual is 1.75e-6;
  the bar allows derivative amplification). FAILED if either residual > 1e-3.
- **K8b (spectral identification):** the two numerical 8 Lambda TT eigentensors of the invariant sector lie in span{K(xi_1;xi_2),
  K(xi_2;xi_1)}: L2 projection defect < 1e-3 for each. And the two K tensors are linearly independent (Gram determinant ratio
  > 1e-3). Prediction: HOLDS.
- **K8c (parity):** under x1 <-> x2, K(xi_1;xi_2) <-> K(xi_2;xi_1), so the even and odd combinations each carry one 8 Lambda mode.
  Prediction: HOLDS.
- **K8d (descriptive):** on the Kahler side, is K(xi_1;xi_2) J-invariant, J-anti-invariant, or mixed (J the complex structure
  of g_K)? Report the fractions.

## Output
seatW/K8.json: {"K8_ctrl": {...}, "K8_null": {"resid": f}, "K8a": {"resid12": f, "resid21": f, "tf": f, "div": f},
"K8b": {"defects": [f, f], "gram_ratio": f}, "K8c": {...}, "K8d": {...}}
