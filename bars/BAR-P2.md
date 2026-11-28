# BAR-P2 — a universal symmetry-built formula for the partner (sealed before any run)

## In plain words
BAR-P1 HOLD: the partner is a local identity of the whole U(2)-invariant Einstein family, with coefficients polynomial in the family
parameters (seatP/family_partner_{1,2}.pkl, INFERRED family-wide; proved on 3 members). A formula built from the U(2) symmetry with
FIXED numerical coefficients, valid on every family member at once, would be the mechanism. Requiring one formula for the whole
family is what makes this a test and not a fit (S7's loose Page-only fit had x-dependent coefficients and passed even with fake
ingredients).

## Dictionary (fixed here)
Tensors built only from the four u(2) Killing one-forms (xi central; Z0, Z1, Z2 the su(2) triple, commuting or not), their
derivatives dK, Hodge duals *dK, twist forms i_U *dV for all ordered pairs, and the metric, by symmetric products and contractions,
total Killing degree <= 4 (degree counts K and dK each as 1), with trace removed; coefficients are rational numbers that do NOT
depend on the family member. Scalar factors are allowed only as products of Killing inner products g(K_i, K_j) inside the degree cap.
Tensors are projected to cells (1,0) and (2,0) in the partner sector with the S6 pipeline conventions.

## Items (scored by the lead from seatP/P2.json; FAILED otherwise)
- **P2-ctrl:** the same dictionary and fitting code recover K(xi; Z0) in cell (1,0) and the polarised H2 = K_s(Z0, Z1; xi) in
  cell (2,0) with family-independent coefficients, on all 3 proved members.
- **P2-null (fake ingredient, doctrine #103):** replacing one Killing field by a non-Killing invariant vector field of the same
  symmetry type (e.g. Z0 -> f(x) Z0 with f non-constant) must NOT produce a family-independent fit (no solution, or residual > 1e-6
  on a held-out member).
- **P2 (prediction):** there exists a family-independent rational combination of dictionary elements whose projections equal the
  family partner (both cells, up to one overall member-dependent scale per cell allowed only if that scale is itself a Killing
  scalar polynomial) on the 3 proved members AND on 2 held-out members not used in the fit (exact equality in Q(member)).
  FAILED if no such combination exists within the degree-4 dictionary.
- **P2-x (descriptive):** the simplest formula found (fewest terms), its structure (which pairs are non-commuting; role of the CKY
  forms Y+-), and whether it reproduces the S^4 / CP^2 quartic partners of RESULT-S6.

## Output
seatP/P2.json: {"ctrl": {...}, "null": {...}, "P2": {"found": bool, "terms": [...], "coeffs": [...], "heldout": {...}}, "x": {...}}
