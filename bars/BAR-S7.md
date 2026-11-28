# BAR-S7 — the second hidden structure: what builds the 8 partner modes? (sealed before any mechanism search)

## In plain words
All 16 exact mu = 6 (Delta_L = 8 Lambda) TT modes of the Page metric are now proved. Eight are K(A;B), a cubic formula in two
commuting Killing fields (RESULT-S6). The other eight, the "partners" P1 (cell (1,0)) and P2 (cell (2,0)), are exact rational
closed forms (seat/closed_PAGE_1_P.pkl, closed_PAGE_2_P.pkl; denominators (1-x^2)(1-nu^2 x^2)^k PU with PU the numerator of
Page's U) but are NOT built from Killing fields up to degree 6. On S^4 and CP^2 the corresponding partners ARE Killing-built.
Something the Page metric has beyond its isometries makes them. This bar seals where we expect to find it.

## Hypotheses (sealed; any may fail)
- **G1 (conformal Killing-Yano):** the Page metric is Type D and conformally Kähler, so it carries a conformal Killing-Yano 2-form Y
  (equivalently the Kähler form of the conformally related Kähler metric, rescaled). The partners are built from Y (and *Y, dY, its
  associated Killing field) together with the U(2) Killing fields, polynomially, e.g. a K-type formula with one Killing field
  replaced by a Y-contraction. Prediction: G1 spans all 8 partners.
- **G2 (Killing tensor):** built from the rank-2 Killing tensor Y∘Y (or the Carter-type Killing tensor of the Type D structure).
- **G3 (symmetry operator):** the partners are the image of the K(A;B) modes under a second-order symmetry operator of Delta_L
  that exists because of the Type D / conformally Kähler structure (an operator S with [S, Delta_L] = 0 mapping cell (j,0) to itself).
- **G4 (none of the above).**

## Items (scored by the lead)
- **S7a:** the Page metric's conformal Killing-Yano 2-form (or the Kähler form of the conformally related Kähler metric) is written
  explicitly and verified exactly (the CKY equation holds symbolically). Control: the same construction gives the Kähler form
  (up to scale) on CP^2.
- **S7b:** a construction from G1, G2 or G3 reproduces the partner modes exactly (difference zero symbolically or by the
  degree-bound method, in the partner's cell). Prediction: G1 or G3 holds. FAILED if none spans them.
- **S7c (universality):** the same construction, unchanged, gives mu = 6 TT eigentensors on the whole biaxial Bianchi IX Einstein
  family and Euclidean Schwarzschild-de Sitter. Prediction: HOLDS.
- **S7d (descriptive):** total exact multiplicity of Delta_L = 8 Lambda produced by K and the partner construction on each
  metric of the family vs. the numerical multiplicity (Page 16; S^4 105; CP^2 70; S^2 x S^2 90).
