# BAR-S6 — the exact mu = 6 eigenspace of the Page metric: what hidden structure makes it exact? (sealed before any eigentensor work)

## In plain words
Seat A's all-sector spectrum (v5_allsectors/seatA/out_PAGE.json; unscored data, BAR-N pending) shows that among 81 symmetry cells of
the Page metric, the ONLY exact eigenvalues of L = Delta_L - 2Lambda on TT tensors are mu = 6 (Delta_L = 8 Lambda): a pair in cell
(j=1, q=0) and a pair in (j=2, q=0), 2*3 + 2*5 = 16 modes (scan_page_tt.py, run before this bar; exploratory). Every other Page
eigenvalue is irrational. The control metrics S^4, CP^2, S^2 x S^2 (all symmetric, all eigenvalues rational) also have mu = 6
eigenspaces: 105, 70 and 90 modes (scan_controls_6.py). An exact eigenvalue surviving on the much less symmetric Page metric
points to a hidden structure. This bar seals what we expect to find BEFORE anyone builds the eigentensors.

## Items (scored by the lead against this text)
- **S1 exactness:** the mu = 6 values in cells (1,0) and (2,0) agree with 6 to 1e-25 in 30-digit arithmetic and are kappa-independent
  (TT, not gauge). FAILED if either pair moves off 6 by more than 1e-20 at 30 digits.
- **S2 closed form:** the 16-dimensional eigenspace has an explicit closed-form basis (components rational in x = cos chi and nu, or
  elementary functions), and L h - 6 h = 0 holds SYMBOLICALLY (exact zero after reduction modulo Page's quartic for nu).
  Prediction: HOLDS. FAILED if no closed form is found (then report the numerical eigentensors).
- **S3 mechanism (hypotheses, sealed; any may fail):**
  - H1 Killing: the eigenspace is spanned by TT parts of tensors built only from the 4 Killing fields of U(2) (symmetric products,
    or their covariant derivatives).
  - H2 conformal-Kähler / forms: it is spanned by tensors h = omega_+ ∘ omega_- type products of self-dual and anti-self-dual 2-forms
    built from the Killing fields (d xi for Killing xi, and the Kähler forms of the conformally related Kähler metric), generalising
    Biquard-Ozuch's destabilising tensor.
  - H3 other (Killing tensors, twistor or spinor construction, or none of the above).
  - Prediction: H1 or H2 spans the full 16-dim eigenspace. FAILED if neither does.
- **S4 universality:** the SAME construction, applied to S^4, CP^2 and S^2 x S^2 in their Bianchi IX forms, gives mu = 6 TT
  eigentensors there too (it lands inside their mu = 6 eigenspaces). Prediction: HOLDS.
- **S5 where else (descriptive):** state the most general class of Einstein 4-manifolds the construction works on (all
  cohomogeneity-one Bianchi IX Einstein metrics? all conformally Kähler Einstein? all Einstein metrics with a U(2) action?), with the
  identity that makes it work, and whether a theorem "Delta_L has eigenvalue 8 Lambda with multiplicity >= 16" follows.

## What counts as new content
All of S1-S5: no exact TT eigenvalue of the Page metric is known in the literature (PRIOR-ART-B1 lists only numerics).
A prior-art check on "exact Lichnerowicz eigenvalue 8 Lambda" on Einstein 4-manifolds is required before any claim (gate after S2).
