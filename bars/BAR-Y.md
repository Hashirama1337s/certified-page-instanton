# BAR-Y — why does our invariant TT eigenvalue disagree with Young / Hennigar et al.? (sealed before any run)

## In plain words
Two of our seats, with independent methods, found the downhill eigenvalue of Delta_L - 2Lambda in the U(2)-invariant cell at
mu0 = -1.62990091788 Lambda (BAR-C C3, certified width 3e-11). Hennigar-Kunduri-Sievers-Wang (HKSW, 2412.19879 eq. 3.5 and
Table 2) report lambda~0 = -6.44142027579817, i.e. mu0 = -1.98928 Lambda through their own conversion
lambda = Lambda lambda~/(3(1+nu^2)); Young 1983 reports -5.75 < lambda~0 < -5.74. Both use Young's master equation (3.4)-(3.10),
which HKSW did not re-derive. This bar tests where the disagreement comes from. FAILED predictions are results.

## Fixed inputs
- Printed master equation and boundary data: HKSW arXiv v1 eqs. (2.1)-(2.6) (A, B), (3.4)-(3.16), as transcribed in
  <LAB>/vectors/v1_gate/PRIOR-ART-B1.md lines 92-114. The seat re-reads them from the PDF
  (v1_gate/src/2412.19879.pdf and the J. Phys. A copy) and reports any transcription difference before running.
- Our eigentensor: seat A's certified TT solution at mu0 (<LAB>/vectors/v3_control/seatA/, NOTES-A.md), recomputed
  by the seat with seat A's scripts (no change to them; copies only).
- nu = 0.28170155790877400592. Lambda = 1.

## Items (scored by verdict_Y.py; FAILED otherwise)
- **Y1 (reproduce their instrument):** our own solver of the PRINTED master equation (3.5) with the printed Robin conditions
  (3.15)-(3.16) on the p- branch (3.13)-(3.14) returns lambda~0 and lambda~1 within 1e-8 relative of HKSW Table 2
  (-6.44142027579817, 12.7327722504243). Prediction: HOLDS.
- **Y2 (cross-substitution, decisive):** the seat identifies the component h00 of OUR eigentensor in HKSW's chart and frame
  (definitions from HKSW Sec. 2-3; the seat states the map explicitly). It computes
  R(lambda~) = || h00'' + C h00' + D h00 + (lambda~/A) h00 || / || (lambda~/A) h00 || (L2 on [-0.95, 0.95]) and its minimum over lambda~.
  - Positive control Y2c: the same residual code applied to the Y1 eigenfunction of the printed equation gives min R < 1e-8 at
    lambda~ = lambda~0 (tests the residual code). Null Y2n: a smooth non-solution (h00 = 1 + x^2) gives min R > 1e-2.
  - Readout: min R and the minimising lambda~*. Prediction: **min R > 1e-3** (our eigentensor does NOT satisfy the printed master
    equation for any lambda~), i.e. the printed equation is not the invariant TT eigen-equation of Delta_L - 2 Lambda.
    The prediction FAILS if min R < 1e-6. (If so, report lambda~* and compare it with 3(1+nu^2) mu0 = -5.27773...: the disagreement
    would then lie in the boundary conditions or in which solution was kept, and Y3 decides.)
  - If the seat cannot fix h00's definition unambiguously from HKSW, Y2 is VOID (not FAILED); say what is missing.
- **Y3 (which solution is the smooth tensor?):** for our eigentensor, the leading exponent of h00 at x -> +1 and x -> -1 (fitted on
  1 - |x| in [1e-6, 1e-3], certified or with a fit error). Compare with HKSW's p- = 0.862628 and p+ = 1.89224 (3.13) for the
  convention h00 ~ (1 - x^2)^(-p). Prediction: our exponent does NOT match p- within 1e-3. FAILED if it matches p-.
- **Y4 (lower bound consistency, exact):** the seat certifies inf over the manifold of the curvature bound used by seat A
  (mu >= -2 sup|Rm|-type bound) and states which of the readings of -6.44142 (as mu/Lambda directly, or via (3.5)) is compatible.
  Descriptive, not scored.

## What counts as new content
Y2 and Y3 (no one has cross-checked Young's master equation against a direct operator computation; PRIOR-ART-B1). Y1 is an
instrument reproduction; Y2c and Y2n are controls.

## Output format (fixed here, lesson #99)
results/Y.json: y1_l0 (float), y1_l1 (float), y2c_minR (float), y2n_minR (float), y2_minR (float or null), y2_lstar (float or null),
y2_void (bool), y3_exp_plus (float), y3_exp_minus (float), y3_err (float), notes (str). Plain JSON numbers only, no ball strings.
