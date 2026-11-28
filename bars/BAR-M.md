# BAR-M — the correct master equation for the U(2)-invariant TT sector (sealed before any derivation run)

## In plain words
Young (1983) reduced the U(2)-invariant TT problem on the Page metric to one "master equation". Hennigar et al. (2024) reused it
without re-deriving it. Our three independent methods put the downhill eigenvalue at -1.629900917873 Lambda, which is not a
solution of that printed equation (BAR-Y Y2 post hoc; REFEREE-B3). Here we derive the reduction ourselves, check it against our
known spectrum, and locate the exact term where Young's equation (as printed in HKSW 2412.19879 eqs 3.4-3.10, TeX source
sources/hksw_tex/x/SpectrumPage.tex lines 577-621) departs from it. A located error is a result; "no single error found" is too.

## Fixed inputs
- Page metric, nu as before. L = Delta_L - 2 Lambda on TT tensors in cell (0,0). Lambda = 1.
- Reference spectrum (our own, three methods): cell (0,0) TT eigenvalues from REFEREE-B3 / v4_tension/referee/fem_out_*.json and
  v5_allsectors/seatA/out_*.json: -1.629900917873, then the next four positive values as listed there.

## Items (scored by the lead against this text; FAILED otherwise)
- **M1 (positive control):** the derived reduction (one master ODE, or the smallest exact system the seat can reach, stating which)
  reproduces the five reference eigenvalues to 1e-9.
- **M2:** its indicial exponents at both bolts are integers or half-integers (smooth tensors), stated with derivation.
- **M3 (the location):** a term-by-term comparison with HKSW (3.4)-(3.10) in a common normalisation (same unknown, same chart).
  Prediction: at least one coefficient (C or D) differs by an identifiable term, and replacing it in the printed equation moves its
  lowest eigenvalue from lambda~ = -6.44142 (= -1.98928 Lambda) to our value. FAILED if no single-term change reconciles them
  (then report the full difference).
- **M4 (descriptive):** whether HKSW's p- = 0.8626 branch corresponds to any finite-energy but NON-smooth TT tensor of the true
  operator, and its L2 status.

Output: v6_master/RESULT-M.md + scripts in v6_master/seat/; numbers as plain decimals.
