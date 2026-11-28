# BAR-P1 — do Page's partner modes continue across the U(2)-invariant Einstein family? (sealed before any run)

## In plain words
K is a local identity: it holds on the whole 2-parameter biaxial Bianchi IX Einstein family (RESULT-S6). If the partners are also
local, the same cell pipeline must find exact (rational-in-x, coefficients in the member's field) TT solutions at mu = 6 (Delta_L =
8 Lambda) in the partner's parity class on generic family members, not just on Page. If they exist only on Page, the partners are
a global (regularity/compactness) phenomenon and the search for a universal formula changes direction.

## Instrument (fixed)
v7_symmetry/seat/pipe.py and its cell conventions (NOTES in RESULT-S6), the same ansatz family and degree caps used to find P1/P2 on
Page, the family parametrisation of t6_tnds.py / t10_locus.py; rational members (s, d1) = (3/7, -5/11) and (2, 0) (where H2 was
proved) plus one new member (s, d1) = (5/13, 2/9) chosen here.

## Items (scored by the lead from seatP/P1.json; FAILED otherwise)
- **P1-ctrl:** on each member, the pipeline finds the K-mode (H1) in cell (1,0) and the polarised H2 in cell (2,0) at mu = 6, exact.
  On Page it re-finds P1 and P2 (same closed forms up to scale). If not: VOID.
- **P1-null:** mu = 5 and mu = 7 give no exact solution in either cell on any member, at the same degree caps.
- **P1 (prediction: partners are LOCAL):** on all three members, cell (1,0) and cell (2,0) each have an exact mu = 6 TT solution in
  the partner parity class (the class of P1/P2, independent of H1/H2), at degree caps no larger than 2x those needed on Page.
  FAILED if any member lacks one in either cell at those caps.
- **P1-x (descriptive):** degrees and coefficient sizes on each member; whether the partner's coefficients are rational functions of
  (s, d1) of low degree (try interpolation from more members if cheap); behaviour at the Page point and at S^4 / CP^2 limits.

## Output
seatP/P1.json: {"ctrl": {member: {"H1": bool, "H2": bool}}, "null": {member: {"mu5": int, "mu7": int}},
"P1": {member: {"cell10": {"found": bool, "deg": int}, "cell20": {...}}}, "x": {...}}
