# BAR-C1 — census of exact Delta_L = 8 Lambda TT modes on CLW (sealed before any run)

## In plain words
On Page, Delta_L = 8 Lambda carries 16 exact TT modes: 8 built by K(A;B) (including polarised versions over the non-abelian
U(2)) and 8 "partners" nobody can explain (RESULT-S7). CLW has only the commuting torus: K gives exactly 2 modes there (BAR-K8
HOLD). If CLW has NO other 8 Lambda modes, the partners need a non-abelian symmetry (a strong clue to their mechanism). If CLW
has extra 8 Lambda modes, they are partner-type and can be studied on a metric without U(2). Seat W's all-sector run stopped below
8 Lambda in sectors (0,+-1), (+-1,0), (1,-1) (8 eigenvalues each, max F < 18), so the question is open.

## Fixed inputs
Seat W's instrument (seatW/clw_spec.py, run_spec.py; hashes in v13_clw/SEALS-W1.txt), M = 30 Bach-class background,
F_kappa (kappa = sqrt 2) on trace-free tensors; Lambda = 3, so Delta_L = 8 Lambda is F = 18 on TT eigentensors.

## Items (scored by the lead from seatC/C1.json; FAILED otherwise)
- **C1-ctrl:** the (0,0) sector reproduces the K pair at F = 18 to 1e-5 (two eigenvalues) at N = 10.
- **C1-null:** an eigenvalue counted as "8 Lambda" must be stable to 1e-5 between N = 8 and N = 10 AND be TT (divergence norm
  < 1e-3); the nearby (1,-1) eigenvalue 17.98349 (seat W) must be EXCLUDED by this rule (it is not 18).
- **C1 (prediction):** in every sector with max(|n1|, |n2|) <= 3, computing all F eigenvalues up to 20, the only TT eigenvalues at
  F = 18 (to 1e-5) are the 2 K-modes in (0,0). Prediction: exactly 2 in total (partners need a non-abelian symmetry).
  FAILED if any other sector holds an 18.0000 TT eigenvalue.
- **C1-x (descriptive):** the same census at Delta_L = 8 Lambda on Page computed with the SAME 2D torus code (seat E's
  tensor_engine or Liu-trapezoid Page via seat W's pipeline), sectors max|n| <= 3: list where Page's 16 modes sit in torus
  sectors, as a positive control that the census instrument finds partners where they exist.

## Output
seatC/C1.json: {"ctrl": [f, f], "null_1m1": {"N8": f, "N10": f}, "C1": {"sector": [eigs near 18 with div]}, "total_8L": int,
"x_page": {...}}
