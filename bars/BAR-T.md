# BAR-T — a rigorous tail bound: every high-spin sector of the Page instanton has no downhill direction (sealed before any run)

## In plain words
B4 counted downhill directions numerically in all 81 U(2) cells with j <= 4: only cell (0,0) has one. A proof must also cover
the infinitely many cells with j > 4, and it must make the low cells rigorous. This bar is the first half: a CERTIFIED lower bound
on L = Delta_L - 2 Lambda (and on the scalar Laplacian), cell by cell, of the form mu_min(j, q) >= f(j, q), with f computed
in interval arithmetic and growing with j, so that every cell with j >= J0 is provably positive (no negative TT eigenvalue), and
every scalar cell has lambda >= lambda_* except the constants. Smarter first: a Weitzenböck/Bochner-type split
L = (radial part >= 0) + (angular part, explicit in (j, q)) - 2 Rm-term, bounded pointwise in x with certified constants.

## Fixed inputs
- Page metric, nu, L, the cell conventions (j, q) of v5_allsectors/seatA/NOTES-A.md (Wigner D^j, left-invariant coframe).
- B4 numerics (v5_allsectors/results/N_A.json, N_B.json): per-cell lowest TT and lowest scalar eigenvalues, used ONLY as a
  sanity control (a valid lower bound can never exceed a computed eigenvalue).

## Items (scored by verdict_T.py against results/T.json)
- **T-ctrl (soundness control):** for every cell with j <= 4, f_TT(j,q) <= lowest_tt(j,q) + 1e-9 and f_S(j,q) <= lowest_scalar(j,q) + 1e-9
  (using B4's values, both seats). Any violation = the bound is WRONG: VOID.
- **T-null:** the same bound code with the curvature term doubled must give a bound that violates the T-ctrl check somewhere or
  becomes negative in a cell known to be positive (shows the control can catch an error). Reported as null_caught (bool).
- **T1 (the tail):** a certified J0 such that f_TT(j,q) > 0 for ALL j >= J0 and all allowed q (an explicit closed-form f, or a
  certified inequality valid for all j >= J0, not only a finite list). Prediction: J0 <= 8. FAILED if no finite J0 is certified.
- **T2 (scalar gap):** f_S(j,q) >= 1.6 for all cells except (0,0), and for (0,0) the certified enclosure of lambda_1 from BAR-C seat A
  ([1.88300372600133, 1.88300372601225]) — together fixing kappa = 1 for the penalty route (PLAN-B2 b(i): N_TT = ind(F_kappa) if every
  nonconstant scalar eigenvalue is >= 4 Lambda (1+kappa)/(2+3kappa) = 1.6 at kappa = 1). Prediction: HOLDS for all j >= J_S with
  J_S <= 4, the remaining low scalar cells to be certified separately (report which).
- **T3 (descriptive):** the gap between f_TT and B4's lowest_tt per j (how much the bound wastes), and the list of low cells
  (j < J0) that still need a cell-by-cell certificate.

## Output format (lesson #99)
results/T.json: {"J0": int|null, "J_S": int|null, "null_caught": bool, "ctrl": [{"j": float, "q": float, "f_tt": float|null,
"f_s": float|null}, ...] for every cell with j <= 4, "tail_statement": str, "notes": str}. Plain JSON numbers.
