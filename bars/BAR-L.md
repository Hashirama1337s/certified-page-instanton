# BAR-L — the last three cells: certify the count that finishes the proof (sealed before any run)

## In plain words
BAR-T certified that every U(2) cell with j >= 3/2 has no downhill direction. Left: cell (0,0), which holds the one known
downhill direction, and cells (1/2, +-1/2) (complex conjugates, identical spectra) and (1, 0), where the numerics (B4, two
seats) say "none" but the pointwise bound is too weak. If this bar holds, the Page instanton has EXACTLY ONE negative TT mode
in total, rigorously, modulo only the standing analytic assumptions stated in the result (to be listed and refereed).

## Fixed inputs
- Page metric, nu (certified ball), L = Delta_L - 2 Lambda, cell conventions of v5_allsectors/seatA/NOTES-A.md, the BAR-T cell
  matrices (v8_tail/seat/cellop.py) and the BAR-C seat A shooter and argument-principle code (v3_control/seatA/).
- Arithmetic: interval/ball (python-flint arb); validated ODE integration with rigorous error bounds.

## Items (scored by verdict_L.py on results/L.json; FAILED otherwise)
- **L-ctrl (positive control):** the same certification code, run on cell (0,0) for L on TRACE-FREE tensors, returns exactly 2
  negative eigenvalues (the TT mode near -1.6299 and the gauge mode lambda_1 - 2 near -0.1170), each enclosed, both enclosures
  containing B4's values. If not: VOID.
- **L-null:** on S^2 x S^2 cell j = 0 (same code path), it returns exactly 1 negative TT eigenvalue, enclosed around -2. If not: VOID.
- **L1:** cells (1/2, +1/2) and (1/2, -1/2): L on trace-free tensors has NO eigenvalue below 0 (certified: e.g. validated shooter
  plus argument principle over [mu_floor, 0] with mu_floor a certified spectrum floor, or a rigorous Lehmann-Goerisch/Temple lower
  bound > 0). Prediction: HOLDS.
- **L2:** cell (1, 0): the same, no eigenvalue below 0. Prediction: HOLDS.
- **L3:** cell (0,0) on TT tensors: exactly one negative eigenvalue (re-certify seat A's count with the same code as L1/L2, and
  enclose it). Prediction: 1.
- **L4 (assembly, descriptive):** the full statement "N_TT(Page) = 1" with every ingredient (BAR-T cells, L1-L3, the TT/trace-free
  relation, multiplicities) and every analytic assumption listed explicitly (regularity, completeness of the cell decomposition,
  the endpoint analysis), each marked PROVED here / STANDARD (cited) / ASSUMED.

## Output format (lesson #99)
results/L.json: {"ctrl_00_tracefree": {"count": int, "enclosures": [[lo, hi], ...]}, "null_s2s2": {"count": int, "enclosure": [lo, hi]},
"L1": {"count": int, "method": str, "floor": float}, "L2": {"count": int, "method": str, "floor": float},
"L3": {"count": int, "enclosure": [lo, hi]}, "assumptions": [str, ...], "notes": str}. Plain decimal numbers; enclosure ends as
decimal strings rounded outward are allowed only if they parse with float().
