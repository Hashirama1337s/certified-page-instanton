"""Scorer for BAR-Y (sealed with it). Reads results/Y.json; comparators printed in BAR-Y."""
import json
from pathlib import Path

Y = json.loads((Path(__file__).resolve().parent / "results" / "Y.json").read_text())
P_MINUS = 0.862628
rel = lambda a, b: abs(a - b) / abs(b)
y1 = rel(Y["y1_l0"], -6.44142027579817) < 1e-8 and rel(Y["y1_l1"], 12.7327722504243) < 1e-8
print(f"Y1   {'HOLDS' if y1 else 'FAILED'}  printed eq gives l0={Y['y1_l0']}, l1={Y['y1_l1']} (HKSW -6.44142027579817, 12.7327722504243)")
ctrl = Y["y2c_minR"] < 1e-8 and Y["y2n_minR"] > 1e-2
print(f"Y2c  {'PASS' if Y['y2c_minR'] < 1e-8 else 'VOID'}  residual code on printed-eq eigenfunction: minR={Y['y2c_minR']:.2e}")
print(f"Y2n  {'PASS' if Y['y2n_minR'] > 1e-2 else 'VOID'}  non-solution 1+x^2: minR={Y['y2n_minR']:.2e}")
if Y.get("y2_void"):
    print("Y2   VOID   h00 not identifiable from HKSW alone (see notes)")
elif not ctrl:
    print("Y2   VOID   controls failed")
else:
    r = Y["y2_minR"]
    v = "HOLDS (printed eq NOT satisfied)" if r > 1e-3 else ("FAILED (satisfied)" if r < 1e-6 else "INCONCLUSIVE (1e-6..1e-3)")
    print(f"Y2   {v}  minR={r:.3e} at lambda~*={Y['y2_lstar']} (3(1+nu^2) mu0 = -5.27773)")
e_hit = abs(Y["y3_exp_plus"] - P_MINUS) < 1e-3 or abs(Y["y3_exp_minus"] - P_MINUS) < 1e-3
print(f"Y3   {'FAILED (matches p-)' if e_hit else 'HOLDS (not p-)'}  exponents +1: {Y['y3_exp_plus']}, -1: {Y['y3_exp_minus']} (err {Y['y3_err']}); p-={P_MINUS}, p+=1.89224")
