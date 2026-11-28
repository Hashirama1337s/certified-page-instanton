"""Scorer for BAR-T0 (sealed with it). Reads results/T0.json:
  m11 ([lo, hi]), null_ok (bool), detG ([lo, hi]), mu ([[lo, hi], [lo, hi]]: certified eigenvalues of m v = mu G v)
"""
import json
from pathlib import Path

T = json.loads((Path(__file__).resolve().parent / "results" / "T0.json").read_text())
ctrl = T["m11"][1] < 0
print(f"T0-ctrl {'PASS' if ctrl else 'VOID'}  m11 in {T['m11']} (BO Thm 7 requires < 0)")
print(f"T0-null {'PASS' if T['null_ok'] else 'VOID'}  constant-f reduction to BO Example 8")
if not (ctrl and T["null_ok"]):
    raise SystemExit("instrument failed: T0 VOID")
if not T["detG"][0] > 0:
    raise SystemExit(f"T0-indep INCONCLUSIVE: det G in {T['detG']} not certified > 0")
neg = sum(1 for lo, hi in T["mu"] if hi < 0)
undecided = sum(1 for lo, hi in T["mu"] if lo <= 0 <= hi)
if neg == 2:
    print("T0-main COUNTEREXAMPLE: two certified negative directions -> N_TT >= 2 (Shi-Turiaci conjecture false)")
    print("T0-P    FAILED (sealed prediction was INCONCLUSIVE)")
elif undecided:
    print(f"T0-main INCONCLUSIVE (an eigenvalue enclosure contains 0: {T['mu']})")
    print("T0-P    HOLDS (no counterexample)")
else:
    print(f"T0-main INCONCLUSIVE: {neg} certified negative eigenvalue(s) of the 2x2 problem; mu = {T['mu']}")
    print("T0-P    HOLDS (sealed prediction: inconclusive, exactly one negative)" if neg == 1 else f"T0-P    FAILED ({neg} negative)")
