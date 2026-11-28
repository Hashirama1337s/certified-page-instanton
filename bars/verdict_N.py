"""Scorer for BAR-N (sealed with it). Reads results/N_A.json and results/N_B.json."""
import json
import sys
from pathlib import Path

R = Path(__file__).resolve().parent / "results"
S = {k: json.loads((R / f"N_{k}.json").read_text()) for k in ("A", "B")}
MU0 = -1.629900917873
L1 = 1.883003726
void = False
for k, d in S.items():
    c = d["controls"]
    k1 = c["S4"]["count"] == 0 and c["CP2"]["count"] == 0 and c["S2S2"]["count"] == 1 and abs(c["S2S2"]["mu"] + 2) < 1e-8
    k2 = d["k2_max_err"] < 1e-8
    k3 = 0.9 <= d["k3_weyl_ratio"] <= 1.1
    inv = [x for x in d["cells"] if x["j"] == 0 and x["q"] == 0]
    k4 = len(inv) == 1 and inv[0]["n_tt_neg"] == 1 and inv[0]["lowest_tt"] is not None and abs(inv[0]["lowest_tt"] - MU0) < 1e-9
    print(f"seat {k}: K1 {'PASS' if k1 else 'VOID'} (S4 {c['S4']['count']}, CP2 {c['CP2']['count']}, S2xS2 {c['S2S2']['count']} at {c['S2S2']['mu']})"
          f" | K2 {'PASS' if k2 else 'VOID'} ({d['k2_max_err']:.1e}) | K3 {'PASS' if k3 else 'VOID'} (Weyl {d['k3_weyl_ratio']:.3f})"
          f" | K4 {'PASS' if k4 else 'VOID'}")
    void |= not (k1 and k2 and k3 and k4)
if void:
    sys.exit("a control failed: BAR-N VOID, predictions not scored")

key = lambda x: (float(x["j"]), float(x["q"]))
A = {key(x): x for x in S["A"]["cells"]}
B = {key(x): x for x in S["B"]["cells"]}
common = sorted(set(A) & set(B))
print(f"cells: A {len(A)}, B {len(B)}, common {len(common)}; only-A {sorted(set(A) - set(B))}; only-B {sorted(set(B) - set(A))}")
disputed, bad_neg, agree = [], [], True
for c in common:
    a, b = A[c], B[c]
    if a["n_tt_neg"] != b["n_tt_neg"]:
        disputed.append(c)
        agree = False
        continue
    la, lb = a["lowest_tt"], b["lowest_tt"]
    if (la is None) != (lb is None) or (la is not None and abs(la - lb) > 1e-6):
        agree = False
        print(f"  lowest_tt mismatch {c}: A {la} B {lb}")
    if c != (0.0, 0.0) and a["n_tt_neg"] > 0:
        bad_neg.append((c, a["n_tt_neg"], la))
print(f"P2 {'HOLDS' if agree and set(A) == set(B) else 'FAILED'}  (disputed cells: {disputed})")
if disputed:
    print("P1 NOT SCORED (disputed cells)")
else:
    print(f"P1 {'HOLDS' if not bad_neg else 'FAILED'}  non-invariant cells with negative TT modes: {bad_neg}")
sc = [(x["lowest_scalar"], key(x)) for x in S["A"]["cells"] if x["lowest_scalar"] is not None and key(x) != (0.0, 0.0)]
inv_s = A[(0.0, 0.0)]["lowest_scalar"]
mn = min(sc) if sc else None
p3 = inv_s is not None and abs(inv_s - L1) < 1e-8 and (mn is None or mn[0] >= inv_s - 1e-8)
print(f"P3 {'HOLDS' if p3 else 'FAILED'}  invariant lowest scalar {inv_s}; lowest elsewhere {mn}")
by_j = {}
for (j, q), x in A.items():
    if x["lowest_tt"] is not None:
        by_j[j] = min(by_j.get(j, 1e9), x["lowest_tt"])
print("P4 (descriptive) lowest TT per j:", {j: round(v, 6) for j, v in sorted(by_j.items())})
