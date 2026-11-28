"""Scorer for BAR-T (sealed with it)."""
import json
from pathlib import Path

H = Path(__file__).resolve().parent
T = json.loads((H / "results" / "T.json").read_text())
N = {k: json.loads((H.parent / "v5_allsectors" / "results" / f"N_{k}.json").read_text()) for k in ("A", "B")}
ref = {}
for d in N.values():
    for c in d["cells"]:
        k = (float(c["j"]), float(c["q"]))
        r = ref.setdefault(k, {"tt": None, "s": None})
        for f, src in (("tt", "lowest_tt"), ("s", "lowest_scalar")):
            v = c[src]
            if v is not None:
                r[f] = v if r[f] is None else min(r[f], v)
bad = []
for c in T["ctrl"]:
    k = (float(c["j"]), float(c["q"]))
    r = ref.get(k)
    if r is None:
        bad.append((k, "cell missing in B4"))
        continue
    if c["f_tt"] is not None and r["tt"] is not None and c["f_tt"] > r["tt"] + 1e-9:
        bad.append((k, f"f_tt {c['f_tt']} > lowest_tt {r['tt']}"))
    if c["f_s"] is not None and r["s"] is not None and c["f_s"] > r["s"] + 1e-9:
        bad.append((k, f"f_s {c['f_s']} > lowest_scalar {r['s']}"))
missing = sorted(set(ref) - {(float(c["j"]), float(c["q"])) for c in T["ctrl"]})
print(f"T-ctrl {'PASS' if not bad and not missing else 'VOID'}  violations {bad[:5]}  missing cells {missing[:5]}")
print(f"T-null {'PASS' if T['null_caught'] else 'VOID'}  doubled-curvature bound caught by the control")
if bad or missing or not T["null_caught"]:
    raise SystemExit("controls failed: BAR-T VOID")
print(f"T1     {'HOLDS' if T['J0'] is not None and T['J0'] <= 8 else ('FAILED' if T['J0'] is None else 'FAILED (J0 > 8)')}  J0 = {T['J0']}; {T['tail_statement'][:200]}")
low_s = [(float(c["j"]), float(c["q"]), c["f_s"]) for c in T["ctrl"] if c["f_s"] is not None and c["f_s"] < 1.6 and (float(c["j"]), float(c["q"])) != (0.0, 0.0)]
print(f"T2     {'HOLDS' if T['J_S'] is not None and T['J_S'] <= 4 else 'FAILED'}  J_S = {T['J_S']}; scalar cells below 1.6 by the bound: {low_s[:10]}")
