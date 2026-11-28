"""Scorer for BAR-L (sealed with it)."""
import json
from pathlib import Path

L = json.loads((Path(__file__).resolve().parent / "results" / "L.json").read_text())
f = lambda e: (float(e[0]), float(e[1]))
c = L["ctrl_00_tracefree"]
encs = sorted(f(e) for e in c["enclosures"])
ctrl = c["count"] == 2 and len(encs) == 2 and encs[0][0] <= -1.629900917873 <= encs[0][1] and encs[1][0] <= -0.116996273994 <= encs[1][1]
print(f"L-ctrl {'PASS' if ctrl else 'VOID'}  (0,0) trace-free count {c['count']}, enclosures {encs}")
n = L["null_s2s2"]
lo, hi = f(n["enclosure"])
null = n["count"] == 1 and lo <= -2 <= hi and hi - lo < 1e-6
print(f"L-null {'PASS' if null else 'VOID'}  S2xS2 j=0 count {n['count']}, enclosure [{lo}, {hi}]")
if not (ctrl and null):
    raise SystemExit("controls failed: BAR-L VOID")
for k in ("L1", "L2"):
    print(f"{k}     {'HOLDS' if L[k]['count'] == 0 else 'FAILED'}  count {L[k]['count']} via {L[k]['method'][:80]} (floor {L[k]['floor']})")
lo3, hi3 = f(L["L3"]["enclosure"])
print(f"L3     {'HOLDS' if L['L3']['count'] == 1 and lo3 <= -1.629900917873 <= hi3 else 'FAILED'}  count {L['L3']['count']}, enclosure [{lo3}, {hi3}]")
print(f"L4     (descriptive) {len(L['assumptions'])} assumptions listed")
for a in L["assumptions"]:
    print("   -", a[:160])
