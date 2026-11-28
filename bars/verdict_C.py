"""Scorer for BAR-C (sealed with it). Reads results/seatA.json, results/seatB.json; comparator values are those printed in
TARGETS-C.md (repeated here verbatim). Prints HOLDS / FAILED / VOID per item. Run under memcap.

seatA.json fields: c0a (bool), c0b_resid (float), c0b_null_resid (float), c0c (bool), c1 ([lo, hi]), c1_null (float),
                   c2_count (int), c3 ([lo, hi]), c4_count (int or null), nifa_ok (bool)
seatB.json fields: internal_control_max_err (float), neg_total (int), n_s (int), c2_count (int)
"""
import itertools
import json
import sys
from pathlib import Path

from mpmath import mp, mpf, polyroots

mp.dps = 40
HERE = Path(__file__).resolve().parent
A = json.loads((HERE / "results" / "seatA.json").read_text())
B = json.loads((HERE / "results" / "seatB.json").read_text())
nu = [r.real for r in polyroots([1, 4, -6, 12, -3], maxsteps=200, extraprec=200) if abs(r.imag) < 1e-30 and 0 < r.real < 1][0]
out = []


def say(item, verdict, why):
    out.append((item, verdict))
    print(f"{item:6s} {verdict:10s} {why}")


# C0 instruments
c0 = A["c0a"] is True and A["c0b_resid"] < 1e-20 and A["c0b_null_resid"] > 1e-6 and A["c0c"] is True
say("C0", "PASS" if c0 else "VOID", f"ric_exact={A['c0a']} hess_resid={A['c0b_resid']:.2e} null_resid={A['c0b_null_resid']:.2e} bo_exact={A['c0c']}")
if not c0:
    print("C0 failed: bar VOID, nothing else scored.")
    sys.exit(2)

# C1 scalar control  (T-C1: [1.8830037255, 1.8830037265]; Hall-Murphy (4/3, 1.89]; null 1.85251690621979)
lo, hi = map(mpf, A["c1"])
c1 = lo <= mpf("1.8830037255") and hi >= mpf("1.8830037265") and (hi - lo) < mpf("1e-8") and lo > mpf(4) / 3 and hi <= mpf("1.89")
n1 = abs(mpf(A["c1_null"]) - mpf("1.85251690621979")) < mpf("1e-6") and not (lo <= mpf(A["c1_null"]) <= hi)
say("C1", "HOLDS" if c1 else "FAILED", f"enclosure [{lo}, {hi}] vs 1.883003726; HM window (4/3, 1.89]")
say("N1", "HOLDS" if n1 else "FAILED", f"sqrt-weight null returned {A['c1_null']} (expect 1.8525169062, outside C1)")
if not (c1 and n1):
    print("Control failed: C2-C4 reported but NOT scored as results (instrument suspect).")

# C2 the count
okB = B["internal_control_max_err"] < 1e-8 and B["neg_total"] - B["n_s"] == B["c2_count"]
c2 = okB and isinstance(A["c2_count"], int) and A["c2_count"] == B["c2_count"]
say("C2", "HOLDS" if c2 else "FAILED", f"count_A={A['c2_count']} count_B={B['c2_count']} (B internal err {B['internal_control_max_err']:.1e}, {B['neg_total']}-{B['n_s']})")
say("C2-P", "HOLDS" if c2 and A["c2_count"] == 1 else "FAILED", "sealed prediction: count_A = count_B = 1")

# C3 tension readout
H = mpf("-6.44142027579817") / (3 * (1 + nu ** 2))
Ylo, Yhi = mpf("-5.75") / (3 * (1 + nu ** 2)), mpf("-5.74") / (3 * (1 + nu ** 2))
c3lo, c3hi = map(mpf, A["c3"])
mid = (c3lo + c3hi) / 2
alpha = 1 / (2 * (3 + nu ** 2))
base = {"1+nu^2": 1 + nu ** 2, "3+nu^2": 3 + nu ** 2, "3+6nu^2-nu^4": 3 + 6 * nu ** 2 - nu ** 4, "1-nu^2": 1 - nu ** 2,
        "3(1+nu^2)": 3 * (1 + nu ** 2), "4alpha^2": 4 * alpha ** 2, "2": mpf(2), "3": mpf(3), "4": mpf(4)}
F = dict(base)
for (a, x), (b, y) in itertools.product(base.items(), repeat=2):
    F[f"{a}*{b}"] = x * y
    F[f"{a}/{b}"] = x / y
if (c3hi - c3lo) >= mpf("1e-8"):
    v3 = "FAILED(width)"
elif abs(mid - H) / abs(H) < mpf("1e-6"):
    v3 = "H"
elif Ylo <= c3lo and c3hi <= Yhi:
    v3 = "Y"
else:
    v3 = "NEITHER"
    for name, f in F.items():
        for val, how in ((mid * f, "*"), (mid / f, "/")):
            if abs(val - H) / abs(H) < mpf("1e-4") or Ylo <= val <= Yhi:
                v3 = f"SLIP-{how}{name}"
                break
        if v3 != "NEITHER":
            break
say("C3", v3, f"mu0/Lambda in [{mp.nstr(c3lo, 15)}, {mp.nstr(c3hi, 15)}]; H={mp.nstr(H, 12)}; Y=[{mp.nstr(Ylo, 6)}, {mp.nstr(Yhi, 6)}]")

# C4
if A.get("c4_count") is None:
    say("C4", "N/A", "seat reports no off-diagonal block in its decomposition")
else:
    say("C4", "HOLDS" if A["c4_count"] == 0 else "FAILED", f"off-diagonal count = {A['c4_count']} (sealed prediction 0)")
print(f"Nifa check (descriptive): {A.get('nifa_ok')}")
