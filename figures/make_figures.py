#!/usr/bin/env python
"""make_figures.py -- draw the three figures from files this repository ships (no number is typed into a plot).

  one-way-down.svg   where the certificates say there is nothing: for each group of cells, the region certified free
                     of eigenvalues, and the two certified windows in cell (0,0)
                     (certificates/lowcells/*.json, results/blind/BL.json, certificates/tail/cert_out.json)
  two-edits.svg      the lowest eigenvalue of the printed master equation and of its three edited versions
                     (results/master/run_M.json), with the two values printed by others (figures/literature_values.json)
  saturation.svg     share of the 2n Lambda level reached by the symmetry-built tensors on six spaces
                     (results/saturation/level_result.json, span_result.json)

usage (from anywhere):  python figures/make_figures.py        writes the SVG files next to this script
Requires matplotlib. Paths are resolved relative to this file.
"""
import json
import logging
import os
from fractions import Fraction

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)   # a missing fallback font is not an error
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
BG, BORDER, GRID, TICK, TEXT, ACC = "#1c2026", "#2f353d", "#22272e", "#9aa4ae", "#e8edf2", "#39ff14"
C1, C2, C3, C4 = "#3987e5", "#d95926", "#199e70", "#c98500"
NEUTRAL = "#5b636c"
plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "certified-page-instanton",
                     "font.family": ["Segoe UI", "Helvetica", "Arial", "sans-serif"],
                     "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG, "axes.edgecolor": BORDER,
                     "axes.labelcolor": TEXT, "text.color": TEXT, "xtick.color": TICK, "ytick.color": TICK,
                     "grid.color": GRID, "grid.linewidth": 0.8, "axes.titlecolor": TEXT, "font.size": 11})


def jl(rel):
    with open(os.path.join(ROOT, rel), encoding="utf-8") as fh:
        return json.load(fh)


def save(fig, name):
    fig.patch.set_edgecolor(BORDER); fig.patch.set_linewidth(2)
    fig.savefig(os.path.join(HERE, name), format="svg", metadata={"Date": None})
    plt.close(fig)
    print("wrote figures/" + name)


def fr(s):
    return Fraction(s)


# ------------------------------------------------------------------------------------------------ figure 1
def cert(name):
    d = jl("certificates/lowcells/" + name)
    assert d["ok"] is True, name
    return fr(d["mu0_exact"]), d["count_le"]


def fig_one_way_down():
    # cell (0,0): the five certified counts
    a, ka = cert("S_0_0_-1.65_exact_-33_20_cert.json")
    b, kb = cert("S_0_0_-0.35_exact_-7_20_cert.json")
    c, kc = cert("S_0_0_0_exact_0_1_cert.json")
    assert (ka, kb, kc) == (0, 1, 2)
    rr = jl("certificates/lowcells/rr_exact.json")
    low = {t["b"]: t for k in ("nvec1", "nvec2") for t in rr[k]["tests"]}
    assert low["-13/8"]["ok"] and low["-13/8"]["certified_at_least"] == 1
    assert low["-11/100"]["ok"] and low["-11/100"]["certified_at_least"] == 2
    tt = (float(a), float(fr("-13/8")))          # exactly one eigenvalue in (-33/20, -13/8)
    ga = (float(b), float(fr("-11/100")))        # exactly one in (-7/20, -11/100)
    bl = jl("results/blind/BL.json")
    e_tt, e_ga = bl["c00_enclosures"]
    assert tt[0] < e_tt[0] <= e_tt[1] < tt[1] and ga[0] < e_ga[0] <= e_ga[1] < ga[1]
    h1, k1 = cert("S_0.5_0.5_0.3_exact_3_10_cert.json")
    h2, k2 = cert("S_0.5_-0.5_0.3_exact_3_10_cert.json")
    t10, k3 = cert("S_1_0_0.1_exact_1_10_cert.json")
    assert (k1, k2, k3) == (0, 0, 0) and h1 == h2
    T = jl("certificates/tail/cert_out.json")
    four = {(0.0, 0.0), (0.5, 0.5), (0.5, -0.5), (1.0, 0.0)}
    low14 = [x["f_tt"] for x in T["cells"] if x["j"] <= 1.0 and (x["j"], x["q"]) not in four]
    mid = [x["f_tt"] for x in T["cells"] if 1.5 <= x["j"] <= 3.5]
    assert len(low14) == 14 and min(low14) > 0 and min(mid) > 0
    f4 = T["tail"]["alpha_lower"] * 20 - T["tail"]["c0_upper"]       # closed form at j = 4, j(j+1) = 20
    assert f4 > 0 and T["tail"]["J_an"] == 4.0
    rows = [  # label, upper end of the region certified free of eigenvalues, text
        ("spin j ≥ 4\n(infinitely many cells)", f4, "none below %.3f (closed form)" % (int(f4 * 1000) / 1000)),
        ("spin 3/2 to 7/2\n(%d cells)" % len(mid), min(mid), "none below %.3f" % (int(min(mid) * 1000) / 1000)),
        ("14 other cells\nwith spin ≤ 1", min(low14), "none below %.3f" % (int(min(low14) * 1000) / 1000)),
        ("cell (1, 0)", float(t10), "none at or below 1/10"),
        ("cells (1/2, ±1/2)", float(h1), "none at or below 3/10"),
    ]
    assert len(T["cells"]) == 81 and len(mid) == 50
    fig, ax = plt.subplots(figsize=(9.0, 4.9))
    xmin, xmax = -2.05, 2.6
    for i, (lab, top, txt) in enumerate(rows):
        y = i + 1
        ax.barh(y, top - xmin, left=xmin, height=0.56, color=NEUTRAL, alpha=0.32, edgecolor=NEUTRAL, linewidth=1)
        ax.text(min(top, xmax) - 0.05, y, txt, ha="right", va="center", fontsize=10, color=TEXT)
    y0 = 0
    # cell (0,0): free regions and the two windows
    for lo, hi in ((xmin, tt[0]), (tt[1], ga[0]), (ga[1], 0.0)):
        ax.barh(y0, hi - lo, left=lo, height=0.56, color=NEUTRAL, alpha=0.32, edgecolor=NEUTRAL, linewidth=1)
    ax.barh(y0, tt[1] - tt[0], left=tt[0], height=0.56, color=ACC, alpha=0.35, edgecolor=ACC, linewidth=1)
    ax.barh(y0, ga[1] - ga[0], left=ga[0], height=0.56, color=C1, alpha=0.35, edgecolor=C1, linewidth=1)
    ax.plot([e_tt[0], e_tt[1]], [y0, y0], color=ACC, linewidth=2, marker="|", markersize=14)
    ax.plot([e_ga[0], e_ga[1]], [y0, y0], color=C1, linewidth=2, marker="|", markersize=14)
    ax.annotate("exactly one eigenvalue here:\nthe one downhill direction", xy=((tt[0] + tt[1]) / 2, y0 - 0.3),
                xytext=(-1.2, -1.0), ha="right", va="top", fontsize=9.5, color=ACC,
                arrowprops=dict(arrowstyle="-", color=ACC, lw=1))
    ax.annotate("exactly one here:\na coordinate relabelling\n(gauge), not counted", xy=((ga[0] + ga[1]) / 2, y0 - 0.3),
                xytext=(-1.02, -1.0), ha="left", va="top", fontsize=9.5, color=C1,
                arrowprops=dict(arrowstyle="-", color=C1, lw=1))
    ax.text(0.06, y0, "nothing else at or below 0", ha="left", va="center", fontsize=10, color=TEXT)
    ax.axvline(0, color=TEXT, linewidth=1.2)
    ax.text(0.04, len(rows) + 0.62, "0", ha="left", va="bottom", fontsize=10, color=TEXT)
    ax.text(xmin + 0.03, len(rows) + 0.62, "downhill (negative)", ha="left", va="bottom", fontsize=10, color=TICK)
    ax.text(xmax - 0.03, len(rows) + 0.62, "uphill (positive)", ha="right", va="bottom", fontsize=10, color=TICK)
    ax.set_yticks([0] + [i + 1 for i in range(len(rows))])
    ax.set_yticklabels(["cell (0, 0)"] + [r[0] for r in rows], fontsize=10)
    ax.set_ylim(-2.2, len(rows) + 1.0)
    ax.set_xlim(xmin, xmax)
    ax.set_xlabel("eigenvalue of Δ_L − 2Λ on trace-free perturbations, in units of Λ (linear scale)")
    ax.set_title("Grey: certified to contain no eigenvalue", fontsize=12, loc="left")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.subplots_adjust(left=0.2, right=0.975, top=0.9, bottom=0.12)
    save(fig, "one-way-down.svg")
    return dict(tt=tt, ga=ga, e_tt=e_tt, e_ga=e_ga, f4=f4, mid=min(mid), low14=min(low14))


# ------------------------------------------------------------------------------------------------ figure 2
def fig_two_edits():
    R = jl("results/master/run_M.json")
    lit = {e["key"]: e for e in jl("figures/literature_values.json")["master"]}
    val = lambda k: float(R[k]["even_mp"]["30"][0])
    for k in ("PRINTED", "PRINTED_Ffix", "PRINTED_Dfix", "PRINTED_Ffix_Dfix", "OURS_a"):
        assert R[k]["even_mp"]["25"][0] == R[k]["even_mp"]["30"][0], k        # two resolutions agree to all printed digits
    assert abs(val("PRINTED_Ffix_Dfix") - val("OURS_a")) < 1e-15
    pts = [("as printed", val("PRINTED"), C2, 1.0),
           ("only (3.6) edited", val("PRINTED_Dfix"), C4, 1.0),
           ("only (3.9) edited", val("PRINTED_Ffix"), C1, 1.0),
           ("both edited\n= derived here", val("PRINTED_Ffix_Dfix"), ACC, 1.0)]
    fig, ax = plt.subplots(figsize=(9.0, 3.5))
    ax.axhline(0, color=BORDER, linewidth=2)
    ylo, yhi = float(lit["young_low"]["value"]), float(lit["young_high"]["value"])
    ax.axvspan(ylo, yhi, ymin=0.38, ymax=0.62, color=C1, alpha=0.3, linewidth=0)
    ax.annotate("range quoted from\nYoung (1983)", xy=((ylo + yhi) / 2, -0.12), xytext=((ylo + yhi) / 2, -0.62), ha="center", va="top",
                fontsize=10, color=TICK, arrowprops=dict(arrowstyle="-", color=TICK, lw=1))
    hk = float(lit["hksw_table2"]["value"])
    ax.annotate("value printed in\nHKSW, Table 2", xy=(hk, -0.12), xytext=(hk, -0.62), ha="center", va="top", fontsize=10, color=TICK,
                arrowprops=dict(arrowstyle="-", color=TICK, lw=1))
    for lab, v, col, _ in pts:
        ax.plot([v], [0], marker="o", markersize=11, color=col, markeredgecolor=BG, markeredgewidth=1.5, zorder=3)
        ax.annotate("%s\n%.4f" % (lab, v), xy=(v, 0.1), xytext=(v, 0.5), ha="center", va="bottom", fontsize=10, color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=1))
    assert abs(hk - val("PRINTED")) < 5e-15 and ylo < val("PRINTED_Ffix") < yhi
    ax.set_xlim(-6.62, -5.08); ax.set_ylim(-1.25, 1.35)
    ax.set_yticks([])
    ax.set_xlabel("lowest eigenvalue of the master equation, in the units of the printed equation (linear scale)")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    fig.subplots_adjust(left=0.04, right=0.975, top=0.97, bottom=0.17)
    save(fig, "two-edits.svg")
    return {lab.replace("\n", " "): v for lab, v, _, _ in pts}


# ------------------------------------------------------------------------------------------------ figure 3
def fig_saturation():
    Lv = jl("results/saturation/level_result.json")["objects"]
    Sp = jl("results/saturation/span_result.json")["objects"]
    names = [("S4", "S⁴"), ("S5", "S⁵"), ("CP2", "CP²"), ("S2xS2", "S²×S²"), ("S2xS3", "S²×S³"),
             ("S3xS3", "S³×S³")]
    rows = []
    for key, lab in names:
        dim = Lv[key]["dim_TT_level"]
        o = Sp[key]
        r0, r1 = o["H_run0"]["rank"], o["H_run1"]["rank"]
        assert r0 == r1, key
        rk = r0
        if "combined_run0" in o:                       # dimension four: triples included
            assert o["combined_run0"]["rank_H_and_T"] == o["combined_run1"]["rank_H_and_T"]
            rk = o["combined_run0"]["rank_H_and_T"]
        assert rk <= dim
        rows.append((lab, dim, rk))
    fig, ax = plt.subplots(figsize=(9.0, 3.9))
    for i, (lab, dim, rk) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.barh(y, 1.0, height=0.5, color=NEUTRAL, alpha=0.3, edgecolor=NEUTRAL, linewidth=1)
        col = ACC if rk == dim else C2
        ax.barh(y, rk / dim, height=0.5, color=col, alpha=0.75, edgecolor=col, linewidth=1)
        ax.text(1.02, y, "%d of %d" % (rk, dim) + ("  (all)" if rk == dim else ""), ha="left", va="center", fontsize=11, color=col)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=12)
    ax.set_xlim(0, 1.3); ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_xticklabels(["0", "1/4", "1/2", "3/4", "all"])
    ax.set_xlabel("share of the vibration patterns at the special pitch that the symmetry recipe produces")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.subplots_adjust(left=0.1, right=0.975, top=0.97, bottom=0.16)
    save(fig, "saturation.svg")
    return rows


if __name__ == "__main__":
    a = fig_one_way_down()
    b = fig_two_edits()
    c = fig_saturation()
    print(json.dumps({"one-way-down": a, "two-edits": b, "saturation": c}))
