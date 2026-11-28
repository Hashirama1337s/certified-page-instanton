# Writes ../results/T.json in BAR-T's format from cert_out.json (all numbers certified unless labelled float/null).
import json
from pathlib import Path

H = Path(__file__).resolve().parent
R = json.loads((H / 'cert_out.json').read_text())
N = {}
for k in ('A', 'B'):
    for c in json.loads((H.parent.parent / 'v5_allsectors' / 'results' / f'N_{k}.json').read_text())['cells']:
        r = N.setdefault((float(c['j']), float(c['q'])), [None, None])
        for i, f in enumerate(('lowest_tt', 'lowest_scalar')):
            if c[f] is not None:
                r[i] = c[f] if r[i] is None else min(r[i], c[f])

sc = {(s['j'], s['q']): s for s in R['scalar']}
ctrl = []
for c in R['cells']:
    k = (c['j'], c['q'])
    fs = None
    if k in sc:
        s = sc[k]
        fs = max(v for v in (s['f_point'], s['f_legendre']) if v is not None)
        if k == (0.0, 0.0):
            fs = 0.0               # the constants: the angular bound is exactly 0 here; lambda_1 comes from BAR-C seat A
    ctrl.append(dict(j=c['j'], q=c['q'], f_tt=c['f_tt'], f_s=fs))

# own replay of T-ctrl
viol = [(d['j'], d['q']) for d in ctrl
        if (d['f_tt'] is not None and N[(d['j'], d['q'])][0] is not None and d['f_tt'] > N[(d['j'], d['q'])][0] + 1e-9)
        or (d['f_s'] is not None and N[(d['j'], d['q'])][1] is not None and d['f_s'] > N[(d['j'], d['q'])][1] + 1e-9)]
# T-null (sealed): curvature doubled; caught if it beats a computed eigenvalue or goes negative in a known-positive cell.
null_hits = [(n['j'], n['q'], n['f_num']) for n in R['null2'] if N[(n['j'], n['q'])][0] is not None and
             (n['f_num'] < 0 < N[(n['j'], n['q'])][0] or n['f_num'] > N[(n['j'], n['q'])][0] + 1e-9)]
flip_hits = [(n['j'], n['q'], n['f_num'], N[(n['j'], n['q'])][0]) for n in R['nullflip'] if N[(n['j'], n['q'])][0] is not None
             and n['f_num'] > N[(n['j'], n['q'])][0] + 1e-9]
# J0: smallest half-integer j* with every cell j >= j* certified positive (cells j <= 4 here + closed-form tail j >= J_an)
J_an = R['tail']['J_an']
bad_j = sorted({d['j'] for d in ctrl if d['f_tt'] is None or d['f_tt'] <= 0})
j_star = (max(bad_j) + 0.5) if bad_j else 0.0
assert J_an <= 4.0 + 1e-9
J0 = int(-(-j_star // 1))                 # int per the bar's format (ceil); the sharp half-integer value is j_star
low_s = sorted({d['j'] for d in ctrl if d['f_s'] is not None and d['f_s'] < 1.6 and (d['j'], d['q']) != (0.0, 0.0)})
js_star = (max(low_s) + 0.5) if low_s else 0.0
J_S = int(-(-js_star // 1))
t = R['tail']
gap = {}
for d in ctrl:
    ref = N[(d['j'], d['q'])][0]
    g = gap.setdefault(d['j'], [None, None])
    if ref is not None:
        g[0] = ref if g[0] is None else min(g[0], ref)
    g[1] = d['f_tt'] if g[1] is None else min(g[1], d['f_tt'])
need = [(d['j'], d['q']) for d in ctrl if d['f_tt'] <= 0]
tail = (f"Certified for ALL j >= {j_star:g}: every cell (j,q) has lowest eigenvalue of L = Delta_L - 2Lambda on trace-free "
        f"(hence TT) tensors > 0. For j >= {J_an:g} by the closed form mu_min(j,q) >= f_tail(j) = alpha j(j+1) - c0 with "
        f"alpha = 2nu/K >= {t['alpha_lower']:.9f}, c0 <= {t['c0_upper']:.9f} (beta <= {t['beta']:.6f}, sigma23 <= {t['sigma23']:.6f}, "
        f"p <= {t['p']:.6f}; eps = 1/2), f_tail({J_an:g}) > 0 and increasing; for {j_star:g} <= j < {J_an:g} by the cell-by-cell "
        f"interval certificates in ctrl. J0 = {J0} is that threshold rounded up to an int (format).")
notes = (f"Bound: drop |nabla_0 h|^2 >= 0 (no boundary terms: bolts are interior points), keep the angular part exactly "
         f"(T_1 diagonal in the helicity basis, W1 = i(2q + nu_tau(x)); T_2,T_3 with Casimir j(j+1)-k^2 over b^2) plus P = -2Rm; "
         f"f_tt = certified inf_x lambda_min(A_cell(x)) by interval Cholesky of D A D - lam D^2 (D = a1 on non-regular bolt components). "
         f"Bounds trace-free kappa=0 eigenvalues, so TT ones a fortiori. Own T-ctrl replay violations: {viol}. "
         f"T-null (curvature doubled, float minima): caught in {len(null_hits)} cells, e.g. {null_hits[:4]}. Extra unsealed null "
         f"(curvature sign flipped, +2Rm): beats a B4 eigenvalue in {len(flip_hits)} cells, e.g. {flip_hits[:3]}. "
         f"Cells with f_tt <= 0 still needing a certificate: {need}. Scalar: f_S >= 4nu j(j+1)/K >= {R['scalar_allj']['coef_lower']:.6f} j(j+1) "
         f"for all cells (>= 1.6 for j >= 1); f_s = max(pointwise, Legendre/Hardy sharpening). (0,0): f_s = 0 (constants), its "
         f"lambda_1 is BAR-C seat A's enclosure [1.88300372600133, 1.88300372601225]. J_S sharp value {js_star:g}. "
         f"Gap per j (B4 min lowest_tt, our min f_tt): {{{', '.join(f'{j:g}: {g[0]}, {g[1]:.4f}' for j, g in sorted(gap.items()))}}}.")
fmap = {(d['j'], d['q']): d['f_tt'] for d in ctrl}
strict = [h for h in null_hits if fmap[(h[0], h[1])] > 0]
notes += (f" DISCLOSURE on T-null: the sealed rule is met, but only in cells where the honest bound is already <= 0 "
          f"(strict catches, honest bound > 0 but doubled < 0: {strict}); the doubled-curvature bound never exceeds a B4 "
          f"eigenvalue. So the sealed null is vacuous as a test of the control; the sign-flip null above is the one that "
          f"actually trips T-ctrl (cell (0,0)).")
T = dict(J0=J0, J_S=J_S, null_caught=bool(null_hits), ctrl=ctrl, tail_statement=tail, notes=notes)
(H.parent / 'results' / 'T.json').write_text(json.dumps(T, indent=1))
print('J0', J0, 'j_star', j_star, 'J_S', J_S, 'js_star', js_star, 'viol', viol, 'null_hits', null_hits, 'flip', flip_hits)
print('need', need)
for j, g in sorted(gap.items()):
    print('gap j=%.1f  B4 %s  ours %.4f' % (j, g[0], g[1]))
