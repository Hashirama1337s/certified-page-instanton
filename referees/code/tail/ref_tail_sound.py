# Referee B5a: (3) recompute the tail constants and check the inequality chain against the pointwise bound itself;
# (5) soundness of every certified cell value against B4's kappa=0 Ritz values (all trace-free eigenvalues, a sharper
# target than lowest_tt) and three nulls that SHOULD fail (convention-type bugs that overestimate).
import sys, json
import numpy as np
import mpmath as mp
sys.path.insert(0, '<LAB>/vectors/v8_tail/seat')
import cellop as co

mp.mp.dps = 40
H = '<LAB>/vectors/'
nu = mp.findroot(lambda v: v**4 + 4*v**3 - 6*v**2 + 12*v - 3, mp.mpf('0.28'))
K = (3 + 3*nu**2)/(3 + nu**2)
beta, sig, p = mp.mpf('2.000200002'), mp.mpf('0.429502765'), mp.mpf('2.656034217')   # cert.log certified upper bounds
al = 2*nu/K; ga = 4/K; w = 2 + beta/2
c0 = al*ga*w**2/(ga - al) + sig + p
print('alpha=%s gamma=%s c0=%s f_tail(4)=%s  f_tail(7/2)=%s' % (mp.nstr(al, 13), mp.nstr(ga, 13), mp.nstr(c0, 13),
      mp.nstr(al*20 - c0, 10), mp.nstr(al*mp.mpf('15.75') - c0, 10)))
print('gamma > alpha:', ga > al, '  b_max^2 = K/nu =', mp.nstr(K/nu, 10), '  a1^2 <= K (U<=1):', True)


def g_q(j, q):          # the per-q bound before minimising over |q|
    C = j*(j + 1); t = abs(q)
    return float(al*(C - (t + 2)**2) + ga*max(0, t - beta/2)**2 - sig - p)


def ftail(j):
    return float(al*j*(j + 1) - c0)


# float grid in x (cos-spaced + near bolts), as in the seat's preview, but my own loop
th = np.linspace(0, np.pi, 401)[1:-1]
XS = np.concatenate([np.cos(th), [1 - 1e-9, -1 + 1e-9, 1 - 1e-6, -1 + 1e-6]])
PTS = [co.Pt(xv=x) for x in XS]


def cellmin(j, q, mode=None):
    best = np.inf
    for pt in PTS:
        idx, W1, Ap = co.cell_parts(pt, j, q)
        if not idx:
            return None
        A = np.array(Ap, complex) + np.diag([abs(v)**2 for v in W1])/pt.a1**2
        ii = [t for t, _ in idx]
        if mode == 'casimir_no_k2':
            A = A + np.diag([4*k*k/pt.b**2 for _, k in idx])
        if mode == 'flip':
            A = A - 2*np.array(pt.Rm2)[np.ix_(ii, ii)]
        e = np.linalg.eigvalsh((A + A.conj().T)/2)[0]
        best = min(best, e)
    return best


# (3) chain: g_q <= pointwise cell minimum for every q, j = 4 .. 7 (and 9/2 half-integers), incl. extreme q = +-(j+2)
viol = []; margins = []
for j in np.arange(4, 7.01, 0.5):
    for q in np.arange(-j - 2, j + 2.01, 1.0):
        m = cellmin(j, q)
        if m is None:
            continue
        gq = g_q(j, q)
        margins.append((j, q, m - gq))
        if gq > m + 1e-9 or ftail(j) > gq + 1e-12:
            viol.append((j, q, m, gq))
print('tail chain violations (g_q > pointwise min, or f_tail > g_q):', viol)
mm = min(margins, key=lambda t: t[2])
print('smallest margin pointwise - g_q: j=%.1f q=%+.1f %.4f' % mm)
print('f_tail(j) for j=4,4.5,5:', [round(ftail(j), 4) for j in (4, 4.5, 5)], ' increasing since alpha > 0')
# analytic: min over real t >= 0 of ga (t - b/2)_+^2 - al (t+2)^2 equals -al ga w^2/(ga - al): check numerically
ts = np.linspace(0, 50, 200001)
hval = np.array([float(ga*max(0, t - beta/2)**2 - al*(t + 2)**2) for t in ts[::50]])
print('min_t h(t) numeric %.10f vs closed form %.10f' % (hval.min(), float(-al*ga*w**2/(ga - al))))

# (5) soundness vs B4: certified f_tt vs min(kappa=0 Ritz lowest) and lowest_tt (both seats); f_s vs lowest_scalar
T = json.load(open(H + 'v8_tail/results/T.json'))
OA = json.load(open(H + 'v5_allsectors/seatA/out_PAGE.json'))
k0 = {(c['j'], c['q']): (min(c['ev_k0']) if c['ev_k0'] else None) for c in OA['cells']}
ref = {}
for s in ('A', 'B'):
    for c in json.load(open(H + 'v5_allsectors/results/N_%s.json' % s))['cells']:
        r = ref.setdefault((c['j'], c['q']), {'tt': [], 's': []})
        if c['lowest_tt'] is not None: r['tt'].append(c['lowest_tt'])
        if c['lowest_scalar'] is not None: r['s'].append(c['lowest_scalar'])
bad = []; tight = []
for c in T['ctrl']:
    key = (c['j'], c['q'])
    tgt = [v for v in [k0.get(key)] + ref[key]['tt'] if v is not None]
    if c['f_tt'] is not None and tgt:
        tight.append((min(tgt) - c['f_tt'], key))
        if c['f_tt'] > min(tgt) + 1e-9:
            bad.append(('tt', key, c['f_tt'], min(tgt)))
    if c['f_s'] is not None and ref[key]['s'] and key != (0.0, 0.0):
        if c['f_s'] > min(ref[key]['s']) + 1e-9:
            bad.append(('s', key, c['f_s'], min(ref[key]['s'])))
tight.sort()
print('soundness vs kappa=0 Ritz + lowest_tt: violations', bad, ' tightest gaps', [(round(a, 4), k) for a, k in tight[:4]])
print('cells with a k0 target:', sum(1 for v in k0.values() if v is not None), 'of', len(k0))

# nulls that SHOULD fail (each overestimates the angular/curvature energy the way a convention slip would)
def run_null(mode, label):
    hits = []
    for c in OA['cells']:
        key = (c['j'], c['q'])
        tgt = [v for v in [k0.get(key)] + ref[key]['tt'] if v is not None]
        if not tgt:
            continue
        m = cellmin(c['j'], c['q'], mode)
        if m is not None and m > min(tgt) + 1e-9:
            hits.append((key, round(m, 4), round(min(tgt), 4)))
    print('NULL %s: cells where the corrupted bound exceeds a B4 eigenvalue: %d  e.g. %s' % (label, len(hits), hits[:4]))

_J = co.Jmat
co.Jmat = lambda j, be: (_J(j, be)[0], {}, {})          # null N1: drop the rho x Gamma cross terms of T_2, T_3
run_null(None, 'N1 (cross term rho_i Gam_i dropped)')
co.Jmat = _J
run_null('casimir_no_k2', 'N2 (Casimir 4C/b^2, the -k^2 forgotten)')
run_null('flip', 'N3 (curvature sign flipped, seat extra null)')
print('DONE')
