# BAR-T certification run.  Every certified number below is a rigorous statement about the Page metric (nu = the root of
# nu^4 + 4nu^3 - 6nu^2 + 12nu - 3 in (0,1), enclosed by nuball.py), proved by interval Cholesky (Arb) over a cover of [-1, 1].
#   cell bound   : lambda_min(A_cell(x)) >= lam for all x in (-1,1)  <=>  M_lam(x) = D A D - lam D^2 > 0  (cellop.M_cong)
#   tail consts  : beta >= sup |nu_tau(x)|, sigma >= sup lambda_max(g2*g2 + g3*g3), p >= sup lambda_max(-P)
#   scalar       : 4q^2/a1^2 + 4(C - q^2)/b^2 >= lam (pointwise), and the Legendre (Hardy-type) sharpening.
import json, sys, time
import numpy as np
from flint import arb, acb, fmpq
import cellop as co

T0 = time.time()
JMAX = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
DEPTH = 16
log = open('cert.log', 'w')


def say(*a):
    s = ' '.join(str(t) for t in a)
    print(s, flush=True); log.write(s + '\n'); log.flush()


def q_of(v):
    return fmpq(int(np.floor(v*2**40)), 2**40)          # rational just below v


# ---- cover of [-1, 1] -------------------------------------------------------------------------------------------
def knots(n):
    th = np.linspace(0, np.pi/2, n + 1)
    xr = sorted({fmpq(0), fmpq(1)} | {fmpq(int(round(np.cos(t)*2**24)), 2**24) for t in th})
    right = [(xr[i], xr[i + 1]) for i in range(len(xr) - 1) if xr[i] < xr[i + 1]]
    left = [(-b, -a) for (a, b) in right][::-1]
    return left, right


LEFT, RIGHT = knots(48)
CACHE = {}


def pt_of(a, b):
    k = (a, b)
    if k not in CACHE:
        CACHE[k] = co.Pt(xl=a, xu=b)
    return CACHE[k]


def cover_ok(check, pieces, depth=DEPTH):
    """True iff check(pt, xe) certifies on every piece (bisecting up to depth). Returns (ok, n_leaves)."""
    n = 0
    stack = [(a, b, xe, depth) for (a, b, xe) in pieces]
    while stack:
        a, b, xe, d = stack.pop()
        if check(pt_of(a, b), xe):
            n += 1
            continue
        if d == 0:
            return False, n
        m = (a + b)/2
        stack += [(a, m, xe, d - 1), (m, b, xe, d - 1)]
    return True, n


PIECES = [(a, b, -1) for (a, b) in LEFT] + [(a, b, 1) for (a, b) in RIGHT]

# ---- float preview on a grid (locates the minimum; not a certificate) -----------------------------------------
th = np.linspace(0, np.pi, 801)[1:-1]
XS = np.concatenate([np.cos(th), [1 - 1e-10, -1 + 1e-10]])
FPTS = [co.Pt(xv=x) for x in XS]


def fmin(j, q, curv=1.0):
    best = np.inf; xb = None
    for pt, x in zip(FPTS, XS):
        idx, W1, Ap = co.cell_parts(pt, j, q)
        if not idx:
            return None, None
        A = np.array(Ap, complex) + np.diag([abs(w)**2 for w in W1])/pt.a1**2
        if curv != 1.0:
            ii = [t for t, _ in idx]
            A = A + (curv - 1)*np.array(pt.Rm2)[np.ix_(ii, ii)]
        e = np.linalg.eigvalsh((A + A.conj().T)/2)[0]
        if e < best:
            best, xb = e, x
    return best, xb


def certify_cell(j, q, f, curv=1.0):
    """largest lam = f - delta (delta = 1e-4, 1e-3, ...) that certifies; returns (lam_float, delta, leaves)."""
    for rel in (1e-4, 1e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1.0):
        delta = rel*max(1.0, abs(f))
        lam = q_of(f - delta)
        ok, n = cover_ok(lambda pt, xe: co.chol_pd(co.M_cong(pt, j, q, xe, arb(lam), curv)), PIECES)
        if ok:
            return float(lam.p)/float(lam.q), delta, n
    return None, None, None


def cells(jmax):
    j = 0.0
    while j <= jmax + 1e-9:
        for q in np.arange(-j - 2, j + 2.01, 1.0):
            if co.cell_index(j, q):
                yield float(j), float(q)
        j += 0.5


res = {'cells': [], 'null2': [], 'nullflip': []}
say('BAR-T cert: nu ball', co.NUB.str(25), ' prec', 128, ' initial pieces', len(PIECES))
for (j, q) in cells(JMAX):
    f, xb = fmin(j, q)
    lam, delta, n = certify_cell(j, q, f)
    f2, x2 = fmin(j, q, curv=2.0)
    ff, xf = fmin(j, q, curv=-1.0)
    res['cells'].append(dict(j=j, q=q, f_num=f, x_min=xb, f_tt=lam, delta=delta, leaves=n))
    res['null2'].append(dict(j=j, q=q, f_num=f2, x_min=x2))
    res['nullflip'].append(dict(j=j, q=q, f_num=ff, x_min=xf))
    say('cell j=%.1f q=%+.1f  f_num=%10.5f @x=%+.4f  certified f_tt=%s (delta %s, %s leaves)   null(2x curv) %.4f   null(+2Rm) %.4f'
        % (j, q, f, xb, 'FAIL' if lam is None else '%.6f' % lam, delta, n, f2, ff))

# ---- tail constants ---------------------------------------------------------------------------------------------
fb = fs = fp = 0.0
for pt in FPTS:
    fb = max(fb, max(abs((pt.g1d[t]/(-1j)).real + 2*co.S_TAU[t]) for t in range(9)))
    g2 = np.array(pt.gam2)*pt.a1; g3 = np.array(pt.gam3)*pt.a1
    fs = max(fs, np.linalg.eigvalsh(g2.conj().T @ g2 + g3.conj().T @ g3).max())
    P = np.array(pt.P); fp = max(fp, np.linalg.eigvalsh(-(P + P.conj().T)/2).max())
say('tail float sups: beta %.6f sigma %.6f p %.6f' % (fb, fs, fp))
# W1_tau = i (2k + mu_tau), mu_tau = -(g01 n01 + g23 s); |W1| = |2q + nu_tau|, nu_tau = mu_tau - 2 s_tau.
def beta_ok(pt, xe, B):
    for t in range(9):
        nu_t = (pt.g1d[t]*acb(0, 1)).real - 2*co.S_TAU[t]      # g1d = -i(...)  ->  i*g1d = (...) = -mu ; sign irrelevant
        if not (abs(nu_t) < B):
            return False
    return True
# note: i*g1d = g01 n01 + g23 s = -mu, so |(i g1d) - 2s|... use |mu - 2s| = |-(i g1d) - 2s| = |(i g1d) + 2s|:
def beta_ok(pt, xe, B):                                      # noqa: F811 (the correct sign)
    for t in range(9):
        v = (pt.g1d[t]*acb(0, 1)).real + 2*co.S_TAU[t]
        if not (abs(v) < B):
            return False
    return True


def herm_le(pt, H, c):                                       # c I - H > 0 ?
    d = len(H)
    M = [[(acb(c) if a == b else acb(0)) - H[a][b] for b in range(d)] for a in range(d)]
    return co.chol_pd(M)


def H23(pt):
    g2 = [[pt.gam2[t][s]*pt.a1 for s in range(9)] for t in range(9)]
    g3 = [[pt.gam3[t][s]*pt.a1 for s in range(9)] for t in range(9)]
    return [[sum(g[u][t].conjugate()*g[u][s] for g in (g2, g3) for u in range(9)) for s in range(9)] for t in range(9)]


consts = {}
for name, fv, chk in (('beta', fb, lambda pt, xe, c: beta_ok(pt, xe, c)),
                      ('sigma23', fs, lambda pt, xe, c: herm_le(pt, H23(pt), c)),
                      ('p', fp, lambda pt, xe, c: herm_le(pt, [[-v for v in row] for row in pt.P], c))):
    for rel in (1e-4, 1e-3, 1e-2, 5e-2):
        c = fmpq(int(np.ceil(fv*(1 + rel)*2**30)) + 1, 2**30)
        ok, n = cover_ok(lambda pt, xe: chk(pt, xe, arb(c)), PIECES)
        if ok:
            consts[name] = (c, n)
            break
    say('certified %s <= %.9f (%s leaves)' % (name, float(consts[name][0].p)/float(consts[name][0].q), consts[name][1]))
nu = co.NUB
K = (3 + 3*nu**2)/(3 + nu**2)
alpha = 2*nu/K                    # eps = 1/2: 4(1-eps)/b_max^2, b_max^2 = K/nu (x = 0)
gam = 4/K                         # 4/a1_max^2 with a1^2 = K U (1-x^2) <= K (0 < U <= 1)
w = 2 + arb(consts['beta'][0])/2
c0 = alpha*gam*w*w/(gam - alpha) + arb(consts['sigma23'][0]) + arb(consts['p'][0])
J_an = None
jj = 0.0
while J_an is None:
    v = alpha*arb(fmpq(int(round(4*jj*(jj + 1))), 4)) - c0
    if v > 0:
        J_an = jj
    jj += 0.5
say('tail: f_tail(j) = alpha j(j+1) - c0, alpha = 2nu/K =', alpha.str(12), ' c0 =', c0.str(12), ' J_an =', J_an)
say('       f_tail(J_an) =', (alpha*arb(fmpq(int(round(4*J_an*(J_an + 1))), 4)) - c0).str(10))
# RELEASE FIX 2026-11-28: the two stored bounds are rounded outward (float() rounds to nearest)
res['tail'] = dict(eps=0.5, alpha=float(alpha.mid()), c0_upper=float(np.nextafter(float(c0.upper()), np.inf)), beta=float(consts['beta'][0]),
                   sigma23=float(consts['sigma23'][0]), p=float(consts['p'][0]), J_an=J_an,
                   alpha_lower=float(np.nextafter(float(alpha.lower()), -np.inf)))

# ---- scalar cells -----------------------------------------------------------------------------------------------
def scal_ok(pt, j, q, lam):
    C = arb(fmpq(int(round(4*j*(j + 1))), 4)); qq = arb(fmpq(int(round(2*q)), 2))
    b2 = pt.b*pt.b; a2 = pt.a1*pt.a1
    if q == 0:
        return (4*C/b2 - lam) > 0
    return (4*qq*qq + a2*(4*(C - qq*qq)/b2 - lam)) > 0

# Legendre constants: m1 <= inf b^2 U, m2 <= inf b^2/U (U = KU/K)
def lo_inf(fun):
    v = None
    stack = list(PIECES)
    for (a, b, xe) in stack:
        pt = pt_of(a, b)
        u = fun(pt).lower()
        v = u if v is None else min(v, u)
    return v
Kf = K
m1 = lo_inf(lambda pt: pt.b*pt.b*co.RF_KU(pt.X)/Kf)
m2 = lo_inf(lambda pt: pt.b*pt.b*Kf/co.RF_KU(pt.X))
say('Legendre constants: m1 <= inf b^2 U :', m1, ' m2 <= inf b^2/U :', m2)
res['scalar'] = []
for (j, q) in cells(JMAX):
    if abs(q) > j + 1e-9:
        continue
    fsv = min(4*q*q/pt.a1**2 + 4*(j*(j + 1) - q*q)/pt.b**2 for pt in FPTS)
    lam = None
    for rel in (1e-6, 1e-4, 1e-2):
        L = q_of(fsv - rel*max(1, fsv))
        ok, n = cover_ok(lambda pt, xe: scal_ok(pt, j, q, arb(L)), PIECES)
        if ok:
            lam = float(L.p)/float(L.q); break
    C = arb(fmpq(int(round(4*j*(j + 1))), 4)); aq = arb(fmpq(int(round(2*abs(q))), 2))
    M1 = arb(m1); M2 = arb(m2)
    fl = nu*(4*aq*aq*M2 + 2*aq*(M1*M2).sqrt() + 4*K*(C - aq*aq))/(K*K)
    res['scalar'].append(dict(j=j, q=q, f_point=lam, f_legendre=float(fl.lower())))
    say('scalar j=%.1f q=%+.1f  pointwise %s   Legendre %.6f' % (j, q, lam, float(fl.lower())))
fall = 4*nu/K
say('scalar all-j: f_S(j,q) >= 4 nu j(j+1)/K, 4nu/K =', fall.str(12), ' at j=1:', (2*fall).str(10))
res['scalar_allj'] = dict(coef_lower=float(fall.lower()))
res['time_s'] = time.time() - T0
json.dump(res, open('cert_out.json', 'w'), indent=1)
say('DONE %.1fs' % (time.time() - T0))
