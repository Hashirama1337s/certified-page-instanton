"""Stage 2 (exact): from a symbolic cell + metric profile, produce per-half rational data in s (half 0: s = t = tan(chi/2);
half 1: s = cot(chi/2)), all with chi-derivatives, vol folded where stated:
  vol(s), Mh = M/vol (d x d), cosx = cos chi, Jac = |dchi/ds| = 2/(1+s^2),
  per component A: prefactor p_A = sin(chi/2)^|n0_A| cos(chi/2)^|npi_A| (smooth class at the bolts, see NOTES-BL),
  and the three d-vectors g0, g1, g2 with   (L F)/vol = g0 T_k(cos chi) + g1 T_k'(cos chi) + g2 T_k''(cos chi)
  for the trial function F = p_A(chi) T_k(cos chi) e_A, where  L F = -(P F' + B F)' + B^H F' + C F  (Euler-Lagrange
  expression of Q; ' = d/dchi).
  Riccati data: Kv = [[C, BH],[B, P]] (vol folded, U = (F, F')) and M (vol folded), for the index certificate.
Every function is checked to be finite at s = 0 (analytic at the bolt) where required.
"""
import sympy as sp, pickle, sys, time
from radial import load
from metrics import subs_dict, vol as volf, t, n, dchi

sinx = 2 * t / (1 + t**2)
cosx = (1 - t**2) / (1 + t**2)


def C_(e):
    return sp.cancel(sp.together(e))


def finite_at0(e):
    e = C_(e)
    num, den = sp.fraction(e)
    return sp.Poly(den, t).eval(0) != 0


def to_half(e, half):
    return C_(e) if half == 0 else C_(e.subs(t, 1 / t))


def ratdata(e):
    """(num coeffs, den coeffs) in s, ascending powers; each coeff a sympy expr in n (maybe complex)."""
    e = C_(e)
    num, den = sp.fraction(e)
    pn = sp.Poly(num, t); pd = sp.Poly(den, t)
    cn = list(reversed(pn.all_coeffs())); cd = list(reversed(pd.all_coeffs()))
    return (cn, cd)


def prep(tag, metric, verbose=True):
    t0 = time.time()
    cell = load(tag)
    d = cell['Mmat'].shape[0]
    rep, G = subs_dict(metric)
    vv = volf(metric)
    K = cell['Kmat'].applyfunc(lambda e: C_(e.subs(rep) * vv))
    M = cell['Mmat'].applyfunc(lambda e: C_(e.subs(rep) * vv))
    P = K[d:, d:]; B = K[d:, :d]; BH = K[:d, d:]; C = K[:d, :d]
    if verbose: print('substituted %.1fs' % (time.time() - t0), flush=True)
    q = cell['q'] if cell['q'] is not None else 0
    w = cell['w']
    if cell['scalar']:
        n0 = [abs(2 * q)] * d if False else [0] * d   # scalar cells: classes from |2q| below
        n0 = [abs(2 * q)]; npi = [abs(2 * q)]
    else:
        n0 = [abs(2 * q - wa) for wa in w]
        npi = [abs(2 * q + wa) for wa in w]
    dP = P.applyfunc(dchi); dB = B.applyfunc(dchi)
    W = (dP + B - BH).applyfunc(C_); V = (C - dB).applyfunc(C_)
    comps = []
    for A in range(d):
        a0, b0 = int(n0[A]), int(npi[A])
        assert (a0 + b0) % 2 == 0
        p = t**a0 / (1 + t**2)**((a0 + b0) // 2)
        p1 = dchi(p); p2 = dchi(p1)
        c0 = [C_(-P[r, A] * p2 - W[r, A] * p1 + V[r, A] * p) for r in range(d)]
        c1 = [C_(-2 * P[r, A] * p1 - W[r, A] * p) for r in range(d)]
        c2 = [C_(-P[r, A] * p) for r in range(d)]
        e1 = [C_(-(c1[r] * sinx + c2[r] * cosx)) for r in range(d)]
        e2 = [C_(c2[r] * sinx**2) for r in range(d)]
        g = [[C_(x / vv) for x in c0], [C_(x / vv) for x in e1], [C_(x / vv) for x in e2]]
        comps.append(dict(a0=a0, b0=b0, p=p, g=g))
        if verbose: print('  component', A, cell['names'][A], 'classes', a0, b0, '%.1fs' % (time.time() - t0), flush=True)
    Mh = M.applyfunc(lambda e: C_(e / vv))
    out = dict(tag=tag, metric=metric, d=d, names=cell['names'], n0=n0, npi=npi, halves=[])
    for half in (0, 1):
        H = {}
        H['vol'] = ratdata(to_half(vv, half))
        H['jac'] = ratdata(2 / (1 + t**2))
        H['cosx'] = ratdata(to_half(cosx, half))
        H['Mh'] = [[ratdata(to_half(Mh[i, k], half)) for k in range(d)] for i in range(d)]
        H['Kv'] = [[ratdata(to_half(K[i, k], half)) for k in range(2 * d)] for i in range(2 * d)]
        H['M'] = [[ratdata(to_half(M[i, k], half)) for k in range(d)] for i in range(d)]
        H['p'] = [ratdata(to_half(c['p'], half)) for c in comps]
        H['g'] = [[[ratdata(to_half(c['g'][m][r], half)) for r in range(d)] for m in range(3)] for c in comps]
        # analyticity at the bolt (s = 0) of everything used in the Lehmann integrals
        bad = []
        for A, c in enumerate(comps):
            for m in range(3):
                for r in range(d):
                    if not finite_at0(to_half(c['g'][m][r], half)):
                        bad.append(('g', A, m, r))
        for i in range(d):
            for k in range(d):
                if not finite_at0(to_half(Mh[i, k], half)):
                    bad.append(('Mh', i, k))
        Mh0 = sp.Matrix(d, d, lambda i, k: sp.limit(to_half(Mh[i, k], half), t, 0))
        H['Mh0_det'] = sp.simplify(Mh0.det())
        H['bad'] = bad
        out['halves'].append(H)
        if verbose:
            print('half', half, 'non-analytic at bolt:', bad, ' det Mh(0) =', sp.N(H['Mh0_det'].subs(n, sp.Float('0.2817015579', 15)), 6),
                  '%.1fs' % (time.time() - t0), flush=True)
    return out


if __name__ == '__main__':
    tag, metric = sys.argv[1], sys.argv[2]
    out = prep(tag, metric)
    with open('cells/prep_%s_%s.pkl' % (tag, metric), 'wb') as fh:
        pickle.dump(out, fh)
    print('saved prep', tag, metric)
