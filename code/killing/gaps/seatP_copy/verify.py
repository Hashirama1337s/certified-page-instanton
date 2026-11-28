# EXACT verification of a closed-form cell solution h = sum_s u_s(x) B_s (u_s rational in x, nu; or with sqrt(R)):
#   (a) symbolic route: build L h - mu h, div h, tr h with sympy, put each component over a common denominator,
#       reduce the numerator modulo Page's quartic -> must be identically 0;
#   (b) proof-by-degree route (independent): rigorous degree bound of every residual numerator from the expression
#       tree, then exact evaluation in Q(nu) at (bound + 1) distinct rational points.
import pickle, sys, time
pass  # (path line of the lab original removed in this copy)
import sympy as sp
from core import Geo, Field, L_op, divergence, trace, x, nu, QUART, spin_rep
from cell import SYM
from pipe import ev, qn_const, Lin

PROGRESS = True


def field_from(geo, Ms, n, us, Bmat):
    comps = {}
    for i, (A, B) in enumerate(SYM):
        v = sp.zeros(n, 1)
        for s in range(len(us)):
            for k in range(n):
                cf = Bmat[i*n + k, s]
                if cf != 0 and us[s] != 0:
                    v[k] += cf*us[s]
        comps[(A, B)] = v; comps[(B, A)] = v
    return Field(geo, Ms, 2, comps)


def residual_trees(name, j, us, Bmat, mu, mult=(0, 1)):
    geo = Geo(name)
    basis, Ms = spin_rep(j, *mult)
    n = len(basis)
    h = field_from(geo, Ms, n, us, Bmat)
    dx = lambda e: sp.diff(e, x)
    Lh, d1 = L_op(h, dx)
    out = []
    for (A, B) in SYM:
        for k in range(n):
            out.append((f'L{A}{B}[{k}]', Lh.get((A, B))[k] - mu*h.get((A, B))[k]))
    dv = divergence(h, d1)
    for B in range(4):
        for k in range(n):
            out.append((f'div{B}[{k}]', dv[B][k]))
    tr = trace(h)
    for k in range(n):
        out.append((f'tr[{k}]', tr[k]))
    return out


def symbolic_zero(e):
    e = sp.together(e)
    num = sp.expand(sp.numer(e))
    if num == 0:
        return True
    if num.has(nu):
        num = sp.expand(sp.rem(num, QUART, nu))
    return num == 0


def degbound(e, memo):
    """(deg num, deg den) bound in x of a sympy tree, as a rational function of x."""
    if e in memo:
        return memo[e]
    if e.is_Number or (e.is_Symbol and e is not x):
        r = (0, 0)
    elif e is x:
        r = (1, 0)
    elif e.is_Add:
        n, d = 0, 0
        for a in e.args:
            na, da = degbound(a, memo)
            n = max(n + da, na + d); d = d + da
        r = (n, d)
    elif e.is_Mul:
        n = d = 0
        for a in e.args:
            na, da = degbound(a, memo); n += na; d += da
        r = (n, d)
    elif e.is_Pow and e.exp.is_Integer:
        nb, db = degbound(e.base, memo); k = int(e.exp)
        r = (k*nb, k*db) if k >= 0 else (-k*db, -k*nb)
    else:
        raise ValueError(f'degbound: {type(e)} {e}')
    memo[e] = r
    return r


def points_proof(trees, extra_pts=3):
    memo = {}
    bounds = [degbound(e, memo)[0] for _, e in trees]
    B = max(bounds)
    npts = B + 1 + extra_pts
    pts = [sp.Rational(2*i + 1, 2*npts + 7) - sp.Rational(1, 2) for i in range(npts)]
    bad = 0
    for i, p in enumerate(pts):
        cache = {}
        x0 = qn_const(p)
        for name_, e in trees:
            try:
                v = ev(e, x0, cache)
            except AssertionError:
                raise
            if not (v.c.iszero() and not v.d):
                bad += 1
        if PROGRESS and i % 100 == 0:
            print(f'   point {i}/{npts}', flush=True)
    return B, npts, bad


if __name__ == '__main__':
    name, j, solfile, idx, mu = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sp.Rational(sys.argv[5])
    route = sys.argv[6] if len(sys.argv) > 6 else 'both'
    D = pickle.load(open(solfile, 'rb'))
    us = D['us'][idx] if 'us' in D else D[idx]
    Bmat = D['Bmat']
    t0 = time.time()
    trees = residual_trees(name, j, us, Bmat, mu)
    print(f'{name} j={j} {solfile}#{idx} mu={mu}: {len(trees)} residual components built ({time.time() - t0:.1f}s)', flush=True)
    if route in ('both', 'points'):
        B, npts, bad = points_proof(trees)
        print(f'  degree-bound proof: numerator degree <= {B}; exact Q(nu) evaluation at {npts} points: {bad} nonzero values '
              f'({time.time() - t0:.1f}s)', flush=True)
    if route in ('both', 'symbolic'):
        nz = []
        for k, (lab, e) in enumerate(trees):
            if not symbolic_zero(e):
                nz.append(lab)
            if PROGRESS and k % 10 == 0:
                print(f'   symbolic {k}/{len(trees)} ({time.time() - t0:.0f}s)', flush=True)
        print(f'  symbolic route (together, numerator mod quartic): nonzero components: {nz} ({time.time() - t0:.1f}s)')
