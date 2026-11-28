# Natural tensors built from the U(2) Killing fields and the two U(2)-invariant 2-forms, as polynomial-valued
# coframe components (functions of x and of the quaternion coordinates y), and their projection to cell coordinates.
import itertools, sys
pass  # (path line of the lab original removed in this copy)
import sympy as sp
from core import Geo, XI, RAD, Y, x, nu, vf_apply
from cell import SYM


class P:
    """Polynomial-valued covariant tensor field; comps dict idx -> expr(x, y, nu)."""

    def __init__(self, geo, r, comps):
        self.geo, self.r, self.T = geo, r, comps

    def get(self, idx):
        return self.T.get(idx, sp.Integer(0))


def eA(A, f):
    return sp.diff(f, x) if A == 0 else vf_apply(XI[A - 1], f)


def cov(F):
    G = F.geo.Gam; out = {}
    for idx in itertools.product(range(4), repeat=F.r):
        for C in range(4):
            v = eA(C, F.get(idx))
            for k in range(F.r):
                for D in range(4):
                    if G[D][C][idx[k]] != 0:
                        v -= G[D][C][idx[k]]*F.get(idx[:k] + (D,) + idx[k + 1:])
            out[(C,) + idx] = v
    return P(F.geo, F.r + 1, out)


def d1form(s):
    C = s.geo.C; out = {}
    for A in range(4):
        for B in range(4):
            out[(A, B)] = eA(A, s.get((B,))) - eA(B, s.get((A,))) - sum(C[A][B][D]*s.get((D,)) for D in range(4))
    return P(s.geo, 2, out)


def killing_flat(geo, a):
    g = geo.g
    return P(geo, 1, {(0,): sp.Integer(0), **{(i,): RAD[a][i - 1]*g[i] for i in (1, 2, 3)}})


def xi1_flat(geo, r2=True):
    # xi_1 = d/dpsi * 2 ; times |y|^2 so that it is homogeneous of the same degree as R (R rows have norm |y|^2)
    rr = sum(v**2 for v in Y) if r2 else 1
    return P(geo, 1, {(1,): geo.g[1]*rr})


def hodge(a):
    geo = a.geo; g = geo.g; vol = geo.vol
    out = {}
    for A, B in itertools.product(range(4), repeat=2):
        v = 0
        for C, D in itertools.product(range(4), repeat=2):
            e = sp.LeviCivita(A, B, C, D)
            if e != 0:
                v += e*a.get((C, D))/(g[C]*g[D])
        out[(A, B)] = vol*v/2
    return P(geo, 2, out)


def sd(a, sign):
    s = hodge(a)
    return P(a.geo, 2, {k: (a.get(k) + sign*s.get(k))/2 for k in itertools.product(range(4), repeat=2)})


def omega(geo, sign):
    g = geo.g
    c01, c23 = geo.r01, geo.r23
    return P(geo, 2, {(0, 1): c01, (1, 0): -c01, (2, 3): sign*c23, (3, 2): -sign*c23})


def compose(a, b):
    g = a.geo.g
    return P(a.geo, 2, {(A, B): sum(a.get((A, C))*b.get((C, B))/g[C] for C in range(4)) for A, B in itertools.product(range(4), repeat=2)})


def symprod(s, t):
    return P(s.geo, 2, {(A, B): (s.get((A,))*t.get((B,)) + s.get((B,))*t.get((A,)))/2 for A, B in itertools.product(range(4), repeat=2)})


def scale(f, a):
    return P(a.geo, a.r, {k: f*v for k, v in a.T.items()})


def add(*ts):
    out = {}
    for t in ts:
        for k, v in t.T.items():
            out[k] = out.get(k, 0) + v
    return P(ts[0].geo, ts[0].r, out)


def tracefree(h):
    g = h.geo.g
    tr = sum(h.get((A, A))/g[A] for A in range(4))
    return P(h.geo, 2, {(A, B): h.get((A, B)) - (tr*g[A]/4 if A == B else 0) for A, B in itertools.product(range(4), repeat=2)})


def symmetrize(h):
    return P(h.geo, 2, {(A, B): (h.get((A, B)) + h.get((B, A)))/2 for A, B in itertools.product(range(4), repeat=2)})


def interior(v, a):
    """(iota_V a)_B = V^A a_AB, V given as 1-form (index raised with g)."""
    g = a.geo.g
    return P(a.geo, 1, {(B,): sum(v.get((A,))*a.get((A, B))/g[A] for A in range(4)) for B in range(4)})


def project(h, basis, Bmat, n):
    """Coframe sym 2-tensor with polynomial components -> cell coordinates u_s(x) (exact), plus residual check."""
    monos = sorted(set(m for f in basis for m in sp.Poly(f, *Y).as_dict()))
    Bm = sp.Matrix([[sp.Poly(f, *Y).as_dict().get(m, 0) for f in basis] for m in monos])
    pinv = (Bm.T*Bm).inv()*Bm.T
    flat = []
    for (A, B) in SYM:
        e = sp.expand(sp.together(h.get((A, B))))
        num, den = sp.fraction(sp.together(e))
        pd = sp.Poly(sp.expand(num), *Y).as_dict()
        extra = set(pd) - set(monos)
        assert not extra, ('component outside the cell functions', (A, B))
        vec = sp.Matrix([pd.get(m, 0) for m in monos])
        c = pinv*vec
        assert all(sp.expand(v) == 0 for v in (Bm*c - vec)), 'not in span'
        flat.extend([ci/den for ci in c])
    flat = sp.Matrix(flat)
    BtB = (Bmat.T*Bmat).inv()
    u = BtB*Bmat.T*flat
    res = flat - Bmat*u
    return [sp.cancel(v) for v in u], res
