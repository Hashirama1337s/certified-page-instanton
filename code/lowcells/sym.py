# BAR-T seat: exact frame data of the Page metric as rational functions of (x, nu), split by sqrt-parity.
# Same geometry as geom.py (copied from v5_allsectors/seatA): g = F^2 dx^2 + a1^2 w1^2 + b^2 (w2^2 + w3^2), x = cos chi,
# F a1 = K, a1^2 = A1 = K U (1-x^2), b^2 = B2 = K (1/nu - nu x^2).  Frame E0 = F^-1 d/dx, E_i = xi_i / a_i.
# Symbols p = a1, r = b are kept as letters; d p/dx = A1'/(2p), d r/dx = B2'/(2r).  Every quantity is reduced to
# c0 + c1 p + c2 r + c3 p r with c_k rational in (x, nu): no hidden square roots, so Arb can enclose it on x-balls.
import pickle
import sympy as sp

x, nu, p, r = sp.symbols('x nu p r')
K = (3 + 3*nu**2)/(3 + nu**2)
U = 1 - 2*nu**2*(1 - x**2)/((3 + nu**2)*(1 - nu**2*x**2))
A1 = sp.cancel(K*U*(1 - x**2))
B2 = sp.cancel(K*(1/nu - nu*x**2))
EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}


def ddx(f):
    return sp.diff(f, x) + sp.diff(f, p)*sp.diff(A1, x)/(2*p) + sp.diff(f, r)*sp.diff(B2, x)/(2*r)


def E0(f):                         # (1/F) d/dx = (a1/K) d/dx
    return p/K*ddx(f)


def reduce_(e):
    """Return dict {(i,k): rational(x,nu)} with e = sum c_ik p^i r^k, i,k in {0,1}."""
    e = sp.together(sp.expand(e)) if e != 0 else sp.Integer(0)
    if e == 0:
        return {}
    num, den = sp.fraction(sp.together(e))
    num = sp.Poly(sp.expand(num), p, r); den = sp.Poly(sp.expand(den), p, r)
    dm = den.monoms()
    assert len(dm) == 1, ('non-monomial denominator in p,r', den)
    (ap, ar), = dm
    dc = den.coeffs()[0]
    out = {}
    for (i, k), c in zip(num.monoms(), num.coeffs()):
        ii, kk = i - ap, k - ar                 # exponent may be negative: p^-1 = p / A1 etc.
        fac = A1**sp.floor(sp.Rational(ii, 2))*B2**sp.floor(sp.Rational(kk, 2))
        key = (ii % 2, kk % 2)
        out[key] = out.get(key, 0) + c*fac/dc
    return {k: sp.factor(sp.cancel(v)) for k, v in out.items() if sp.cancel(v) != 0}


def build():
    a = [None, p, r, r]
    Z = sp.Integer(0)
    C = [[[Z]*4 for _ in range(4)] for _ in range(4)]
    for i in (1, 2, 3):
        c = -E0(a[i])/a[i]
        C[0][i][i] = c; C[i][0][i] = -c
        for j in (1, 2, 3):
            for k in (1, 2, 3):
                e = EPS.get((i-1, j-1, k-1), 0)
                if e:
                    C[i][j][k] = -2*e*a[k]/(a[i]*a[j])
    G = [[[(C[A][B][Cc] + C[Cc][A][B] - C[B][Cc][A])/2 for Cc in range(4)] for B in range(4)] for A in range(4)]
    R = [[[[None]*4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for A in range(4):
        for B in range(4):
            for Cc in range(4):
                for D in range(4):
                    v = (E0(G[B][Cc][D]) if A == 0 else 0) - (E0(G[A][Cc][D]) if B == 0 else 0)
                    v += sum(G[B][Cc][E]*G[A][E][D] - G[A][Cc][E]*G[B][E][D] - C[A][B][E]*G[E][Cc][D] for E in range(4))
                    R[A][B][Cc][D] = v
    out = dict(G={}, R={})
    for A in range(4):
        for B in range(4):
            for D in range(4):
                fac = p if A == 1 else 1           # store a1*G_1 (G_1 has 1/a1 pieces)
                d = reduce_(fac*G[A][B][D])
                if d:
                    out['G'][(A, B, D)] = d
    for A in range(4):
        for B in range(4):
            for Cc in range(4):
                for D in range(4):
                    d = reduce_(R[A][B][Cc][D])
                    if d:
                        out['R'][(A, B, Cc, D)] = d
    return out


if __name__ == '__main__':
    out = build()
    for k, v in out['G'].items():
        print('G', k, {kk: str(vv)[:90] for kk, vv in v.items()})
    par = {}
    for k, v in out['R'].items():
        par.setdefault(tuple(sorted(v)), []).append(k)
    print('R parity classes:', {k: len(v) for k, v in par.items()})
    dens = set()
    for v in out['R'].values():
        for e in v.values():
            dens.add(sp.factor(sp.fraction(e)[1]))
    print('R denominators:', dens)
    pickle.dump({'G': {k: {kk: sp.srepr(vv) for kk, vv in v.items()} for k, v in out['G'].items()},
                 'R': {k: {kk: sp.srepr(vv) for kk, vv in v.items()} for k, v in out['R'].items()}},
                open('sym.pkl', 'wb'))
    print('saved sym.pkl')
