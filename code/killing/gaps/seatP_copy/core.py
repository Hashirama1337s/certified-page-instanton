# BAR-S6 seat: exact symbolic machinery for L = Delta_L - 2 Lambda (Lambda = 1) on Bianchi IX metrics
#   g = g0(x) dx^2 + g1(x) w1^2 + g2(x) w2^2 + g3(x) w3^2   (x = cos chi; 0912.4922 eqs 12-15, 23-26)
# Frame e0 = d/dx, e_i = xi_i (left-invariant on SU(2) = unit quaternions), [e_i, e_j] = -2 eps_ijk e_k, [e0, e_i] = 0.
# Every metric coefficient is RATIONAL in (x, nu) in this (non-normalised) coframe, so every identity below is an
# identity of rational functions; for Page it is reduced modulo nu^4 + 4nu^3 - 6nu^2 + 12nu - 3.
# Functions on SU(2) are homogeneous polynomials in quaternion coordinates y0..y3 (degree 2j <-> spin j).
import itertools
import sympy as sp

x, nu = sp.symbols('x nu')
Y = sp.symbols('y0:4')
QUART = nu**4 + 4*nu**3 - 6*nu**2 + 12*nu - 3
NU_NUM = sp.Float('0.28170155790877400592', 30)


def eps(i, j, k):
    return sp.LeviCivita(i, j, k)


# ---------------------------------------------------------------- SU(2) side
def qmul(p, q):
    a0, a1, a2, a3 = p; b0, b1, b2, b3 = q
    return (a0*b0 - a1*b1 - a2*b2 - a3*b3, a0*b1 + a1*b0 + a2*b3 - a3*b2,
            a0*b2 - a1*b3 + a2*b0 + a3*b1, a0*b3 + a1*b2 - a2*b1 + a3*b0)


UNITS = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]


def vf_apply(V, f):
    return sp.expand(sum(V[a]*sp.diff(f, Y[a]) for a in range(4)))


def _make_fields():
    # left-invariant: q -> s * q.e_i ; right-invariant (generators of the left SU(2) action): q -> e_a.q
    for s in (1, -1):
        xi = [tuple(s*c for c in qmul(Y, u)) for u in UNITS]
        f = Y[0]*Y[1] + Y[2]**2 + 3*Y[3]*Y[0]
        ok = True
        for i, j in ((0, 1), (1, 2), (2, 0)):
            k = 3 - i - j
            br = sp.expand(vf_apply(xi[i], vf_apply(xi[j], f)) - vf_apply(xi[j], vf_apply(xi[i], f)))
            ok &= sp.expand(br + 2*eps(i, j, k)*vf_apply(xi[k], f)) == 0
        if ok:
            zr = [qmul(u, Y) for u in UNITS]
            return xi, zr
    raise RuntimeError('no sign gives [xi_i, xi_j] = -2 eps xi_k')


XI, ZR = _make_fields()
# components of the right-invariant fields in the left-invariant frame: Z_a = sum_i R[a][i] xi_i  (homogeneous deg 2)
RAD = [[sp.expand(sum(ZR[a][c]*XI[i][c] for c in range(4))) for i in range(3)] for a in range(3)]


def rep(funcs):
    """Basis of span(funcs) closed under xi_i, and matrices M_i with xi_i v_k = sum_l M_i[l,k] v_l."""
    polys = [sp.Poly(f, *Y) for f in funcs]
    basis = []
    def coeffvec(p, monos):
        d = p.as_dict()
        return [d.get(m, 0) for m in monos]
    todo = list(funcs)
    while todo:
        f = todo.pop(0)
        cand = basis + [f]
        monos = sorted(set(m for g in cand for m in sp.Poly(g, *Y).as_dict()))
        Mx = sp.Matrix([coeffvec(sp.Poly(g, *Y), monos) for g in cand])
        if Mx.rank() == len(cand):
            basis.append(f)
            for i in range(3):
                todo.append(vf_apply(XI[i], f))
    n = len(basis)
    monos = sorted(set(m for g in basis for m in sp.Poly(g, *Y).as_dict()))
    Bm = sp.Matrix([coeffvec(sp.Poly(g, *Y), monos) for g in basis]).T   # monos x n
    Ms = []
    for i in range(3):
        cols = []
        for f in basis:
            img = vf_apply(XI[i], f)
            pd = sp.Poly(img, *Y).as_dict()
            extra = set(pd) - set(monos)
            assert not extra
            v = sp.Matrix([pd.get(m, 0) for m in monos])
            sol = (Bm.T*Bm).LUsolve(Bm.T*v)
            assert sp.simplify(Bm*sol - v) == sp.zeros(len(monos), 1)
            cols.append(sol)
        Ms.append(sp.Matrix.hstack(*cols))
    for i, j in ((0, 1), (1, 2), (2, 0)):
        k = 3 - i - j
        # xi_i(xi_j f) on coefficients: f = v.c -> xi_j f = v.(M_j c) -> xi_i xi_j f = v.(M_j M_i c)?  check consistency
        # coefficient rule: xi_i (sum_k c_k v_k) = sum_l (M_i c)_l v_l, so xi_i xi_j acts as M_i M_j on c? No:
        # xi_j f has coeffs M_j c; then xi_i of that has coeffs M_i M_j c.  Bracket: [M_i, M_j] = -2 eps M_k.
        assert sp.simplify(Ms[i]*Ms[j] - Ms[j]*Ms[i] + 2*eps(i, j, k)*Ms[k]) == sp.zeros(n, n)
    return basis, Ms


def spin_rep(j, a=0, b=1):
    """Fixed-multiplicity spin-j space: j=0 constants, j=1 span R[a][.], j=2 span sym products R[a].R[b] (a != b)."""
    if j == 0:
        return [sp.Integer(1)], [sp.zeros(1, 1)]*3
    if j == 1:
        return rep([RAD[a][i] for i in range(3)])
    if j == 2:
        return rep([sp.expand(RAD[a][i]*RAD[b][k] + RAD[b][i]*RAD[a][k]) for i in range(3) for k in range(3)])
    raise ValueError(j)


# ---------------------------------------------------------------- metrics
def metric(name, nuv=nu):
    s2 = 1 - x**2
    R = sp.Rational
    if name == 'S4':
        return [3/s2, 3*s2, 3*s2, 3*s2]
    if name == 'CP2':
        return [R(3, 2)/s2, R(3, 2)*s2, 3*(1 - x), 3*(1 - x)]
    if name == 'S2S2':
        return [R(1, 2)/s2, 4*(1 - x), 4*(1 + x), 8]
    if name == 'PAGE':
        K = (3 + 3*nuv**2)/(3 + nuv**2)
        U = 1 - 2*nuv**2*s2/((3 + nuv**2)*(1 - nuv**2*x**2))
        return [sp.cancel(K/(U*s2)), sp.cancel(K*U*s2), sp.cancel(K*(1/nuv - nuv*x**2)), sp.cancel(K*(1/nuv - nuv*x**2))]
    raise ValueError(name)


def reduce_nu(e):
    """Exact zero test for rational functions of (x, nu, ...) modulo Page's quartic."""
    e = sp.together(sp.expand(e))
    nmr, den = sp.fraction(e)
    nmr = sp.expand(nmr)
    if nmr == 0:
        return sp.Integer(0)
    if nmr.has(nu):
        return sp.expand(sp.rem(sp.Poly(nmr, nu), sp.Poly(QUART, nu)).as_expr())
    return nmr


class Geo:
    def __init__(self, name):
        self.name = name
        self.g = metric(name)
        g = self.g
        C = [[[sp.Integer(0)]*4 for _ in range(4)] for _ in range(4)]
        for i in range(1, 4):
            for j in range(1, 4):
                for k in range(1, 4):
                    C[i][j][k] = -2*eps(i - 1, j - 1, k - 1)
        self.C = C
        dg = lambda A, B, Cc: (sp.diff(g[B], x) if (A == 0 and B == Cc) else 0)  # e_A(g_BC)
        Gam = [[[None]*4 for _ in range(4)] for _ in range(4)]   # Gam[C][A][B] = Gamma^C_{AB}: nabla_{e_A} e_B = Gamma^C_AB e_C
        for A in range(4):
            for B in range(4):
                for Cc in range(4):
                    low = (dg(A, B, Cc) + dg(B, A, Cc) - dg(Cc, A, B)
                           + C[A][B][Cc]*g[Cc] - C[B][Cc][A]*g[A] + C[Cc][A][B]*g[B])/2
                    Gam[Cc][A][B] = sp.cancel(low/g[Cc])
        self.Gam = Gam
        # curvature R^E_{C A B}: R(e_A, e_B) e_C = R^E_{CAB} e_E
        def eA(A, f):
            return sp.diff(f, x) if A == 0 else 0
        Rm = {}
        for A, B, Cc, E in itertools.product(range(4), repeat=4):
            v = eA(A, Gam[E][B][Cc]) - eA(B, Gam[E][A][Cc])
            v += sum(Gam[D][B][Cc]*Gam[E][A][D] - Gam[D][A][Cc]*Gam[E][B][D] - C[A][B][D]*Gam[E][D][Cc] for D in range(4))
            Rm[(E, Cc, A, B)] = sp.cancel(v)
        # Rlow(X,Y,Z,W) = g(R(X,Y)Z, W)
        self.Rlow = {(A, B, Cc, D): sp.cancel(Rm[(D, Cc, A, B)]*g[D]) for A, B, Cc, D in itertools.product(range(4), repeat=4)}
        self.Ric = [[sp.cancel(sum(self.Rlow[(A, B, Cc, A)]/g[A] for A in range(4))) for Cc in range(4)] for B in range(4)]
        # explicit positive square roots (sympy would leave sqrt((1-x^2)^2) unsimplified): sqrt(g0 g1), sqrt(g2 g3), vol
        s2 = 1 - x**2
        R = sp.Rational
        roots = {'S4': (3, 3*s2), 'CP2': (R(3, 2), 3*(1 - x)), 'S2S2': (sp.sqrt(2/(1 + x)), sp.sqrt(32*(1 + x))),
                 'PAGE': ((3 + 3*nu**2)/(3 + nu**2), g[2])}
        self.r01, self.r23 = roots.get(name, (sp.sqrt(sp.cancel(g[0]*g[1])), g[2]))
        for r, gg in ((self.r01, g[0]*g[1]), (self.r23, g[2]*g[3])):
            assert sp.cancel(r**2 - gg) == 0
        self.vol = sp.Integer(8) if name == 'S2S2' else sp.cancel(self.r01*self.r23)   # dx ^ w1 ^ w2 ^ w3 positive
        assert sp.cancel(self.vol**2 - g[0]*g[1]*g[2]*g[3]) == 0

    def check_einstein(self):
        bad = []
        for B in range(4):
            for Cc in range(4):
                r = reduce_nu(self.Ric[B][Cc] - (self.g[B] if B == Cc else 0))
                if r != 0:
                    bad.append((B, Cc))
        return bad


# ---------------------------------------------------------------- tensor fields valued in a rep (n x 1 coefficient vectors)
class Field:
    """Covariant tensor of rank r with components T[(A1..Ar)] = sympy column (n x 1), entries functions of x (and jets)."""

    def __init__(self, geo, Ms, r, comps=None):
        self.geo, self.Ms, self.r = geo, Ms, r
        self.n = Ms[0].shape[0]
        self.T = comps if comps is not None else {}

    def get(self, idx):
        return self.T.get(idx, sp.zeros(self.n, 1))


def make_dx(jet_syms):
    """d/dx on expressions linear in jet symbols U[s][k] (k = 0,1,2,3): d U_k = U_{k+1}."""
    def dx(e):
        out = sp.diff(e, x)
        for s in jet_syms:
            for k in range(len(s) - 1):
                out += s[k + 1]*sp.diff(e, s[k])
        return out
    return dx


def e_act(geo, Ms, A, vec, dx):
    if A == 0:
        return vec.applyfunc(dx)
    return Ms[A - 1]*vec


def cov(F, dx):
    """nabla T: (nabla T)_{C, A1..Ar} = e_C(T_A) - sum_k Gamma^D_{C A_k} T_{..D..}."""
    geo = F.geo; G = geo.Gam; out = {}
    for idx in itertools.product(range(4), repeat=F.r):
        for Cc in range(4):
            v = e_act(geo, F.Ms, Cc, F.get(idx), dx)
            for k in range(F.r):
                for D in range(4):
                    gam = G[D][Cc][idx[k]]
                    if gam != 0:
                        j2 = idx[:k] + (D,) + idx[k + 1:]
                        v = v - gam*F.get(j2)
            out[(Cc,) + idx] = v
    return Field(geo, F.Ms, F.r + 1, out)


def L_op(h, dx):
    """L h = nabla*nabla h - 2 Rcirc h  (= Delta_L h - 2h on an Einstein metric with Ric = g)."""
    geo = h.geo; g = geo.g
    d1 = cov(h, dx); d2 = cov(d1, dx)
    out = {}
    for A in range(4):
        for B in range(4):
            v = -sum((d2.get((Cc, Cc, A, B))/g[Cc] for Cc in range(4)), sp.zeros(h.n, 1))
            # (Rcirc h)_AB = sum_{C,D} Rlow(C, A, B, D) h^{CD}
            for Cc in range(4):
                for D in range(4):
                    rr = geo.Rlow[(Cc, A, B, D)]
                    if rr != 0:
                        v = v - 2*rr*h.get((Cc, D))/(g[Cc]*g[D])
            out[(A, B)] = v
    return Field(geo, h.Ms, 2, out), d1


def divergence(h, d1):
    g = h.geo.g
    return [-sum((d1.get((A, A, B))/g[A] for A in range(4)), sp.zeros(h.n, 1)) for B in range(4)]


def trace(h):
    g = h.geo.g
    return sum((h.get((A, A))/g[A] for A in range(4)), sp.zeros(h.n, 1))
