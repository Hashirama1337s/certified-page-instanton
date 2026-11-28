# BAR-T seat: the pointwise "angular + curvature" matrix of L = nabla*nabla - 2Rm in each U(2) cell (j, q).
#
# Quadratic form (v5 seatA conventions, kappa = 0):  Q(h) = int [ |nabla_0 h|^2 + sum_{i=1..3} |T_i h|^2 + <h, P h> ] dvol,
#   T_i h = rho_i h / a_i + Gam_i h,   Gam_A h = -(G_A h + h G_A^T),  (G_A)_{BD} = G_ABD,   P = -2Rm + Ric o + o Ric - 2.
# Dropping |nabla_0 h|^2 >= 0 (pointwise; the bolts are interior points of a closed manifold, so there is no boundary term)
# gives  Q(h) >= int <h, A(x) h> dvol,  A = sum_i T_i^* T_i + P  restricted to the cell, an explicit d x d matrix (d <= 9).
# Hence every eigenvalue of L on trace-free tensors of the cell (TT included) is >= inf_x lambda_min(A_cell(x)).
#
# Cell basis: |k> (x) E_tau, with E_tau the 9 helicity tensors below and J_1 |k> = k |k>, k = q - s_tau, |k| <= j.
# Backends: 'f' (numpy floats, exploration) and 'a' (python-flint arb/acb balls, certification).
import pickle
import numpy as np
import sympy as sp
from flint import arb, acb, fmpq, ctx
from sym import x as X_, nu as NU_, A1 as A1s, B2 as B2s
from nuball import nu_ball

ctx.prec = 128
SYM = pickle.load(open(__file__.replace('cellop.py', 'sym.pkl'), 'rb'))


def _load(expr_srepr):
    return sp.sympify(eval(expr_srepr, {**{n: getattr(sp, n) for n in dir(sp) if not n.startswith('_')}}))


def _ratfun(e):
    """rational function in x with coefficients rational functions of nu -> (num coeff list, den coeff list) as sympy."""
    n, d = sp.fraction(sp.cancel(sp.together(e)))
    return sp.Poly(n, X_).all_coeffs(), sp.Poly(d, X_).all_coeffs()


ctx.prec = 200
NUB = nu_ball()          # certified enclosure of the root in (0,1) of nu^4 + 4nu^3 - 6nu^2 + 12nu - 3 (Page)
ctx.prec = 128
assert abs(NUB - arb('0.28170155790877400592')) < 1e-19
NUF = float(NUB.mid())


def _coef_arb(c):
    """evaluate a polynomial-in-nu with rational coefficients at the nu ball (exactly-rounded arb)."""
    P = sp.Poly(sp.expand(c), NU_)
    v = arb(0)
    for co in P.all_coeffs():
        co = sp.Rational(co)
        v = v*NUB + arb(fmpq(int(co.p), int(co.q)))
    return v


class RF:
    """rational function of x, evaluated by Horner (float or arb)."""
    def __init__(self, e):
        num, den = _ratfun(e)
        # coefficients may be rational functions of nu: put all over a common nu-denominator
        nd = [sp.fraction(sp.cancel(c)) for c in num]; dd = [sp.fraction(sp.cancel(c)) for c in den]
        L = sp.lcm([t[1] for t in nd + dd])
        self.na = [_coef_arb(sp.cancel(t[0]*L/t[1])) for t in nd]
        self.da = [_coef_arb(sp.cancel(t[0]*L/t[1])) for t in dd]
        self.nf = [float(sp.N(sp.cancel(t[0]*L/t[1]).subs(NU_, sp.Float(NUB.mid().str(40, radius=False), 40)), 30)) for t in nd]
        self.df = [float(sp.N(sp.cancel(t[0]*L/t[1]).subs(NU_, sp.Float(NUB.mid().str(40, radius=False), 40)), 30)) for t in dd]

    def __call__(self, xv):
        if isinstance(xv, arb):
            n = arb(0); d = arb(0)
            for c in self.na:
                n = n*xv + c
            for c in self.da:
                d = d*xv + c
            return n/d
        n = 0.0; d = 0.0
        for c in self.nf:
            n = n*xv + c
        for c in self.df:
            d = d*xv + c
        return n/d


# ---- exact frame data --------------------------------------------------------------------------------------------
RAW = {'G': {}, 'R': {}}
for kind in ('G', 'R'):
    for k, v in SYM[kind].items():
        RAW[kind][k] = {kk: _load(vv) for kk, vv in v.items()}
for k, v in RAW['R'].items():
    assert set(v) == {(0, 0)}
G1 = {}; G23 = {}
for k, v in RAW['G'].items():
    if k[0] == 1:
        assert set(v) == {(0, 0)}; G1[k] = v[(0, 0)]          # a1 * G_1BD, rational
    elif k[0] in (2, 3):
        assert set(v) == {(1, 0)}; G23[k] = v[(1, 0)]         # G_iBD / a1, rational
    else:
        raise AssertionError(('G_0 entry should not be needed here', k))
KU = sp.cancel(A1s/(1 - X_**2))
RF_G1 = {k: RF(e) for k, e in G1.items()}
RF_G23 = {k: RF(e) for k, e in G23.items()}
RF_R = {k: RF(v[(0, 0)]) for k, v in RAW['R'].items()}
RF_KU = RF(KU)
RF_B2 = RF(B2s)
# bolt remainders: (a1 G_1(x) - a1 G_1(x_e)) / (1 -+ x) as rational functions (x_e = +1: divide by (1-x); x_e = -1: by (1+x))
RF_Y = {}
for xe in (1, -1):
    for k, e in G1.items():
        num = sp.cancel(e - e.subs(X_, xe))
        Y = sp.cancel(num/(1 - xe*X_))
        assert sp.fraction(Y)[1].subs(X_, xe) != 0
        RF_Y[(xe, k)] = RF(Y)


# ---- helicity basis of trace-free Sym^2 -------------------------------------------------------------------------
def tensor_basis(be):
    """be = backend 'f' or 'a'.  Returns (list of 9 4x4 matrices as nested lists, labels)."""
    if be == 'f':
        h = 1/np.sqrt(2); I = 1j; one = 1.0; half = 0.5; zero = 0.0
    else:
        h = acb(1/arb(2).sqrt()); I = acb(0, 1); one = acb(1); half = acb(fmpq(1, 2)); zero = acb(0)
    def vec(a, b, c, d):
        return [a, b, c, d]
    npl = vec(h, I*h, zero, zero); nmi = vec(h, -I*h, zero, zero)
    mpl = vec(zero, zero, h, I*h); mmi = vec(zero, zero, h, -I*h)
    def outer(u, v, sym):
        if sym:
            return [[(u[a]*v[b] + v[a]*u[b])*h for b in range(4)] for a in range(4)]
        return [[u[a]*u[b] for b in range(4)] for a in range(4)]
    E = [outer(npl, npl, 0), outer(nmi, nmi, 0), outer(mpl, mpl, 0), outer(mmi, mmi, 0),
         outer(npl, mpl, 1), outer(npl, mmi, 1), outer(nmi, mpl, 1), outer(nmi, mmi, 1)]
    D = [[zero]*4 for _ in range(4)]
    D[0][0] = half; D[1][1] = half; D[2][2] = -half; D[3][3] = -half
    E.append(D)
    lab = ['n+n+', 'n-n-', 'm+m+', 'm-m-', 'n+m+', 'n+m-', 'n-m+', 'n-m-', 'diag']
    return E, lab


def mm(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def ip(A, B, be):          # Frobenius <A, B> = sum conj(A) B
    if be == 'f':
        return sum(np.conj(A[i][j])*B[i][j] for i in range(4) for j in range(4))
    return sum(A[i][j].conjugate()*B[i][j] for i in range(4) for j in range(4))


def gam(Gm, Eh):           # -(G h + h G^T)
    GT = [[Gm[j][i] for j in range(4)] for i in range(4)]
    a = mm(Gm, Eh); b = mm(Eh, GT)
    return [[-(a[i][j] + b[i][j]) for j in range(4)] for i in range(4)]


# helicity labels s_tau = eigenvalue of -(i/2)(h -> -R h - h R^T), R[b][d] = -2 eps_{1bd} (frame indices 1..3): from spec.Lround
def helicities(plane=(2, 3)):
    E, _ = tensor_basis('f')
    Rm_ = [[0.0]*4 for _ in range(4)]
    Rm_[plane[0]][plane[1]] = -2.0; Rm_[plane[1]][plane[0]] = 2.0
    s = []
    for Eh in E:
        out = gam(Rm_, Eh)               # -(R h + h R^T)
        out = [[-0.5j*out[i][j] for j in range(4)] for i in range(4)]
        lam = ip(Eh, out, 'f')
        res = max(abs(out[i][j] - lam*Eh[i][j]) for i in range(4) for j in range(4))
        assert res < 1e-14 and abs(lam.imag) < 1e-14 and abs(lam.real - round(lam.real)) < 1e-14
        s.append(int(round(lam.real)))
    return s


S_TAU = helicities()            # 2-3 plane helicity s_tau (enters q = k + s_tau)
N01 = helicities((0, 1))        # 0-1 plane helicity
# a1 G_1 = g01 R01 + g23 R23 (R_ab = E_ab - E_ba; checked from sym.py: only these entries, antisymmetric), and
# gam(R23) E_tau = -i s_tau E_tau, gam(R01) E_tau = -i n01_tau E_tau exactly, so a1 Gam_1 = diag(-i (g01 n01 + g23 s)).
assert set(RF_G1) == {(1, 0, 1), (1, 1, 0), (1, 2, 3), (1, 3, 2)}


# ---- data at a point / ball -------------------------------------------------------------------------------------
class Pt:
    """Tensor-level data at x (float) or on an x-interval [xl, xu] (fmpq endpoints, arb backend)."""
    def __init__(self, xv=None, xl=None, xu=None):
        if xl is None:
            self.be = 'f'; X = float(xv)
            self.a1 = np.sqrt(RF_KU(X)*(1 - X*X)); self.b = np.sqrt(RF_B2(X))
            self.sq = {1: np.sqrt(max(1 - X, 0.0)), -1: np.sqrt(max(1 + X, 0.0))}
            self.sKU1 = {1: np.sqrt(RF_KU(X)*(1 + X)), -1: np.sqrt(RF_KU(X)*(1 - X))}
            zero = 0.0
        else:
            self.be = 'a'
            assert -1 <= xl < xu <= 1
            X = arb((xl + xu)/2, (xu - xl)/2)
            def mono(f, lo, hi):       # range of a monotone function: union of endpoint balls
                return f(lo).union(f(hi))
            s1m = mono(lambda t: arb(1 - t).sqrt(), xl, xu)           # sqrt(1-x), decreasing
            s1p = mono(lambda t: arb(1 + t).sqrt(), xl, xu)           # sqrt(1+x), increasing
            ku = RF_KU(X)
            assert ku > 0
            self.a1 = s1m*s1p*ku.sqrt(); self.b = RF_B2(X).sqrt()
            self.sq = {1: s1m, -1: s1p}
            self.sKU1 = {1: (ku*(1 + X)).sqrt(), -1: (ku*(1 - X)).sqrt()}
            zero = arb(0)
        self.X = X
        be = self.be
        E, _ = tensor_basis(be)
        self.E = E
        def mat(d):
            M = [[zero]*4 for _ in range(4)]
            for (B, D), v in d.items():
                M[B][D] = v
            return M
        # a1 G_1 (rational), G_i/a1 for i = 2, 3
        G1m = mat({(k[1], k[2]): f(X) for k, f in RF_G1.items()})
        G2m = mat({(k[1], k[2]): f(X) for k, f in RF_G23.items() if k[0] == 2})
        G3m = mat({(k[1], k[2]): f(X) for k, f in RF_G23.items() if k[0] == 3})
        R = {k: f(X) for k, f in RF_R.items()}
        def proj(op):
            cols = [op(Eh) for Eh in E]
            return [[ip(E[t], cols[s], be) for s in range(9)] for t in range(9)]
        mI = (-1j if be == 'f' else acb(0, -1))
        g01 = RF_G1[(1, 0, 1)](X); g23 = RF_G1[(1, 2, 3)](X)
        self.g1d = [mI*(g01*N01[t] + g23*S_TAU[t]) for t in range(9)]                 # diagonal of a1 * Gam_1
        self.yd = {xe: [mI*(RF_Y[(xe, (1, 0, 1))](X)*N01[t] + RF_Y[(xe, (1, 2, 3))](X)*S_TAU[t]) for t in range(9)]
                   for xe in (1, -1)}                             # (a1 Gam_1(x) - a1 Gam_1(x_e)) / (1 -+ x), diagonal
        if be == 'f':                                             # check the diagonal formula against the full projection
            self.g1a = proj(lambda Eh: gam(G1m, Eh))
            assert max(abs(self.g1a[t][s] - (self.g1d[t] if t == s else 0)) for t in range(9) for s in range(9)) < 1e-12
        self.gam2 = proj(lambda Eh: gam(G2m, Eh))                 # Gam_2 / a1
        self.gam3 = proj(lambda Eh: gam(G3m, Eh))
        Ric = [[sum(R.get((A, B, C, A), zero) for A in range(4)) for C in range(4)] for B in range(4)]
        self.ric = Ric
        def Pop(Eh):
            out = [[zero]*4 for _ in range(4)]
            for B in range(4):
                for C in range(4):
                    v = sum(R.get((B, D, Ee, C), zero)*Eh[D][Ee] for D in range(4) for Ee in range(4))
                    out[B][C] = -2*v + sum(Ric[B][D]*Eh[D][C] + Eh[B][D]*Ric[D][C] for D in range(4)) - 2*Eh[B][C]
            return out
        self.P = proj(Pop)
        def Rm2op(Eh):
            return [[-2*sum(R.get((B, D, Ee, C), zero)*Eh[D][Ee] for D in range(4) for Ee in range(4)) for C in range(4)]
                    for B in range(4)]
        self.Rm2 = proj(Rm2op)


def Jmat(j, be):
    """J_1 diagonal basis (k = j..-j); returns k list and the matrices of rho_2 = 2i J_2, rho_3 = 2i J_3 as dicts {(k',k): v}."""
    n = int(round(2*j + 1)); ks = [j - t for t in range(n)]
    C = j*(j + 1)
    r2 = {}; r3 = {}
    for k in ks:
        if k + 1 <= j:
            c = C - k*(k + 1)
            v = np.sqrt(c) if be == 'f' else arb(fmpq(int(round(4*c)), 4)).sqrt()
            # J+ |k> = v |k+1>,  J2 = (J+ + J-)/2,  J3 = (J+ - J-)/(2i)
            for (kk, ll, w2, w3) in ((k + 1, k, v/2, v/2), (k, k + 1, v/2, -v/2)):
                if be == 'f':
                    r2[(kk, ll)] = 2j*w2; r3[(kk, ll)] = 2j*w3/1j
                else:
                    r2[(kk, ll)] = acb(0, 2)*w2; r3[(kk, ll)] = 2*w3*acb(1)        # 2i * w3 / i = 2 w3
    return ks, r2, r3


def cell_index(j, q):
    out = []
    for t, s in enumerate(S_TAU):
        k = q - s
        if abs(k) <= j + 1e-12 and abs(round(2*k) - 2*k) < 1e-12:
            out.append((t, k))
    return out


def cell_parts(pt, j, q):
    """Return (idx, W1diag, Aprime): T_1 = W1/a1 (W1 = 2i k + a1 Gam_1 restricted, checked diagonal), A' = the i=2,3 terms + P."""
    be = pt.be
    idx = cell_index(j, q)
    if not idx:
        return idx, None, None
    ks, r2, r3 = Jmat(j, be)
    C = j*(j + 1)
    d = len(idx)
    I2 = (1j if be == 'f' else acb(0, 1))
    zero = 0.0 if be == 'f' else acb(0)
    W1 = []
    for a_, (t, k) in enumerate(idx):
        kk = k if be == 'f' else arb(fmpq(int(round(2*k)), 2))
        W1.append(2*I2*kk + pt.g1d[t])
    a1 = pt.a1; b = pt.b
    g2 = [[pt.gam2[t][s]*a1 for s in range(9)] for t in range(9)]
    g3 = [[pt.gam3[t][s]*a1 for s in range(9)] for t in range(9)]
    def gg(g, t, s):
        return sum((np.conj(g[u][t]) if be == 'f' else g[u][t].conjugate())*g[u][s] for u in range(9))
    Ap = [[zero]*d for _ in range(d)]
    for a_, (t, k) in enumerate(idx):
        for b_, (s, l) in enumerate(idx):
            v = pt.P[t][s]
            if a_ == b_:
                v = v + 4*(C - k*k)/(b*b) if be == 'f' else v + 4*(arb(fmpq(int(round(4*C)), 4)) - arb(fmpq(int(round(2*k)), 2))**2)/(b*b)
            for (r_, g) in ((r2, g2), (r3, g3)):
                if (k, l) in r_:
                    v = v - 2*r_[(k, l)]*g[t][s]/b
                if k == l:
                    v = v + gg(g, t, s)
            Ap[a_][b_] = v
    return idx, W1, Ap


def A_float(pt, j, q):
    idx, W1, Ap = cell_parts(pt, j, q)
    if not idx:
        return None
    A = np.array(Ap, complex)
    A += np.diag([abs(w)**2 for w in W1])/pt.a1**2
    return A


def bolt_kernel(j, q, xe):
    """indices (within the cell) where W1(x_e) = 0, i.e. the components that do not blow up at the bolt x_e."""
    idx = cell_index(j, q)
    # W1(x_e) = 2 i k + a1 Gam_1(x_e) (exact rational at x_e): evaluate the rational functions at x_e
    out = []
    E, _ = tensor_basis('f')
    G1m = [[0.0]*4 for _ in range(4)]
    for k_, f in RF_G1.items():
        G1m[k_[1]][k_[2]] = f(float(xe))
    for a_, (t, k) in enumerate(idx):
        w = 2j*k + ip(E[t], gam(G1m, E[t]), 'f')
        assert abs(w.real) < 1e-12 and abs(w.imag - round(w.imag)) < 1e-9, w
        if abs(w) < 1e-9:
            out.append(a_)
    return out


def M_cong(pt, j, q, xe, lam, curv=1.0):
    """M = D A D - lam D^2, D = 1 on the bolt kernel, a1 elsewhere (x_e the bolt of this half).  M >= 0  <=>  A >= lam (a1 > 0).
    curv scales the curvature term P + 2 (P = -2Rm + 2Ric - 2; P + 2 = -2Rm + 2Ric: curv = 2 doubles -2Rm, the null)."""
    be = pt.be
    idx, W1, Ap = cell_parts(pt, j, q)
    if not idx:
        return None
    ker = set(bolt_kernel(j, q, xe))
    d = len(idx)
    a1 = pt.a1
    one = 1.0 if be == 'f' else arb(1)
    D = [one if a_ in ker else a1 for a_ in range(d)]
    M = [[None]*d for _ in range(d)]
    for a_ in range(d):
        for b_ in range(d):
            v = Ap[a_][b_]
            if curv != 1.0:
                # Ap contains P = -2Rm + Ric o + o Ric - 2; add (curv-1)*(-2Rm) = (curv-1)*(P - Ric o - o Ric + 2)
                t, s = idx[a_][0], idx[b_][0]
                v = v + (curv - 1)*pt.Rm2[t][s]
            M[a_][b_] = v*D[a_]*D[b_]
        # Z part (diagonal)
        t = idx[a_][0]
        if a_ in ker:
            # (W1(x) - W1(x_e))/a1 = (a1Gam1(x) - a1Gam1(x_e))/a1 = y(x) (1 -+ x)/a1 = y sqrt(1 -+ x)/sqrt(KU (1 +- x))
            z = pt.yd[xe][t]*pt.sq[xe]/pt.sKU1[xe]
        else:
            z = W1[a_]
        za = abs(z)**2 if be == 'f' else (z.real**2 + z.imag**2)
        M[a_][a_] = M[a_][a_] + za - lam*D[a_]*D[a_]
    return M


def chol_pd(M):
    """Interval Cholesky of a Hermitian acb matrix: True only if every matrix in the enclosure is positive definite."""
    d = len(M)
    L = [[acb(0)]*d for _ in range(d)]
    for k in range(d):
        s = M[k][k] - sum((L[k][m]*L[k][m].conjugate()) for m in range(k))
        piv = s.real
        if not (piv > 0):
            return False
        lk = piv.sqrt()
        L[k][k] = acb(lk)
        for i in range(k + 1, d):
            L[i][k] = (M[i][k] - sum(L[i][m]*L[k][m].conjugate() for m in range(k)))/lk
    return True
