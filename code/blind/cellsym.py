"""Seat BL (blind cert), symbolic cell-operator builder.  COORDINATE-basis tensor calculus, exact (sympy).

Metric (Bianchi IX, Page arXiv:0912.4922 eq. 19 one-forms; eqs. 12/25 for the profiles; Lambda = 1):
  g = G0 dchi^2 + G1 w1^2 + G2 w2^2 + G3 w3^2,  w1 = (dpsi + cos th dphi)/2,
  w2 = (cos psi dth + sin psi sin th dphi)/2,  w3 = (sin psi dth - cos psi sin th dphi)/2.
Coordinates x^mu = (chi, psi, theta, phi).  theta is carried through the rational parametrisation
  v = tan(theta/4):  a = cos(theta/2) = (1-v^2)/(1+v^2),  b = sin(theta/2) = 2v/(1+v^2),  d/dtheta = (1+v^2)/4 d/dv.
psi is carried by symbols cp = cos psi, sn = sin psi, E = e^{i psi} with d/dpsi cp = -sn, sn -> cp, E -> iE
(set to cp = 1, sn = 0, E = 1 after all derivatives, i.e. evaluated on the slice psi = 0).
G_i, G_i', G_i'' and 1/G_i are plain symbols g, dg, ddg, ig with the chi-derivation d g = dg, d dg = ddg, d ig = -ig^2 dg;
radial unknowns F_A, F_A', F_A'' likewise (f, df, ddf).

Everything (Christoffels, Riemann, nabla h) is computed on COORDINATE components:
  Gam^s_mn = 1/2 g^sl (d_m g_ln + d_n g_lm - d_l g_mn)
  R^r_smn = d_m Gam^r_ns - d_n Gam^r_ms + Gam^r_ml Gam^l_ns - Gam^r_nl Gam^l_ms,  R_rsmn = g_ra R^a_smn
  (nabla h)_lmn = d_l h_mn - Gam^s_lm h_sn - Gam^s_ln h_ms
Only at the very end are coordinate tensors evaluated on the (complex) dual frame Y_0 = d_chi, Y_1 = X_1,
Y_+ = X_2 - i X_3, Y_- = X_2 + i X_3 (X_i dual to w_i), with per-slot weights w_0 = 1/G0, w_1 = 1/G1, w_+- = 1/(2 G2)
(sesquilinear norm: |T|^2 = sum_abc w_a w_b w_c |T(Y_a,Y_b,Y_c)|^2 when G2 = G3; for G2 != G3 the REAL frame
X_2, X_3 with weights 1/G2, 1/G3).  Bilinear contraction pairs + with - (derived in NOTES-BL.md).
"""
import sympy as sp
from sympy import Rational as Rat, I

v = sp.symbols('v', positive=True)
cp, sn, Eps = sp.symbols('cp sn E')
a_ = (1 - v**2) / (1 + v**2)
b_ = 2 * v / (1 + v**2)
cth = sp.cancel(a_**2 - b_**2)
sth = sp.cancel(2 * a_ * b_)
gs = sp.symbols('g0:4', positive=True)
dgs = sp.symbols('dg0:4', real=True)
ddgs = sp.symbols('ddg0:4', real=True)
d3gs = sp.symbols('d3g0:4', real=True)
igs = sp.symbols('ig0:4', positive=True)
rr = sp.symbols('rr', positive=True)      # rr = sqrt(G1/G0)  (rational for Page: U sin chi)
NF = 12
fs = sp.symbols('f0:%d' % NF)
dfs = sp.symbols('df0:%d' % NF)
ddfs = sp.symbols('ddf0:%d' % NF)
_DCHI = {}
for i in range(4):
    _DCHI[gs[i]] = dgs[i]; _DCHI[dgs[i]] = ddgs[i]; _DCHI[ddgs[i]] = d3gs[i]; _DCHI[igs[i]] = -igs[i]**2 * dgs[i]
_DCHI[rr] = rr * (dgs[1] / (2 * gs[1]) - dgs[0] / (2 * gs[0]))
for i in range(NF):
    _DCHI[fs[i]] = dfs[i]; _DCHI[dfs[i]] = ddfs[i]


def canc(e):
    return sp.cancel(sp.together(e))


def D(e, l, mphi=0):
    """partial derivative wrt coordinate l (0 chi, 1 psi, 2 theta via v, 3 phi -> i m' for e^{i m' phi} factors)."""
    e = sp.sympify(e)
    if l == 0:
        fr = e.free_symbols
        return sum((sp.diff(e, s) * ds for s, ds in _DCHI.items() if s in fr), sp.Integer(0))
    if l == 1:
        fr = e.free_symbols
        r = sp.Integer(0)
        if cp in fr: r += -sn * sp.diff(e, cp)
        if sn in fr: r += cp * sp.diff(e, sn)
        if Eps in fr: r += I * Eps * sp.diff(e, Eps)
        return r
    if l == 2:
        return (1 + v**2) / 4 * sp.diff(e, v)
    return I * mphi * e


PSI0 = {cp: 1, sn: 0, Eps: 1}


class Bianchi:
    def __init__(self, u1=True):
        self.u1 = u1
        G = list(gs); IG = [1 / x for x in gs]
        if u1:
            G[3] = G[2]; IG[3] = IG[2]
        self.G, self.IG = G, IG
        dchi = sp.Matrix([1, 0, 0, 0])
        w1 = sp.Matrix([0, Rat(1, 2), 0, cth / 2])
        w2 = sp.Matrix([0, 0, cp / 2, sn * sth / 2])
        w3 = sp.Matrix([0, 0, sn / 2, -cp * sth / 2])
        self.cof = [dchi, w1, w2, w3]
        g = G[0] * dchi * dchi.T + G[1] * w1 * w1.T + G[2] * w2 * w2.T + G[3] * w3 * w3.T
        if u1:
            g = g.subs(cp**2, 1 - sn**2)
        self.g = g.applyfunc(lambda e: canc(sp.expand(e)))
        Wm = sp.Matrix([[w[k] for k in (1, 2, 3)] for w in (w1, w2, w3)])
        Xm = Wm.inv().applyfunc(lambda e: canc(sp.expand(e).subs(cp**2, 1 - sn**2)))
        X = [sp.Matrix([1, 0, 0, 0])] + [sp.Matrix([0] + list(Xm[:, i])) for i in range(3)]
        for i in range(4):
            for k in range(4):
                r = canc(sp.expand(self.cof[i].dot(X[k])).subs(cp**2, 1 - sn**2)) - (1 if i == k else 0)
                assert canc(r) == 0, (i, k, r)
        self.X = X
        gi = sp.zeros(4)
        for i in range(4):
            gi += IG[i] * X[i] * X[i].T
        self.gi = gi.applyfunc(lambda e: canc(sp.expand(e).subs(cp**2, 1 - sn**2)))
        dg = [[[canc(D(self.g[m, n], l)) for n in range(4)] for m in range(4)] for l in range(4)]
        Gam = [[[0] * 4 for _ in range(4)] for _ in range(4)]
        for s in range(4):
            for m in range(4):
                for n in range(m, 4):
                    e = 0
                    for l in range(4):
                        if self.gi[s, l] != 0:
                            e += self.gi[s, l] * (dg[m][l][n] + dg[n][l][m] - dg[l][m][n])
                    e = canc(sp.expand(e / 2).subs(cp**2, 1 - sn**2))
                    Gam[s][m][n] = e; Gam[s][n][m] = e
        self.Gam = Gam

    def frame(self):
        """frame vectors (coordinate components) and per-slot weights, at psi = 0."""
        X = [x.subs(PSI0) for x in self.X]
        if self.u1:
            Y = [X[0], X[1], X[2] - I * X[3], X[2] + I * X[3]]
            w = [1 / gs[0], 1 / gs[1], 1 / (2 * gs[2]), 1 / (2 * gs[2])]
            conjidx = [0, 1, 3, 2]
        else:
            Y = X
            w = [1 / gs[0], 1 / gs[1], 1 / gs[2], 1 / gs[3]]
            conjidx = [0, 1, 2, 3]
        return Y, w, conjidx

    def riemann_frame(self):
        """R(Y_a, Y_c, Y_b, Y_d) with R_rsmn convention (sphere: R_abab > 0), at psi = 0."""
        Gam = self.Gam
        Y, w, cj = self.frame()
        Rup = [[[[0] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
        for r in range(4):
            for s in range(4):
                for m in range(4):
                    for n in range(m + 1, 4):
                        e = D(Gam[r][n][s], m) - D(Gam[r][m][s], n)
                        for l in range(4):
                            e += Gam[r][m][l] * Gam[l][n][s] - Gam[r][n][l] * Gam[l][m][s]
                        e = canc(e.subs(PSI0))
                        Rup[r][s][m][n] = e; Rup[r][s][n][m] = -e
        g0 = self.g.subs(PSI0)
        Rdn = [[[[sum(g0[r, aa] * Rup[aa][s][m][n] for aa in range(4)) for n in range(4)] for m in range(4)]
                for s in range(4)] for r in range(4)]
        Rf = {}
        for A in range(4):
            for C in range(4):
                for B in range(4):
                    for Dd in range(4):
                        e = 0
                        for r in range(4):
                            if Y[A][r] == 0: continue
                            for s in range(4):
                                if Y[C][s] == 0: continue
                                for m in range(4):
                                    if Y[B][m] == 0: continue
                                    for n in range(4):
                                        if Y[Dd][n] == 0: continue
                                        e += Y[A][r] * Y[C][s] * Y[B][m] * Y[Dd][n] * Rdn[r][s][m][n]
                        Rf[(A, C, B, Dd)] = canc(e)
        self.Rf = Rf
        return Rf

    def ricci_frame(self):
        Y, w, cj = self.frame()
        Rf = self.Rf
        return {(A, B): canc(sum(w[C] * Rf[(C, A, cj[C], B)] for C in range(4))) for A in range(4) for B in range(4)}


def wigner_ab(j, m1, m2):
    """d^j_{m1 m2}(theta) as a polynomial in a = cos(theta/2), b = sin(theta/2), WITHOUT the sqrt-factorial prefactor
    (each component carries its own free radial function, so constant factors are irrelevant)."""
    from math import factorial
    A, B = sp.symbols('A B')
    jm1p, jm1m, jm2p, jm2m = [int(x) for x in (j + m1, j - m1, j + m2, j - m2)]
    d12 = int(m1 - m2)
    e = 0
    for s in range(0, 4 * int(2 * j) + 4):
        a1, a2, a3, a4 = jm2p - s, s, d12 + s, jm1m - s
        if min(a1, a2, a3, a4) < 0:
            continue
        coef = Rat((-1) ** (d12 + s), factorial(a1) * factorial(a2) * factorial(a3) * factorial(a4))
        e += coef * A ** int(2 * j + m2 - m1 - 2 * s) * B ** (d12 + 2 * s)
    return sp.expand(e), A, B


def wig_v(j, m1, m2):
    e, A, B = wigner_ab(j, m1, m2)
    return canc(e.subs({A: a_, B: b_})), e, A, B


def wig_norm(j, m1, m2):
    """int_0^pi |d~|^2 sin(theta) d theta for the unnormalised polynomial d~ (exact, Beta integrals)."""
    e, A, B = wigner_ab(j, m1, m2)
    sq = sp.Poly(sp.expand(e * e), A, B)
    tot = 0
    for (p, q), c in sq.terms():
        tot += c * 2 * sp.gamma(Rat(p + 2, 2)) * sp.gamma(Rat(q + 2, 2)) / sp.gamma(Rat(p + q + 4, 2))
    return sp.nsimplify(sp.simplify(tot))


def sym2(a, b):
    return (a * b.T + b * a.T) / 2
