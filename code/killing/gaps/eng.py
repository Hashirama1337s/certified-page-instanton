# Referee P2 engine (independent; no code from proofP/, seatU/, seatP/).
# Truncated multivariate Taylor jets at a point p, exact Fractions (rational data) or mpmath (irrational data).
# Conventions (mine, chosen to match PROOF-P Sec 0 statements):
#   R^a_bcd = d_c G^a_db - d_d G^a_cb + G^a_ce G^e_db - G^a_de G^e_cb   ([D_c,D_d]V^a = R^a_bcd V^b), Ric_bd = R^a_bad
#   eps_abcd = s [abcd]; here s is replaced by shat = sqrt(det g / det g(p)) (times s0 if det g(p) is a square);
#   every tested identity is linear in eps, so the constant factor is harmless.
#   (*F)_ab = 1/2 eps_abcd F^cd ; (i_V F)_b = V^a F_ab ; P^V_ab = D_a V_b ; Q = *P ; omega_VW = i_V *dW = 2 i_V Q^W
#   (XY)_ab = X_a^c Y_cb ; {X,Y} = XY+YX ; tf h = h - tr h g/4 ; u.v = (u v + v u)/2
#   Delta_L h = -D^c D_c h - 2 R_acbd h^cd + Ric_a^c h_cb + Ric_b^c h_ac
import itertools
from fractions import Fraction
import sympy as sp
import mpmath as mp

DIM = 4


class Ctx:
    def __init__(self, N, exact=True, dps=60):
        self.N = N
        self.exact = exact
        mp.mp.dps = dps
        self.monos = [m for d in range(N + 1) for m in itertools.product(range(N + 1), repeat=DIM) if sum(m) == d]
        self.idx = {m: i for i, m in enumerate(self.monos)}
        self.nm = [sum(1 for m in self.monos if sum(m) <= n) for n in range(N + 1)]
        self.mul = {}
        for n in range(N + 1):
            tab = []
            for i, a in enumerate(self.monos[:self.nm[n]]):
                for j, b in enumerate(self.monos[:self.nm[n]]):
                    c = tuple(x + y for x, y in zip(a, b))
                    if sum(c) <= n:
                        tab.append((i, j, self.idx[c]))
            self.mul[n] = tab
        self.zero = Fraction(0) if exact else mp.mpf(0)
        self.one = Fraction(1) if exact else mp.mpf(1)

    def num(self, v):
        if self.exact:
            v = sp.nsimplify(v) if not isinstance(v, (sp.Rational, sp.Integer)) else v
            if not isinstance(v, (sp.Rational, sp.Integer)):
                raise ValueError('non-rational coefficient %s' % v)
            return Fraction(int(v.p), int(v.q))
        return mp.mpf(sp.N(v, mp.mp.dps + 10))

    def iszero(self, v, tol=None):
        if self.exact:
            return v == 0
        return abs(v) < (tol if tol is not None else mp.mpf(10) ** (-(mp.mp.dps - 15)))


class Jet:
    __slots__ = ('c', 'n', 'ctx')

    def __init__(self, ctx, c, n):
        self.ctx, self.c, self.n = ctx, c, n

    @staticmethod
    def const(ctx, v, n=None):
        n = ctx.N if n is None else n
        c = [ctx.zero] * ctx.nm[n]
        c[0] = v
        return Jet(ctx, c, n)

    def __add__(self, o):
        if not isinstance(o, Jet):
            o = Jet.const(self.ctx, o, self.n)
        n = min(self.n, o.n)
        k = self.ctx.nm[n]
        return Jet(self.ctx, [a + b for a, b in zip(self.c[:k], o.c[:k])], n)

    __radd__ = __add__

    def __neg__(self):
        return Jet(self.ctx, [-a for a in self.c], self.n)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Jet):
            return Jet(self.ctx, [a * o for a in self.c], self.n)
        n = min(self.n, o.n)
        r = [self.ctx.zero] * self.ctx.nm[n]
        a, b = self.c, o.c
        for i, j, k in self.ctx.mul[n]:
            ai = a[i]
            if ai:
                bj = b[j]
                if bj:
                    r[k] += ai * bj
        return Jet(self.ctx, r, n)

    __rmul__ = __mul__

    def d(self, mu):
        ctx = self.ctx
        n = self.n - 1
        if n < 0:
            raise ValueError('jet order exhausted')
        r = [ctx.zero] * ctx.nm[n]
        for i, m in enumerate(ctx.monos[:ctx.nm[n]]):
            mm = list(m)
            mm[mu] += 1
            r[i] = (m[mu] + 1) * self.c[ctx.idx[tuple(mm)]]
        return Jet(ctx, r, n)

    def val(self):
        return self.c[0]

    def trunc(self, n):
        return Jet(self.ctx, self.c[:self.ctx.nm[n]], n)

    def iszero(self, upto=None):
        k = self.ctx.nm[self.n if upto is None else min(upto, self.n)]
        return all(self.ctx.iszero(v) for v in self.c[:k])

    def maxabs(self, upto=None):
        k = self.ctx.nm[self.n if upto is None else min(upto, self.n)]
        return max(abs(v) for v in self.c[:k])


def jet_of(ctx, expr, X, p, N=None):
    N = ctx.N if N is None else N
    expr = sp.sympify(expr)
    sub = dict(zip(X, p))
    c = []
    cache = {(0, 0, 0, 0): expr}
    for m in ctx.monos[:ctx.nm[N]]:
        if m not in cache:
            mu = max(i for i in range(DIM) if m[i] > 0)
            prev = list(m)
            prev[mu] -= 1
            cache[m] = sp.diff(cache[tuple(prev)], X[mu])
        e = cache[m]
        fact = 1
        for mu in range(DIM):
            fact *= sp.factorial(m[mu])
        v = e.subs(sub)
        if ctx.exact and not v.is_Rational:
            v = sp.nsimplify(sp.simplify(v))
        elif not ctx.exact:
            v = v.evalf(mp.mp.dps + 10)
        c.append(ctx.num(v / fact))
    return Jet(ctx, c, N)


def zeros(shape, ctx, n):
    if len(shape) == 0:
        return Jet.const(ctx, ctx.zero, n)
    return [zeros(shape[1:], ctx, n) for _ in range(shape[0])]


R4 = range(DIM)


def perm_sign(t):
    t = list(t)
    s = 1
    for i in range(len(t)):
        for j in range(i + 1, len(t)):
            if t[i] == t[j]:
                return 0
            if t[i] > t[j]:
                s = -s
    return s


LC = {t: perm_sign(t) for t in itertools.product(R4, repeat=4) if perm_sign(t) != 0}


class Geom:
    """Metric jets and curvature at point p.  g: 4x4 sympy matrix in coords X."""

    def __init__(self, ctx, g, X, p, name=''):
        self.ctx, self.X, self.p, self.name = ctx, X, p, name
        N = ctx.N
        self.gsym = g
        self.g = [[jet_of(ctx, g[a, b], X, p) for b in R4] for a in R4]
        g0 = sp.Matrix(4, 4, lambda a, b: sp.Rational(self.g[a][b].val()) if ctx.exact else sp.Float(str(self.g[a][b].val()), mp.mp.dps))
        g0inv = g0.inv()
        G0i = [[ctx.num(g0inv[a, b]) for b in R4] for a in R4]
        # ginv = sum_k (-1)^k (G0i delta)^k G0i
        delta = [[self.g[a][b] - self.g[a][b].val() for b in R4] for a in R4]
        A = [[sum((G0i[a][c] * delta[c][b] for c in R4), Jet.const(ctx, ctx.zero)) for b in R4] for a in R4]
        term = [[Jet.const(ctx, G0i[a][b]) for b in R4] for a in R4]
        ginv = [[term[a][b] for b in R4] for a in R4]
        for k in range(1, N + 1):
            term = [[sum((A[a][c] * term[c][b] for c in R4), Jet.const(ctx, ctx.zero)) * (-1) for b in R4] for a in R4]
            ginv = [[ginv[a][b] + term[a][b] for b in R4] for a in R4]
        self.gi = ginv
        # det and shat
        det = Jet.const(ctx, ctx.zero)
        for t, s in LC.items():
            det = det + self.g[0][t[0]] * self.g[1][t[1]] * self.g[2][t[2]] * self.g[3][t[3]] * s
        d0 = det.val()
        self.sig_det = 1 if d0 > 0 else -1
        u = det * (ctx.one / d0) - ctx.one
        shat = Jet.const(ctx, ctx.one)
        pw = Jet.const(ctx, ctx.one)
        for k in range(1, N + 1):
            pw = pw * u
            shat = shat + pw * ctx.num(sp.binomial(sp.Rational(1, 2), k))
        s0 = ctx.one
        if ctx.exact:
            ad = abs(d0)
            rn, rd = sp.sqrt(ad.numerator), sp.sqrt(ad.denominator)
            if rn.is_Integer and rd.is_Integer:
                s0 = Fraction(int(rn), int(rd))
        else:
            s0 = mp.sqrt(abs(d0))
        self.s = shat * s0
        # Christoffel G^a_bc
        dg = [[[self.g[b][c].d(a) for c in R4] for b in R4] for a in R4]  # dg[a][b][c] = d_a g_bc
        self.dg = dg
        Gl = [[[(dg[b][a][c] + dg[c][a][b] - dg[a][b][c]) * Fraction(1, 2) if ctx.exact else (dg[b][a][c] + dg[c][a][b] - dg[a][b][c]) * mp.mpf(0.5)
                for c in R4] for b in R4] for a in R4]  # G_abc lowered first
        self.G = [[[sum((self.gi[a][e] * Gl[e][b][c] for e in R4), Jet.const(ctx, ctx.zero)) for c in R4] for b in R4] for a in R4]
        G = self.G
        # Riemann R^a_bcd
        Rm = [[[[None] * 4 for _ in R4] for _ in R4] for _ in R4]
        for a in R4:
            for b in R4:
                for c in R4:
                    for d in R4:
                        if d < c:
                            Rm[a][b][c][d] = -Rm[a][b][d][c]
                            continue
                        if c == d:
                            Rm[a][b][c][d] = Jet.const(ctx, ctx.zero, N - 2)
                            continue
                        v = G[a][d][b].d(c) - G[a][c][b].d(d)
                        for e in R4:
                            v = v + G[a][c][e] * G[e][d][b] - G[a][d][e] * G[e][c][b]
                        Rm[a][b][c][d] = v
        self.Rup = Rm
        self.Rl = [[[[sum((self.g[a][e] * Rm[e][b][c][d] for e in R4), Jet.const(ctx, ctx.zero)) for d in R4] for c in R4] for b in R4] for a in R4]
        self.Ric = [[sum((Rm[a][b][a][d] for a in R4), Jet.const(ctx, ctx.zero)) for d in R4] for b in R4]
        # Lambda from trace
        Rs = sum((self.gi[a][b] * self.Ric[a][b] for a in R4 for b in R4), Jet.const(ctx, ctx.zero))
        self.Lam = Rs.val() / 4
        self.einstein_res = max((self.Ric[a][b] - self.g[a][b] * self.Lam).maxabs() for a in R4 for b in R4)

    # ---- tensor helpers ----
    def Z(self, n=None):
        return Jet.const(self.ctx, self.ctx.zero, self.ctx.N if n is None else n)

    def lower(self, V):
        return [sum((self.g[a][b] * V[b] for b in R4), self.Z()) for a in R4]

    def raise1(self, w):
        return [sum((self.gi[a][b] * w[b] for b in R4), self.Z()) for a in R4]

    def raise2(self, T):  # T_ab -> T^ab
        Tm = [[sum((self.gi[a][c] * T[c][b] for c in R4), self.Z()) for b in R4] for a in R4]
        return [[sum((Tm[a][c] * self.gi[c][b] for c in R4), self.Z()) for b in R4] for a in R4]

    def vec(self, comps):
        return [jet_of(self.ctx, comps[a], self.X, self.p) for a in R4]

    def P(self, V):  # P_ab = D_a V_b
        Vl = self.lower(V)
        return [[Vl[b].d(a) - sum((self.G[c][a][b] * Vl[c] for c in R4), self.Z()) for b in R4] for a in R4]

    def hodge(self, F):  # (*F)_ab = 1/2 eps_abcd F^cd
        Fu = self.raise2(F)
        out = [[self.Z() for _ in R4] for _ in R4]
        for (a, b, c, d), s in LC.items():
            out[a][b] = out[a][b] + Fu[c][d] * s
        h = Fraction(1, 2) if self.ctx.exact else mp.mpf(0.5)
        return [[out[a][b] * self.s * h for b in R4] for a in R4]

    def iV(self, V, F):
        return [sum((V[a] * F[a][b] for a in R4), self.Z()) for b in R4]

    def mm(self, X, Y):  # (XY)_ab = X_a^c Y_cb = X_ac g^cd Y_db
        XG = [[sum((X[a][c] * self.gi[c][d] for c in R4), self.Z()) for d in R4] for a in R4]
        return [[sum((XG[a][d] * Y[d][b] for d in R4), self.Z()) for b in R4] for a in R4]

    def tr(self, h):
        return sum((self.gi[a][b] * h[a][b] for a in R4 for b in R4), self.Z())

    def tf(self, h):
        t = self.tr(h) * (Fraction(1, 4) if self.ctx.exact else mp.mpf(0.25))
        return [[h[a][b] - self.g[a][b] * t for b in R4] for a in R4]

    def sym(self, u, v):  # u.v for 1-forms
        h = Fraction(1, 2) if self.ctx.exact else mp.mpf(0.5)
        return [[(u[a] * v[b] + v[a] * u[b]) * h for b in R4] for a in R4]

    def add(self, *terms):  # terms: (coef, tensor2)
        out = None
        for c, T in terms:
            if out is None:
                out = [[T[a][b] * c for b in R4] for a in R4]
            else:
                out = [[out[a][b] + T[a][b] * c for b in R4] for a in R4]
        return out

    def addv(self, *terms):
        out = None
        for c, T in terms:
            out = [T[a] * c for a in R4] if out is None else [out[a] + T[a] * c for a in R4]
        return out

    def nabla2(self, h):  # (Dh)_cab
        return [[[h[a][b].d(c) - sum((self.G[d][c][a] * h[d][b] + self.G[d][c][b] * h[a][d] for d in R4), self.Z())
                  for b in R4] for a in R4] for c in R4]

    def div(self, h):  # (div h)_b = g^ca D_c h_ab
        Dh = self.nabla2(h)
        return [sum((self.gi[c][a] * Dh[c][a][b] for c in R4 for a in R4), self.Z()) for b in R4]

    def lapl(self, h):  # g^ec D_e D_c h_ab
        Dh = self.nabla2(h)
        out = [[self.Z() for _ in R4] for _ in R4]
        for a in R4:
            for b in R4:
                acc = self.Z()
                for e in R4:
                    for c in R4:
                        gec = self.gi[e][c]
                        t = Dh[c][a][b].d(e)
                        for d in R4:
                            t = t - self.G[d][e][c] * Dh[d][a][b] - self.G[d][e][a] * Dh[c][d][b] - self.G[d][e][b] * Dh[c][a][d]
                        acc = acc + gec * t
                out[a][b] = acc
        return out

    def DL(self, h):
        L = self.lapl(h)
        hu = self.raise2(h)
        Ricm = [[sum((self.gi[c][d] * self.Ric[a][d] for d in R4), self.Z()) for c in R4] for a in R4]  # Ric_a^c
        out = [[None] * 4 for _ in R4]
        for a in R4:
            for b in R4:
                v = -L[a][b]
                for c in R4:
                    for d in R4:
                        v = v - self.Rl[a][c][b][d] * hu[c][d] * 2
                for c in R4:
                    v = v + Ricm[a][c] * h[c][b] + Ricm[b][c] * h[a][c]
                out[a][b] = v
        return out

    def lieg(self, X):  # (L_X g)_ab coordinate form
        return [[sum((X[e] * self.g[a][b].d(e) + self.g[e][b] * X[e].d(a) + self.g[a][e] * X[e].d(b) for e in R4), self.Z())
                 for b in R4] for a in R4]

    def linRiem(self, h):  # delta R_abcd (all lowered)
        Dh = self.nabla2(h)
        h2 = Fraction(1, 2) if self.ctx.exact else mp.mpf(0.5)
        dGl = [[[(Dh[b][e][c] + Dh[c][e][b] - Dh[e][b][c]) * h2 for c in R4] for b in R4] for e in R4]
        dG = [[[sum((self.gi[a][e] * dGl[e][b][c] for e in R4), self.Z()) for c in R4] for b in R4] for a in R4]

        def DdG(c, a, d, b):  # D_c dG^a_db
            v = dG[a][d][b].d(c)
            for e in R4:
                v = v + self.G[a][c][e] * dG[e][d][b] - self.G[e][c][d] * dG[a][e][b] - self.G[e][c][b] * dG[a][d][e]
            return v
        out = {}
        for a in R4:
            for b in R4:
                for c in R4:
                    for d in R4:
                        v = self.Z()
                        for e in R4:
                            v = v + self.g[a][e] * (DdG(c, e, d, b) - DdG(d, e, c, b)) + h[a][e] * self.Rup[e][b][c][d]
                        out[(a, b, c, d)] = v
        return out


def bracket(V, W, X):
    return [sp.simplify(sum(V[b] * sp.diff(W[a], X[b]) - W[b] * sp.diff(V[a], X[b]) for b in R4)) for a in R4]


def tmax(T):
    if isinstance(T, Jet):
        return T.maxabs(0)
    if isinstance(T, dict):
        return max(v.maxabs(0) for v in T.values())
    return max(tmax(t) for t in T)


def tmaxall(T):
    if isinstance(T, Jet):
        return T.maxabs()
    return max(tmaxall(t) for t in T)


class Kill:
    """Killing-field toolkit on a Geom: fields given as sympy component lists (coordinate basis)."""

    def __init__(self, G, fields):
        self.G = G
        self.sym = dict(fields)
        self.cache = {}

    def add(self, name, comps):
        self.sym[name] = comps

    def data(self, name):
        if name not in self.cache:
            G = self.G
            V = G.vec(self.sym[name])
            P = G.P(V)
            Q = G.hodge(P)
            self.cache[name] = dict(V=V, Vl=G.lower(V), P=P, Q=Q)
        return self.cache[name]

    def killing_res(self, name):
        P = self.data(name)['P']
        return max((P[a][b] + P[b][a]).maxabs() for a in R4 for b in R4)

    def br(self, A, B):
        nm = '[%s,%s]' % (A, B)
        if nm not in self.sym:
            self.sym[nm] = bracket(self.sym[A], self.sym[B], self.G.X)
        return nm

    def omega(self, V, W):  # i_V *dW = 2 i_V Q^W
        G = self.G
        return [x * 2 for x in G.iV(self.data(V)['V'], self.data(W)['Q'])]

    def alpha(self, U, V):
        G = self.G
        return G.addv((1, self.omega(U, V)), (-1, self.omega(V, U)))

    def beta(self, U, V):  # tf{Q^U, P^V}
        G = self.G
        QU, PV = self.data(U)['Q'], self.data(V)['P']
        A = G.mm(QU, PV)
        B = G.mm(PV, QU)
        return G.tf(G.add((1, A), (1, B)))

    def H(self, Z, K1, K2):
        G = self.G
        dZ, d1, d2 = self.data(Z)['Vl'], self.data(K1)['Vl'], self.data(K2)['Vl']
        w = G.addv((1, self.omega(K1, K2)), (-1, self.omega(K2, K1)))
        return G.add((1, G.sym(dZ, w)), (1, G.sym(d2, self.omega(K1, Z))), (-1, G.sym(d1, self.omega(K2, Z))))

    def Phi_beta(self, Z, K1, K2):
        G = self.G
        a = self.beta(self.br(Z, K1), K2)
        b = self.beta(K1, self.br(Z, K2))
        c = self.beta(Z, self.br(K1, K2))
        return G.add((1, a), (1, b), (2, c))

    def Phi_alpha(self, Z, K1, K2):
        G = self.G
        return G.addv((1, self.alpha(self.br(Z, K1), K2)), (1, self.alpha(K1, self.br(Z, K2))), (2, self.alpha(Z, self.br(K1, K2))))

    def Hhat(self, Z, K1, K2):
        G = self.G
        tH = G.tf(self.H(Z, K1, K2))
        Ph = self.Phi_beta(Z, K1, K2)
        return G.add((1, tH), (-G.ctx.one / (2 * G.Lam), Ph))
