# BAR-L seat: the S^2 x S^2 null, cell j = 0 (all 9 trace-free components), as a data provider for the SAME certifier.
# Metric (0912.4922 eq 25 as transcribed in v5 seatA geom.py), theta = chi/2:
#   a1 = 2 sqrt2 sin(theta), a2 = 2 sqrt2 cos(theta), a3 = 2 sqrt2,  F_chi = 1/sqrt2  (g = F_chi^2 dchi^2 + sum a_i^2 w_i^2).
# Frame / Koszul / curvature exactly as v8_tail sym.py (C_0ii = -E0(a_i)/a_i, C_ijk = -2 eps_ijk a_k/(a_i a_j)), j = 0 so
# T_A = Gam_A (no rho), A = sum_A Gam_A^* Gam_A + P, P = -2Rm + Ric o + o Ric - 2.
# Ends: chi = 0 (x = +1) collapses a1; chi = pi (x = -1) collapses a2.  Each half uses the helicity basis of the planes
# (0,i),(j,k) of its collapsing index i, in which W_i = a_i Gam_i is diagonal (asserted).  Same five pieces as halfdata.py:
#   B = A - diag|W_a|^2/a_i^2 + diag r_a, r_a = |W_a|^2 (1-x^2)/a_i^2 (a not in ker) or |W_a|^2/a_i^2 (a in ker),
#   S_H = -diag(s_a h_a), h_a = x ImW_a a_j a_k,  dH_a = s_a dh_a/dx,  c2 = (1-x^2)/(a1 a2 a3)^2,  c3 = 1/(F a1 a2 a3).
import pickle, os
import numpy as np
import sympy as sp
from flint import arb, acb, fmpq, ctx

ctx.prec = 128
th = sp.Symbol('theta', real=True)
S2 = sp.sqrt(2)
a = [None, 2*S2*sp.sin(th), 2*S2*sp.cos(th), 2*S2]
Fchi = 1/S2
EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}
X = sp.cos(2*th)


def E0(f):                       # (1/F_chi) d/dchi = (1/F_chi) (1/2) d/dtheta
    return sp.diff(f, th)/(2*Fchi)


def simp(e):
    return sp.simplify(sp.trigsimp(sp.expand_trig(e)))


def geometry():
    Z = sp.Integer(0)
    C = [[[Z]*4 for _ in range(4)] for _ in range(4)]
    for i in (1, 2, 3):
        c = -E0(a[i])/a[i]
        C[0][i][i] = c; C[i][0][i] = -c
        for j in (1, 2, 3):
            for k in (1, 2, 3):
                e = EPS.get((i - 1, j - 1, k - 1), 0)
                if e:
                    C[i][j][k] = -2*e*a[k]/(a[i]*a[j])
    G = [[[simp((C[A][B][Cc] + C[Cc][A][B] - C[B][Cc][A])/2) for Cc in range(4)] for B in range(4)] for A in range(4)]
    R = {}
    for A in range(4):
        for B in range(4):
            for Cc in range(4):
                for D in range(4):
                    v = (E0(G[B][Cc][D]) if A == 0 else 0) - (E0(G[A][Cc][D]) if B == 0 else 0)
                    v += sum(G[B][Cc][E]*G[A][E][D] - G[A][Cc][E]*G[B][E][D] - C[A][B][E]*G[E][Cc][D] for E in range(4))
                    v = simp(v)
                    if v != 0:
                        R[(A, B, Cc, D)] = v
    return G, R


def tbasis(i):
    """helicity basis (9 trace-free tensors) for the planes (0,i), (j,k), (i,j,k) cyclic; exact sympy."""
    j, k = {1: (2, 3), 2: (3, 1), 3: (1, 2)}[i]
    h = 1/S2; I = sp.I
    def vec(p, q_, c):
        v = [0]*4; v[p] = h; v[q_] = c*h
        return v
    npl, nmi = vec(0, i, I), vec(0, i, -I)
    mpl, mmi = vec(j, k, I), vec(j, k, -I)
    def outer(u, v, sym):
        if sym:
            return sp.Matrix(4, 4, lambda A, B: (u[A]*v[B] + v[A]*u[B])*h)
        return sp.Matrix(4, 4, lambda A, B: u[A]*u[B])
    E = [outer(npl, npl, 0), outer(nmi, nmi, 0), outer(mpl, mpl, 0), outer(mmi, mmi, 0),
         outer(npl, mpl, 1), outer(npl, mmi, 1), outer(nmi, mpl, 1), outer(nmi, mmi, 1)]
    Dg = sp.zeros(4, 4)
    for t in (0, i):
        Dg[t, t] = sp.Rational(1, 2)
    for t in (j, k):
        Dg[t, t] = -sp.Rational(1, 2)
    E.append(Dg)
    return E


def ip(A, B):
    return sum(sp.conjugate(A[r, c])*B[r, c] for r in range(4) for c in range(4))


def build(i):
    """Symbolic data of the half whose collapsing index is i (1: chi = 0 / x = +1;  2: chi = pi / x = -1)."""
    G, R = geometry()
    E = tbasis(i)
    for s_ in range(9):
        for t in range(9):
            assert sp.simplify(ip(E[s_], E[t]) - (1 if s_ == t else 0)) == 0
    def gam(A, h):
        Gm = sp.Matrix(4, 4, lambda B, D: G[A][B][D])
        return -(Gm*h + h*Gm.T)
    def proj(op):
        cols = [op(Eh) for Eh in E]
        return sp.Matrix(9, 9, lambda t, s_: simp(ip(E[t], cols[s_])))
    Gam = {A: proj(lambda h, A=A: gam(A, h)) for A in (1, 2, 3)}
    Ric = sp.Matrix(4, 4, lambda B, Cc: simp(sum(R.get((A, B, Cc, A), 0) for A in range(4))))
    def Pop(h):
        out = sp.zeros(4, 4)
        for B in range(4):
            for Cc in range(4):
                v = sum(R.get((B, D, Ee, Cc), 0)*h[D, Ee] for D in range(4) for Ee in range(4))
                out[B, Cc] = -2*v + sum(Ric[B, D]*h[D, Cc] + h[B, D]*Ric[D, Cc] for D in range(4)) - 2*h[B, Cc]
        return out
    P = proj(Pop)
    W = sp.Matrix(9, 9, lambda t, s_: simp(a[i]*Gam[i][t, s_]))
    for t in range(9):
        for s_ in range(9):
            if t != s_:
                assert W[t, s_] == 0, ('W_i not diagonal', i, t, s_, W[t, s_])
    th_end = 0 if i == 1 else sp.pi/2
    xe = 1 if i == 1 else -1
    j_, k_ = {1: (2, 3), 2: (3, 1)}[i]
    Wd = [W[t, t] for t in range(9)]
    ImW = [simp(-sp.I*w) for w in Wd]
    for w in ImW:
        assert sp.simplify(sp.im(w)) == 0
    endval = [sp.nsimplify(sp.simplify(w.subs(th, th_end))) for w in ImW]
    ker = [t for t in range(9) if endval[t] == 0]
    sgn = [0 if t in ker else int(sp.sign(endval[t])) for t in range(9)]
    exps = [abs(int(v)) for v in endval]
    Areg = sp.zeros(9, 9)
    for A in (1, 2, 3):
        if A != i:
            GA = Gam[A]
            Areg += GA.H*GA
    Areg += P
    r = []
    for t in range(9):
        if t in ker:
            r.append(simp(ImW[t]**2/a[i]**2))
        else:
            r.append(simp(ImW[t]**2*(1 - X**2)/a[i]**2))
    Areg = sp.Matrix(9, 9, lambda t, s_: simp(Areg[t, s_] + (r[t] if t == s_ else 0)))
    Afull = sp.Matrix(9, 9, lambda t, s_: Areg[t, s_] - (r[t] if t == s_ else 0) + (ImW[t]**2/a[i]**2 if t == s_ else 0))
    h = [simp(X*ImW[t]*a[j_]*a[k_]) if t not in ker else sp.Integer(0) for t in range(9)]
    # d/dx = -(1/sin chi) d/dchi = -(1/(2 sin 2theta)) d/dtheta
    dh = [simp(-sp.diff(h[t], th)/(2*sp.sin(2*th))) if t not in ker else sp.Integer(0) for t in range(9)]
    c2 = simp((1 - X**2)/(a[1]*a[2]*a[3])**2)
    c3 = simp(1/((Fchi/sp.sin(2*th))*a[1]*a[2]*a[3]))        # F (x-metric) = F_chi / sin chi
    ptil = simp((a[1]*a[2]*a[3]/Fchi)/sp.sin(2*th)); wtil = simp(Fchi*a[1]*a[2]*a[3]/sp.sin(2*th))
    return dict(i=i, E=E, ker=ker, sgn=sgn, exps=exps, Areg=Areg, Afull=Afull, h=h, dh=dh, c2=c2, c3=c3,
                ptil=ptil, wtil=wtil, ImW=ImW)


# ---- Arb evaluation of the sympy expressions (exact rationals, sqrt(2), I, sin/cos of theta) ----------------------
def ev_arb(e, env):
    if e.is_Symbol:
        return env[e.name]
    if e.is_Integer:
        return acb(int(e))
    if e.is_Rational:
        return acb(arb(fmpq(int(e.p), int(e.q))))
    if e is sp.I:
        return acb(0, 1)
    if e is sp.pi:
        return acb(arb.pi())
    if e.is_Add:
        out = acb(0)
        for t in e.args:
            out = out + ev_arb(t, env)
        return out
    if e.is_Mul:
        out = acb(1)
        for t in e.args:
            out = out*ev_arb(t, env)
        return out
    if e.is_Pow:
        b, ex = e.args
        if ex.is_Integer:
            bb = ev_arb(b, env); n = int(ex)
            return bb**n if n >= 0 else 1/(bb**(-n))
        if ex == sp.Rational(1, 2) or ex == sp.Rational(-1, 2):
            bb = ev_arb(b, env)
            assert b.is_number and b > 0, ('sqrt of non-constant', b)
            v = acb(bb.real.sqrt())
            return v if ex > 0 else 1/v
        if ex.is_Rational and b.is_number and b > 0:
            return acb(ev_arb(b, env).real**arb(fmpq(int(ex.p), int(ex.q))))
        raise ValueError(('pow', e))
    if isinstance(e, sp.sin):
        return acb(ev_arb(e.args[0], env).real.sin())
    if isinstance(e, sp.cos):
        return acb(ev_arb(e.args[0], env).real.cos())
    if isinstance(e, sp.tan):
        return acb(ev_arb(e.args[0], env).real.tan())
    raise ValueError(('unsupported', type(e), e))


CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 's2s2_sym.pkl')


def load(raw=False):
    clean = CACHE.replace('.pkl', '_clean.pkl')        # written by s2_clean.py (Pythagorean-reduced, removable 0/0 gone)
    if not raw and os.path.exists(clean):
        return pickle.load(open(clean, 'rb'))
    if os.path.exists(CACHE):
        return pickle.load(open(CACHE, 'rb'))
    D = {i: build(i) for i in (1, 2)}
    pickle.dump(D, open(CACHE, 'wb'))
    return D


class S2Half:
    """Half of the S2xS2 j=0 cell: end 0 (chi in [0, pi/2], collapsing a1) or end 1 (chi in [pi/2, pi], collapsing a2)."""
    def __init__(self, end, D=None):
        D = D or load()
        self.end = end
        self.Dd = D[1 if end == 0 else 2]
        self.d = 9
        self.ker = set(self.Dd['ker']); self.s = self.Dd['sgn']; self.exps = self.Dd['exps']
        f = lambda e: sp.lambdify(th, e, 'numpy')
        self._Areg = f(self.Dd['Areg']); self._Afull = f(self.Dd['Afull'])
        self._h = [f(e) for e in self.Dd['h']]; self._dh = [f(e) for e in self.Dd['dh']]
        self._c2 = f(self.Dd['c2']); self._c3 = f(self.Dd['c3'])
        self._pt = f(self.Dd['ptil']); self._wt = f(self.Dd['wtil'])
        # radial exponent in chi: the singular potential is |W|^2/a_i^2 with a_i ~ 2 kappa rho, rho = F_chi * (distance in chi);
        # kappa = lim a_i / (2 rho) = 1 here (v5: kappa = 1 for S2xS2), so e = |ImW(end)| / 2 (v5 exponents 2, 0).
        eps_ = 1e-7
        ai = (2*np.sqrt(2)*np.sin(eps_/2)) if end == 0 else (2*np.sqrt(2)*np.sin(eps_/2))
        kappa = ai/(2*float(Fchi)*eps_)
        assert abs(kappa - 1) < 1e-6, kappa
        self.exps = [int(round(v/(2*kappa))) for v in self.exps]
        self.e0 = np.array(self.exps); self.ep = np.array(self.exps)     # the cell object exponents at its own end

    # ---- float (construction) ----
    def A(self, chi):
        M = np.array(self._Afull(chi/2), complex)
        return (M + M.conj().T)/2

    def ptil(self, chi):
        return float(self._pt(chi/2))

    def wtil(self, chi):
        return float(self._wt(chi/2))

    def float_data(self, chi):
        t = chi/2
        B = np.array(self._Areg(t), complex)
        SH = [-self.s[a]*float(self._h[a](t)) for a in range(9)]
        dH = [self.s[a]*float(self._dh[a](t)) for a in range(9)]
        return B, SH, dH, float(self._c2(t)), float(self._c3(t))

    # ---- Arb (certification) ----
    def arb_data(self, c1, c2):
        chi = c1.union(c2)
        env = {'theta': acb(chi/2)}
        D = self.Dd
        B = [[ev_arb(D['Areg'][t, s_], env) for s_ in range(9)] for t in range(9)]
        SH = [(-self.s[a]*ev_arb(D['h'][a], env)).real if a not in self.ker else arb(0) for a in range(9)]
        dH = [(self.s[a]*ev_arb(D['dh'][a], env)).real if a not in self.ker else arb(0) for a in range(9)]
        return B, SH, dH, ev_arb(D['c2'], env).real, ev_arb(D['c3'], env).real


def change_of_basis(Dd_from, Dd_to):
    """C[t][s] = <E_to_t, E_from_s> (exact), so coordinates transform y_to = C y_from."""
    E1, E2 = Dd_to['E'], Dd_from['E']
    return sp.Matrix(9, 9, lambda t, s_: sp.simplify(ip(E1[t], E2[s_])))


if __name__ == '__main__':
    import time
    t0 = time.time()
    D = load()
    for i in (1, 2):
        Dd = D[i]
        print('half i =', i, 'ker', Dd['ker'], 'exps', Dd['exps'], 'sgn', Dd['sgn'], 'c2', Dd['c2'], 'c3', Dd['c3'],
              'ptil', Dd['ptil'], 'wtil', Dd['wtil'])
        for t in range(9):
            print('   ImW', t, Dd['ImW'][t], '  h', Dd['h'][t], '  dh', Dd['dh'][t])
    print('time %.0fs' % (time.time() - t0))
