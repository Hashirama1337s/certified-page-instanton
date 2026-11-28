# BAR-L seat: per-half cell data for the Riccati certificate (Page cells, built on v8_tail cellop.py, copied unedited).
# On the half H_e (e = +1: chi in [0, pi/2], x in [0, 1];  e = -1: chi in [pi/2, pi], x in [-1, 0]):
#   A = Ap + diag(|W1|^2)/a1^2,  W1 = i*ImW (diagonal),  ker_e = {a: W1_a(e) = 0},  s_a = sign ImW_a(e) (a not in ker_e).
#   S = S_H + sin^2(chi) M(chi),  S_H = -diag(s_a h_a(x)),  h_a = x ImW_a(x) b^2(x)  (a not in ker_e; 0 on ker_e).
#   G/w = A - mu + (S' - S^2/p)/w  (chi-derivative), p = U b^2 sin chi, w = K b^2 sin chi.  Every singular term cancels:
#   Ghat = Ap + diag(r_a) - mu + c3 [diag(s_a h_a') + 2 x M + sin(chi) M'] - c2 [(S_H M + M S_H) + (1 - x^2) M^2]
#     r_a = |ImW_a|^2 c1 (a not in ker_e),  r_a = |y_a|^2 (1 - e x)/(K U (1 + e x)) (a in ker_e; W1_a = (1 - e x) y_a),
#     c1 = 1/(K U), c2 = 1/(K U b^4), c3 = 1/(K b^2),  h_a' = d h_a / dx.
import numpy as np
import sympy as sp
from flint import arb, acb, fmpq
import cellop as co

X, NU = co.X_, co.NU_
G01 = co.G1[(1, 0, 1)]; G23 = co.G1[(1, 2, 3)]
KUs = co.KU; B2s = co.B2s
Ks = (3 + 3*NU**2)/(3 + NU**2)
Us = sp.cancel(KUs/Ks)

_RF = {}


def RF(key, expr):
    if key not in _RF:
        _RF[key] = co.RF(sp.cancel(sp.together(expr)))
    return _RF[key]


RF_c1 = RF('c1', 1/KUs)
RF_c2 = RF('c2', 1/(KUs*B2s**2))
RF_c3 = RF('c3', 1/(Ks*B2s))
RF_U = RF('U', Us)


def imw_expr(t, k):
    return 2*sp.Rational(k).limit_denominator(4) - (G01*co.N01[t] + G23*co.S_TAU[t])


def h_rf(t, k):
    e = X*imw_expr(t, k)*B2s
    return RF(('h', t, k), e), RF(('dh', t, k), sp.diff(e, X))


class Half:
    def __init__(self, j, q, e):
        self.j, self.q, self.e = j, q, e
        self.idx = co.cell_index(j, q)
        self.d = len(self.idx)
        self.ker = set(co.bolt_kernel(j, q, e))
        self.s = []
        for a, (t, k) in enumerate(self.idx):
            if a in self.ker:
                self.s.append(0)
            else:
                v = float(sp.N(imw_expr(t, k).subs({X: e, NU: co.NUF})))
                assert abs(v - round(v)) < 1e-9 and round(v) != 0
                self.s.append(int(np.sign(v)))
        self.exps = [0 if a in self.ker else abs(round(float(sp.N(imw_expr(t, k).subs({X: e, NU: co.NUF})))))
                     for a, (t, k) in enumerate(self.idx)]
        self.hrf = [h_rf(t, k) for (t, k) in self.idx]

    def pieces(self, pt):
        """Return (Ap+diag r, SH diag (list), dSH-term diag s_a h_a', c2, c3, x) at a float point or arb x-ball."""
        be = pt.be
        idx, W1, Ap = co.cell_parts(pt, self.j, self.q)
        d = self.d
        X_ = pt.X
        c1 = RF_c1(X_); c2 = RF_c2(X_); c3 = RF_c3(X_)
        B = [[Ap[a][b] for b in range(d)] for a in range(d)]
        SH = []; dH = []
        e = self.e
        for a, (t, k) in enumerate(self.idx):
            if a in self.ker:
                y = pt.yd[e][t]
                if be == 'f':
                    r = abs(y)**2*pt.sq[e]**2*(1.0/(RF_U(X_)*co.RF_KU(X_)/RF_U(X_)))/(1 + e*X_) if False else \
                        abs(y)**2*(1 - e*X_)/(co.RF_KU(X_)*(1 + e*X_))
                else:
                    yy = y.real**2 + y.imag**2
                    # (1 - e x)/(KU (1 + e x)) = sq^2 / sKU1^2 (sq = sqrt(1 - e x), sKU1 = sqrt(KU (1 + e x)))
                    r = yy*(pt.sq[e]/pt.sKU1[e])**2
                SH.append(0 if be == 'f' else arb(0)); dH.append(0 if be == 'f' else arb(0))
            else:
                w = W1[a]
                ww = abs(w)**2 if be == 'f' else (w.real**2 + w.imag**2)
                r = ww*c1
                h, dh = self.hrf[a]
                SH.append(-self.s[a]*h(X_)); dH.append(self.s[a]*dh(X_))
            B[a][a] = B[a][a] + r
        return B, SH, dH, c2, c3


def ghat_float(half, chi, M, dM, mu):
    if hasattr(half, 'float_data'):
        B, SH, dH, c2, c3 = half.float_data(chi)
    else:
        pt = co.Pt(xv=np.cos(chi))
        B, SH, dH, c2, c3 = half.pieces(pt)
    x = np.cos(chi); s = np.sin(chi)
    B = np.array(B, complex); SH = np.diag(SH).astype(complex)
    G = B - mu*np.eye(half.d) + c3*(np.diag(dH) + 2*x*M + s*dM) - c2*(SH @ M + M @ SH + (1 - x*x)*(M @ M))
    return (G + G.conj().T)/2
