# BAR-L seat: the rigorous part.  Interval (Arb, 128-bit) certification of the piecewise Riccati certificate.
#
# Identity (any Hermitian S, C^1 on each piece, continuous up to the bolts; Y = cell coefficient vector of a smooth tensor):
#   Q(Y) - mu0 ||Y||^2 = sum_pieces int [ p |Y' + S Y / p|^2 + Y* G Y ] dchi + sum_c Y(c)* J_c Y(c),
#   G = V - mu0 w + S' - S^2/p,  J_c = S(c+) - S(c-),   boundary terms at the bolts vanish (S = S_H there, S_H acts only on
#   the components that are not in the bolt kernel, and those components of a smooth tensor vanish at the bolt).
# Certified here: Ghat = G/w >= 0 on every piece (interval Cholesky of Ghat - eps on a cover), and the inertia bound of each
# J_c (interval Cholesky of U+^* J_c U+ on a (d - k_c)-dim float subspace U+  =>  J_c has at most k_c eigenvalues <= 0).
# Consequence: the cell has at most sum_c k_c eigenvalues < mu0 + eps (counted with multiplicity).
import numpy as np
from flint import arb, acb, fmpq, ctx
import cellop as co
from halfdata import Half

ctx.prec = 128
PI = arb.pi()


def to_acb(z):
    return acb(arb(float(np.real(z))), arb(float(np.imag(z))))        # floats are exact dyadics


def herm_acb(Mf):
    d = Mf.shape[0]
    M = [[None]*d for _ in range(d)]
    for a in range(d):
        M[a][a] = acb(arb(float(np.real(Mf[a, a]))))
        for b in range(a + 1, d):
            M[a][b] = to_acb(Mf[a, b]); M[b][a] = M[a][b].conjugate()
    return M


def _fq(a):
    """exact fmpq of an exact arb (a midpoint or a radius)."""
    m, e = a.man_exp()
    m, e = int(m), int(e)
    return fmpq(m*2**e) if e >= 0 else fmpq(m, 2**(-e))


PAD = fmpq(1, 2**100)


def arb_to_fmpq_lo(v):
    """a rational <= every point of the ball v (mid - rad - pad)."""
    return _fq(v.mid()) - _fq(arb(v.rad())) - PAD


def arb_to_fmpq_hi(v):
    return _fq(v.mid()) + _fq(arb(v.rad())) + PAD


class ArbPiece:
    """Chebyshev data of M on [lo, hi] (lo, hi given as arb balls containing the exact ends: rationals or multiples of pi)."""
    def __init__(self, coef, lo, hi, herm=True):
        self.deg = coef.shape[0] - 1
        self.d = coef.shape[1]
        self.c = [herm_acb(coef[k]) for k in range(self.deg + 1)]
        self.lo, self.hi = lo, hi
        # map u = (chi - mid)/hw; hw is widened by 2^-40 (relative) so that the true piece (whose ends 0, pi/2, pi are
        # irrational balls) lies strictly inside u in (-1, 1).  M is DEFINED by this map (any polynomial is admissible).
        self.mid = (lo + hi)/2; self.hw = (hi - lo)/2*(1 + arb(fmpq(1, 2**40)))

    def _series(self, coefs, u):
        """sum_k coefs[k] T_k(u) (matrix coefficients, acb).  For a ball inside [-1, 1]: T_k(u) = cos(k acos u) (no
        wrapping); otherwise the three-term recurrence."""
        d = self.d
        if u > -1 and u < 1:
            t = u.acos()
            out = [[acb(0)]*d for _ in range(d)]
            for k in range(len(coefs)):
                Tk = (k*t).cos()
                for a in range(d):
                    for b in range(d):
                        out[a][b] += coefs[k][a][b]*Tk
            return out
        T0, T1 = arb(1), u
        out = [[coefs[0][a][b]*T0 for b in range(d)] for a in range(d)]
        if len(coefs) > 1:
            for a in range(d):
                for b in range(d):
                    out[a][b] += coefs[1][a][b]*T1
        for k in range(2, len(coefs)):
            T0, T1 = T1, 2*u*T1 - T0
            for a in range(d):
                for b in range(d):
                    out[a][b] += coefs[k][a][b]*T1
        return out

    def _der(self, coefs):
        """Chebyshev coefficients of the u-derivative (exact recurrence in ball arithmetic)."""
        n = len(coefs) - 1; d = self.d
        Z = [[acb(0)]*d for _ in range(d)]
        out = [Z]*(n + 2)
        out = [[[acb(0)]*d for _ in range(d)] for _ in range(n + 2)]
        for k in range(n, 0, -1):
            out[k - 1] = [[out[k + 1][a][b] + 2*k*coefs[k][a][b] for b in range(d)] for a in range(d)]
        out[0] = [[v/2 for v in row] for row in out[0]]
        return out[:max(n, 1)]

    def MdM(self, chi):
        """Mean-value form: M(chi) in M(m) + (chi - m) M'(chi-ball), M'(chi) in M'(m) + (chi - m) M''(chi-ball), m = mid."""
        if not hasattr(self, 'c1'):
            self.c1 = self._der(self.c); self.c2 = self._der(self.c1)
        m = arb(chi.mid()); dl = chi - m
        um = (m - self.mid)/self.hw; ub = (chi - self.mid)/self.hw
        M0 = self._series(self.c, um); D0 = self._series(self.c1, um)
        D1 = self._series(self.c1, ub); D2 = self._series(self.c2, ub)
        d = self.d
        M = [[M0[a][b] + dl*D1[a][b]/self.hw for b in range(d)] for a in range(d)]
        dM = [[D0[a][b]/self.hw + dl*D2[a][b]/(self.hw*self.hw) for b in range(d)] for a in range(d)]
        return M, dM

    def MdM_direct(self, chi):
        """M(chi), dM/dchi(chi) for an arb ball chi (exact Chebyshev recurrences)."""
        u = (chi - self.mid)/self.hw
        T = [arb(1), u]; Ud = [arb(0), arb(1)]           # T_k' = k U_{k-1}; Ud[k] = T_k'
        Uc = [arb(1), 2*u]                                   # Chebyshev U_k
        for k in range(2, self.deg + 1):
            T.append(2*u*T[-1] - T[-2])
            Uc.append(2*u*Uc[-1] - Uc[-2])
        Ud = [arb(0)] + [k*Uc[k - 1] for k in range(1, self.deg + 1)]
        d = self.d
        M = [[acb(0)]*d for _ in range(d)]; dM = [[acb(0)]*d for _ in range(d)]
        for k in range(self.deg + 1):
            ck = self.c[k]
            for a in range(d):
                for b in range(d):
                    M[a][b] += ck[a][b]*T[k]
                    dM[a][b] += ck[a][b]*Ud[k]
        dM = [[v/self.hw for v in row] for row in dM]
        return M, dM


def mm(A, B):
    d = len(A)
    return [[sum((A[i][k]*B[k][j] for k in range(d)), acb(0)) for j in range(d)] for i in range(d)]


def xball_from_chi(c1, c2):
    """fmpq interval [xl, xu] containing cos([c1, c2]) (0 <= c1 < c2 <= pi), clipped to [-1, 1]."""
    lo = arb_to_fmpq_lo(c2.cos()); hi = arb_to_fmpq_hi(c1.cos())
    lo = max(lo, fmpq(-1)); hi = min(hi, fmpq(1))
    if not lo < hi:
        hi = lo + fmpq(1, 2**60)
    return lo, hi


def ghat_arb(half, ap, c1, c2, mu0, eps):
    """Interval enclosure of Ghat - (mu0 + eps) ... returns the acb matrix for chi in [c1, c2]."""
    if hasattr(half, 'arb_data'):                      # non-Page providers (S2xS2 null) supply the same five pieces
        B, SH, dH, c2_, c3 = half.arb_data(c1, c2)
    else:
        xl, xu = xball_from_chi(c1, c2)
        pt = co.Pt(xl=xl, xu=xu)
        B, SH, dH, c2_, c3 = half.pieces(pt)
    chi = c1.union(c2)
    x = chi.cos(); s = chi.sin()
    # use the x-ball from cellop for the rational pieces, and x = cos(chi) for the explicit x factors (both enclose)
    M, dM = ap.MdM(chi)
    d = half.d
    SHM = [[(SH[a] + SH[b])*M[a][b] for b in range(d)] for a in range(d)]
    MM = mm(M, M)
    G = [[None]*d for _ in range(d)]
    one_m_x2 = s*s
    for a in range(d):
        for b in range(d):
            v = acb(B[a][b]) + c3*(2*x*M[a][b] + s*dM[a][b]) - c2_*(SHM[a][b] + one_m_x2*MM[a][b])
            if a == b:
                v = v + c3*dH[a] - (mu0 + eps)
            G[a][b] = v
    # symmetrize (the exact matrix is Hermitian): average with the conjugate transpose (keeps the enclosure)
    for a in range(d):
        for b in range(a, d):
            if a == b:
                G[a][a] = acb(G[a][a].real)
            else:
                m = (G[a][b] + G[b][a].conjugate())/2
                G[a][b] = m; G[b][a] = m.conjugate()
    return G


def cert_piece(half, ap, lo, hi, mu0, eps, npieces=64, depth=34):
    """Certify Ghat >= mu0 + eps on chi in [lo, hi] (arb balls). Returns (ok, leaves, worst_depth)."""
    # initial cover: npieces equal pieces in chi with rational interior knots
    los = float(lo.mid()); his = float(hi.mid())
    knots = [lo] + [arb(fmpq(int(round((los + (his - los)*k/npieces)*2**30)), 2**30)) for k in range(1, npieces)] + [hi]
    stack = [(knots[i], knots[i + 1], 0) for i in range(npieces)]
    leaves = 0; maxd = 0
    while stack:
        a, b, dd = stack.pop()
        G = ghat_arb(half, ap, a, b, mu0, eps)
        if co.chol_pd(G):
            leaves += 1; maxd = max(maxd, dd)
            continue
        if dd >= depth:
            return False, leaves, (float(a.mid()), float(b.mid()))
        m = arb(fmpq(int(round(float(((a + b)/2).mid())*2**62)), 2**62))
        stack += [(a, m, dd + 1), (m, b, dd + 1)]
    return True, leaves, maxd


def inertia_le(Jf_acb, Uplus):
    """True iff U+^* J U+ is certified positive definite (=> J has at most d - dim U+ eigenvalues <= 0)."""
    d = len(Jf_acb); m = Uplus.shape[1]
    U = [[to_acb(Uplus[a, k]) for k in range(m)] for a in range(d)]
    R = [[sum((U[a][k].conjugate()*sum((Jf_acb[a][b]*U[b][l] for b in range(d)), acb(0)) for a in range(d)), acb(0))
          for l in range(m)] for k in range(m)]
    for k in range(m):
        for l in range(k, m):
            if k == l:
                R[k][k] = acb(R[k][k].real)
            else:
                mm_ = (R[k][l] + R[l][k].conjugate())/2
                R[k][l] = mm_; R[l][k] = mm_.conjugate()
    return co.chol_pd(R)
