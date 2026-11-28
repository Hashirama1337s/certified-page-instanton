"""A-priori spectral parameter by a Legendre-Riccati (Jacobi / Morse-index) certificate, rigorous (python-flint arb).

Claim certified: lambda_{r+1}(cell) >= mu, where r = total negative inertia of the jump matrices of S.
Derivation (NOTES-BL.md): for Hermitian S(chi), piecewise C^1 with jumps J_k = S(x_k-) - S(x_k+),
   Q(F) - mu N(F) = int U^* W U dchi + sum_k F(x_k)^* J_k F(x_k) + [boundary terms at the bolts, = 0 here],
   U = (F, F'),  W = [[C - mu M - S', B^H - S], [B - S, P]]   (vol-folded radial matrices of the cell form).
If W >= 0 pointwise, Q - mu N >= -(form of rank r) => by min-max lambda_{r+1} >= mu.
Bolt boundary terms vanish: on the core of smooth tensors F_A(bolt) = 0 unless n_A = 0, and S_AB = O(s^2) when both
n_A = n_B = 0, S_AB = O(s) when exactly one is 0 (structural zeros of the end-panel polynomial).

Construction (float, not part of the proof): end panel [0, s0]: S = diag(+-theta*sqrt(c_A p_A) for n_A != 0,
sigma_A s^2 for n_A = 0); then the Riccati ODE  S' = C - mu' M - (B^H - S) P^{-1} (B - S)  (mu' > mu) integrated outward
to the junction chi = pi/2 (s = 1), restarting with a rank-one jump whenever S blows up.
Verification (rigorous): on every panel, Wh = E D W D E (D = diag(s^(e/2)) bolt scaling, E constant equilibration)
satisfies lambda_min(Wh(mid)) - (h/2) * sup_panel ||Wh'||_F > 0, lambda_min certified by an arb LDL^T of Wh(mid) - sigma I.
"""
import numpy as np, pickle, sys, time, json
from scipy.integrate import solve_ivp
from flint import arb, acb, acb_mat, ctx
from evalr import HalfData

ctx.prec = 128


# ---------------------------------------------------------------- float side
class FHalf:
    def __init__(self, H, d, half, jf=2):
        self.h = HalfData(H, d, 'f', galerkin=False)
        self.d = d; self.half = half; self.jf = jf
        self.sgn = 1.0 if half == 0 else -1.0      # dchi/ds = sgn * jf/(1+s^2)

    def mats(self, s):
        d = self.d
        K = np.array([[self.h.Kv[i][k](s) for k in range(2 * d)] for i in range(2 * d)], complex)
        M = np.array([[self.h.M[i][k](s) for k in range(d)] for i in range(d)], complex)
        return K[:d, :d], K[:d, d:], K[d:, :d], K[d:, d:], M

    def rhs(self, s, S, mu):
        C, BH, B, P, M = self.mats(s)
        Sp = C - mu * M - (BH - S) @ np.linalg.solve(P, B - S)       # dS/dchi
        return Sp * self.sgn * self.jf / (1 + s * s)                 # dS/ds


def pack(S):
    return np.concatenate([S.real.ravel(), S.imag.ravel()])


def unpack(y, d):
    return y[:d * d].reshape(d, d) + 1j * y[d * d:].reshape(d, d)


def leading(rd):
    """leading coefficient and power of a RatData at s = 0 (float)."""
    if rd['zero']:
        return 0.0, None
    from evalr import _poly_n_float
    a = _poly_n_float(rd['num_re'][0]) + 1j * _poly_n_float(rd['num_im'][0])
    b = _poly_n_float(rd['den'][0])
    return a / b, int(rd['shift'])


def end_panel(D, half, mu, theta=0.6, margin=0.3):
    """structured end-panel S(s) = S0 + S2 s^2 (diagonal).  Returns (S0, S2) float and component classes."""
    d = D['d']; H = D['halves'][half]
    n0 = D['n0'] if half == 0 else D['npi']
    S0 = np.zeros((d, d), complex); S2 = np.zeros((d, d), complex)
    sgn = 1.0 if half == 0 else -1.0
    for A in range(d):
        cC, pC = leading(H['Kv'][A][A]); cP, pP = leading(H['Kv'][d + A][d + A]); cM, pM = leading(H['M'][A][A])
        assert pP == 1, ('P shift', A, pP)
        if n0[A] != 0:
            assert pC == -1, ('C shift', A, pC)
            # chi ~ 2 s: P ~ cP s, C ~ cC / s;  S' = C - S^2/P = 0  =>  S = +-sqrt(cC cP)
            S0[A, A] = sgn * theta * np.sqrt((cC * cP).real)
        else:
            assert (pC is None or pC >= 1) and pM == 1
    # n = 0 block: (C - mu M - S')/s at s = 0 with S = S2 s^2, S' = sgn (1+s^2) (2/jf) S2 s:  C1 - mu M1 - sgn (2/jf) S2
    z = [A for A in range(d) if n0[A] == 0]
    jf = D.get('jacfac', 2)
    for A in z:
        for B in z:
            cC, pC = leading(H['Kv'][A][B]); cM, pM = leading(H['M'][A][B])
            c1 = cC if pC == 1 else 0.0
            m1 = cM if pM == 1 else 0.0
            assert pC is None or pC >= 1
            val = c1 - mu * m1
            if A == B:
                val = val.real - margin * abs(cM)
            S2[A, B] = sgn * jf / 2 * val
    S2 = (S2 + S2.conj().T) / 2
    return S0, S2


def integrate_half(fh, S_start, s0, mu, Smax=300.0, verbose=True):
    """integrate dS/ds from s0 to 1; restart (rank-one jump) when an eigenvalue of sgn*S < -Smax.
    Returns list of segments (s_a, s_b, dense sol) and jumps [(s, Sold, Snew)]."""
    d = fh.d
    segs = []; jumps = []
    s = s0; S = S_start.copy()
    while s < 1.0 - 1e-15:
        def f(x, y):
            return pack(fh.rhs(x, unpack(y, d), mu))
        def ev(x, y):
            Sx = unpack(y, d); Sx = (Sx + Sx.conj().T) / 2
            return np.linalg.eigvalsh(fh.sgn * Sx).min() + Smax
        ev.terminal = True; ev.direction = -1
        sol = solve_ivp(f, (s, 1.0), pack(S), method='DOP853', rtol=1e-12, atol=1e-12, dense_output=True, events=ev)
        segs.append((s, sol.t[-1], sol.sol))
        if sol.status == 1:     # blow-up event: restart with rank-one jump along the offending eigenvector
            sx = sol.t[-1]
            Sx = unpack(sol.y[:, -1], d); Sx = (Sx + Sx.conj().T) / 2
            w, V = np.linalg.eigh(fh.sgn * Sx)
            v = V[:, 0]
            Snew = Sx + fh.sgn * (Smax - 2.0 * w[0]) * np.outer(v, v.conj())   # eigenvalue -Smax -> +Smax along v (mirror: mimics passage through the pole)
            jumps.append((sx, Sx, Snew))
            if verbose: print('     restart at s=%.6f (chi=%.6f)' % (sx, 2 * np.arctan(sx) if fh.half == 0 else np.pi - 2 * np.arctan(sx)), flush=True)
            s = sx; S = Snew
        else:
            s = 1.0; S = unpack(sol.y[:, -1], d)
    return segs, jumps, (S + S.conj().T) / 2


def construct(D, mu, mup, s0=0.05, theta=0.6, margin=0.3, verbose=True):
    d = D['d']
    out = []
    for half in (0, 1):
        fh = FHalf(D['halves'][half], d, half)
        S0, S2 = end_panel(D, half, mu, theta, margin)
        Sst = S0 + S2 * s0**2
        segs, jumps, Send = integrate_half(fh, Sst, s0, mup, verbose=verbose)
        out.append(dict(S0=S0, S2=S2, segs=segs, jumps=jumps, Send=Send))
        if verbose:
            print('  half %d: %d restarts' % (half, len(jumps)), flush=True)
    J = out[0]['Send'] - out[1]['Send']           # S(chi_J-) - S(chi_J+)
    wJ = np.linalg.eigvalsh((J + J.conj().T) / 2)
    r = len(out[0]['jumps']) + len(out[1]['jumps']) + int((wJ < 0).sum())
    if verbose:
        print('  junction jump eigenvalues', np.array2string(wJ, precision=4), ' => predicted index r =', r, flush=True)
    return out, r


if __name__ == '__main__':
    pf = sys.argv[1]; mu = float(sys.argv[2]); mup = float(sys.argv[3])
    D = pickle.load(open(pf, 'rb'))
    construct(D, mu, mup)


# ---------------------------------------------------------------- rigorous side
def ex(x):
    """float -> exact dyadic acb."""
    x = complex(x)
    return acb(arb(float(x.real)), arb(float(x.imag)))


def herm_exact(Sf):
    """float Hermitian matrix -> exact Hermitian list-of-lists of acb (dyadic)."""
    d = Sf.shape[0]
    S = [[None] * d for _ in range(d)]
    for i in range(d):
        S[i][i] = acb(arb(float(Sf[i, i].real)))
        for k in range(i + 1, d):
            S[i][k] = ex(Sf[i, k]); S[k][i] = S[i][k].conjugate()
    return S


def chol_pd(Mx, n):
    """certify Hermitian acb matrix (list of lists) positive definite via arb Cholesky; returns bool."""
    L = [[acb(0)] * n for _ in range(n)]
    for k in range(n):
        piv = Mx[k][k].real
        for j in range(k):
            piv = piv - (L[k][j] * L[k][j].conjugate()).real
        if not (piv > 0):
            return False
        r = piv.sqrt()
        L[k][k] = acb(r)
        for i in range(k + 1, n):
            v = Mx[i][k]
            for j in range(k):
                v = v - L[i][j] * L[k][j].conjugate()
            L[i][k] = v / r
    return True


def cheb_coeffs(vals):
    """Chebyshev coefficients (local x in [-1,1], Lobatto nodes x_j = cos(pi j/m)) of interpolant through vals[j] (acb)."""
    m = len(vals) - 1
    pi = arb.pi()
    cs = []
    for k in range(m + 1):
        acc = acb(0)
        for j in range(m + 1):
            w = arb(1) if 0 < j < m else arb(1) / 2
            acc += vals[j] * w * (pi * k * j / m).cos()
        acc = acc * 2 / m
        if k == 0 or k == m:
            acc = acc / 2
        cs.append(acc)
    return cs


def cheb_eval(cs, x):
    """value, d/dx, d2/dx2 of sum c_k T_k(x) (x acb)."""
    N = len(cs)
    T = [acb(1)] + [acb(0)] * (N - 1); dT = [acb(0)] * N; ddT = [acb(0)] * N
    if N > 1:
        T[1] = x; dT[1] = acb(1)
    for k in range(1, N - 1):
        T[k + 1] = 2 * x * T[k] - T[k - 1]
        dT[k + 1] = 2 * T[k] + 2 * x * dT[k] - dT[k - 1]
        ddT[k + 1] = 4 * dT[k] + 2 * x * ddT[k] - ddT[k - 1]
    v = sum((c * t for c, t in zip(cs, T)), acb(0))
    dv = sum((c * t for c, t in zip(cs, dT)), acb(0))
    ddv = sum((c * t for c, t in zip(cs, ddT)), acb(0))
    return v, dv, ddv


class Verifier:
    def __init__(self, D, half, mu):
        self.D = D; self.d = D['d']; self.half = half
        self.H = HalfData(D['halves'][half], self.d, 'a', galerkin=False)
        self.mu = arb(mu)
        n0 = D['n0'] if half == 0 else D['npi']
        self.e = [(1 if n0[A] != 0 else -1) for A in range(self.d)] + [-1] * self.d
        self.sgn = 1 if half == 0 else -1
        self.jf = D.get('jacfac', 2)

    def base(self, s, deriv=False):
        """scaled base matrix D (Kv - mu diag(M,0)) D (or its s-derivative) at acb s."""
        d = self.d; e = self.e
        out = [[acb(0)] * (2 * d) for _ in range(2 * d)]
        for i in range(2 * d):
            for k in range(2 * d):
                sh = (e[i] + e[k]) // 2
                rf = self.H.Kv[i][k]
                v = (rf.deriv(s, sh) if deriv else rf(s, sh)) if not rf.zero else acb(0)
                if i < d and k < d and not self.H.M[i][k].zero:
                    mm = self.H.M[i][k]
                    v = v - self.mu * (mm.deriv(s, sh) if deriv else mm(s, sh))
                out[i][k] = v
        return out

    def spart(self, S, Ss, Sss, s, deriv=False, endpanel=None):
        """scaled S-part  D [[S', S], [S, 0]] D  (S' = dS/dchi = sgn (1+s^2)/2 dS/ds) or its s-derivative.
        endpanel: (S0, S2) diagonal exact lists -> exact structural evaluation including s = 0."""
        d = self.d; e = self.e; sg = self.sgn
        out = [[acb(0)] * (2 * d) for _ in range(2 * d)]
        if endpanel is not None:
            S0, S2 = endpanel          # S0: diagonal list (n != 0 comps); S2: d x d list, nonzero only on the n = 0 block
            for A in range(d):
                if e[A] == 1:       # n != 0: S_AA = S0[A] constant, no S2 entries in row A
                    assert all(S2[A][B] == 0 and S2[B][A] == 0 for B in range(d))
                    out[A][d + A] = acb(0) if deriv else S0[A]
                    out[d + A][A] = out[A][d + A]
                else:               # n = 0: S0 = 0; S_AB = S2_AB s^2 on the n = 0 block
                    assert S0[A] == 0
                    for B in range(d):
                        if S2[A][B] == 0:
                            continue
                        # (A,B): s^-1 S'_AB = sg (1+s^2) (2/jf) S2_AB ; (A,B'): s^-1 S_AB = S2_AB s ; (B',A) = conj
                        if deriv:
                            out[A][B] = sg * 2 * s * S2[A][B] * 2 / self.jf
                            out[A][d + B] = S2[A][B]
                        else:
                            out[A][B] = sg * (1 + s * s) * S2[A][B] * 2 / self.jf
                            out[A][d + B] = S2[A][B] * s
                        out[d + B][A] = out[A][d + B].conjugate()
            return out
        # interior: s ball away from 0
        for A in range(d):
            for B in range(d):
                Sp = sg * (1 + s * s) / self.jf * Ss[A][B]
                if deriv:
                    Spp = sg * (2 * s / self.jf * Ss[A][B] + (1 + s * s) / self.jf * Sss[A][B])
                    k1 = (e[A] + e[B]) // 2
                    # d/ds [s^k1 S'] = k1 s^(k1-1) S' + s^k1 S''
                    out[A][B] = k1 * s ** (k1 - 1) * Sp + s ** k1 * Spp if k1 != 0 else Spp
                    k2 = (e[A] - 1) // 2
                    v = (k2 * s ** (k2 - 1) * S[A][B] + s ** k2 * Ss[A][B]) if k2 != 0 else Ss[A][B]
                else:
                    k1 = (e[A] + e[B]) // 2
                    out[A][B] = s ** k1 * Sp if k1 >= 0 else Sp / s ** (-k1)
                    k2 = (e[A] - 1) // 2
                    v = s ** k2 * S[A][B] if k2 >= 0 else S[A][B] / s ** (-k2)
                out[A][d + B] = v
            for B in range(d):
                pass
        for A in range(d):
            for B in range(d):
                out[d + B][A] = out[A][d + B].conjugate() if not deriv else out[A][d + B].conjugate()
        return out

    def W(self, s, Sdat, deriv=False, endpanel=None):
        b = self.base(s, deriv)
        if endpanel is not None:
            sp_ = self.spart(None, None, None, s, deriv, endpanel)
        else:
            S, Ss, Sss = Sdat
            sp_ = self.spart(S, Ss, Sss, s, deriv)
        n = 2 * self.d
        return [[b[i][k] - sp_[i][k] for k in range(n)] for i in range(n)]
