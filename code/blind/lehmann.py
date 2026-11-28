"""Rigorous Rayleigh-Ritz (upper) and Lehmann-Maehly (lower) eigenvalue bounds for one cell (python-flint arb/acb).

Trial functions u_b = p_A(chi) T_k(cos chi) e_A (smooth tensors on the manifold => in the operator domain D(A); the
code also checks analyticity of every integrand at the bolts, prep2.py).  Matrices
   A1_ij = <u_i, u_j> = int u_i^* M u_j dchi,   A0_ij = <u_i, A u_j> = int u_i^* (L u_j) dchi,
   A2_ij = <A u_i, A u_j> = int (L u_i)^* M^{-1} (L u_j) dchi,
are enclosed by Gauss-Legendre quadrature on panels in s (both halves) with the rigorous error bound
   |I - Q_n| <= (64/15) * Mmax * rho^(-2(n-1)) / (rho^2 - 1) * (b - a)/2   for the n-point rule
   (Trefethen, SIAM Review 50 (2008), Thm 4.5 eq. (4.14), stated there for the (n+1)-point rule with rho^(-2n);
   RELEASE FIX 2026-11-28: the lab version used rho^(-2n) for the n-point rule, a factor rho^2 = 9 too small)
where Mmax bounds |integrand| on the Bernstein ellipse E_rho of the panel; Mmax and analyticity (no poles, Mh invertible)
are certified by evaluating every building block on complex balls covering the filled ellipse.

Lehmann-Maehly (derived in NOTES-BL.md): if rho_s <= lambda_{m+1} (a-priori bound, from riccati.py) and rho_s is not
an eigenvalue, let kappa_1 <= ... be the eigenvalues of (a0 - rho a1) x = kappa (a2 - 2 rho a0 + rho^2 a1) x on the trial
span (denominator positive definite).  For every kappa_i < 0:  lambda_{m+1-i} >= rho + 1/kappa_i.
"""
import numpy as np, pickle, sys, json, time
from flint import arb, acb, acb_mat, arb_mat, ctx
from evalr import HalfData, RF
from galf import FloatCell, ritz
from numpy.polynomial.legendre import leggauss

ctx.prec = 200


def cheb_acb(c, N):
    T = [acb(1)] + [acb(0)] * (N - 1); dT = [acb(0)] * N; ddT = [acb(0)] * N
    if N > 1:
        T[1] = c; dT[1] = acb(1)
    for k in range(1, N - 1):
        T[k + 1] = 2 * c * T[k] - T[k - 1]
        dT[k + 1] = 2 * T[k] + 2 * c * dT[k] - dT[k - 1]
        ddT[k + 1] = 4 * dT[k] + 2 * c * ddT[k] - ddT[k - 1]
    return T, dT, ddT


class ArbCell:
    def __init__(self, prepfile):
        with open(prepfile, 'rb') as fh:
            self.D = pickle.load(fh)
        self.d = self.D['d']
        self.H = [HalfData(H, self.d, 'a') for H in self.D['halves']]

    def FG(self, H, s, idx, N):
        """F (d x nb), G (d x nb) acb_mats, vol, jac, Mh at point/ball s."""
        d = self.d
        vol = H.vol(s); jac = 2 / (1 + s * s); c = H.cosx(s)
        Mh = acb_mat([[H.Mh[i][k](s) for k in range(d)] for i in range(d)])
        T, dT, ddT = cheb_acb(c, N)
        pv = [H.p[A](s) for A in range(d)]
        gv = [[[H.g[A][m][r](s) for r in range(d)] for m in range(3)] for A in range(d)]
        nb = len(idx)
        F = acb_mat(d, nb); G = acb_mat(d, nb)
        for b, (A, k) in enumerate(idx):
            F[A, b] = pv[A] * T[k]
            for r in range(d):
                G[r, b] = gv[A][0][r] * T[k] + gv[A][1][r] * dT[k] + gv[A][2][r] * ddT[k]
        return F, G, vol, jac, Mh


def herm(Mx):
    n = Mx.nrows()
    out = acb_mat(n, n)
    for i in range(n):
        for k in range(n):
            out[i, k] = (Mx[i, k] + Mx[k, i].conjugate()) / 2
    return out


def ctrans(Mx):
    return Mx.transpose().conjugate()


_GL = {}


def GLNODES(nq):
    key = (nq, ctx.prec)
    if key not in _GL:
        _GL[key] = [arb.legendre_p_root(nq, k, weight=True) for k in range(nq)]
    return _GL[key]


def ellipse_cover(a, b, rho, nr=6, nth=24):
    """complex balls covering the filled Bernstein ellipse of [a,b] with parameter rho (map z = mid + half*(w+1/w)/2)."""
    mid = (a + b) / 2; half = (b - a) / 2
    A = (rho + 1 / rho) / 2; B = (rho - 1 / rho) / 2
    balls = []
    # grid of the bounding box [-A, A] x [-B, B] in local units, cells of size h; keep cells meeting the ellipse
    nx, ny = 4 * nth // 2, 2 * nth // 2
    hx = 2 * A / nx; hy = 2 * B / ny
    for i in range(nx):
        for k in range(ny):
            x0 = -A + (i + 0.5) * hx; y0 = -B + (k + 0.5) * hy
            # nearest point of the cell to the origin
            xn = max(abs(x0) - hx / 2, 0); yn = max(abs(y0) - hy / 2, 0)
            if (xn / A) ** 2 + (yn / B) ** 2 > 1:
                continue
            rad = 0.5 * np.hypot(hx, hy) * 1.0001
            cz = acb(arb(mid + half * x0, half * rad), arb(half * y0, half * rad))
            balls.append(cz)
    return balls


def assemble(cell, N, panels=(0, 0.25, 0.5, 0.75, 1.0), nq=40, rhoE=3.0, verbose=True):
    d = cell.d
    idx = [(A, k) for A in range(d) for k in range(N)]
    nb = len(idx)
    A0 = acb_mat(nb, nb); A1 = acb_mat(nb, nb); A2 = acb_mat(nb, nb)
    E0 = np.zeros((nb, nb)); E1 = np.zeros((nb, nb)); E2 = np.zeros((nb, nb))
    xg, wg = leggauss(nq)
    t0 = time.time()
    for h, H in enumerate(cell.H):
        for pa, pb in zip(panels[:-1], panels[1:]):
            half = (pb - pa) / 2; mid = (pa + pb) / 2
            for x, wq in GLNODES(nq):
                s = acb(arb(mid) + arb(half) * x)      # rigorous GL nodes/weights (arb balls, flint legendre_p_root)
                w = arb(half) * wq
                F, G, vol, jac, Mh = cell.FG(H, s, idx, N)
                wt = w * jac * vol
                FH = ctrans(F)
                A1 += (FH * (Mh * F)) * wt
                A0 += (FH * G) * wt
                A2 += (ctrans(G) * Mh.solve(G)) * wt
            # error bound on this panel: sup over filled ellipse
            balls = ellipse_cover(pa, pb, rhoE)
            mF = np.zeros(nb); mG = np.zeros(nb); mM = 0.0; mMi = 0.0; mv = 0.0
            for z in balls:
                F, G, vol, jac, Mh = cell.FG(H, z, idx, N)
                vb = abs(vol * jac)
                ub = float(vb.upper()) if hasattr(vb, 'upper') else float(abs(vb).mid() + abs(vb).rad())
                assert np.isfinite(ub), 'pole/singularity inside ellipse'
                mv = max(mv, ub)
                for b in range(nb):
                    nf = sum(float(abs(F[r, b]).upper()) for r in range(d))
                    ng = sum(float(abs(G[r, b]).upper()) for r in range(d))
                    assert np.isfinite(nf) and np.isfinite(ng)
                    mF[b] = max(mF[b], nf); mG[b] = max(mG[b], ng)
                Mi = Mh.inv()
                mM = max(mM, max(float(abs(Mh[i, k]).upper()) for i in range(d) for k in range(d)) * d)
                mMi = max(mMi, max(float(abs(Mi[i, k]).upper()) for i in range(d) for k in range(d)) * d)
                assert np.isfinite(mMi), 'Mh singular inside ellipse'
            fac = (64 / 15) * rhoE ** (-2 * (nq - 1)) / (rhoE**2 - 1) * half   # nq nodes = (n+1)-point rule with n = nq - 1
            E1 += fac * mv * np.outer(mF, mF) * mM
            E0 += fac * mv * np.outer(mF, mG)
            E2 += fac * mv * np.outer(mG, mG) * mMi
            if verbose:
                print('   half %d panel [%.2f,%.2f] done %.1fs; max quad error bound %.2e' % (
                    h, pa, pb, time.time() - t0, max(E0.max(), E1.max(), E2.max())), flush=True)
    # add error radii, symmetrise (true matrices are Hermitian: the average of enclosures encloses them)
    def addrad(Mx, E):
        out = acb_mat(nb, nb)
        for i in range(nb):
            for k in range(nb):
                e = arb(0, float(E[i, k]) * 1.0000001 + 1e-300)
                out[i, k] = Mx[i, k] + acb(e, e)
        return herm(out)
    return addrad(A0, E0), addrad(A1, E1), addrad(A2, E2), idx


def to_exact(X):
    """float complex matrix -> exact acb_mat (dyadic)."""
    n, m = X.shape
    out = acb_mat(n, m)
    for i in range(n):
        for k in range(m):
            out[i, k] = acb(float(X[i, k].real), float(X[i, k].imag))
    return out


def pencil2(a, b):
    """eigenvalues of the 1x1 or 2x2 Hermitian pencil a x = kappa b x (b PD), as arb balls (ascending)."""
    n = a.nrows()
    if n == 1:
        return [(a[0, 0] / b[0, 0]).real]
    a11, a12, a21, a22 = a[0, 0].real, a[0, 1], a[1, 0], a[1, 1].real
    b11, b12, b21, b22 = b[0, 0].real, b[0, 1], b[1, 0], b[1, 1].real
    detb = (b11 * b22 - (b12 * b21).real)
    assert detb > 0 and b11 > 0, 'denominator matrix not certified positive definite'
    trm = (a11 * b22 + a22 * b11 - (a12 * b21 + a21 * b12).real)
    deta = (a11 * a22 - (a12 * a21).real)
    disc = trm * trm - 4 * detb * deta
    assert disc > 0, 'eigenvalues not certified distinct'
    r = disc.sqrt()
    return [(trm - r) / (2 * detb), (trm + r) / (2 * detb)]


def bounds(A0, A1, A2, X, rho):
    """X: exact trial combinations (nb x n).  Returns Ritz values (upper bounds for lambda_1..n) and Lehmann lower bounds."""
    XH = ctrans(X)
    a0 = herm(XH * A0 * X); a1 = herm(XH * A1 * X); a2 = herm(XH * A2 * X)
    ritzv = pencil2(a0, a1)
    rho = arb(rho)
    num = herm(a0 - a1 * rho)
    den = herm(a2 - a0 * (2 * rho) + a1 * (rho * rho))
    kap = pencil2(num, den)
    n = X.ncols()
    lows = []
    for i, k in enumerate(kap):       # kappa_1 <= kappa_2 ...
        assert k < 0, 'kappa_%d not certified negative: %s' % (i + 1, k)
        lows.append(rho + 1 / k)      # bound for lambda_{m+1-i}; with m = n trial targets: lambda_{n-i}
    lows = lows[::-1]                 # now lows[j] bounds lambda_{j+1} (assuming m = n)
    return ritzv, lows, (a0, a1, a2)


if __name__ == '__main__':
    pf = sys.argv[1]; N = int(sys.argv[2]); nt = int(sys.argv[3]); rho = float(sys.argv[4])
    fc = FloatCell(pf)
    A0f, A1f, A2f, _, idxf = fc.assemble(N)
    ev, Xf = ritz(A0f, A1f)
    print('float Ritz', ev[:nt + 2])
    cell = ArbCell(pf)
    t0 = time.time()
    A0, A1, A2, idx = assemble(cell, N)
    print('assembled %.1fs' % (time.time() - t0))
    X = to_exact(Xf[:, :nt])
    ritzv, lows, _ = bounds(A0, A1, A2, X, rho)
    for i in range(nt):
        print('lambda_%d in [%s, %s]' % (i + 1, lows[i].str(12, radius=False), ritzv[i].str(12, radius=False)))
        print('   (lower ball %s ; upper ball %s)' % (lows[i].str(15), ritzv[i].str(15)))
