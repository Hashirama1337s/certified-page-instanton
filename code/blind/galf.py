"""Float Galerkin exploration (NOT a certificate): trial functions F = p_A(chi) T_k(cos chi) e_A, k < N.
Computes A1 = <u_i,u_j>, A0 = <u_i, A u_j> = int u_i^* L u_j, A2 = <A u_i, A u_j>, and the form version of A0 as a
check of D(A)-membership (boundary terms must vanish), then Ritz values and (Temple-type) residuals."""
import numpy as np, pickle, sys
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from evalr import HalfData


def cheb_all(c, N):
    T = np.zeros((N,) + np.shape(c), complex); dT = np.zeros_like(T); ddT = np.zeros_like(T)
    T[0] = 1
    if N > 1:
        T[1] = c; dT[1] = 1
    for k in range(1, N - 1):
        T[k + 1] = 2 * c * T[k] - T[k - 1]
        dT[k + 1] = 2 * T[k] + 2 * c * dT[k] - dT[k - 1]
        ddT[k + 1] = 4 * dT[k] + 2 * c * ddT[k] - ddT[k - 1]
    return T, dT, ddT


class FloatCell:
    def __init__(self, prepfile):
        with open(prepfile, 'rb') as fh:
            self.D = pickle.load(fh)
        self.d = self.D['d']
        self.H = [HalfData(H, self.d, 'f') for H in self.D['halves']]

    def assemble(self, N, nq=120, sJ=1.0, check_form=False, comps=None):
        d = self.d
        comps = list(range(d)) if comps is None else comps
        idx = [(A, k) for A in comps for k in range(N)]
        nb = len(idx)
        A0 = np.zeros((nb, nb), complex); A1 = np.zeros_like(A0); A2 = np.zeros_like(A0); A0f = np.zeros_like(A0)
        xg, wg = leggauss(nq)
        s_nodes = sJ * (xg + 1) / 2; w_nodes = sJ * wg / 2
        for h, H in enumerate(self.H):
            for s, ws in zip(s_nodes, w_nodes):
                vol = H.vol(s); jac = H.jac(s); c = H.cosx(s).real
                Mh = np.array([[H.Mh[i][k](s) for k in range(d)] for i in range(d)])
                T, dT, ddT = cheb_all(c, N)
                F = np.zeros((d, nb), complex); G = np.zeros((d, nb), complex)
                for b, (A, k) in enumerate(idx):
                    F[A, b] = H.p[A](s) * T[k]
                    for r in range(d):
                        G[r, b] = H.g[A][0][r](s) * T[k] + H.g[A][1][r](s) * dT[k] + H.g[A][2][r](s) * ddT[k]
                wt = ws * jac * vol
                A1 += wt * F.conj().T @ Mh @ F
                A0 += wt * F.conj().T @ G
                A2 += wt * G.conj().T @ np.linalg.solve(Mh, G)
                if check_form:
                    eps = 1e-6
                    def Fat(sv):
                        cc = H.cosx(sv).real
                        Tt = cheb_all(cc, N)[0]
                        Fm = np.zeros((d, nb), complex)
                        for b, (A, k) in enumerate(idx):
                            Fm[A, b] = H.p[A](sv) * Tt[k]
                        return Fm
                    dFds = (Fat(s + eps) - Fat(s - eps)) / (2 * eps)
                    sign = 1 if h == 0 else -1
                    dF = dFds / jac * sign        # dchi/ds = +-jac
                    U = np.vstack([F, dF])
                    Kv = np.array([[H.Kv[i][k](s) for k in range(2 * d)] for i in range(2 * d)])
                    A0f += ws * jac * U.conj().T @ Kv @ U
        return A0, A1, A2, A0f, idx


def ritz(A0, A1, nev=6):
    A0h = (A0 + A0.conj().T) / 2; A1h = (A1 + A1.conj().T) / 2
    ev, X = eigh(A0h, A1h)
    return ev, X


if __name__ == '__main__':
    fc = FloatCell(sys.argv[1])
    print(fc.D['names'], 'classes n0', fc.D['n0'], 'npi', fc.D['npi'])
    for N in (8, 14, 20):
        A0, A1, A2, A0f, idx = fc.assemble(N, check_form=(N == 8))
        if N == 8:
            print('  form-vs-L check: max|A0 - A0form| / max|A0| = %.2e' % (np.abs(A0 - A0f).max() / np.abs(A0).max()),
                  ' Hermitian defect %.2e' % (np.abs(A0 - A0.conj().T).max() / np.abs(A0).max()))
        ev, X = ritz(A0, A1)
        res = []
        for i in range(6):
            x = X[:, i]
            lam = ev[i]
            r2 = (x.conj() @ A2 @ x - 2 * lam * (x.conj() @ A0 @ x).real + lam**2 * (x.conj() @ A1 @ x)).real
            res.append(np.sqrt(max(r2, 0)))
        print('N=%d Ritz:' % N, np.array2string(ev[:6], precision=10), ' residual:', np.array2string(np.array(res), precision=2))
