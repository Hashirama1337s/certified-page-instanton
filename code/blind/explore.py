"""Float exploration (NOT a certificate): C0 Lagrange FEM in chi on the radial forms of a cell.
Endpoint values restricted to ker(lim chi*C) at each end (finite-energy condition for constant endpoint values)."""
import numpy as np, sympy as sp, sys, pickle
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh, null_space
from radial import load, radial, lead
from metrics import t, n

NUV = 0.28170155790877400592


class NumCell:
    def __init__(self, tag, metric, nu=NUV):
        cell = load(tag)
        self.d = cell['Mmat'].shape[0]
        self.names = cell['names']
        self.halves = []
        self.ends = []
        for half in (0, 1):
            R = radial(cell, metric, half)
            fn = {}
            for key in ('P', 'B', 'C', 'M'):
                Mx = R[key].subs(n, nu) if metric == 'Page' else R[key]
                fn[key] = sp.lambdify(t, Mx, 'numpy')
            self.halves.append(fn)
            # leading 1/chi part of C at this end: chi ~ 2t near the end
            d = self.d
            Cm1 = np.zeros((d, d), complex)
            for i in range(d):
                for k in range(d):
                    L = lead(R['C'][i, k])
                    if L is not None and L[0] < 0:
                        assert L[0] == -1, ('C more singular than 1/chi', L)
                        cval = complex(sp.N(L[1].subs(n, nu)))
                        Cm1[i, k] = cval * 2.0     # C ~ c t^-1 = 2c/chi
            self.ends.append(null_space(Cm1) if np.abs(Cm1).max() > 0 else np.eye(d))
        self.R = cell

    def mats(self, chi):
        out = {k: np.zeros((len(chi), self.d, self.d), complex) for k in ('P', 'B', 'C', 'M')}
        for i, x in enumerate(chi):
            if x <= np.pi / 2:
                tv = np.tan(x / 2); fn = self.halves[0]
            else:
                tv = 1 / np.tan(x / 2); fn = self.halves[1]
            for k in out:
                out[k][i] = np.array(fn[k](tv), dtype=complex)
        return out


def gll(p):
    from numpy.polynomial import legendre as L
    c = np.zeros(p + 1); c[p] = 1
    return np.concatenate([[-1.0], np.sort(np.real(L.legroots(L.legder(c)))), [1.0]])


def lagr(nodes, x):
    m = len(nodes); V = np.zeros((len(x), m)); Dv = np.zeros((len(x), m))
    for j in range(m):
        o = [k for k in range(m) if k != j]
        den = np.prod([nodes[j] - nodes[k] for k in o])
        for i, xi in enumerate(x):
            V[i, j] = np.prod([xi - nodes[k] for k in o]) / den
            Dv[i, j] = sum(np.prod([xi - nodes[k] for k in o if k != l]) for l in o) / den
    return V, Dv


def fem(nc, N=24, p=6, graded=True, nev=8):
    d = nc.d
    if graded:
        s = np.linspace(0, 1, N + 1)
        edges = np.pi * (s - np.sin(2 * np.pi * s) / (2 * np.pi))   # clustered at both ends
    else:
        edges = np.linspace(0, np.pi, N + 1)
    xg, wg = leggauss(p + 6)
    V, Dv = lagr(gll(p), xg)
    ndof = N * p + 1
    K = np.zeros((ndof * d, ndof * d), complex); Mm = np.zeros_like(K)
    for e in range(N):
        a, b = edges[e], edges[e + 1]; J = (b - a) / 2
        chi = a + J * (xg + 1); wq = J * wg
        m = nc.mats(chi)
        idx = np.arange(e * p, e * p + p + 1)
        for qn in range(len(xg)):
            phi = V[qn]; dphi = Dv[qn] / J
            P, B, C, M = m['P'][qn], m['B'][qn], m['C'][qn], m['M'][qn]
            # element blocks: sum over basis functions
            for A in range(d):
                for Bc in range(d):
                    rows = idx * d + A; cols = idx * d + Bc
                    blk = (np.outer(dphi, dphi) * P[A, Bc] + np.outer(dphi, phi) * B[A, Bc]
                           + np.outer(phi, dphi) * np.conj(B[Bc, A]) + np.outer(phi, phi) * C[A, Bc])
                    K[np.ix_(rows, cols)] += wq[qn] * blk
                    Mm[np.ix_(rows, cols)] += wq[qn] * np.outer(phi, phi) * M[A, Bc]
    # endpoint restriction
    T = np.eye(ndof * d, dtype=complex)
    keep = []
    cols = []
    for node in range(ndof):
        if node == 0 or node == ndof - 1:
            Z = nc.ends[0] if node == 0 else nc.ends[1]
            for k in range(Z.shape[1]):
                col = np.zeros(ndof * d, complex); col[node * d:(node + 1) * d] = Z[:, k]; cols.append(col)
        else:
            for A in range(d):
                col = np.zeros(ndof * d, complex); col[node * d + A] = 1; cols.append(col)
    T = np.array(cols).T
    Kr = T.conj().T @ K @ T; Mr = T.conj().T @ Mm @ T
    Kr = (Kr + Kr.conj().T) / 2; Mr = (Mr + Mr.conj().T) / 2
    ev = eigh(Kr, Mr, eigvals_only=True)
    return ev[:nev]


if __name__ == '__main__':
    tag, metric = sys.argv[1], sys.argv[2]
    nc = NumCell(tag, metric)
    print(tag, metric, nc.names)
    print('endpoint kernels dims', [z.shape[1] for z in nc.ends])
    for (N, p) in ((16, 5), (24, 7)):
        print(N, p, np.array2string(fem(nc, N, p), precision=10))
