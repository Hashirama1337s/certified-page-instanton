# BAR-L seat: float side (exploration + construction of the certificate; nothing here is a proof).
# Cell form in chi (x = cos chi, chi in (0, pi); chi = 0 is the bolt x = +1, chi = pi the bolt x = -1):
#   Q(Y) = int_0^pi [ p(chi) |Y'|^2 + w(chi) Y* A(x) Y ] dchi ,   ||Y||^2 = int_0^pi w |Y|^2 dchi,
#   p = ptil(x) sin(chi), w = wtil(x) sin(chi).
# Page: dvol = F a1 b^2 dx = K b^2 dx, |nabla_0 h|^2 = |dY/dx|^2 / F^2, F^2 = K/(U(1-x^2))  =>  ptil = U b^2, wtil = K b^2.
# A(x) = sum_i T_i^* T_i + P (v8_tail cellop.A_float, copied unedited).
import numpy as np
from numpy.polynomial import legendre as npl
import cellop as co


class PageCell:
    name = 'PAGE'

    def __init__(self, j, q):
        self.j, self.q = j, q
        self.idx = co.cell_index(j, q)
        self.d = len(self.idx)
        self.K = co.RF_KU(0.0)/co.RF_KU(0.0)  # placeholder, replaced below
        nu = co.NUF
        self.K = (3 + 3*nu**2)/(3 + nu**2)
        self.e0 = self._exps(1.0)      # chi = 0  <-> x = +1
        self.ep = self._exps(-1.0)     # chi = pi <-> x = -1

    def _exps(self, xe):
        pt = co.Pt(xv=xe*(1 - 1e-13))
        _, W1, _ = co.cell_parts(pt, self.j, self.q)
        e = np.array([abs(w) for w in W1])
        assert np.abs(e - np.round(e)).max() < 1e-6, e
        return np.round(e).astype(int)

    def A(self, chi):
        pt = co.Pt(xv=np.cos(chi))
        M = co.A_float(pt, self.j, self.q)
        return (M + M.conj().T)/2

    def ptil(self, chi):
        x = np.cos(chi)
        return co.RF_KU(x)/self.K*co.RF_B2(x)

    def wtil(self, chi):
        return self.K*co.RF_B2(np.cos(chi))


def basis_vals(cell, N, chi):
    """phi[a,k](chi) = sin(chi/2)^e0_a cos(chi/2)^ep_a P_k(t), t = 2chi/pi - 1; returns phi, dphi (d, N, nq)."""
    t = 2*chi/np.pi - 1
    s = np.sin(chi/2); c = np.cos(chi/2)
    P = np.array([npl.legval(t, np.eye(N)[k]) for k in range(N)])
    dP = np.array([npl.legval(t, npl.legder(np.eye(N)[k])) for k in range(N)])*2/np.pi
    phi = np.zeros((cell.d, N, chi.size)); dphi = np.zeros_like(phi)
    for a in range(cell.d):
        e0, ep = cell.e0[a], cell.ep[a]
        g = s**e0*c**ep
        dg = 0.5*(e0*s**(e0 - 1)*c**(ep + 1) if e0 else 0) - 0.5*(ep*c**(ep - 1)*s**(e0 + 1) if ep else 0)
        phi[a] = g*P; dphi[a] = dg*P + g*dP
    return phi, dphi


def galerkin(cell, N=24, nq=None, mu_shift=0.0):
    nq = nq or 3*N + 40
    tq, wq = npl.leggauss(nq)
    chi = (tq + 1)*np.pi/2; wq = wq*np.pi/2
    phi, dphi = basis_vals(cell, N, chi)
    d = cell.d
    Aq = np.array([cell.A(c) for c in chi])                        # nq, d, d
    pq = np.array([cell.ptil(c) for c in chi])*np.sin(chi)
    wwq = np.array([cell.wtil(c) for c in chi])*np.sin(chi)
    n = d*N
    Km = np.zeros((n, n), complex); Mm = np.zeros((n, n))
    for a in range(d):
        for b in range(d):
            blk = np.einsum('q,kq,lq->kl', wq*wwq, phi[a], phi[b])*Aq[:, a, b][None, None, :].squeeze() if False else \
                np.einsum('q,kq,lq->kl', wq*wwq*Aq[:, a, b], phi[a], phi[b])
            if a == b:
                blk = blk + np.einsum('q,kq,lq->kl', wq*pq, dphi[a], dphi[b])
                Mm[a*N:(a + 1)*N, a*N:(a + 1)*N] = np.einsum('q,kq,lq->kl', wq*wwq, phi[a], phi[a])
            Km[a*N:(a + 1)*N, b*N:(b + 1)*N] = blk
    Km = (Km + Km.conj().T)/2
    import scipy.linalg as sl
    ev, V = sl.eigh(Km, Mm)
    return ev, V, dict(N=N, nq=nq)
