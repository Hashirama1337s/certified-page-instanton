# Seat A spectral engine: Legendre/Jacobi-Galerkin in x = cos chi, orthonormal invariant frame, every (j, q) cell.
# Tensor h = sum_{B,C} h_BC(x, g) e^B e^C with h_BC(x, g) = sum_k c_BC,k(x) D^j_{mk}(g) (m fixed: multiplicity 2j+1).
# Left-invariant field xi_i acts on the coefficient vector c (k index) by rho_i = 2i J_i  ([rho_i, rho_j] = -2 eps rho_k,
# the same bracket as [xi_i, xi_j], so the representation is that of the right-regular action on D^j_{m.}).
# Quadratic form (weak form, no boundary terms; trial functions are in H^1):
#   Q_kappa(h) = int [ sum_A |nabla_A h|^2 + <h, P h> + kappa |delta h|^2 ] dvol ,  P h = -2 Rm(h) + Ric h + h Ric - 2 h
#   nabla_A h = delta_A0 h'/F + T_A h,  (T_A h)_BC = [A>0] rho_A h_BC / a_A - G_ABD h_DC - G_ACD h_BD
#   (delta h)_C = - sum_A (nabla_A h)_AC ,  Rm(h)_BC = sum_DE <R(E_B,E_D)E_E,E_C> h_DE.
import numpy as np
import scipy.linalg as sl
from scipy.special import eval_jacobi, gammaln
from geom import Geometry, EPS


def Jmats(j):
    n = int(round(2*j + 1)); m = j - np.arange(n)
    Jp = np.zeros((n, n), complex)
    for i in range(1, n):
        Jp[i - 1, i] = np.sqrt(j*(j + 1) - m[i]*(m[i] + 1))
    Jm = Jp.conj().T
    return [(Jp + Jm)/2, (Jp - Jm)/(2j), np.diag(m).astype(complex)]


def rhos(j):
    J = Jmats(j)
    r = [2j*Ji for Ji in J]
    assert np.abs(r[0] @ r[1] - r[1] @ r[0] + 2*r[2]).max() < 1e-12
    return r


def tf_basis():
    out = []
    for A in range(4):
        for B in range(A, 4):
            M = np.zeros((4, 4))
            if A == B:
                M[A, A] = 1
            else:
                M[A, B] = M[B, A] = 1/np.sqrt(2)
            out.append(M)
    I2 = np.eye(4)/2
    out = [M - np.sum(M*I2)*I2 for M in out]
    Q = np.array([M.ravel() for M in out]).T          # 16 x 10, rank 9
    U, s, _ = np.linalg.svd(Q, full_matrices=False)
    B = U[:, s > 1e-10].T
    assert B.shape[0] == 9
    return [b.reshape(4, 4) for b in B]


class Space:
    """Vectors of V = Sym2 (as 4x4) (x) C^n, stored as arrays (..., 4, 4, n); or scalars (..., n)."""

    def __init__(self, j, tensor=True):
        self.j = j; self.n = int(round(2*j + 1)); self.tensor = tensor
        self.rho = rhos(j)
        if tensor:
            B = tf_basis()
            vecs = []
            for M in B:
                for k in range(self.n):
                    v = np.zeros((4, 4, self.n), complex); v[:, :, k] = M; vecs.append(v.ravel())
            self.Vtf = np.array(vecs).T           # D x 9n, orthonormal
            self.D = 16*self.n
        else:
            self.Vtf = np.eye(self.n, dtype=complex)
            self.D = self.n

    def Lround(self, i):
        """Matrix of the Lie derivative along xi_i with the frame rotated as for equal coefficients a_k = a_l (k,l != i)."""
        D = self.D
        M = np.zeros((D, D), complex)
        rho = self.rho[i - 1]
        if not self.tensor:
            return rho.copy()
        R = np.zeros((4, 4))
        for b in (1, 2, 3):
            for d in (1, 2, 3):
                R[b, d] = -2*EPS[i - 1, b - 1, d - 1]
        for c in range(D):
            e = np.zeros(D, complex); e[c] = 1; h = e.reshape(4, 4, self.n)
            out = np.einsum('kl,bcl->bck', rho, h) - np.einsum('bd,dck->bck', R, h) - np.einsum('cd,bdk->bck', R, h)
            M[:, c] = out.ravel()
        return M

    def Sn(self, i, s_e):
        D = self.D
        if not self.tensor:
            return np.zeros((D, D), complex)
        G = np.zeros((4, 4)); G[0, i] = s_e; G[i, 0] = -s_e
        M = np.zeros((D, D), complex)
        for c in range(D):
            e = np.zeros(D, complex); e[c] = 1; h = e.reshape(4, 4, self.n)
            out = -1j*(np.einsum('bd,dck->bck', G, h) + np.einsum('cd,bdk->bck', G, h))
            M[:, c] = out.ravel()
        return M


def restrict(Mfull, S):
    Ms = S.conj().T @ Mfull @ S
    inv = np.abs(Mfull @ S - S @ Ms).max()
    return Ms, inv


def cells(space, u1=True):
    """List of (q, S) with S (D x d) orthonormal basis of the q-eigenspace of Q = -i L_{d/dpsi} = -(i/2) L_{xi_1}."""
    if not u1:
        return [(None, space.Vtf)]
    Q = -0.5j*space.Lround(1)
    Qs, inv = restrict(Q, space.Vtf)
    assert inv < 1e-12
    w, U = np.linalg.eigh((Qs + Qs.conj().T)/2)
    out = []
    labels = np.round(2*w)/2
    assert np.abs(w - labels).max() < 1e-10
    for q in sorted(set(labels)):
        idx = np.where(labels == q)[0]
        out.append((float(q), space.Vtf @ U[:, idx]))
    return out


class End:
    def __init__(self, geom, xe):
        self.xe = xe
        xs = np.array([xe*(1 - 1e-12)])
        a = np.array([float(np.ravel(v)[0]) for v in geom._a(xs)])
        zero = [i + 1 for i in range(3) if abs(a[i]) < 1e-4]
        assert len(zero) in (1, 3), (geom.name, xe, a)
        self.kind = 'nut' if len(zero) == 3 else 'bolt'
        self.s_e = 1 if xe < 0 else -1          # e0 = F dx; outward radial d rho = s_e e0 at this end
        if self.kind == 'bolt':
            i = zero[0]; self.i = i
            ks = []
            for eps in (1e-8, 1e-10):
                xx = np.array([xe*(1 - eps)])
                da = abs(float(np.ravel(geom._da(xx)[i - 1])[0])); F = float(np.ravel(geom._F(xx))[0])
                ks.append(da/(2*F))
            assert abs(ks[0] - ks[1]) < 1e-6*ks[1], ks
            self.kappa = ks[1]
            # non-collapsing coefficients must agree at a bolt (round bolt), else the rule below is not derived
            others = [a[k] for k in range(3) if k + 1 != i]
            assert abs(others[0] - others[1]) < 1e-6, others

    def decompose(self, space, S):
        """Return (W, exps): W (D x d) end-adapted orthonormal basis of span(S), exps = vanishing order in rho."""
        j = space.j
        if self.kind == 'nut':
            e = 2*abs(j - 1) if space.tensor else 2*j
            return S.copy(), np.full(S.shape[1], float(e))
        Qa = (-1j/(2*self.kappa))*space.Lround(self.i)
        Sn = space.Sn(self.i, self.s_e)
        Qs, i1 = restrict(Qa, S); Ss, i2 = restrict(Sn, S)
        assert i1 < 1e-9 and i2 < 1e-9, (i1, i2)
        H = Qs + 0.1234567*Ss
        w, U = np.linalg.eigh((H + H.conj().T)/2)
        qa = np.real(np.einsum('is,ij,js->s', U.conj(), Qs, U))
        sg = np.real(np.einsum('is,ij,js->s', U.conj(), Ss, U))
        assert np.abs(qa - np.round(qa)).max() < 1e-8, qa     # integrality = the period of psi is the regular one
        assert np.abs(sg - np.round(sg)).max() < 1e-8, sg
        exps = np.abs(np.round(qa) - np.round(sg))
        return S @ U, exps


def radial(side, N, e, t):
    """Orthonormal (in dt) weighted Jacobi functions on an element; returns phi[n], dphi/dt[n] at points t."""
    phi = np.zeros((N, t.size)); dphi = np.zeros((N, t.size))
    for n in range(N):
        if side == 'L':     # end at t = -1 : (1+t)^{e/2} P_n^{(0,e)}(t)
            a_, b_ = 0.0, e; wgt = (1 + t)**(e/2); dw = (e/2)*(1 + t)**(e/2 - 1) if e > 0 else 0*t
        else:               # end at t = +1 : (1-t)^{e/2} P_n^{(e,0)}(t)
            a_, b_ = e, 0.0; wgt = (1 - t)**(e/2); dw = -(e/2)*(1 - t)**(e/2 - 1) if e > 0 else 0*t
        hn = np.exp((a_ + b_ + 1)*np.log(2) - np.log(2*n + a_ + b_ + 1) + gammaln(n + a_ + 1) + gammaln(n + b_ + 1)
                    - gammaln(n + a_ + b_ + 1) - gammaln(n + 1))
        P = eval_jacobi(n, a_, b_, t)
        dP = 0.5*(n + a_ + b_ + 1)*eval_jacobi(n - 1, a_ + 1, b_ + 1, t) if n > 0 else 0*t
        phi[n] = wgt*P/np.sqrt(hn); dphi[n] = (dw*P + wgt*dP)/np.sqrt(hn)
    return phi, dphi


def element(geom, space, W, exps, side, N, nq):
    """Element matrices (M, K0 = rough + potential, Dv = |delta h|^2 form) and interface values."""
    t, wt = np.polynomial.legendre.leggauss(nq)
    xq = (t - 1)/2 if side == 'L' else (t + 1)/2      # dx = dt/2
    g = geom.at(xq)
    F, a, G, R, Ric = g['F'], g['a'], g['G'], g['R'], g['Ric']
    Wq = wt*g['dvol']/2
    d = W.shape[1]; n = space.n
    if space.tensor:
        Wv = W.T.reshape(d, 4, 4, n)
        Tv = []
        for A in range(4):
            T = -np.einsum('bdq,sdck->qsbck', G[A], Wv) - np.einsum('cdq,sbdk->qsbck', G[A], Wv)
            if A > 0:
                T = T + np.einsum('q,kl,sbcl->qsbck', 1/a[A - 1], space.rho[A - 1], Wv)
            Tv.append(T.reshape(nq, d, -1))
        Pv = (-2*np.einsum('bdecq,sdek->qsbck', R, Wv) + np.einsum('bdq,sdck->qsbck', Ric, Wv)
              + np.einsum('sbdk,dcq->qsbck', Wv, Ric) - 2*Wv[None]).reshape(nq, d, -1)
        r0 = Wv[:, 0].reshape(d, -1)
        D1 = sum(Tv[A].reshape(nq, d, 4, 4, n)[:, :, A] for A in range(4)).reshape(nq, d, -1)
    else:
        Wv = W.T
        Tv = [np.zeros((nq, d, n), complex)] + [np.einsum('q,kl,sl->qsk', 1/a[A - 1], space.rho[A - 1], Wv) for A in (1, 2, 3)]
        Pv = np.zeros((nq, d, n), complex)
    Wf = W.T                                           # d x D
    m00 = Wf.conj() @ Wf.T
    m01 = np.einsum('sz,qtz->qst', Wf.conj(), Tv[0])
    m11 = sum(np.einsum('qsz,qtz->qst', T.conj(), T) for T in Tv)
    mP = np.einsum('sz,qtz->qst', Wf.conj(), Pv)
    phi = np.zeros((nq, N, d)); dphi = np.zeros((nq, N, d)); v0 = np.zeros((N, d))
    tb = np.array([1.0]) if side == 'L' else np.array([-1.0])
    for s in range(d):
        p, dp = radial(side, N, exps[s], t)
        phi[:, :, s] = p.T; dphi[:, :, s] = 2*dp.T       # d/dx = 2 d/dt
        pb, _ = radial(side, N, exps[s], tb)
        v0[:, s] = pb[:, 0]
    dF = dphi/F[:, None, None]

    def form(A0, A1, A2, const0=False):
        # sum_q Wq [ dF_ns dF_mt A0_st + dF_ns phi_mt A1_st + phi_ns dF_mt conj(A1_ts) + phi_ns phi_mt A2_st ]
        if const0:
            K = np.einsum('q,qns,qmt,st->nsmt', Wq, dF, dF, A0, optimize=True)
        else:
            K = np.einsum('q,qns,qmt,qst->nsmt', Wq, dF, dF, A0, optimize=True)
        X = np.einsum('q,qns,qmt,qst->nsmt', Wq, dF, phi, A1, optimize=True)
        K = K + X + X.transpose(2, 3, 0, 1).conj()
        K = K + np.einsum('q,qns,qmt,qst->nsmt', Wq, phi, phi, A2, optimize=True)
        return K.reshape(N*d, N*d)
    M = np.einsum('q,qns,qmt,st->nsmt', Wq, phi, phi, m00, optimize=True).reshape(N*d, N*d)
    K0 = form(m00, m01, m11 + mP, const0=True)
    if space.tensor:
        d00 = r0.conj() @ r0.T
        d01 = np.einsum('sz,qtz->qst', r0.conj(), D1)
        d11 = np.einsum('qsz,qtz->qst', D1.conj(), D1)
        Dv = form(d00, d01, d11, const0=True)
    else:
        Dv = np.zeros_like(K0)
    return M, K0, Dv, v0


def solve(geom, space, S, N=16, nq=None, kappas=(0.0, 1.0, 10.0), single=False):
    """Eigenvalues of the cell (span S) for each kappa (two elements glued by continuity at x = 0)."""
    d = S.shape[1]
    ends = [End(geom, -1.0), End(geom, 1.0)]
    WL, eL = ends[0].decompose(space, S)
    WR, eR = ends[1].decompose(space, S)
    emax = max(eL.max(), eR.max())
    nq = nq or int(2*N + emax + 40)
    ML, KL, DL, vL = element(geom, space, WL, eL, 'L', N, nq)
    MR, KR, DR, vR = element(geom, space, WR, eR, 'R', N, nq)
    # continuity of all components at x = 0, in sector coordinates
    cL = S.conj().T @ WL; cR = S.conj().T @ WR      # d x d
    C = np.hstack([np.einsum('ns,as->ans', vL, cL).reshape(d, -1), -np.einsum('ns,as->ans', vR, cR).reshape(d, -1)])
    Z = sl.null_space(C)
    def red(A, B):
        X = sl.block_diag(A, B)
        Y = Z.conj().T @ X @ Z
        return (Y + Y.conj().T)/2
    M = red(ML, MR); K0 = red(KL, KR); Dv = red(DL, DR)
    out = {}
    for kap in kappas:
        out[kap] = sl.eigh(K0 + kap*Dv, M, eigvals_only=True)
    info = dict(d=d, N=N, nq=nq, expL=eL.tolist(), expR=eR.tolist(), kinds=(ends[0].kind, ends[1].kind),
                condM=float(np.linalg.cond(M)))
    return out, info


def tt_from(ev, tol=1e-8, top=10.0):
    """kappa-independent eigenvalues: present (with multiplicity) in all three spectra to tol."""
    e0, e1, e2 = ev[0.0], ev[1.0], ev[10.0]
    tt = []
    used1 = np.zeros(e1.size, bool); used2 = np.zeros(e2.size, bool)
    for mu in e0[e0 < top]:
        i1 = np.where((np.abs(e1 - mu) < tol) & ~used1)[0]
        i2 = np.where((np.abs(e2 - mu) < tol) & ~used2)[0]
        if i1.size and i2.size:
            used1[i1[0]] = True; used2[i2[0]] = True
            tt.append(float(mu))
    return tt
