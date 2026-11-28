# Referee B5a: independent rebuild of the pointwise cell matrix A_cell(x) = sum_i T_i^* T_i - 2Rm on trace-free tensors.
# Independent of geom.py / sym.py / spec.py: connection by SOLVING Cartan's first structure equation (no Koszul formula),
# curvature by Cartan's second structure equation with a central finite difference in mpmath (no symbolic derivative),
# real Cartesian trace-free basis (no helicity basis), standard J_z-diagonal rep with xi_1 -> 2i J_x (not J_1-diagonal),
# cells found by diagonalising my own q-operator  q = -(i/2) Lie_{xi_1}.  Then compare spectra with seat/cellop.A_float.
import sys
import numpy as np
import mpmath as mp

mp.mp.dps = 50
SEAT = '<LAB>/vectors/v8_tail/seat'


def page_nu():
    f = lambda v: v**4 + 4*v**3 - 6*v**2 + 12*v - 3
    return mp.findroot(f, mp.mpf('0.28'))


def metric(name, nu):
    if name == 'PAGE':
        K = (3 + 3*nu**2)/(3 + nu**2)
        def fun(x):
            U = 1 - 2*nu**2*(1 - x**2)/((3 + nu**2)*(1 - nu**2*x**2))
            F = mp.sqrt(K/(U*(1 - x**2))); a1 = mp.sqrt(K*U*(1 - x**2)); b = mp.sqrt(K*(1/nu - nu*x**2))
            return F, [a1, b, b]
        return fun
    if name == 'S4':
        def fun(x):
            return mp.sqrt(3/(1 - x**2)), [mp.sqrt(3*(1 - x**2))]*3
        return fun


def dtheta(F, a, da):
    """D[a][c][d] = d theta^a (e_c, e_d).  theta^0 = F dx, theta^i = a_i w_i, d w_i = 2 w_j ^ w_k (ijk cyclic)."""
    D = [[[mp.mpf(0)]*4 for _ in range(4)] for _ in range(4)]
    for i in range(3):
        c = da[i]/(F*a[i])
        D[i+1][0][i+1] = c; D[i+1][i+1][0] = -c
        j, k = (i+1) % 3, (i+2) % 3
        c2 = 2*a[i]/(a[j]*a[k])
        D[i+1][j+1][k+1] = c2; D[i+1][k+1][j+1] = -c2
    return D


PAIRS = [(a, b) for a in range(4) for b in range(a+1, 4)]


def omega_from(D):
    """solve d theta^a = - omega^a_b ^ theta^b for omega_{abc} = omega^a_b(e_c), antisymmetric in (a,b)."""
    nunk = 6*4
    rows = []; rhs = []
    def w(a, b, c):           # coefficient vector of omega_{abc} in the unknowns
        v = [0]*nunk
        if a == b:
            return v
        s = 1
        if a > b:
            a, b, s = b, a, -1
        v[PAIRS.index((a, b))*4 + c] = s
        return v
    for a in range(4):
        for c in range(4):
            for d in range(c+1, 4):
                # D^a_{cd} = -(omega_{a d c} - omega_{a c d})
                v1 = w(a, d, c); v2 = w(a, c, d)
                rows.append([-(p - q) for p, q in zip(v1, v2)]); rhs.append(D[a][c][d])
    M = mp.matrix(rows); r = mp.matrix(rhs)
    sol = mp.lu_solve(M, r)
    om = [[[mp.mpf(0)]*4 for _ in range(4)] for _ in range(4)]
    for n, (a, b) in enumerate(PAIRS):
        for c in range(4):
            om[a][b][c] = sol[n*4 + c]; om[b][a][c] = -sol[n*4 + c]
    return om


def frame(fun, x):
    F, a = fun(x)
    h = mp.mpf('1e-15')
    da = [(fun(x + h)[1][i] - fun(x - h)[1][i])/(2*h) for i in range(3)]
    return F, a, dtheta(F, a, da)


def curvature(fun, x):
    F, a, D = frame(fun, x)
    om = omega_from(D)
    h = mp.mpf('1e-14')
    omp = omega_from(frame(fun, x + h)[2]); omm = omega_from(frame(fun, x - h)[2])
    dom = [[[(omp[p][q][c] - omm[p][q][c])/(2*h) for c in range(4)] for q in range(4)] for p in range(4)]
    # Omega^a_b(e_p, e_q) = d omega^a_b (e_p,e_q) + omega^a_c(e_p) omega^c_b(e_q) - omega^a_c(e_q) omega^c_b(e_p)
    R = np.zeros((4, 4, 4, 4))   # R[a][b][p][q] = Omega^a_b(e_p, e_q) = <R(e_p,e_q) e_b, e_a>
    for A in range(4):
        for B in range(4):
            for p in range(4):
                for q in range(4):
                    v = mp.mpf(0)
                    # d(f theta^c) = f'/F theta^0 ^ theta^c + f d theta^c
                    for c in range(4):
                        v += dom[A][B][c]/F*((1 if p == 0 else 0)*(1 if q == c else 0) - (1 if q == 0 else 0)*(1 if p == c else 0))
                        v += om[A][B][c]*D[c][p][q]
                    for c in range(4):
                        v += om[A][c][p]*om[c][B][q] - om[A][c][q]*om[c][B][p]
                    R[A, B, p, q] = float(v)
    omn = np.array([[[float(om[A][B][c]) for c in range(4)] for B in range(4)] for A in range(4)])
    return float(F), [float(t) for t in a], omn, R


def ricci(R):          # Ric_{bq} = sum_a <R(e_a, e_b) e_q, e_a> = sum_a R[a][q][a][b]
    return np.einsum('aqab->bq', R)


def tf_cart():
    B = []
    for i in range(4):
        for k in range(i+1, 4):
            M = np.zeros((4, 4)); M[i, k] = M[k, i] = 1/np.sqrt(2); B.append(M)
    for v in ([1, -1, 0, 0], [1, 1, -2, 0], [1, 1, 1, -3]):
        v = np.array(v, float); v /= np.linalg.norm(v); B.append(np.diag(v))
    return B


def rep(j):
    n = int(round(2*j + 1)); m = j - np.arange(n)
    Jp = np.zeros((n, n), complex)
    for i in range(1, n):
        Jp[i-1, i] = np.sqrt(j*(j+1) - m[i]*(m[i]+1))
    Jm = Jp.conj().T
    Jx = (Jp + Jm)/2; Jy = (Jp - Jm)/(2j); Jz = np.diag(m).astype(complex)
    pi = [2j*Jx, 2j*Jy, 2j*Jz]
    assert np.abs(pi[0] @ pi[1] - pi[1] @ pi[0] + 2*pi[2]).max() < 1e-12
    return pi


def A_full(j, x, geo):
    F, a, om, R = geo
    pi = rep(j); n = pi[0].shape[0]
    B = tf_cart()
    dim = 9*n
    # basis vector (t, k): h_BC = B_t[B,C] |k>
    def vec(t, k):
        v = np.zeros(dim, complex); v[t*n + k] = 1; return v
    Ts = []
    for i in range(3):
        W = om[:, :, i+1]                  # W[D][B] = omega^D_B(E_i)
        T = np.zeros((16*n, dim), complex)
        for t in range(9):
            G = -(W.T @ B[t] + B[t] @ W)    # (Gam_i h)_BC = -sum_D (omega^D_B h_DC + omega^D_C h_BD)
            for k in range(n):
                e = np.zeros(n); e[k] = 1
                out = np.kron(B[t].ravel(), pi[i] @ e)/a[i] + np.kron(G.ravel(), e)
                T[:, t*n + k] = out
        Ts.append(T)
    A = sum(T.conj().T @ T for T in Ts)
    Ric = ricci(R)
    P = np.zeros((9, 9))
    for s in range(9):
        h = B[s]
        Rm = np.einsum('cebd,de->bc', R, h)       # Rm(h)_BC = sum_DE <R(E_B,E_D)E_E,E_C> h_DE = R[C][E][B][D]
        Ph = -2*Rm + Ric @ h + h @ Ric - 2*h
        for t in range(9):
            P[t, s] = np.sum(B[t]*Ph)
    A = A + np.kron(P, np.eye(n))
    # q operator: [xi_1, E_2] = -2 E_3, [xi_1, E_3] = 2 E_2 ; N[D][B] with [xi1, E_B] = sum_D N_DB E_D
    N = np.zeros((4, 4)); N[3, 2] = -2; N[2, 3] = 2
    L = np.zeros((dim, dim), complex)
    for t in range(9):
        G = -(N.T @ B[t] + B[t] @ N)
        for s in range(9):
            c = np.sum(B[s]*G)
            L[s*n:(s+1)*n, t*n:(t+1)*n] += c*np.eye(n)
        L[t*n:(t+1)*n, t*n:(t+1)*n] += pi[0]
    Q = -0.5j*L
    return A, Q, Ric


def restrict(A, Q, q):
    w, V = np.linalg.eigh((Q + Q.conj().T)/2)
    S = V[:, np.abs(w - q) < 1e-8]
    if S.shape[1] == 0:
        return None
    Ac = S.conj().T @ A @ S
    return np.linalg.eigvalsh((Ac + Ac.conj().T)/2)


if __name__ == '__main__':
    sys.path.insert(0, SEAT)
    nu = page_nu()
    print('nu (quartic root) =', mp.nstr(nu, 25))
    fun = metric('PAGE', nu)
    # positive controls: Einstein, S4 round form; null: nu*1.01 breaks Einstein
    g = curvature(fun, mp.mpf('0.37'))
    print('control Ric - g (PAGE, x=0.37): %.2e' % np.abs(ricci(g[3]) - np.eye(4)).max())
    gn = curvature(metric('PAGE', nu*mp.mpf('1.01')), mp.mpf('0.37'))
    print('null Ric - g (PAGE nu*1.01): %.2e' % np.abs(ricci(gn[3]) - np.eye(4)).max())
    gs = curvature(metric('S4', nu), mp.mpf('0.3'))
    I = np.eye(4)
    ref = (np.einsum('bq,ap->abpq', I, I) - np.einsum('bp,aq->abpq', I, I))/3   # <R(e_p,e_q)e_b,e_a> = (d_qb d_pa - d_pb d_qa)/3
    print('control S4 round form: %.2e' % np.abs(gs[3] - ref).max())
    print('omega(E_0) max (radial connection; should vanish): %.2e' % np.abs(g[2][:, :, 0]).max())
    import cellop as co
    worst = 0.0; worst_herm = 0.0
    cells = [(1.5, 0.5), (1.5, -0.5), (2, 0), (2, 2), (4, 6), (4, -6), (4, 0), (0.5, 0.5), (1, 0), (0, 0), (3.5, 5.5), (4.5, 1.5)]
    for xv in ('-0.9993', '-0.71', '-0.05', '0.33', '0.88', '0.99991'):
        geo = curvature(fun, mp.mpf(xv))
        for (j, q) in cells:
            A, Q, Ric = A_full(j, float(xv), geo)
            assert np.abs(A @ Q - Q @ A).max() < 1e-8 * max(1, np.abs(A).max())
            e_me = restrict(A, Q, q); e_me2 = restrict(A, Q, -q)
            Am = co.A_float(co.Pt(xv=float(xv)), j, q)
            worst_herm = max(worst_herm, np.abs(Am - Am.conj().T).max())
            e_seat = np.linalg.eigvalsh((Am + Am.conj().T)/2)
            d1 = np.abs(e_me - e_seat).max()/max(1, np.abs(e_seat).max()) if len(e_me) == len(e_seat) else np.inf
            d2 = np.abs(e_me2 - e_seat).max()/max(1, np.abs(e_seat).max()) if len(e_me2) == len(e_seat) else np.inf
            worst = max(worst, min(d1, d2))
            if xv in ('-0.05', '0.99991'):
                print('x=%s cell (%.1f,%+.1f) dim %d  lam_min mine %.10f  seat %.10f  (q-sign match: %s)'
                      % (xv, j, q, len(e_seat), e_me.min() if d1 <= d2 else e_me2.min(), e_seat.min(), 'same' if d1 <= d2 else 'flipped'))
    print('MAX rel spectral diff (independent vs seat) over cells x points: %.2e ; seat A non-Hermiticity %.2e' % (worst, worst_herm))
    print('DONE')
