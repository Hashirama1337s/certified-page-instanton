# Build the exact ODE system of a (j, q=0) cell: h = sum_s u_s(x) B_s, B_s a rational basis of the q = 0 subspace
# (L_{xi_1} h = 0) of Sym2 (x) V_j.  Returns L h, div h and tr h as expressions linear in the jets U[s][k] = u_s^(k).
import itertools, pickle, sys, time
pass  # (path line of the lab original removed in this copy)
import sympy as sp
from core import Geo, Field, make_dx, L_op, divergence, trace, spin_rep, x, nu, reduce_nu

SYM = [(A, B) for A in range(4) for B in range(A, 4)]


def lie_xi1_matrix(Ms, n, C):
    """Matrix of L_{xi_1} on constant coefficient arrays (10 sym comps x n), coordinates (AB, k)."""
    Dm = 10*n
    M = sp.zeros(Dm, Dm)
    def col(a, k):
        return SYM.index(a)*n + k
    for (A, B) in SYM:
        for k in range(n):
            # basis element: h_AB = h_BA = e_k
            h = {}
            e = sp.zeros(n, 1); e[k] = 1
            h[(A, B)] = e; h[(B, A)] = e
            out = {}
            for (P, Q) in SYM:
                v = Ms[0]*h.get((P, Q), sp.zeros(n, 1))
                for D in range(4):
                    if C[1][P][D] != 0:
                        v -= C[1][P][D]*h.get((D, Q), sp.zeros(n, 1))
                    if C[1][Q][D] != 0:
                        v -= C[1][Q][D]*h.get((P, D), sp.zeros(n, 1))
                for kk in range(n):
                    M[col((P, Q), kk), col((A, B), k)] = v[kk]
    return M


def build(name, j, q0=True, verbose=True):
    t0 = time.time()
    geo = Geo(name)
    basis, Ms = spin_rep(j)
    n = len(basis)
    if q0:
        Lm = lie_xi1_matrix(Ms, n, geo.C)
        ns = Lm.nullspace()
    else:
        ns = [sp.eye(10*n)[:, i] for i in range(10*n)]
    Bmat = sp.Matrix.hstack(*ns)
    Dq = Bmat.shape[1]
    U = [sp.symbols(f'u{s}_0:4') for s in range(Dq)]
    dx = make_dx(U)
    comps = {}
    for (A, B) in SYM:
        v = sp.zeros(n, 1)
        for s in range(Dq):
            for k in range(n):
                v[k] += U[s][0]*Bmat[SYM.index((A, B))*n + k, s]
        comps[(A, B)] = v; comps[(B, A)] = v
    h = Field(geo, Ms, 2, comps)
    Lh, d1 = L_op(h, dx)
    dv = divergence(h, d1)
    tr = trace(h)
    # project L h onto the B basis (exact): flatten sym comps
    flat = sp.Matrix([Lh.get((A, B))[k] for (A, B) in SYM for k in range(n)])
    P = (Bmat.T*Bmat).inv()*Bmat.T
    coef = P*flat
    resid = flat - Bmat*coef
    out = dict(name=name, j=j, n=n, Dq=Dq, Bmat=Bmat, U=U, basis=basis, Ms=Ms,
               L=[sp.expand(c) for c in coef], resid=resid, div=dv, tr=tr[0:n, 0] if n else tr)
    if verbose:
        print(f'{name} j={j}: n={n} Dq={Dq} built in {time.time() - t0:.1f}s')
    return out


def collect_ops(expr, U):
    """expr linear in jets -> dict (s, k) -> coefficient (cancelled)."""
    e = sp.expand(expr)
    d = {}
    for s, us in enumerate(U):
        for k, u in enumerate(us):
            c = e.coeff(u)
            if c != 0:
                d[(s, k)] = sp.cancel(c)
    return d


if __name__ == '__main__':
    name, j = sys.argv[1], int(sys.argv[2])
    cell = build(name, j)
    ops = dict(L=[collect_ops(c, cell['U']) for c in cell['L']],
               div=[[collect_ops(c, cell['U']) for c in vec] for vec in cell['div']],
               tr=[collect_ops(c, cell['U']) for c in cell['tr']],
               resid=[collect_ops(c, cell['U']) for c in cell['resid']])
    nz = sum(1 for r in ops['resid'] for v in r.values() if reduce_nu(v) != 0)
    print('projection residual nonzero coefficients:', nz)
    with open(f'<LAB>/vectors/v15_partners/seatP/ops_{name}_{j}.pkl', 'wb') as f:
        pickle.dump(dict(ops=ops, Bmat=cell['Bmat'], n=cell['n'], Dq=cell['Dq'], basis=cell['basis'], Ms=cell['Ms']), f)
    print('saved')
