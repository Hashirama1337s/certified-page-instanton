# Fast exact pipeline (replaces the slow expand/cancel route of cell.py for Page):
#  1. build L h, div h, tr h for the generic cell field h = sum_s u_s(x) B_s as UNSIMPLIFIED sympy trees (core.py);
#  2. evaluate them at rational points x0 in the number field Q(nu) = Q[nu]/(nu^4+4nu^3-6nu^2+12nu-3) (python-flint),
#     as linear forms in the jets u_s^(k)(x0);
#  3. ansatz u_s = sum_m c_sm x^m / Den, c_sm in Q(nu): exact rational nullspace of the point equations.
# A solution found here is then verified as an identity in x by verify.py (no reliance on point sampling).
import pickle, sys, time, random
pass  # (path line of the lab original removed in this copy)
import sympy as sp
import flint
from core import Geo, Field, make_dx, L_op, divergence, trace, spin_rep, x, nu
from cell import SYM, lie_xi1_matrix

QF = flint.fmpq_poly([-3, 12, -6, 4, 1])


class QN:
    __slots__ = ('p',)

    def __init__(self, p):
        self.p = p % QF if p.degree() >= 4 else p

    def __add__(self, o): return QN(self.p + o.p)
    def __sub__(self, o): return QN(self.p - o.p)
    def __mul__(self, o): return QN(self.p*o.p)
    def __neg__(self): return QN(-self.p)
    def inv(self):
        g, s, t = self.p.xgcd(QF)
        assert g == 1, 'non-invertible'
        return QN(s)
    def iszero(self): return self.p.is_zero()


def qn_const(r):
    r = sp.Rational(r)
    return QN(flint.fmpq_poly([flint.fmpq(int(r.p), int(r.q))]))


NUQ = QN(flint.fmpq_poly([0, 1]))
ZERO = qn_const(0); ONE = qn_const(1)


class Lin:
    """Linear form: const QN + sum jets -> QN."""
    __slots__ = ('c', 'd')

    def __init__(self, c, d=None):
        self.c = c; self.d = d or {}


def ev(e, x0, cache, nuval=NUQ):
    """Evaluate sympy tree at x = x0 (QN) -> Lin."""
    if e in cache:
        return cache[e]
    if e.is_Rational:
        r = Lin(qn_const(e))
    elif e is x:
        r = Lin(x0)
    elif e is nu:
        r = Lin(nuval)
    elif e.is_Symbol:          # jet symbol
        r = Lin(ZERO, {e: ONE})
    elif e.is_Add:
        c = ZERO; d = {}
        for a in e.args:
            v = ev(a, x0, cache, nuval)
            c = c + v.c
            for k, w in v.d.items():
                d[k] = d[k] + w if k in d else w
        r = Lin(c, d)
    elif e.is_Mul:
        c = ONE; lin = None
        for a in e.args:
            v = ev(a, x0, cache, nuval)
            if v.d:
                if lin is not None:
                    raise ValueError('nonlinear in jets')
                lin = v
            else:
                c = c*v.c
        if lin is None:
            r = Lin(c)
        else:
            r = Lin(c*lin.c, {k: c*w for k, w in lin.d.items()})
    elif e.is_Pow:
        b, n = e.args
        v = ev(b, x0, cache, nuval)
        assert not v.d and n.is_Integer, e
        n = int(n); base = v.c
        if n < 0:
            base = base.inv(); n = -n
        out = ONE
        for _ in range(n):
            out = out*base
        r = Lin(out)
    else:
        raise ValueError(f'cannot evaluate {type(e)}: {e}')
    cache[e] = r
    return r


def build_cell(name, j, mult=(0, 1)):
    t0 = time.time()
    geo = Geo(name)
    basis, Ms = spin_rep(j, *mult)
    n = len(basis)
    Lm = lie_xi1_matrix(Ms, n, geo.C)
    Bmat = sp.Matrix.hstack(*Lm.nullspace())
    Dq = Bmat.shape[1]
    U = [sp.symbols(f'u{s}_0:4') for s in range(Dq)]
    dx = make_dx(U)
    comps = {}
    for (A, B) in SYM:
        v = sp.zeros(n, 1)
        for s in range(Dq):
            for k in range(n):
                cf = Bmat[SYM.index((A, B))*n + k, s]
                if cf != 0:
                    v[k] += U[s][0]*cf
        comps[(A, B)] = v; comps[(B, A)] = v
    h = Field(geo, Ms, 2, comps)
    Lh, d1 = L_op(h, dx)
    dv = divergence(h, d1)
    tr = trace(h)
    flat = sp.Matrix([Lh.get((A, B))[k] for (A, B) in SYM for k in range(n)])
    P = (Bmat.T*Bmat).inv()*Bmat.T
    coefL = [sum((P[t, i]*flat[i] for i in range(flat.shape[0]) if P[t, i] != 0), sp.Integer(0)) for t in range(Dq)]
    # residual of the projection (must vanish: L preserves the cell); kept as trees, checked at points
    resid = [flat[i] - sum((Bmat[i, t]*coefL[t] for t in range(Dq) if Bmat[i, t] != 0), sp.Integer(0)) for i in range(flat.shape[0])]
    print(f'{name} j={j}: n={n} Dq={Dq} trees built in {time.time() - t0:.1f}s', flush=True)
    return dict(name=name, j=j, n=n, Dq=Dq, Bmat=Bmat, U=U, basis=basis, Ms=Ms, L=coefL, resid=resid,
                div=[dv[B][k] for B in range(4) for k in range(n)], tr=[tr[k] for k in range(n)], geo=geo)


SQ = sp.Symbol('SQ')   # stands for sqrt(1 - x^2); points are chosen with rational sqrt(1 - x0^2)


def rand_points(npts, seed=7):
    rnd = random.Random(seed)
    pts = set()
    while len(pts) < npts:
        t = sp.Rational(rnd.randint(1, 997), rnd.randint(1, 997))
        x0 = (1 - t**2)/(1 + t**2)
        if abs(x0) < sp.Rational(99, 100):
            pts.add((x0, 2*t/(1 + t**2)))
    return sorted(pts)


def basis_funcs(N, den, sq):
    out = []
    if isinstance(sq, sp.Expr):          # pure family sqrt(R) * x^m/den: store rho_k = (d/dx)^k(sqrt(R) g)/sqrt(R)
        for m in range(N + 1):
            r = [x**m/den]
            for k in range(3):
                r.append(sp.diff(r[-1], x) + r[-1]*sp.diff(sq, x)/(2*sq))
            out.append((SQ*x**m/den, r))
        return out
    for fam in ([sp.Integer(1), SQ] if sq else [sp.Integer(1)]):
        for m in range(N + 1):
            f = (sp.sqrt(1 - x**2) if fam == SQ else 1)*x**m/den
            ds = [sp.diff(f, x, k) for k in range(4)]
            ds = [d.replace(lambda e: e.is_Pow and e.base == 1 - x**2 and not e.exp.is_Integer,
                            lambda e: SQ**int(2*e.exp)) for d in ds]
            out.append((fam*x**m/den, ds))
    return out


def solve(cell, mu, N, den, npts, use_nu, check_resid=True, verbose=True, sq=False):
    t0 = time.time()
    Dq = cell['Dq']; U = cell['U']
    P = 4 if use_nu else 1
    bf = basis_funcs(N, den, sq)
    nb = len(bf)
    ncol = Dq*nb*P
    col = lambda s, m, p: (s*nb + m)*P + p
    phis = [b[1] for b in bf]
    rows = []
    mu = sp.Rational(mu)
    for x0r, s0r in rand_points(npts):
        x0 = qn_const(x0r); cache = {}
        phv = [[ev(phis[m][k], x0, {SQ: Lin(qn_const(s0r))}).c for k in range(4)] for m in range(nb)]
        exprs = [(cell['L'][t], t) for t in range(Dq)] + [(e, None) for e in cell['div'] + cell['tr']]
        if check_resid:
            for e in cell['resid']:
                v = ev(e, x0, cache)
                assert v.c.iszero() and all(w.iszero() for w in v.d.values()), 'projection residual nonzero'
        for e, t in exprs:
            v = ev(e, x0, cache)
            assert v.c.iszero()
            row = {}  # col -> QN
            for jet, w in v.d.items():
                nm = jet.name          # u{s}_{k}
                s, k = int(nm[1:nm.index('_')]), int(nm[nm.index('_') + 1:])
                for m in range(nb):
                    val = w*phv[m][k]
                    row[(s, m)] = row[(s, m)] + val if (s, m) in row else val
            if t is not None:
                for m in range(nb):
                    val = qn_const(-mu)*phv[m][0]
                    row[(t, m)] = row[(t, m)] + val if (t, m) in row else val
            # split into P rational rows: coefficient of nu^i in sum_{s,m,p} c_smp nu^p * row[(s,m)]
            rr = [dict() for _ in range(P)]
            for (s, m), val in row.items():
                for p in range(P):
                    prod = (val*QN(flint.fmpq_poly([0]*p + [1]))) if p else val
                    cs = prod.p.coeffs()
                    for i, cv in enumerate(cs):
                        if cv != 0:
                            if i >= P:
                                raise ValueError('nu appears in a control metric')
                            rr[i][col(s, m, p)] = rr[i].get(col(s, m, p), 0) + cv
            rows.extend(r for r in rr if r)
    M = flint.fmpz_mat(len(rows), ncol)
    for i, r in enumerate(rows):
        dens = [int(v.q) for v in r.values()]
        lc = 1
        for dd in dens:
            lc = lc*dd//sp.igcd(lc, dd)
        for c, v in r.items():
            M[i, c] = int(v*lc)
    X, nullity = M.nullspace()
    sols = [[flint.fmpq(X[i, k]) for i in range(ncol)] for k in range(nullity)]
    if verbose:
        print(f'  mu={mu} N={N} den={den} pts={npts}: rows={len(rows)} unknowns={ncol} nullity={nullity} ({time.time() - t0:.1f}s)', flush=True)
    us = []
    for v in sols:
        u = []
        for s in range(Dq):
            poly = sum(sum(sp.Rational(int(v[col(s, m, p)].p), int(v[col(s, m, p)].q))*nu**p for p in range(P))*bf[m][0]
                       for m in range(nb))
            u.append(poly.subs(SQ, sp.sqrt(sq) if isinstance(sq, sp.Expr) else sp.sqrt(1 - x**2)))
        us.append(u)
    return us


if __name__ == '__main__':
    name, j = sys.argv[1], int(sys.argv[2])
    cell = build_cell(name, j)
    s2 = 1 - x**2
    PU = (3 - nu**2) - nu**2*(1 + nu**2)*x**2     # numerator of Page's U (times 3 + nu^2)
    dens = {'1': sp.Integer(1), 'nx': 1 - nu**2*x**2, 'nx2': (1 - nu**2*x**2)**2, 's2': s2, 's2nx': s2*(1 - nu**2*x**2),
            's2nx2': s2*(1 - nu**2*x**2)**2, 'nx3': (1 - nu**2*x**2)**3, 's2nx3': s2*(1 - nu**2*x**2)**3, 'nx4': (1 - nu**2*x**2)**4, 's2nx2U': s2*(1 - nu**2*x**2)**2*PU, 's2nx2U2': s2*(1 - nu**2*x**2)**2*PU**2, 's2nx3U2': s2*(1 - nu**2*x**2)**3*PU**2, 's22nx2U': s2**2*(1 - nu**2*x**2)**2*PU, 's2nx3U': s2*(1 - nu**2*x**2)**3*PU, 's22nx3U2': s2**2*(1 - nu**2*x**2)**3*PU**2}
    PU = (3 - nu**2) - nu**2*(1 + nu**2)*x**2
    use_nu = name == 'PAGE'
    SQFLAG = len(sys.argv) > 7 and sys.argv[7] == 'sq'
    RS = {'PU': PU, 'nx': 1 - nu**2*x**2, 'PUnx': PU*(1 - nu**2*x**2), 's2PU': s2*PU, 's2nx': s2*(1 - nu**2*x**2), 's2PUnx': s2*PU*(1 - nu**2*x**2), 'p': 1 + nu*x, 'm': 1 - nu*x, 's2p': s2*(1 + nu*x), 'PUp': PU*(1 + nu*x), 's2PUp': s2*PU*(1 + nu*x), 'xp': 1 + x, 'xm': 1 - x}
    if len(sys.argv) > 7 and sys.argv[7].startswith('R='):
        SQFLAG = RS[sys.argv[7][2:]]
    mus = sys.argv[3].split(',')
    for mu in mus:
        for dk in sys.argv[4].split(','):
            for N in [int(v) for v in sys.argv[5].split(',')]:
                npts = int(sys.argv[6]) if len(sys.argv) > 6 else 3*N + 40
                us = solve(cell, mu, N, dens[dk], npts, use_nu, sq=SQFLAG)
                if us:
                    with open(f'<LAB>/vectors/v15_partners/seatP/sol_{name}_{j}_{mu.replace("/", "o")}_{dk}_{N}.pkl', 'wb') as f:
                        pickle.dump(dict(us=us, Bmat=cell['Bmat'], basis=cell['basis'], den=dens[dk], N=N), f)
