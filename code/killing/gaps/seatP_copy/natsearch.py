# EXACT search for mu-eigentensors inside the Q(nu)-span (constant coefficients) of natural candidate tensors.
# Candidates are cubic Killing expressions T(A,B,C) = tracefree((iota_A *dB) . C) etc. (A, B, C Killing fields of U(2)).
# For each candidate: exact cell coordinates u_s(x); then L(sum c_k T_k) = mu sum c_k T_k, div = 0, tr = 0 imposed
# exactly at rational points in Q(nu) (python-flint nullspace).  Any hit is re-verified as an identity by verify.py.
import itertools, pickle, sys, time
pass  # (path line of the lab original removed in this copy)
import sympy as sp
import flint
from core import Geo, x, nu, Y, spin_rep, RAD
from cell import SYM
from cand import (P, killing_flat, xi1_flat, d1form, hodge, symprod, tracefree, interior, symmetrize, compose, sd, add, scale)
import pipe
from pipe import QN, qn_const, ev, Lin

R2 = sum(v**2 for v in Y)


def project_exact(h, basis, Bmat):
    """sym coframe tensor with homogeneous polynomial components -> exact cell coordinates u_s(x)."""
    deg0 = sp.Poly(basis[0], *Y).total_degree()
    cache = {}
    def bas_for(deg):
        if deg not in cache:
            k = (deg - deg0)//2
            bs = [sp.expand(b*R2**k) for b in basis]
            monos = sorted(set(m for f in bs for m in sp.Poly(f, *Y).as_dict()))
            Bm = sp.Matrix([[sp.Poly(f, *Y).as_dict().get(m, 0) for f in bs] for m in monos])
            cache[deg] = (monos, Bm, (Bm.T*Bm).inv()*Bm.T)
        return cache[deg]
    flat = []
    for (A, B) in SYM:
        e = sp.together(h.get((A, B)))
        num, den = sp.fraction(e)
        num = sp.expand(num)
        if num == 0:
            flat.extend([0]*len(basis)); continue
        pnum = sp.Poly(num, *Y)
        degs = set(sum(m) for m in pnum.as_dict())
        assert len(degs) == 1, 'inhomogeneous'
        monos, Bm, pinv = bas_for(degs.pop())
        pd = pnum.as_dict()
        assert set(pd) <= set(monos)
        vec = sp.Matrix([pd.get(m, 0) for m in monos])
        c = pinv*vec
        assert all(sp.expand(v) == 0 for v in (Bm*c - vec)), 'component not in the cell functions'
        flat.extend([ci/den for ci in c])
    flat = sp.Matrix(flat)
    u = (Bmat.T*Bmat).inv()*Bmat.T*flat
    res = flat - Bmat*u
    return list(u), list(res)


def search(name, j, cands, mu, npts=40, verbose=True):
    t0 = time.time()
    cell = pipe.build_cell(name, j)
    basis, Bmat, Dq = cell['basis'], cell['Bmat'], cell['Dq']
    use_nu = name == 'PAGE'
    Pn = 4 if use_nu else 1
    keys = list(cands)
    U = {}
    for k in keys:
        u, res = project_exact(cands[k], basis, Bmat)
        U[k] = (u, res)
    if verbose:
        print(f'  projected {len(keys)} candidates ({time.time() - t0:.1f}s)', flush=True)
    ncol = len(keys)*Pn
    rows = []
    jets = {}
    for k in keys:
        jets[k] = [[sp.diff(us, x, kk) for kk in range(4)] for us in U[k][0]]
    exprs = [(cell['L'][t], t) for t in range(Dq)] + [(e, None) for e in cell['div'] + cell['tr']]
    for x0r, _ in pipe.rand_points(npts, seed=11):
        x0 = qn_const(x0r); cache = {}
        jv = {k: [[ev(jets[k][s][kk], x0, {}).c for kk in range(4)] for s in range(Dq)] for k in keys}
        # q=0 residual of the projection must vanish
        for k in keys:
            for r in U[k][1]:
                if r != 0:
                    assert ev(r, x0, {}).c.iszero(), ('candidate leaves the q=0 cell', k)
        for e, t in exprs:
            v = ev(e, x0, cache)
            row = {}
            for ci, k in enumerate(keys):
                val = pipe.ZERO
                for jet, w in v.d.items():
                    nm = jet.name; s = int(nm[1:nm.index('_')]); kk = int(nm[nm.index('_') + 1:])
                    val = val + w*jv[k][s][kk]
                if t is not None:
                    val = val - qn_const(mu)*jv[k][t][0]
                row[ci] = val
            rr = [dict() for _ in range(Pn)]
            for ci, val in row.items():
                for p in range(Pn):
                    prod = val*QN(flint.fmpq_poly([0]*p + [1])) if p else val
                    for i, cv in enumerate(prod.p.coeffs()):
                        if cv != 0:
                            rr[i][ci*Pn + p] = rr[i].get(ci*Pn + p, 0) + cv
            rows.extend(r for r in rr if r)
    # combinations that are the ZERO tensor (linear relations among candidates) -- quotient them out
    zrows = []
    for x0r, _ in pipe.rand_points(12, seed=5):
        x0 = qn_const(x0r)
        for s in range(Dq):
            vals = [ev(sp.sympify(U[k][0][s]), x0, {}).c for k in keys]
            rr = [dict() for _ in range(Pn)]
            for ci, val in enumerate(vals):
                for p in range(Pn):
                    prod = val*QN(flint.fmpq_poly([0]*p + [1])) if p else val
                    for i, cv in enumerate(prod.p.coeffs()):
                        if cv != 0:
                            rr[i][ci*Pn + p] = rr[i].get(ci*Pn + p, 0) + cv
            zrows.extend(r for r in rr if r)
    def nullsp(rws):
        Mz = flint.fmpz_mat(max(1, len(rws)), ncol)
        for i, r in enumerate(rws):
            lc = 1
            for v in r.values():
                lc = lc*int(v.q)//sp.igcd(lc, int(v.q))
            for cc, v in r.items():
                Mz[i, cc] = int(v*lc)
        return Mz.nullspace()
    _, zero_nullity = nullsp(zrows)
    _, both_nullity = nullsp(rows + zrows)

    def mat(rws, cols):
        idx = {c: i for i, c in enumerate(cols)}
        Mz = flint.fmpz_mat(max(1, len(rws)), len(cols))
        for i, r in enumerate(rws):
            lc = 1
            for v in r.values():
                lc = lc*int(v.q)//sp.igcd(lc, int(v.q))
            for cc, v in r.items():
                if cc in idx:
                    Mz[i, idx[cc]] = int(v*lc)
        return Mz
    # greedy independent subset of candidates (as tensors)
    kept = []
    rank = 0
    for ci in range(len(keys)):
        cols = [kc*Pn + p for kc in kept + [ci] for p in range(Pn)]
        rk = mat(zrows, cols).rank()
        if rk > rank:
            kept.append(ci); rank = rk
    cols = [kc*Pn + p for kc in kept for p in range(Pn)]
    X, nullity = mat(rows, cols).nullspace()
    sols = []
    for kk in range(nullity):
        vec = [flint.fmpq(X[i, kk]) for i in range(len(cols))]
        coeffs = {keys[kc]: sum(sp.Rational(int(vec[ii*Pn + p].p), int(vec[ii*Pn + p].q))*nu**p for p in range(Pn))
                  for ii, kc in enumerate(kept)}
        sols.append(coeffs)
    if verbose:
        print(f'  independent candidates kept: {[keys[k] for k in kept]}', flush=True)
        print(f'  eigen-nullity on the independent set = {nullity} (over Q)', flush=True)
    if verbose:
        print(f'  {name} j={j} mu={mu}: {len(keys)} candidates; eigen-nullity={nullity}, zero-combos={zero_nullity} -> GENUINE eigentensors = {(nullity - zero_nullity)//Pn} over Q(nu) '
              f'({time.time() - t0:.1f}s)', flush=True)
    return sols, U, cell


def killing_set(G):
    Zs = [killing_flat(G, a) for a in range(3)]
    XI = xi1_flat(G, r2=False)
    return Zs, XI


def T(A, B, C, kind):
    """tracefree((iota_A *dB) . C) for kind '*', tracefree((iota_A dB) . C) for kind 'd'."""
    dB = d1form(B)
    alpha = hodge(dB) if kind == '*' else dB
    return tracefree(symprod(interior(A, alpha), C))


def cands_j1(G, extra=True):
    Zs, XI = killing_set(G)
    Z = Zs[0]
    c = {}
    for kind in ('*', 'd'):
        for (A, B, C, lab) in ((Z, XI, XI, 'Z,xi,xi'), (XI, Z, XI, 'xi,Z,xi'), (XI, XI, Z, 'xi,xi,Z')):
            c[f'T{kind}({lab})'] = T(A, B, C, kind)
    if extra:
        # cubic in Z, contracted to spin 1 (row index a = 0 survives): sum_c T(Z_c, Z_c, Z_0) etc.
        for kind in ('*', 'd'):
            for lab, f in (('Zc,Zc,Z', lambda c_: (Zs[c_], Zs[c_], Z)), ('Zc,Z,Zc', lambda c_: (Zs[c_], Z, Zs[c_])),
                           ('Z,Zc,Zc', lambda c_: (Z, Zs[c_], Zs[c_]))):
                terms = [T(*f(c_), kind) for c_ in range(3)]
                c[f'T{kind}({lab})'] = add(*terms)
        c['tf(Z.xi)'] = tracefree(symprod(Z, XI))
    return c


def gprod(a, b):
    """scalar g(a, b) of two 1-forms."""
    g = a.geo.g
    return sum(a.get((A,))*b.get((A,))/g[A] for A in range(4))


def cands_j1b(G):
    """wider set: cubic T's, quartic products of interior 1-forms, scalar-weighted quadratic terms."""
    Zs, XI = killing_set(G)
    Z = Zs[0]
    c = cands_j1(G, extra=False)
    dX = d1form(XI); dZ = d1form(Z); sdX = hodge(dX); sdZ = hodge(dZ)
    one = {'iXdX': interior(XI, dX), 'iXsdX': interior(XI, sdX), 'iZdX': interior(Z, dX), 'iZsdX': interior(Z, sdX),
           'iXdZ': interior(XI, dZ), 'iXsdZ': interior(XI, sdZ)}
    X_side = ['iXdX', 'iXsdX']
    Z_side = ['iZdX', 'iZsdX', 'iXdZ', 'iXsdZ']
    for a in X_side:
        for b in Z_side:
            c[f'tf({a}.{b})'] = tracefree(symprod(one[a], one[b]))
    nX = gprod(XI, XI); nXZ = gprod(XI, Z)
    c['tf(Z.xi)'] = tracefree(symprod(Z, XI))
    c['|xi|^2 tf(Z.xi)'] = scale(nX, tracefree(symprod(Z, XI)))
    c['<xi,Z> tf(xi.xi)'] = scale(nXZ, tracefree(symprod(XI, XI)))
    c['dZ+ o dxi-'] = symmetrize(compose(sd(dZ, 1), sd(dX, -1)))
    c['dxi+ o dZ-'] = symmetrize(compose(sd(dX, 1), sd(dZ, -1)))
    c['<xi,Z> dxi+ o dxi-'] = scale(nXZ, symmetrize(compose(sd(dX, 1), sd(dX, -1))))
    c['|xi|^2 dZ+ o dxi-'] = scale(nX, symmetrize(compose(sd(dZ, 1), sd(dX, -1))))
    c['|xi|^2 dxi+ o dZ-'] = scale(nX, symmetrize(compose(sd(dX, 1), sd(dZ, -1))))
    for a in X_side:
        c[f'<xi,Z> tf({a}.{a})'] = scale(nXZ, tracefree(symprod(one[a], one[a])))
    c['<xi,Z> tf(iXdX.iXsdX)'] = scale(nXZ, tracefree(symprod(one['iXdX'], one['iXsdX'])))
    return c


def gen_cands(G, Zlist, maxdeg=4):
    """Grammar of tensors built only from Killing fields: 1-forms V (deg 1), iota_A dB, iota_A *dB (deg 2);
    2-forms dB+- (deg 1); scalars <A,B> (deg 2).  Tensors tf(u.v), sym(alpha+ o beta-), times scalars, total degree
    <= maxdeg, containing each field of Zlist exactly once (xi any number).  Zlist of length 2 is symmetrised."""
    Zs, XI = killing_set(G)
    F = {'xi': XI}
    for i, z in enumerate(Zlist):
        F[f'Z{i}'] = z
    names = list(F)
    content = lambda labs: tuple(sorted(l for l in labs if l != 'xi'))
    target = tuple(sorted(f'Z{i}' for i in range(len(Zlist))))
    d = {k: d1form(v) for k, v in F.items()}
    sdd = {k: hodge(v) for k, v in d.items()}
    ones = []   # (label, deg, fields, form)
    for k in names:
        ones.append((k, 1, [k], F[k]))
    for a in names:
        for b in names:
            ones.append((f'i_{a}d{b}', 2, [a, b], interior(F[a], d[b])))
            ones.append((f'i_{a}*d{b}', 2, [a, b], interior(F[a], sdd[b])))
    twos = [(f'd{b}', 1, [b], d[b]) for b in names]
    scal = [('1', 0, [], sp.Integer(1))]
    for i, a in enumerate(names):
        for b in names[i:]:
            scal.append((f'<{a},{b}>', 2, [a, b], gprod(F[a], F[b])))
    if maxdeg >= 6:
        base = [t for t in scal if t[1] == 2]
        for i, a in enumerate(base):
            for b in base[i:]:
                scal.append((f'{a[0]}{b[0]}', 4, a[2] + b[2], a[3]*b[3]))
    out = {}
    for s in scal:
        for i, u in enumerate(ones):
            for v in ones[i:]:
                deg = s[1] + u[1] + v[1]
                if deg <= maxdeg and content(s[2] + u[2] + v[2]) == target:
                    lab = f'{s[0]}*tf({u[0]}.{v[0]})'
                    out[lab] = scale(s[3], tracefree(symprod(u[3], v[3]))) if s[0] != '1' else tracefree(symprod(u[3], v[3]))
        for a in twos:
            for b in twos:
                deg = s[1] + a[1] + b[1]
                if deg <= maxdeg and content(s[2] + a[2] + b[2]) == target:
                    lab = f'{s[0]}*({a[0]}+ o {b[0]}-)'
                    t = symmetrize(compose(sd(a[3], 1), sd(b[3], -1)))
                    out[lab] = scale(s[3], t) if s[0] != '1' else t
    return out


def cands_j2(G):
    Zs, XI = killing_set(G)
    Z0, Z1 = Zs[0], Zs[1]
    c = {}
    for kind in ('*', 'd'):
        for lab, tri in (('Z,Z\',xi', (Z0, Z1, XI)), ('Z,xi,Z\'', (Z0, XI, Z1)), ('xi,Z,Z\'', (XI, Z0, Z1))):
            A, B, C = tri
            # symmetrise in Z0 <-> Z1 (spin-2 part of the pair)
            swap = {id(Z0): Z1, id(Z1): Z0, id(XI): XI}
            A2, B2, C2 = swap[id(A)], swap[id(B)], swap[id(C)]
            c[f'T{kind}({lab})'] = add(T(A, B, C, kind), T(A2, B2, C2, kind))
    c['tf(Z.Z\')'] = add(tracefree(symprod(Z0, Z1)), tracefree(symprod(Z1, Z0)))
    return c


if __name__ == '__main__':
    name, j, mu = sys.argv[1], int(sys.argv[2]), sp.Rational(sys.argv[3])
    G = Geo(name)
    which = sys.argv[4] if len(sys.argv) > 4 else 'a'
    if which == 'g':
        Zs, _ = killing_set(G)
        if j == 1:
            cands = gen_cands(G, [Zs[0]])
        else:
            c1 = gen_cands(G, [Zs[0], Zs[1]]); c2 = gen_cands(G, [Zs[1], Zs[0]])
            cands = {k: add(c1[k], c2[k]) for k in c1}
        print(f'  generated {len(cands)} candidates', flush=True)
    else:
        cands = (cands_j1(G) if which == 'a' else cands_j1b(G)) if j == 1 else cands_j2(G)
    sols, U, cell = search(name, j, cands, mu)
    for s in sols:
        print('   ', {k: v for k, v in s.items() if v != 0})
    pickle.dump(dict(sols=sols, U={k: v[0] for k, v in U.items()}, Bmat=cell['Bmat'], basis=cell['basis']),
                open(f'<LAB>/vectors/v15_partners/seatP/nat_{name}_{j}_{sys.argv[3].replace("/", "o")}_{which}.pkl', 'wb'))
