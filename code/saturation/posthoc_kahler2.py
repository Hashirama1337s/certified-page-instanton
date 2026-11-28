"""posthoc_kahler.py - POST HOC, UNSEALED exploration (run after BAR-SAT was settled; changes no verdict).
Question: on S^2 x S^2, which extra structure reaches the 60 modes at 8 Lambda that Killing-built tensors miss?
Try: Killing fields plus the two parallel Kahler forms w1, w2 (area forms of the factors) used SEPARATELY
(the theorem's formulas only use the volume form w1 ^ w2).
  T_oo(A,A';B) = sym[(mu_A A' + mu_A' A) (x) B],  mu_A = <nabla A, w1>  (A, A' Killing on factor 1, B on factor 2)
  T_ee(A,A';B) = mu_B [c1 A.A' + c2 g(A,A') g1 + c3 g(A,A') g2] + c4 d g(A,A') . (i_B w2),  c solved from trace = div = 0
and the mirror images (factors swapped). Imports the sealed span_rank.py unchanged."""
import json, os, sys
import numpy as np
from fractions import Fraction as Fr
import span_rank as S

HERE = os.path.dirname(os.path.abspath(__file__))
p = S.PRIMES[0]
sp = S.Space(['S2', 'S2'], Fr(1), p)
half = sp.half


def part(X, f):
    Y = np.zeros_like(X)
    o = 3 * f
    Y[o:o + 3, o:o + 3] = X[o:o + 3, o:o + 3]
    return Y


def sym(u, v):
    o = np.outer(u, v) % p
    return (o + o.T) % p * half % p


def blocks(f):
    i = 2 * f
    return i, i + 1


def T_oo(X, Y, Z, f):
    """f = factor carrying the two fields X, Y; Z on the other factor."""
    i, j = blocks(f)
    jx, jy, jz = sp.jet(part(X, f)), sp.jet(part(Y, f)), sp.jet(part(Z, 1 - f))
    mx, my = int(jx[3][i, j]), int(jy[3][i, j])
    xi = (mx * jy[1] + my * jx[1]) % p
    return sym(xi, jz[1])


def T_ee_parts(X, Y, Z, f):
    i, j = blocks(f)
    k, l = blocks(1 - f)
    jx, jy, jz = sp.jet(part(X, f)), sp.jet(part(Y, f)), sp.jet(part(Z, 1 - f))
    mu = int(jz[3][k, l])
    gxy = int(np.sum(jx[0] * jy[1] % p) % p)
    g1 = np.zeros((4, 4), dtype=S.I64); g1[i, i] = sp.q[i]; g1[j, j] = sp.q[j]
    g2 = np.zeros((4, 4), dtype=S.I64); g2[k, k] = sp.q[k]; g2[l, l] = sp.q[l]
    dg = (jx[2] @ jy[0] + jy[2] @ jx[0]) % p
    iw = np.zeros(4, dtype=S.I64); iw[l] = jz[0][k] * sp.q[l] % p; iw[k] = (-jz[0][l] * sp.q[k]) % p
    mx, my = int(jx[3][i, j]), int(jy[3][i, j])
    mm_ = mx * my % p

    def iw1(jv):
        w = np.zeros(4, dtype=S.I64); w[j] = jv[0][i] * sp.q[j] % p; w[i] = (-jv[0][j] * sp.q[i]) % p
        return w
    dmm = (mx * iw1(jy) + my * iw1(jx)) % p
    return [mu * sym(jx[1], jy[1]) % p, mu * gxy % p * g1 % p, mu * gxy % p * g2 % p, sym(dg, iw),
            mu * mm_ % p * g1 % p, mu * mm_ % p * g2 % p, sym(dmm, iw)]


def nullspace(M):
    M = [[int(x) % p for x in r] for r in M]
    rows, cols = len(M), len(M[0])
    piv, r = [], 0
    for c in range(cols):
        pr = next((i for i in range(r, rows) if M[i][c]), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        iv = pow(M[r][c], -1, p)
        M[r] = [x * iv % p for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                fct = M[i][c]
                M[i] = [(x - fct * y) % p for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    free = [c for c in range(cols) if c not in piv]
    out = []
    for fc in free:
        v = [0] * cols; v[fc] = 1
        for i, c in enumerate(piv):
            v[c] = (-M[i][fc]) % p
        out.append(v)
    return out


def ratrec(x):
    for d in range(1, 200):
        n = x * d % p
        if n > p // 2:
            n -= p
        if abs(n) < 200:
            return '%d/%d' % (n, d) if d > 1 else str(n)
    return '?'


rng = np.random.RandomState(7)
res = {'label': 'POST HOC, unsealed', 'instrument_sha256': S.sha_self()}
# ---- solve the T_ee coefficients from trace = 0 and divergence = 0 at random data (f = 0)
eqs = []
for _ in range(4):
    X = [sp.rand_alg(rng) % p for _ in range(3)]
    phi = lambda A: T_ee_parts(A[0], A[1], A[2], 0)
    base, cas, div = S.casimir_and_div(sp, X, phi, 3)
    eqs.append([sp.trace(b) for b in base])
    for comp in range(4):
        eqs.append([int(d[comp]) for d in div])
ns = nullspace(eqs)
res['T_ee_solution_space_dim'] = len(ns)
res['T_ee_coefficients_mod_p'] = ns
res['T_ee_coefficients_rational_guess'] = [[ratrec(x) for x in v] for v in ns]
print('T_ee: solutions of trace = div = 0:', len(ns), res['T_ee_coefficients_rational_guess'])
target = 8 * sp.lam_p % p


def T_ee(X, Y, Z, f, c):
    parts = T_ee_parts(X, Y, Z, f)
    out = np.zeros((4, 4), dtype=S.I64)
    for ci, t in zip(c, parts):
        out = (out + ci * t) % p
    return out


fams = {'T_oo': lambda X, Y, Z, f: T_oo(X, Y, Z, f)}
for n_, c in enumerate(ns):
    fams['T_ee_%d' % n_] = (lambda X, Y, Z, f, c=c: T_ee(X, Y, Z, f, c))
checks = {}
for name, fn in fams.items():
    for f in (0, 1):
        X = [sp.rand_alg(rng) % p for _ in range(3)]
        b, c_, d = S.casimir_and_div(sp, X, lambda A: [fn(A[0], A[1], A[2], f)], 3)
        checks['%s_f%d' % (name, f)] = {'nonzero': bool(np.any(b[0])), 'trace_zero': sp.trace(b[0]) == 0,
                                        'div_zero': bool(not np.any(d[0])), 'casimir_8Lambda': bool(np.array_equal(c_[0], target * b[0] % p))}
        print(name, 'f', f, checks['%s_f%d' % (name, f)])
res['checks'] = checks

# ---- ranks on common points
npts = 16
pts = [sp.rand_group(rng) for _ in range(npts)]
hs = [sp.rand_group(rng) for _ in range(70)]
I1 = [i for i in range(sp.dimg) if np.any(part(sp.B[i], 0))]
I2 = [i for i in range(sp.dimg) if np.any(part(sp.B[i], 1))]
rows = {'H': []}
for name in fams:
    rows[name] = []
for g in pts:
    gt = g.T.copy()
    blk = {k: [] for k in rows}
    for h in hs:
        u = S.mm(gt, h, p)
        for Hm in sp.H_all([sp.conj(u, T) for T in sp.torus[:2]]):
            blk['H'].append(sp.vec(Hm))
    Bs = [sp.conj(gt, Bm) for Bm in sp.B]
    for name, fn in fams.items():
        for f, (Ia, Ib) in ((0, (I1, I2)), (1, (I2, I1))):
            for a in range(3):
                for b in range(a, 3):
                    for c in range(3):
                        blk[name].append(sp.vec(fn(Bs[Ia[a]], Bs[Ia[b]], Bs[Ib[c]], f)))
    for k in rows:
        rows[k].append(np.array(blk[k], dtype=S.I64))
mats = {k: np.hstack(v) for k, v in rows.items()}
rk = {k: S.rank_mod(m, p) for k, m in mats.items()}
rk['H + T_oo'] = S.rank_mod(np.vstack([mats['H'], mats['T_oo']]), p)
rk['all'] = S.rank_mod(np.vstack(list(mats.values())), p)
res['ranks'] = rk
res['columns'] = int(mats['H'].shape[1])
print('ranks', rk, 'columns', mats['H'].shape[1])
json.dump(res, open(os.path.join(HERE, 'posthoc_kahler2.json'), 'w'), indent=1, default=str)
