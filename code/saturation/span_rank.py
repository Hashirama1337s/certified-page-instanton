"""span_rank.py - exact rank of the span of Killing-built tensors on compact symmetric Einstein spaces
(products of round spheres and CP^2), by arithmetic in a prime field from rational data.

Formulas coded (never retyped into the bar; cited by file:line):
- H(Z): v14_hidden/PROOF-H.md:59-71 (omega, theta, tau, S(Z), rewriting (0.1)); H = tf S.
- H(Z;K1,K2), Phi, H-hat (n = 4): v15_partners/PROOF-P.md:60-61 (omega_VW, beta), :69 (0.1), :75 (0.2), :308 (H-hat).

Setting. M = G/K symmetric, g = k + p, realised by integer matrices in so(N). Metric on p: Q = -B/(2 Lambda)
(so Ric = Lambda g). A Killing field X in g has, at the base point o, the 1-jet
    V = X_p,    nabla_Y X = [X_k, Y]  (Y in p),
and at the point g.o, in the frame carried by g, the 1-jet of Ad(g^-1) X. So a Killing-built tensor field T(X_1,..)
is the function g -> Phi(Ad(g^-1) X_1, ...) with Phi the pointwise formula at o. The volume form is taken as the
Levi-Civita symbol of the chosen p-basis (the true one differs by the constant sqrt(det Q), an overall factor).

Rank certificate. Group elements are Cayley transforms of small integer Lie-algebra elements, hence rational; all
divisions are by units mod p (checked). The matrix computed mod p is the reduction of a rational matrix, so
    rank over F_p  <=  rank over Q  =  dimension of the span of the sampled fields restricted to the sampled points
                   <=  dimension of the span of all Killing-built tensors.
In-run exact checks (mod p identities of rational quantities): trace, divergence, Casimir eigenvalue 2n Lambda.

Usage: python span_rank.py --toy | --controls | --main
"""
import sys, os, json, hashlib, itertools, time
from fractions import Fraction as Fr
from math import factorial
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
I64 = np.int64


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def prev_prime(n):
    n -= 1
    while not is_prime(n):
        n -= 1
    return n


P1 = prev_prime(2 ** 26)
P2 = prev_prime(P1)
PRIMES = (P1, P2)


def fmod(fr, p):
    fr = Fr(fr)
    assert fr.denominator % p != 0
    return fr.numerator % p * pow(fr.denominator, -1, p) % p


def inv_mat(M, p):
    """Gauss-Jordan inverse mod p (python ints). Raises if singular."""
    n = len(M)
    A = [[int(M[i][j]) % p for j in range(n)] + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for c in range(n):
        pr = next((r for r in range(c, n) if A[r][c]), None)
        if pr is None:
            raise ZeroDivisionError('singular mod p')
        A[c], A[pr] = A[pr], A[c]
        iv = pow(A[c][c], -1, p)
        A[c] = [x * iv % p for x in A[c]]
        for r in range(n):
            if r != c and A[r][c]:
                f = A[r][c]
                A[r] = [(x - f * y) % p for x, y in zip(A[r], A[c])]
    return np.array([row[n:] for row in A], dtype=I64)


def mm(A, B, p):
    return (A @ B) % p


def levi(n):
    T = np.zeros((n,) * n, dtype=I64)
    for perm in itertools.permutations(range(n)):
        s = 1
        for i in range(n):
            for j in range(i + 1, n):
                if perm[i] > perm[j]:
                    s = -s
        T[perm] = s
    return T


class Space:
    def __init__(self, factors, Lam, p, scale=None):
        """factors: list like ['S2','S3'] or ['CP2']; Lam: Fraction; scale: optional per-factor metric multipliers
        (non-Einstein 'squashed product' null when not all 1)."""
        self.p, self.factors, self.Lam = p, factors, Fr(Lam)
        scale = scale or [Fr(1)] * len(factors)
        blocks = []
        for f in factors:
            blocks.append(6 if f == 'CP2' else int(f[1:]) + 1)
        N = sum(blocks)
        self.N = N
        B, isp, Qn, nu, fac_of = [], [], [], [], []
        torus = []
        off = 0
        for fi, f in enumerate(factors):
            nb = blocks[fi]

            def emb(M):
                Z = np.zeros((N, N), dtype=I64)
                Z[off:off + nb, off:off + nb] = M
                return Z

            if f == 'CP2':
                def realify(C):
                    A, Bm = np.real(C).astype(I64), np.imag(C).astype(I64)
                    return np.block([[A, -Bm], [Bm, A]])
                els = []
                for (a, b) in ((0, 1), (0, 2), (1, 2)):
                    X = np.zeros((3, 3), dtype=complex); X[a, b] = 1; X[b, a] = -1
                    Y = np.zeros((3, 3), dtype=complex); Y[a, b] = 1j; Y[b, a] = 1j
                    els.append((realify(X), a == 0)); els.append((realify(Y), a == 0))
                h1 = realify(np.diag([1j, -1j, 0])); h2 = realify(np.diag([1j, 1j, -2j]))
                els.append((h1, False)); els.append((h2, False))
                kfac = Fr(3)
                tor = [emb(h1), emb(h2)]
            else:
                d = int(f[1:])
                els = []
                for i in range(d + 1):
                    for j in range(i + 1, d + 1):
                        E = np.zeros((d + 1, d + 1), dtype=I64); E[i, j] = 1; E[j, i] = -1
                        els.append((E, i == 0))
                kfac = Fr(d - 1)
                tor = []
                for t in range((d + 1) // 2):
                    E = np.zeros((d + 1, d + 1), dtype=I64); E[2 * t, 2 * t + 1] = 1; E[2 * t + 1, 2 * t] = -1
                    tor.append(emb(E))
            for M, pflag in els:
                Mb = emb(M)
                v = int(-np.trace(Mb @ Mb))
                B.append(Mb); isp.append(pflag); nu.append(v); fac_of.append(fi)
                Qn.append(fmod(kfac * v / (2 * self.Lam) * scale[fi], p))
            torus += tor
            off += nb
        self.B = B
        self.dimg = len(B)
        self.Qn = Qn
        self.pidx = [i for i in range(len(B)) if isp[i]]
        self.n = len(self.pidx)
        self.Eb = np.array([B[i] for i in self.pidx], dtype=I64)          # (n,N,N), entries -1,0,1 (or small)
        self.nu_p = [nu[i] for i in self.pidx]
        self.inu = np.array([pow(v, -1, p) for v in self.nu_p], dtype=I64)
        self.q = np.array([Qn[i] for i in self.pidx], dtype=I64)          # metric diag on p
        self.iq = np.array([pow(int(x), -1, p) for x in self.q], dtype=I64)
        self.torus = torus
        self.m = self.n - 2
        self.k = self.n - 3
        self.eps = levi(self.n)
        self.lam_p = fmod(self.Lam, p)
        self.half = pow(2, -1, p)
        self.inv_n = pow(self.n, -1, p)
        self.iu = np.triu_indices(self.n)
        # orthogonality of the basis under -tr (needed for the Casimir sum)
        for i in range(len(B)):
            for j in range(i + 1, len(B)):
                assert int(np.trace(B[i] @ B[j])) == 0, (factors, i, j)

    # ---- Killing 1-jet at o
    def jet(self, X):
        p = self.p
        V = (np.einsum('ij,aij->a', X, self.Eb) % p) * self.inu % p           # V^a
        Xk = (X - np.einsum('a,aij->ij', V, self.Eb)) % p
        comm = (np.einsum('ij,ajk->aik', Xk, self.Eb) % p - np.einsum('aij,jk->aik', self.Eb, Xk) % p) % p
        C = (np.einsum('aij,bij->ab', comm, self.Eb) % p) * self.inu[None, :] % p   # [Xk,e_a] = sum_b C[a,b] e_b
        Plow = C * self.q[None, :] % p                                       # P_ab = q_b C^b_a
        Pup = C * self.iq[:, None] % p                                       # P^{ab} = C^b_a / q_a
        Vlow = V * self.q % p
        return V, Vlow, Plow, Pup

    def bracket(self, X, Y):
        return (X @ Y % self.p - Y @ X % self.p) % self.p

    # ---- H(K_l), l = 1..m   (PROOF-H.md:59-71)
    def H_all(self, Ks):
        p, n, m, k = self.p, self.n, self.m, self.k
        J = [self.jet(X) for X in Ks]
        om = [[None] * m for _ in range(m)]
        for j in range(m):
            T = self.eps
            for i in range(m):
                if i == j:
                    continue
                T = np.tensordot(J[i][0], T, axes=(0, 0)) % p               # contract the first free index
            for x in range(m):
                om[j][x] = np.einsum('cde,de->c', T, J[x][3]) % p
        kf = factorial(k) % p
        sgn = [(1 if (m - (j + 1)) % 2 == 0 else p - 1) for j in range(m)]
        tau = np.zeros(n, dtype=I64)
        for j in range(m):
            tau = (tau + kf * sgn[j] % p * om[j][j]) % p
        out = []
        for l in range(m):
            S = np.zeros((n, n), dtype=I64)
            for j in range(m):
                al = kf * sgn[j] % p * om[j][l] % p
                if j == l:
                    al = (al + tau) % p
                o = np.outer(J[j][1], al) % p
                S = (S + (o + o.T) % p * self.half) % p
            out.append(self.tf(S))
        return out

    def tf(self, S):
        p = self.p
        tr = int(np.sum(np.diag(S) * self.iq % p) % p)
        return (S - tr * self.inv_n % p * np.diag(self.q)) % p

    def trace(self, S):
        return int(np.sum(np.diag(S) * self.iq % self.p) % self.p)

    # ---- slow, independent coding of the DEFINITION PROOF-H.md:65 (permutation sums), for the (0.1) control
    def S_def(self, Ks, l):
        p, n, m, k = self.p, self.n, self.m, self.k
        J = [[int(x) for x in self.jet(X)[0]] for X in Ks]
        Jl = [[int(x) for x in self.jet(X)[1]] for X in Ks]
        Pu = [[[int(x) for x in row] for row in self.jet(X)[3]] for X in Ks]

        def sign(perm):
            s = 1
            for i in range(len(perm)):
                for j in range(i + 1, len(perm)):
                    if perm[i] > perm[j]:
                        s = -s
            return s

        def omega(vs, x):
            w = [0] * n
            for perm in itertools.permutations(range(n)):
                t = sign(perm)
                for i, v in enumerate(vs):
                    t = t * J[v][perm[i]] % p
                c, d, e = perm[k], perm[k + 1], perm[k + 2]
                w[c] = (w[c] + t * Pu[x][d][e]) % p
            return w

        S = [[0] * n for _ in range(n)]
        for sg in itertools.permutations(range(m)):
            es = sign(sg)
            w1 = omega(sg[:k], sg[m - 1])
            w2 = omega(sg[:k], l)
            for a in range(n):
                for b in range(n):
                    t = Jl[l][a] * w1[b] + w1[a] * Jl[l][b] + Jl[sg[m - 1]][a] * w2[b] + w2[a] * Jl[sg[m - 1]][b]
                    S[a][b] = (S[a][b] + es * t * self.half) % p
        return self.tf(np.array(S, dtype=I64))

    # ---- n = 4 triples   (PROOF-P.md:60-61, 69, 75, 308)
    def Hhat(self, Z, K1, K2, bsign):
        p = self.p
        assert self.n == 4
        jz, j1, j2 = self.jet(Z), self.jet(K1), self.jet(K2)

        def om(jv, jw):
            T = np.tensordot(jv[0], self.eps, axes=(0, 0)) % p
            return np.einsum('cde,de->c', T, jw[3]) % p

        def sym2(u, v):
            o = np.outer(u, v) % p
            return (o + o.T) % p * self.half % p

        H = (sym2(jz[1], (om(j1, j2) - om(j2, j1)) % p) + sym2(j2[1], om(j1, jz)) - sym2(j1[1], om(j2, jz))) % p
        H = self.tf(H)

        def beta(ju, jv):
            Q = np.einsum('abcd,cd->ab', self.eps, ju[3]) % p * self.half % p   # Q_ab = (1/2) eps_abcd P^cd
            A = (Q * self.iq[None, :] % p) @ jv[2] % p
            Bm = (jv[2] * self.iq[None, :] % p) @ Q % p
            return self.tf((A + Bm) % p)

        def br(X, Y):
            return self.bracket(X, Y) * (bsign % p) % p

        jb1, jb2, jb3 = self.jet(br(Z, K1)), self.jet(br(Z, K2)), self.jet(br(K1, K2))
        Phi = (beta(jb1, j2) + beta(j1, jb2) + 2 * beta(jz, jb3)) % p
        i2l = pow(2 * self.lam_p % p, -1, p)
        return (H - Phi * i2l) % p

    # ---- group elements
    def rand_alg(self, rng, lo=-3, hi=3):
        A = np.zeros((self.N, self.N), dtype=I64)
        for Bm in self.B:
            A += int(rng.randint(lo, hi + 1)) * Bm
        return A

    def cayley(self, A):
        p = self.p
        I = np.eye(self.N, dtype=I64)
        g = mm((I - A) % p, inv_mat((I + A) % p, p), p)
        assert np.array_equal(mm(g, g.T, p), I % p)
        return g

    def rand_group(self, rng):
        while True:
            try:
                return mm(self.cayley(self.rand_alg(rng)), self.cayley(self.rand_alg(rng)), self.p)
            except ZeroDivisionError:
                continue

    def conj(self, u, X):
        return mm(mm(u, X % self.p, self.p), u.T, self.p)

    def vec(self, S):
        return S[self.iu]


def vander_inv(D, p):
    return inv_mat([[pow(t, e, p) for e in range(D + 1)] for t in range(D + 1)], p)


def coeff(vals, order, D, p, _cache={}):
    """vals: list of arrays f(t), t = 0..D, f polynomial of degree <= D mod p; returns the t^order coefficient."""
    key = (D, p)
    if key not in _cache:
        _cache[key] = vander_inv(D, p)
    Vi = _cache[key]
    out = np.zeros_like(vals[0])
    for t in range(D + 1):
        out = (out + int(Vi[order][t]) * vals[t]) % p
    return out


def casimir_and_div(sp, Xs, phi, deg):
    """phi: function(list of Lie elements) -> list of (n,n) tensors (all the same degree deg in the inputs).
    Returns (Cas phi, div phi) at the base point, exactly mod p."""
    p = sp.p
    base = phi(Xs)
    nt = len(base)
    cas = [np.zeros((sp.n, sp.n), dtype=I64) for _ in range(nt)]
    div = [np.zeros(sp.n, dtype=I64) for _ in range(nt)]
    D2, D1 = 2 * deg, deg
    half = sp.half
    for i, Bm in enumerate(sp.B):
        b1 = [sp.bracket(Bm % p, X) for X in Xs]
        b2 = [sp.bracket(Bm % p, Y) for Y in b1]
        vals = []
        for t in range(D2 + 1):
            arg = [(X - t * Y + (t * t % p) * half % p * W) % p for X, Y, W in zip(Xs, b1, b2)]
            vals.append(phi(arg))
        iq = pow(int(sp.Qn[i]), -1, p)
        for s in range(nt):
            c2 = coeff([v[s] for v in vals], 2, D2, p)
            cas[s] = (cas[s] - 2 * c2 % p * iq) % p
        if i in sp.pidx:
            a = sp.pidx.index(i)
            vals1 = [phi([(X - t * Y) % p for X, Y in zip(Xs, b1)]) for t in range(D1 + 1)]
            for s in range(nt):
                c1 = coeff([v[s] for v in vals1], 1, D1, p)
                div[s] = (div[s] + c1[a, :] * int(sp.iq[a])) % p
    return base, cas, div


def rank_mod(M, p):
    M = M.copy() % p
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        pr = r + int(nz[0])
        if pr != r:
            M[[r, pr]] = M[[pr, r]]
        iv = pow(int(M[r, c]), -1, p)
        M[r] = M[r] * iv % p
        below = np.nonzero(M[r + 1:, c])[0] + r + 1
        if len(below):
            M[below] = (M[below] - np.outer(M[below, c], M[r]) % p) % p
        r += 1
        if r == rows:
            break
    return r


SPEC = {'S3': ['S3'], 'S4': ['S4'], 'S5': ['S5'], 'CP2': ['CP2'], 'S2xS2': ['S2', 'S2'], 'S2xS3': ['S2', 'S3'],
        'S3xS3': ['S3', 'S3']}
# sampling sizes only (rows and columns must exceed the level dimension, so that a larger span would be seen)
SIZE = {'S3': 10, 'S4': 105, 'S5': 729, 'CP2': 70, 'S2xS2': 90, 'S2xS3': 315, 'S3xS3': 1102}
LAMS = (Fr(1), Fr(3, 7))


def checks(name, seed=1):
    """In-run exact checks and nulls for one object."""
    out = {}
    for Lam in LAMS:
        for p in PRIMES[:1]:
            sp = Space(SPEC[name], Lam, p)
            rng = np.random.RandomState(seed)
            h = sp.rand_group(rng)
            Ks = [sp.conj(h, T) for T in sp.torus[:sp.m]]
            assert len(Ks) == sp.m, (name, len(sp.torus), sp.m)
            base, cas, div = casimir_and_div(sp, Ks, sp.H_all, sp.n - 1)
            target = 2 * sp.n * sp.lam_p % p
            key = 'Lambda=%s' % Lam
            out[key] = {
                'n': sp.n, 'm': sp.m,
                'H_nonzero_all': bool(all(np.any(b) for b in base)),
                'trace_zero_all': bool(all(sp.trace(b) == 0 for b in base)),
                'div_zero_all': bool(all(not np.any(d) for d in div)),
                'casimir_2nLambda_all': bool(all(np.array_equal(c, target * b % p) for c, b in zip(cas, base))),
                'null_casimir_(2n-1)Lambda': bool(all(np.array_equal(c, (2 * sp.n - 1) * sp.lam_p % p * b % p) for c, b in zip(cas, base))),
            }
            if sp.n in (4, 5) or name == 'S3':
                out[key]['def_vs_(0.1)_all'] = bool(all(np.array_equal(sp.S_def(Ks, l), base[l]) for l in range(sp.m)))
            # null: non-commuting tuple (last field moved by a different group element)
            if sp.m >= 2:
                h2 = sp.rand_group(rng)
                Kbad = Ks[:-1] + [sp.conj(h2, sp.torus[sp.m - 1])]
                comm_zero = not np.any(sp.bracket(Kbad[0], Kbad[-1]))
                b2, c2, d2 = casimir_and_div(sp, Kbad, sp.H_all, sp.n - 1)
                out[key]['null_noncommuting'] = {
                    'tuple_commutes': bool(comm_zero),
                    'null_casimir_2nLambda': bool(all(np.array_equal(c, target * b % p) for c, b in zip(c2, b2))),
                    'null_div_zero': bool(all(not np.any(d) for d in d2))}
            if sp.n == 4:
                tri = {}
                for bs in (-1, 1):
                    X = [sp.conj(h, sp.rand_alg(rng) % p) for _ in range(3)]
                    phi = lambda A, bs=bs: [sp.Hhat(A[0], A[1], A[2], bs)]
                    b3, c3, d3 = casimir_and_div(sp, X, phi, 3)
                    tri['bracket_sign_%+d' % bs] = {
                        'nonzero': bool(np.any(b3[0])), 'trace_zero': bool(sp.trace(b3[0]) == 0),
                        'div_zero': bool(not np.any(d3[0])),
                        'casimir_8Lambda': bool(np.array_equal(c3[0], target * b3[0] % p))}
                good = [bs for bs in (-1, 1) if tri['bracket_sign_%+d' % bs]['casimir_8Lambda'] and tri['bracket_sign_%+d' % bs]['div_zero']]
                tri['passing_signs'] = good
                out[key]['triples'] = tri
    return out


def squashed_null(seed=3):
    """S^2 x S^2 with the second factor's metric scaled by r = 3/2 (not Einstein). The 2n Lambda identity must break;
    descriptive: H(K_1) is still a Casimir eigentensor, with eigenvalue 6/q1 + 2/q2 (hand prediction, BAR-SAT P6)."""
    p = PRIMES[0]
    out = {}
    for Lam in LAMS:
        r = Fr(3, 2)
        sp = Space(['S2', 'S2'], Lam, p, scale=[Fr(1), r])
        rng = np.random.RandomState(seed)
        h = sp.rand_group(rng)
        Ks = [sp.conj(h, T) for T in sp.torus[:2]]
        base, cas, div = casimir_and_div(sp, Ks, sp.H_all, 3)
        q1, q2 = 1 / Lam, r / Lam
        pred = [fmod(6 / q1 + 2 / q2, p), fmod(2 / q1 + 6 / q2, p)]
        out['Lambda=%s' % Lam] = {
            'scale': '1, 3/2',
            'null_casimir_8Lambda1': bool(all(np.array_equal(c, 8 * sp.lam_p % p * b % p) for c, b in zip(cas, base))),
            'div_zero_all': bool(all(not np.any(d) for d in div)),
            'trace_zero_all': bool(all(sp.trace(b) == 0 for b in base)),
            'eig_H(K1)_is_6/q1+2/q2': bool(np.array_equal(cas[0], pred[0] * base[0] % p) and np.any(base[0])),
            'eig_H(K2)_is_2/q1+6/q2': bool(np.array_equal(cas[1], pred[1] * base[1] % p) and np.any(base[1])),
        }
    return out


def sample_matrix(sp, rng, mode, nfields_min, ncols_min, only_l=None, bsign=-1):
    """Rows = fields, columns = (point, component). mode 'H': fields H_{Ad(h_i) t0}(Ad(h_i) K_l);
    mode 'T': fields H-hat(e_i; e_j, e_k) over all basis triples (j < k)."""
    p = sp.p
    ncomp = len(sp.iu[0])
    npts = -(-ncols_min // ncomp)
    pts = [sp.rand_group(rng) for _ in range(npts)]
    if mode == 'H':
        ls = list(range(sp.m)) if only_l is None else [only_l]
        nh = -(-nfields_min // len(ls))
        hs = [sp.rand_group(rng) for _ in range(nh)]
        M = np.zeros((nh * len(ls), npts * ncomp), dtype=I64)
        for j, g in enumerate(pts):
            gt = g.T.copy()
            for i, h in enumerate(hs):
                u = mm(gt, h, p)
                Hs = sp.H_all([sp.conj(u, T) for T in sp.torus[:sp.m]])
                for a, l in enumerate(ls):
                    M[i * len(ls) + a, j * ncomp:(j + 1) * ncomp] = sp.vec(Hs[l])
        return M
    else:
        trip = [(i, j, k) for i in range(sp.dimg) for j in range(sp.dimg) for k in range(j + 1, sp.dimg)]
        M = np.zeros((len(trip), npts * ncomp), dtype=I64)
        for j, g in enumerate(pts):
            gt = g.T.copy()
            Bs = [sp.conj(gt, Bm) for Bm in sp.B]
            for r, (a, b, c) in enumerate(trip):
                M[r, j * ncomp:(j + 1) * ncomp] = sp.vec(sp.Hhat(Bs[a], Bs[b], Bs[c], bsign))
        return M


def ranks(name, with_single=True):
    out = {}
    need = int(1.2 * SIZE[name]) + 24
    t0 = time.time()
    for run, (p, seed) in enumerate(((PRIMES[0], 11), (PRIMES[1], 23))):
        sp = Space(SPEC[name], Fr(1), p)
        rng = np.random.RandomState(seed)
        grow = 1 if run == 0 else 1.25
        M = sample_matrix(sp, rng, 'H', int(need * grow), int(need * grow))
        r = rank_mod(M, p)
        out['H_run%d' % run] = {'prime': p, 'seed': seed, 'fields': M.shape[0], 'columns': M.shape[1], 'rank': r}
        print(name, 'H run', run, M.shape, 'rank', r, '%.0fs' % (time.time() - t0), flush=True)
        if run == 0 and with_single:
            M1 = sample_matrix(sp, rng, 'H', need, need, only_l=0)
            r1 = rank_mod(M1, p)
            out['H_single_generator_l=1'] = {'prime': p, 'fields': M1.shape[0], 'columns': M1.shape[1], 'rank': r1}
            print(name, 'single generator', M1.shape, 'rank', r1, flush=True)
        if sp.n == 4 and name != 'S3':
            Mt = sample_matrix(sp, rng, 'T', 0, int(need * grow), bsign=-1)
            rt = rank_mod(Mt, p)
            # combined span: same points are needed -> rebuild both on common points
            rng2 = np.random.RandomState(seed + 100)
            st = rng2.get_state()
            MH = sample_matrix(sp, rng2, 'H', int(need * grow), int(need * grow))
            rng2.set_state(st)
            MT = sample_matrix(sp, rng2, 'T', 0, int(need * grow), bsign=-1)
            assert MH.shape[1] == MT.shape[1]
            rc = rank_mod(np.vstack([MH, MT]), p)
            rH2 = rank_mod(MH, p)
            rT2 = rank_mod(MT, p)
            out['T_run%d' % run] = {'prime': p, 'seed': seed, 'fields': Mt.shape[0], 'columns': Mt.shape[1], 'rank': rt}
            out['combined_run%d' % run] = {'prime': p, 'rank_H': rH2, 'rank_T': rT2, 'rank_H_and_T': rc,
                                           'fields': MH.shape[0] + MT.shape[0], 'columns': MH.shape[1]}
            print(name, 'triples run', run, Mt.shape, 'rank', rt, 'combined', rc, '(H', rH2, 'T', rT2, ')', flush=True)
    return out


def sha_self():
    return hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()


if __name__ == '__main__':
    assert is_prime(P1) and is_prime(P2) and P1 < 2 ** 26
    if '--toy' in sys.argv:
        print('primes', PRIMES)
        print(json.dumps(checks('S3'), indent=1))
        print(json.dumps(ranks('S3'), indent=1))
    elif '--smoke' in sys.argv:
        # crash test of every code path; prints shapes only, never a value, a rank or a check result
        for name in ('S4', 'S5', 'CP2', 'S2xS2', 'S2xS3', 'S3xS3'):
            sp = Space(SPEC[name], Fr(3, 7), PRIMES[0])
            rng = np.random.RandomState(0)
            h = sp.rand_group(rng)
            Ks = [sp.conj(h, T) for T in sp.torus[:sp.m]]
            b, c, d = casimir_and_div(sp, Ks, sp.H_all, sp.n - 1)
            shapes = [len(b), c[0].shape, d[0].shape, sample_matrix(sp, rng, 'H', 4, 4).shape]
            if sp.n == 4:
                X = [sp.rand_alg(rng) % sp.p for _ in range(3)]
                shapes.append(sp.Hhat(X[0], X[1], X[2], -1).shape)
                shapes.append(sample_matrix(sp, rng, 'T', 0, 4).shape)
            if sp.n in (4, 5):
                shapes.append(sp.S_def(Ks, 0).shape)
            print('smoke', name, 'n', sp.n, 'm', sp.m, 'dim g', sp.dimg, shapes, flush=True)
    elif '--controls' in sys.argv:
        res = {'instrument_sha256': sha_self(), 'resume_tested': 'n/a - no checkpoint path', 'primes': list(PRIMES),
               'expected_false': ['every key starting with null_ (nulls that must fail)'], 'checks': {}}
        for name in ('S3', 'S4', 'S5', 'CP2', 'S2xS2', 'S2xS3', 'S3xS3'):
            t0 = time.time()
            res['checks'][name] = checks(name)
            print(name, json.dumps(res['checks'][name]), '%.0fs' % (time.time() - t0), flush=True)
        res['squashed_S2xS2'] = squashed_null()
        print('squashed', json.dumps(res['squashed_S2xS2']), flush=True)
        res['toy_S3_ranks'] = ranks('S3')
        json.dump(res, open(os.path.join(HERE, 'controls_span.json'), 'w'), indent=1)
    elif '--main' in sys.argv:
        names = [a for a in sys.argv[2:] if a in SPEC] or ['S4', 'CP2', 'S2xS2', 'S2xS3', 'S5', 'S3xS3']
        path = os.path.join(HERE, 'span_result.json')
        res = json.load(open(path)) if os.path.exists(path) else {'instrument_sha256': sha_self(), 'primes': list(PRIMES), 'objects': {}}
        assert res['instrument_sha256'] == sha_self(), 'instrument changed since the first result'
        for name in names:
            t0 = time.time()
            res['objects'][name] = ranks(name)
            res['objects'][name]['seconds'] = round(time.time() - t0, 1)
            json.dump(res, open(path, 'w'), indent=1)
    else:
        print(__doc__)
