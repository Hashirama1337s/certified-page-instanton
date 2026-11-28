"""Stage 2 (exact, flint): substitute a metric profile into a symbolic cell; produce per-half RatData (see ratfun.py).
half 0: s = t = tan(chi/2) in [0,1] (chi in [0, pi/2]); half 1: s = cot(chi/2) in [0,1] (chi in [pi/2, pi]).
For each half:
  vol, cosx, Mh = M/vol, Kv = vol*Kmat (2d x 2d, U = (F, F')), M = vol*Mmat,
  per component A: p_A = sin(chi/2)^|n0_A| cos(chi/2)^|npi_A| and g_A[m] (m = 0,1,2; d-vectors) with
     (L F)/vol = g0 T_k(cos chi) + g1 T_k'(cos chi) + g2 T_k''(cos chi)   for F = p_A T_k(cos chi) e_A,
     L F = -(P F' + B F)' + B^H F' + C F,   ' = d/dchi.
Exact arithmetic in Q[t, n] (n = nu symbol); coefficients finally reduced modulo nu's quartic (irreducible, checked)."""
import sympy as sp, pickle, sys, time
from flint import fmpq_poly
from radial import load
from cellsym import gs, dgs, ddgs, rr
from ratfun import CR, T, N, ONE, ZERO, CTX, QN, from_sympy, ratdata

HALF = sp.Rational(1, 2)


def profile_cr(metric):
    c = CR(ONE - T * T, ZERO, ONE + T * T)
    s = CR(2 * T, ZERO, ONE + T * T)
    s2h = CR(T * T, ZERO, ONE + T * T)
    c2h = CR(ONE, ZERO, ONE + T * T)
    n = CR(N)
    if metric == 'Page':
        K = (CR.const(3) + 3 * n * n) / (CR.const(3) + n * n)
        U = CR.const(1) - 2 * n * n * s * s / ((CR.const(3) + n * n) * (CR.const(1) - n * n * c * c))
        G2 = K * (n.inv() - n * c * c)
        G = [K / U, K * U * s * s, G2, G2]
        rrv = U * s
        vol = K * K * s * (n.inv() - n * c * c)
    elif metric == 'S2S2':
        G = [CR.const(HALF), 8 * s2h, 8 * c2h, CR.const(8)]
        rrv = None
        vol = 8 * s
    elif metric == 'S4':
        G = [CR.const(3), 3 * s * s, 3 * s * s, 3 * s * s]; rrv = s; vol = 9 * s * s * s
    elif metric == 'CP2':
        G = [CR.const(sp.Rational(3, 2)), CR.const(sp.Rational(3, 2)) * s * s, 6 * s2h, 6 * s2h]; rrv = s
        vol = 9 * s * s2h
    else:
        raise ValueError(metric)
    return G, rrv, vol, c, s


def prep(tag, metric, verbose=True):
    t0 = time.time()
    cell = load(tag)
    d = cell['Mmat'].shape[0]
    G, rrv, vol, cosx, sinx = profile_cr(metric)
    # exact identity checks of the profile: vol^2 = G0 G1 G2 G3, rr^2 = G1/G0
    chk = vol * vol - G[0] * G[1] * G[2] * G[3]
    assert chk.iszero(), 'vol identity'
    if rrv is not None:
        assert (rrv * rrv - G[1] / G[0]).iszero(), 'rr identity'
    env = {}
    for i in range(4):
        env[gs[i]] = G[i]; d1 = G[i].dchi(); env[dgs[i]] = d1; env[ddgs[i]] = d1.dchi()
    if rrv is not None:
        env[rr] = rrv
    Kv = [[from_sympy(cell['Kmat'][i, k], env) * vol for k in range(2 * d)] for i in range(2 * d)]
    M = [[from_sympy(cell['Mmat'][i, k], env) * vol for k in range(d)] for i in range(d)]
    if verbose: print('substituted %.1fs' % (time.time() - t0), flush=True)
    # Hermitian check (exact)
    for i in range(2 * d):
        for k in range(2 * d):
            assert (Kv[i][k] - Kv[k][i].conj()).iszero(), ('Kv not Hermitian', i, k)
    P = [[Kv[d + i][d + k] for k in range(d)] for i in range(d)]
    B = [[Kv[d + i][k] for k in range(d)] for i in range(d)]
    BH = [[Kv[i][d + k] for k in range(d)] for i in range(d)]
    C = [[Kv[i][k] for k in range(d)] for i in range(d)]
    q = cell['q'] if cell['q'] is not None else 0
    if cell['scalar']:
        n0 = [abs(2 * q)]; npi = [abs(2 * q)]
    elif cell['w'] is not None:
        n0 = [abs(2 * q - wa) for wa in cell['w']]; npi = [abs(2 * q + wa) for wa in cell['w']]
    else:
        n0 = npi = None
    out = dict(tag=tag, metric=metric, d=d, names=cell['names'], n0=n0, npi=npi, halves=[])
    comps = []
    if n0 is not None:
        W = [[P[i][k].dchi() + B[i][k] - BH[i][k] for k in range(d)] for i in range(d)]
        V = [[C[i][k] - B[i][k].dchi() for k in range(d)] for i in range(d)]
        vinv = vol.inv()
        for A in range(d):
            a0, b0 = int(n0[A]), int(npi[A])
            assert (a0 + b0) % 2 == 0
            p = CR(T ** a0 if a0 else ONE, ZERO, (ONE + T * T) ** ((a0 + b0) // 2) if a0 + b0 else ONE)
            p1 = p.dchi(); p2 = p1.dchi()
            c0 = [CR.const(-1) * P[r][A] * p2 - W[r][A] * p1 + V[r][A] * p for r in range(d)]
            c1 = [CR.const(-2) * P[r][A] * p1 - W[r][A] * p for r in range(d)]
            c2 = [CR.const(-1) * P[r][A] * p for r in range(d)]
            e1 = [CR.const(-1) * (c1[r] * sinx + c2[r] * cosx) for r in range(d)]
            e2 = [c2[r] * sinx * sinx for r in range(d)]
            g = [[x * vinv for x in c0], [x * vinv for x in e1], [x * vinv for x in e2]]
            comps.append(dict(a0=a0, b0=b0, p=p, g=g))
            if verbose: print('  component', A, cell['names'][A], 'classes', a0, b0, '%.1fs' % (time.time() - t0), flush=True)
    Mh = [[M[i][k] * vol.inv() for k in range(d)] for i in range(d)]
    for half in (0, 1):
        H = {}
        H['vol'] = ratdata(vol, half)
        H['cosx'] = ratdata(cosx, half)
        H['Mh'] = [[ratdata(Mh[i][k], half) for k in range(d)] for i in range(d)]
        H['Kv'] = [[ratdata(Kv[i][k], half) for k in range(2 * d)] for i in range(2 * d)]
        H['M'] = [[ratdata(M[i][k], half) for k in range(d)] for i in range(d)]
        if comps:
            H['p'] = [ratdata(c['p'], half) for c in comps]
            H['g'] = [[[ratdata(c['g'][m][r], half) for r in range(d)] for m in range(3)] for c in comps]
        bad = []
        def chk(rd, label):
            if rd['zero']: return
            if rd['shift'] < 0 or len(rd['den'][0]) == 0:
                bad.append((label, rd['shift']))
        if comps:
            for A in range(d):
                for m in range(3):
                    for r in range(d):
                        chk(H['g'][A][m][r], ('g', A, m, r))
                chk(H['p'][A], ('p', A))
        for i in range(d):
            for k in range(d):
                chk(H['Mh'][i][k], ('Mh', i, k))
        H['bad'] = bad
        H['Kv_shift'] = [[None if x['zero'] else x['shift'] for x in row] for row in H['Kv']]
        H['M_shift'] = [[None if x['zero'] else x['shift'] for x in row] for row in H['M']]
        out['halves'].append(H)
        if verbose:
            print('half', half, 'non-analytic at bolt:', bad, '%.1fs' % (time.time() - t0), flush=True)
            print('   Kv shifts:', H['Kv_shift'])
            print('   M shifts:', H['M_shift'])
    return out


if __name__ == '__main__':
    print('quartic irreducible over Q:', len(QN.factor()[1]) == 1 and QN.factor()[1][0][1] == 1)
    tag, metric = sys.argv[1], sys.argv[2]
    out = prep(tag, metric)
    with open('cells/prep_%s_%s.pkl' % (tag, metric), 'wb') as fh:
        pickle.dump(out, fh)
    print('saved prep', tag, metric)
