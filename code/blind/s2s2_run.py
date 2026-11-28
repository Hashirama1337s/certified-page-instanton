"""S2xS2 (Page eq. 25) j = 0 control through the same certificate code.
 1. exact eigenfunction h = g_{S^2_1} - g_{S^2_2} (derived in NOTES-BL.md) in the chi=0-adapted basis; check EXACTLY
    (flint rational functions in u = tan(chi/4)) that L F = -2 M F;
 2. exact basis change R at the junction chi_J (u = 1/3 <-> u' = tan((pi-chi_J)/4) = 1/2);
 3. Riccati index certificate (ric3) with the mirror half and R:  lambda_2 >= rho;
 4. Lehmann bound (lehmann.bounds) with the exact eigenfunction as the single trial function.
Usage: s2s2_run.py sweep | cert rho mup"""
import sys, json, pickle, time
from fractions import Fraction
import numpy as np, sympy as sp
import prep_s2s2
from ratfun import CR, T, ONE, ZERO
from flint import arb, acb, acb_mat, ctx

D = pickle.load(open('cells/prep_tri2_S2S2.pkl', 'rb'))
d = D['d']
names = D['names']


def exact_eigen_check():
    out = prep_s2s2.prep()
    Kv, M = out['Kv_cr'], out['M_cr']
    G, rrv, vol, cosx, sh, ch = prep_s2s2.profile()
    i_ = CR(ZERO, ONE, ONE)
    F = [CR(ZERO)] * d
    idx = {n: k for k, n in enumerate(names)}
    half_i = (2 * i_).inv()
    F[idx['N+s+']] = half_i * (ch + 1); F[idx['N+s-']] = half_i * (ch - 1)
    F[idx['N-s+']] = half_i * (CR.const(1) - ch); F[idx['N-s-']] = half_i * (CR.const(-1) - ch)
    dF = [f.dchi() for f in F]
    P = [[Kv[d + a][d + b] for b in range(d)] for a in range(d)]
    B = [[Kv[d + a][b] for b in range(d)] for a in range(d)]
    BH = [[Kv[a][d + b] for b in range(d)] for a in range(d)]
    C = [[Kv[a][b] for b in range(d)] for a in range(d)]
    flux = [sum((P[a][b] * dF[b] + B[a][b] * F[b] for b in range(d)), CR(ZERO)) for a in range(d)]
    LF = [CR.const(-1) * flux[a].dchi() + sum((BH[a][b] * dF[b] + C[a][b] * F[b] for b in range(d)), CR(ZERO))
          for a in range(d)]
    res = [LF[a] + 2 * sum((M[a][b] * F[b] for b in range(d)), CR(ZERO)) for a in range(d)]
    exact = all(r.iszero() for r in res)
    # null: the other relative sign (b = -4) must NOT be an eigenfunction
    F2 = list(F)
    F2[idx['N+s-']] = half_i * (ch + 1) * CR.const(1); F2[idx['N+s+']] = half_i * (ch - 1)
    F2[idx['N-s-']] = half_i * (CR.const(1) - ch); F2[idx['N-s+']] = half_i * (CR.const(-1) - ch)
    dF2 = [f.dchi() for f in F2]
    flux2 = [sum((P[a][b] * dF2[b] + B[a][b] * F2[b] for b in range(d)), CR(ZERO)) for a in range(d)]
    LF2 = [CR.const(-1) * flux2[a].dchi() + sum((BH[a][b] * dF2[b] + C[a][b] * F2[b] for b in range(d)), CR(ZERO))
           for a in range(d)]
    res2 = [LF2[a] + 2 * sum((M[a][b] * F2[b] for b in range(d)), CR(ZERO)) for a in range(d)]
    null_fails = not all(r.iszero() for r in res2)
    return exact, null_fails


def basis_mats(u, mirror=False):
    """basis tensors (4x4 symmetric, coframe dchi, w1, w2, w3) at the point with u = tan(chi/4)."""
    u = sp.Rational(u)
    shv = 2 * u / (1 + u**2); chv = (1 - u**2) / (1 + u**2)
    G0, G1, G2, G3 = sp.Rational(1, 2), 8 * shv**2, 8 * chv**2, sp.Integer(8)
    rr_ = 4 * shv
    I = sp.I
    d0 = sp.Matrix([1, 0, 0, 0]); w1 = sp.Matrix([0, 1, 0, 0]); w2 = sp.Matrix([0, 0, 1, 0]); w3 = sp.Matrix([0, 0, 0, 1])
    s1 = 2 * w1; spl = 2 * (w2 + I * w3); smi = 2 * (w2 - I * w3)
    nup = d0 + I * rr_ / 2 * s1; num = d0 - I * rr_ / 2 * s1
    sym = lambda a, b: (a * b.T + b * a.T) / 2
    tau = 2 * G0 * (1 / G2 - 1 / G3)
    E = [sym(nup, nup), sym(num, num), sym(nup, spl), sym(nup, smi), sym(num, spl), sym(num, smi),
         G0 * sym(nup, num) - G2 * G3 / (2 * (G2 + G3)) * sym(spl, smi),
         sym(spl, spl) - tau * sym(nup, num), sym(smi, smi) - tau * sym(nup, num)]
    if mirror:
        # (iota^-1)^*: dchi -> -dchi, w1 -> -w2, w2 -> w1, w3 -> w3 ; coefficient vector (a0,a1,a2,a3) -> (-a0, a2, -a1, a3)
        Pm = sp.Matrix([[-1, 0, 0, 0], [0, 0, 1, 0], [0, -1, 0, 0], [0, 0, 0, 1]])
        E = [Pm * e * Pm.T for e in E]
    return E


def junction_R():
    A = basis_mats(sp.Rational(1, 3))                  # basis A at chi_J (u = 1/3)
    Bm = basis_mats(sp.Rational(1, 2), mirror=True)    # basis B at chi_J = pushforward of A at pi - chi_J (u' = 1/2)
    idx = [(i, k) for i in range(4) for k in range(i, 4)]
    Amat = sp.Matrix([[e[i, k] for e in A] for (i, k) in idx])
    R = sp.zeros(d, d)
    for kk, e in enumerate(Bm):
        rhs = sp.Matrix([e[i, k] for (i, k) in idx])
        sol, params = Amat.gauss_jordan_solve(rhs)
        assert len(params) == 0
        R[:, kk] = sol.applyfunc(sp.nsimplify)
        assert (Amat * R[:, kk] - rhs).applyfunc(sp.simplify) == sp.zeros(len(idx), 1)
    return R


def R_acb(R):
    out = []
    for i in range(d):
        row = []
        for k in range(d):
            re, im = sp.re(R[i, k]), sp.im(R[i, k])
            re = sp.Rational(re); im = sp.Rational(im)
            row.append(acb(arb(int(re.p)) / int(re.q), arb(int(im.p)) / int(im.q)))
        out.append(row)
    return out


LEGS = ([(0, 0.05, Fraction(1, 3))], [(1, 0.05, Fraction(1, 2))])

if __name__ == '__main__':
    import ric2, ric3
    R = junction_R()
    Rf = np.array(R.evalf(30).tolist(), dtype=complex)
    if sys.argv[1] == 'sweep':
        ric2.SMAX[0] = 3000.0
        for mup in [float(x) for x in sys.argv[2].split(',')]:
            B = ric2.build(D, mup - 0.3, mup, verbose=False, legs=LEGS, Rmat=Rf)
            print("mu'=%.3f restarts L %d R %d junction %s r=%d" % (mup, len(B['left'][1]), len(B['right'][1]),
                  np.array2string(B['wJ'], precision=3), B['r']), flush=True)
        sys.exit()
    rho, mup = float(sys.argv[2]), float(sys.argv[3])
    t0 = time.time()
    exact, nullf = exact_eigen_check()
    print('exact eigenfunction L F = -2 M F:', exact, '; null (wrong relative sign) fails:', nullf, flush=True)
    rep = ric3.certify(D, rho, mup, legs=LEGS, R=R_acb(R), Rf=Rf)
    # Lehmann with the exact eigenfunction: a0 = -2 a1, a2 = 4 a1 exactly (normalise a1 = 1)
    from lehmann import bounds
    ctx.prec = 200
    a0 = acb_mat([[acb(-2)]]); a1 = acb_mat([[acb(1)]]); a2 = acb_mat([[acb(4)]])
    X = acb_mat([[acb(1)]])
    ritzv, lows, _ = bounds(a0, a1, a2, X, rho)
    res = dict(exact_eigenfunction=exact, null_sign_fails=nullf, riccati=rep, enclosure=[float(lows[0].lower()),
               float(ritzv[0].upper())], enclosure_str=[lows[0].str(20), ritzv[0].str(20)], seconds=time.time() - t0)
    print(json.dumps(res, default=str))
    json.dump(res, open('../results/s2s2_control.json', 'w'), indent=1, default=str)
