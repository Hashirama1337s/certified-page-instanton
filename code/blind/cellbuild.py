"""Build the radial quadratic forms of one cell (coordinate calculus, exact).  See cellsym.py header for conventions.

Cell ansatz (U(1) case, G2 = G3): h = sum_A F_A(chi) d^j_{k_A m'}(theta) e^{i k_A psi + i m' phi} E_A, k_A = q - c_A,
basis E_A (coordinate symmetric products; sigma1 = dpsi + cos th dphi = 2 w1,
sigma_pm = e^{+-i psi}(dth -+ i sin th dphi) = 2(w2 +- i w3)):
  c=0 :  T1 = G0 dchi^2 - (G1/4) sigma1^2,  T2 = G0 dchi^2 + (G1/4) sigma1^2 - (G2/4) sigma_+ . sigma_-,  dchi.sigma1
  c=+1:  dchi.sigma_+, sigma1.sigma_+     c=-1: dchi.sigma_-, sigma1.sigma_-     c=+2: sigma_+^2   c=-2: sigma_-^2
(only components with |k_A| <= j are present; all are trace-free; checked).
Triaxial case (S2xS2, j = 0): all left-invariant symmetric tensors, 3 trace-free diagonal combinations + 6 off-diagonal.
Orbit integration: every frame component of a cell tensor (and of nabla h, Rm h) equals r(chi) d^j_{k' m'}(theta) at psi = 0
(left-invariant frame + Peter-Weyl); the code DIVIDES by the reference Wigner polynomial and checks EXACTLY that the quotient
is theta-independent, then uses the exact integral of |d~|^2 sin(theta).  Common factors (psi, phi ranges) are dropped.
Output: Q = int dchi vol U^* Kmat U,  N = int dchi vol F^* Mmat F,  U = (F_1..F_d, F_1'..F_d'),  vol = sqrt(G0 G1 G2 G3),
Q(h) = int |nabla h|^2 - 2 <Rm(h), h>,  Rm(h)_ab = R_acbd h^cd   (= <L h, h> when Ric = g, L = Delta_L - 2).
"""
import sympy as sp
from sympy import I, Rational as Rat
import pickle, sys, time, os
from cellsym import (rr, Bianchi, v, a_, b_, cth, sth, cp, sn, Eps, PSI0, gs, dgs, ddgs, igs, fs, dfs, D, canc, wig_v,
                     wig_norm, sym2)

_GEO = {}


def geo(u1):
    if u1 not in _GEO:
        gm = Bianchi(u1)
        fn = 'cells/riem_%s.pkl' % ('u1' if u1 else 'tri')
        if os.path.exists(fn):
            with open(fn, 'rb') as fh:
                gm.Rf = pickle.load(fh)
        else:
            gm.riemann_frame()
            with open(fn, 'wb') as fh:
                pickle.dump(gm.Rf, fh)
        _GEO[u1] = gm
    return _GEO[u1]


def basis_u1(G):
    """(name, psi-charge c, normal-plane weight w at chi=0, coordinate tensor).  nu_pm = dchi +- (i/2) rr sigma1
    = (theta0 +- i theta1)/sqrt(G0); smooth class at chi = 0: F ~ chi^|2q - w| x even; at chi = pi: |2q + w|."""
    dchi = sp.Matrix([1, 0, 0, 0])
    s1 = sp.Matrix([0, 1, 0, cth])
    sp_ = Eps * sp.Matrix([0, 0, 1, -I * sth])
    sm_ = (1 / Eps) * sp.Matrix([0, 0, 1, I * sth])
    nup = dchi + I * rr / 2 * s1
    num = dchi - I * rr / 2 * s1
    B = [('N++', 0, 2, sym2(nup, nup)), ('N--', 0, -2, sym2(num, num)),
         ('T2', 0, 0, G[0] * sym2(nup, num) - G[2] / 4 * sym2(sp_, sm_)),
         ('N+s+', 1, 1, sym2(nup, sp_)), ('N-s+', 1, -1, sym2(num, sp_)),
         ('N+s-', -1, 1, sym2(nup, sm_)), ('N-s-', -1, -1, sym2(num, sm_)),
         ('s+s+', 2, 0, sym2(sp_, sp_)), ('s-s-', -2, 0, sym2(sm_, sm_))]
    return B


def basis_tri(G, cof):
    d0, w1, w2, w3 = cof
    B = [('T1', 0, G[0] * sym2(d0, d0) - G[1] * sym2(w1, w1)),
         ('T2', 0, G[0] * sym2(d0, d0) + G[1] * sym2(w1, w1) - 2 * G[2] * sym2(w2, w2)),
         ('T3', 0, G[0] * sym2(d0, d0) + G[1] * sym2(w1, w1) + G[2] * sym2(w2, w2) - 3 * G[3] * sym2(w3, w3))]
    names = ['0', '1', '2', '3']
    for i in range(4):
        for k in range(i + 1, 4):
            B.append((names[i] + names[k], 0, sym2(cof[i], cof[k])))
    return B


def basis_tri2(G, cof):
    """S2xS2 j = 0 basis adapted at the chi = 0 bolt (w1 collapses; RP^3, normal angle alpha = psi):
    nu_pm = dchi +- (i/2) rr sigma1 (rr = sqrt(G1/G0)), sigma_pm = 2 (w2 +- i w3).  Smooth class at chi = 0:
    F ~ chi^|n| x even, n = c_tan - w.  Returns (name, |n| at chi=0, tensor)."""
    d0, w1, w2, w3 = cof
    s1 = 2 * w1
    spl = 2 * (w2 + I * w3); smi = 2 * (w2 - I * w3)
    nup = d0 + I * rr / 2 * s1; num = d0 - I * rr / 2 * s1
    tau = 2 * G[0] * (1 / G[2] - 1 / G[3])
    B = [('N++', 2, sym2(nup, nup)), ('N--', 2, sym2(num, num)),
         ('N+s+', 0, sym2(nup, spl)), ('N+s-', 2, sym2(nup, smi)), ('N-s+', 2, sym2(num, spl)), ('N-s-', 0, sym2(num, smi)),
         ('T2', 0, G[0] * sym2(nup, num) - G[2] * G[3] / (2 * (G[2] + G[3])) * sym2(spl, smi)),
         ('s+s+', 2, sym2(spl, spl) - tau * sym2(nup, num)), ('s-s-', 2, sym2(smi, smi) - tau * sym2(nup, num))]
    return B


_WREF = {}


VPTS = [Rat(1, 3), Rat(2, 5), Rat(3, 7)]   # v = tan(theta/4) sample points (theta in (0, pi): every d~ nonzero)


def quotient(coefs, j, mp, kcands):
    """coefs: per sample point v_p, the list of coefficients of a frame component at theta(v_p).  Find k' such that
    coef(v_p) / d~^j_{k' m'}(v_p) is the SAME for all three points (the component is r(chi) d~_{k'}, Peter-Weyl), return r."""
    if all(c == 0 for cl in coefs for c in cl):
        return None, None
    for kp in kcands:
        key = (j, kp, mp)
        if key not in _WREF:
            _WREF[key] = wig_v(j, kp, mp)[0]
        refs = [_WREF[key].subs(v, vp) for vp in VPTS]
        if any(r == 0 for r in refs):
            continue
        rs = [[canc(c / refs[p]) for c in coefs[p]] for p in range(len(VPTS))]
        ok = all(canc(rs[0][x] - rs[p][x]) == 0 for p in range(1, len(VPTS)) for x in range(len(rs[0])))
        if ok:
            if all(o == 0 for o in rs[0]):
                return None, None
            return kp, rs[0]
    raise RuntimeError('frame component not proportional to a single Wigner function')


def build(kind, j, q=None, mp=None, scalar=False, verbose=True):
    t0 = time.time()
    j = sp.nsimplify(j)
    u1 = (kind == 'u1')
    n0abs = None
    gm = geo(u1)
    G = gm.G
    Y, w, cj = gm.frame()
    if mp is None:
        mp = j
    mp = sp.nsimplify(mp)
    ks_all = [-j + i for i in range(int(2 * j) + 1)]
    if scalar:
        comps = [('s', 0, None)]
        wts = [0]
        kk = [q if u1 else 0]
        if u1:
            assert abs(q) <= j
    elif u1:
        comps = [(c[0], c[1], c[3]) for c in basis_u1(G) if abs(q - c[1]) <= j]
        wts = [c[2] for c in basis_u1(G) if abs(q - c[1]) <= j]
        kk = [q - c[1] for c in comps]
    elif kind == 'tri2':
        assert j == 0
        b2 = basis_tri2(G, gm.cof)
        comps = [(c[0], 0, c[2]) for c in b2]
        kk = [0] * len(comps)
        wts = None
        n0abs = [c[1] for c in b2]
    else:
        assert j == 0
        comps = basis_tri(G, gm.cof)
        kk = [0] * len(comps)
        wts = None
    d = len(comps)
    F = list(fs[:d]); DF = list(dfs[:d])
    Phi = [wig_v(j, kk[i], mp)[0] * Eps ** kk[i] for i in range(d)]
    if verbose:
        print('cell', kind, 'j', j, 'q', q, 'mp', mp, 'scalar', scalar, 'components', [c[0] for c in comps], 'k', kk,
              flush=True)
    U = F + DF
    nU = 2 * d

    def to_lin(e):
        out = []
        for vp in VPTS:
            ep = sp.expand(sp.sympify(e).subs(v, vp))
            out.append([sp.expand(ep.coeff(s)) for s in U])
        return out

    Ntab = {}

    def NN(kp):
        if kp not in Ntab:
            Ntab[kp] = wig_norm(j, kp, mp)
        return Ntab[kp]

    Kmat = sp.zeros(nU, nU)
    Mmat = sp.zeros(d, d)
    if scalar:
        u = F[0] * Phi[0]
        du = [D(u, l, mp).subs(PSI0) for l in range(4)]
        for A in range(4):
            e = sum(Y[A][l] * du[l] for l in range(4))
            kp, qs = quotient(to_lin(e), j, mp, ks_all)
            if kp is None: continue
            for x in range(nU):
                for y in range(nU):
                    if qs[x] != 0 and qs[y] != 0:
                        Kmat[x, y] += w[A] * NN(kp) * sp.conjugate(qs[x]) * qs[y]
        kp, qs = quotient(to_lin(u.subs(PSI0)), j, mp, ks_all)
        Mmat[0, 0] = NN(kp) * sp.conjugate(qs[0]) * qs[0]
    else:
        h = sp.zeros(4, 4)
        for i in range(d):
            h += F[i] * Phi[i] * comps[i][2]
        tr = canc(sp.expand(sum(gm.gi[m, n] * h[m, n] for m in range(4) for n in range(4)).subs(PSI0)))
        tr = canc(tr.subs({igs[i]: 1 / gs[i] for i in range(4)}).subs(rr, sp.sqrt(gs[1] / gs[0])))
        assert tr == 0, tr
        dh = [h.applyfunc(lambda e: D(e, l, mp)) for l in range(4)]
        h0 = h.subs(PSI0)
        Gam0 = [[[gm.Gam[s][m][n].subs(PSI0) for n in range(4)] for m in range(4)] for s in range(4)]
        nab = [[[0] * 4 for _ in range(4)] for _ in range(4)]
        for l in range(4):
            for m in range(4):
                for n in range(m, 4):
                    e = dh[l][m, n].subs(PSI0)
                    for s in range(4):
                        if Gam0[s][l][m] != 0:
                            e -= Gam0[s][l][m] * h0[s, n]
                        if Gam0[s][l][n] != 0:
                            e -= Gam0[s][l][n] * h0[m, s]
                    nab[l][m][n] = e; nab[l][n][m] = e
        if verbose:
            print('  nabla h done %.1fs' % (time.time() - t0), flush=True)
        rows = {}
        for A in range(4):
            T2 = [[sum(Y[A][l] * nab[l][m][n] for l in range(4) if Y[A][l] != 0) for n in range(4)] for m in range(4)]
            for B in range(4):
                for C in range(B, 4):
                    e = sum(Y[B][m] * Y[C][n] * T2[m][n] for m in range(4) for n in range(4)
                            if Y[B][m] != 0 and Y[C][n] != 0)
                    kp, qs = quotient(to_lin(e), j, mp, ks_all)
                    if kp is None: continue
                    rows[(A, B, C)] = (kp, qs, 1 if B == C else 2)
        if verbose:
            print('  frame components of nabla h: %d nonzero, %.1fs' % (len(rows), time.time() - t0), flush=True)
        for (A, B, C), (kp, qs, mult) in rows.items():
            W = w[A] * w[B] * w[C] * NN(kp) * mult
            nz = [x for x in range(nU) if qs[x] != 0]
            for x in nz:
                cx = sp.conjugate(qs[x])
                for y in nz:
                    Kmat[x, y] += W * cx * qs[y]
        hf = {}
        for A in range(4):
            for B in range(4):
                e = sum(Y[A][m] * Y[B][n] * h0[m, n] for m in range(4) for n in range(4) if Y[A][m] != 0 and Y[B][n] != 0)
                hf[(A, B)] = to_lin(e)
        Rf = gm.Rf
        for A in range(4):
            for B in range(A, 4):
                kp, qh = quotient(hf[(A, B)], j, mp, ks_all)
                Rh = [[0] * nU for _ in VPTS]
                for C in range(4):
                    for Dd in range(4):
                        r = Rf[(A, C, B, Dd)]
                        if r == 0: continue
                        hc = hf[(cj[C], cj[Dd])]
                        for p in range(len(VPTS)):
                            for x in range(nU):
                                if hc[p][x] != 0:
                                    Rh[p][x] += w[C] * w[Dd] * r * hc[p][x]
                kr, qr = quotient([[sp.expand(x) for x in Rp] for Rp in Rh], j, mp, ks_all)
                mult = 1 if A == B else 2
                if kp is not None:
                    Wm_ = w[A] * w[B] * NN(kp) * mult
                    for x in range(d):
                        for y in range(d):
                            if qh[x] != 0 and qh[y] != 0:
                                Mmat[x, y] += Wm_ * sp.conjugate(qh[x]) * qh[y]
                if kr is not None:
                    assert kp is not None and kr == kp, (A, B, kp, kr)
                    for x in range(d):
                        for y in range(d):
                            if qh[x] != 0 and qr[y] != 0:
                                Kmat[x, y] += -2 * Wm_ * sp.conjugate(qh[x]) * qr[y]
    Kmat = Kmat.applyfunc(lambda e: sp.factor(canc(e)))
    Mmat = Mmat.applyfunc(lambda e: sp.factor(canc(e)))
    herm = (Kmat - Kmat.H).applyfunc(canc) == sp.zeros(nU, nU)
    if verbose:
        print('  done %.1fs; Kmat Hermitian: %s' % (time.time() - t0, herm), flush=True)
    return dict(kind=kind, j=j, q=q, mp=mp, scalar=scalar, names=[c[0] for c in comps], k=kk, w=wts, n0abs=n0abs, Kmat=Kmat, Mmat=Mmat,
                herm=herm)


def tagname(kind, j, q, mp, scalar):
    f = lambda x: str(x).replace('/', '_').replace('-', 'm')
    return '%s_j%s_q%s_m%s%s' % (kind, f(j), f(q), f(mp), '_s' if scalar else '')


if __name__ == '__main__':
    kind = sys.argv[1]; j = sp.nsimplify(sys.argv[2]); q = sp.nsimplify(sys.argv[3]) if sys.argv[3] != 'x' else None
    mp = sp.nsimplify(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4] != 'd' else None
    scalar = len(sys.argv) > 5 and sys.argv[5] == 's'
    out = build(kind, j, q, mp, scalar)
    tag = tagname(kind, j, q, out['mp'], scalar)
    with open('cells/%s.pkl' % tag, 'wb') as fh:
        pickle.dump(out, fh)
    print('saved', tag, flush=True)
