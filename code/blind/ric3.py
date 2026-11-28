"""Riccati index certificate, version 3 (rigorous; the one used for the results).

Same statement as riccati.py: for Hermitian S, piecewise C^1 with jumps J_k = S(x_k-) - S(x_k+),
   Q(F) - mu N(F) = int U^* W U + sum_k F(x_k)^* J_k F(x_k),   W = [[C - mu M - S', B^H - S], [B - S, P]],
and W >= 0 everywhere  =>  lambda_{r+1} >= mu,  r = sum of negative inertias of the J_k.
Interior panels (s >= s0 > 0, away from the bolts):  W >= 0  <=>  P > 0 and the Riccati defect
   Sigma = C - mu M - S' - (B^H - S) P^{-1} (B - S) >= 0      (block LDL^T; P is diagonal here, asserted).
Sigma is checked with a rigorous Taylor model at the panel midpoint m (order k, exact series arithmetic in arb) plus a
Cauchy-estimate tail on the circle |s - m| = R (all denominators certified zero-free on the disk), so the huge
cancelling terms near Riccati poles (|S| ~ 3000) do not destroy the check.
End panels [0, s0]: scaled Lipschitz check of riccati_verify.check_panel (structured end-panel S).
Construction (float): ric2.build (left run 0 -> chi_J, right run pi -> chi_J, rank-one restarts at |S| = Smax)."""
import numpy as np, pickle, sys, time, json
from flint import arb, acb, acb_series, ctx
import ric2
from riccati import Verifier, ex, herm_exact, chol_pd, cheb_coeffs, cheb_eval, unpack
from riccati_verify import Piece, check_panel

ctx.prec = 160
KORD = 14


def ser(c, k):
    return acb_series([c] + [acb(0)] * (k - 1), prec=k) if False else acb_series([c], prec=k)


def rf_eval(rf, s):
    """RF value at s (acb, or acb_series): s^shift num/den."""
    if rf.zero:
        return acb(0)
    a = acb(0) if not isinstance(s, acb_series) else acb_series([acb(0)])
    for c in reversed(rf.num):
        a = a * s + c
    b = acb(0) if not isinstance(s, acb_series) else acb_series([acb(0)])
    for c in reversed(rf.den):
        b = b * s + c
    k = rf.shift
    if k >= 0:
        sk = s ** k if k > 0 else 1
    else:
        sk = 1 / (s ** (-k))
    return sk * a / b


def den_ok(rf, ball):
    if rf.zero:
        return True
    b = acb(0)
    for c in reversed(rf.den):
        b = b * ball + c
    return not b.contains(0)


def gauss_solve(A, Bm, d):
    """solve A X = Bm (entries acb or acb_series) by Gauss-Jordan without pivoting; A is a Gram-type positive matrix
    (nonzero pivots); a pivot ball containing 0 makes the division non-finite and the panel check fails."""
    A = [row[:] for row in A]; X = [row[:] for row in Bm]
    for c in range(d):
        inv = 1 / A[c][c]
        for k in range(d):
            A[c][k] = A[c][k] * inv
        for k in range(len(X[c])):
            X[c][k] = X[c][k] * inv
        for r_ in range(d):
            if r_ == c:
                continue
            f = A[r_][c]
            for k in range(d):
                A[r_][k] = A[r_][k] - f * A[c][k]
            for k in range(len(X[r_])):
                X[r_][k] = X[r_][k] - f * X[c][k]
    return X


class TaylorCheck:
    def __init__(self, D, half, mu):
        self.V = Verifier(D, half, mu)
        self.d = D['d']; self.mu = arb(mu); self.sgn = 1 if half == 0 else -1
        self.jf = D.get('jacfac', 2)
        H = self.V.H
        d = self.d
        self.pdiag = all(H.Kv[d + i][d + k].zero for i in range(d) for k in range(d) if i != k)
        self.rfs = [H.Kv[i][k] for i in range(2 * d) for k in range(2 * d)] + [H.M[i][k] for i in range(d) for k in range(d)]

    def sigma(self, s, piece):
        """Sigma(s) (list of lists) for s an acb or acb_series; also P diagonal."""
        d = self.d; H = self.V.H
        if isinstance(s, acb_series):
            x = (2 * s - (piece.A + piece.B)) / (piece.B - piece.A)
        else:
            x = (2 * s - (piece.A + piece.B)) / (piece.B - piece.A)
        fac = arb(2) / (piece.B - piece.A)
        S = [[None] * d for _ in range(d)]; Sp = [[None] * d for _ in range(d)]
        for i in range(d):
            for k in range(d):
                v, dv, _ = cheb_eval(piece.cs[i][k], x)
                S[i][k] = v
                Sp[i][k] = self.sgn * (1 + s * s) / self.jf * (dv * fac)
        C = [[rf_eval(H.Kv[i][k], s) for k in range(d)] for i in range(d)]
        BH = [[rf_eval(H.Kv[i][d + k], s) for k in range(d)] for i in range(d)]
        B = [[rf_eval(H.Kv[d + i][k], s) for k in range(d)] for i in range(d)]
        Pd = [rf_eval(H.Kv[d + i][d + i], s) for i in range(d)]
        M = [[rf_eval(H.M[i][k], s) for k in range(d)] for i in range(d)]
        L = [[BH[i][k] - S[i][k] for k in range(d)] for i in range(d)]
        R = [[B[i][k] - S[i][k] for k in range(d)] for i in range(d)]
        if self.pdiag:
            PR = [[R[l][k] / Pd[l] for k in range(d)] for l in range(d)]
        else:
            Pm = [[rf_eval(H.Kv[d + i][d + k], s) for k in range(d)] for i in range(d)]
            PR = gauss_solve(Pm, R, d)
        Sig = [[None] * d for _ in range(d)]
        for i in range(d):
            for k in range(d):
                acc = C[i][k] - self.mu * M[i][k] - Sp[i][k]
                for l in range(d):
                    acc = acc - L[i][l] * PR[l][k]
                Sig[i][k] = acc
        return Sig, Pd

    def check(self, lo, hi, piece):
        d = self.d
        m = (arb(lo) + arb(hi)) / 2; h = (hi - lo) / 2 * (1 + 1e-9) + 1e-15
        R = min(5 * h, 0.5 * lo)
        if R <= h * 1.5:
            return False, 'R too small'
        disk = acb(arb(float((lo + hi) / 2), R * 1.0001), arb(0, R * 1.0001))
        for rf in self.rfs:
            if not den_ok(rf, disk):
                return False, 'denominator zero in disk'
        for i in range(d):                       # 1/P is used: P's numerator must be zero-free on the disk too
            rf = self.V.H.Kv[d + i][d + i]
            a = acb(0)
            for c in reversed(rf.num):
                a = a * disk + c
            if a.contains(0):
                return False, 'P zero in disk'
        old = ctx.cap
        ctx.cap = KORD + 1
        tau = acb_series([acb(m), acb(1)], prec=KORD + 1)
        Sig, Pd = self.sigma(tau, piece)
        ctx.cap = old
        coef = [[(Sig[i][k].coeffs() + [acb(0)] * (KORD + 1))[:KORD + 1] if isinstance(Sig[i][k], acb_series)
                 else [Sig[i][k]] + [acb(0)] * KORD for k in range(d)] for i in range(d)]
        S0 = [[coef[i][k][0] for k in range(d)] for i in range(d)]
        dg = [float(S0[i][i].real.mid()) for i in range(d)]
        if min(dg) <= 0:
            return False, 'Sigma_0 diag not positive'
        E = [arb(float(1 / np.sqrt(x))) for x in dg]
        Sf = np.array([[complex(float((S0[i][k] * E[i] * E[k]).real.mid()), float((S0[i][k] * E[i] * E[k]).imag.mid()))
                        for k in range(d)] for i in range(d)])
        lm = np.linalg.eigvalsh((Sf + Sf.conj().T) / 2).min()
        if lm <= 0:
            return False, 'Sigma_0 not PD'
        sig = arb(float(0.9 * lm))
        if not chol_pd([[S0[i][k] * E[i] * E[k] - (sig if i == k else 0) for k in range(d)] for i in range(d)], d):
            return False, 'cholesky'
        poly = 0.0
        for j in range(1, KORD + 1):
            nrm = 0.0
            for i in range(d):
                for k in range(d):
                    x = abs(coef[i][k][j] * E[i] * E[k])
                    u = float(x.mid() + x.rad()); nrm += u * u
            poly += np.sqrt(nrm) * h ** j
        # tail via Cauchy estimates on |s - m| = R  (cover the circle by 32 balls)
        nb = 32
        Mx = np.zeros((d, d))
        for l in range(nb):
            th = 2 * np.pi * (l + 0.5) / nb
            z = acb(arb(float((lo + hi) / 2 + R * np.cos(th)), R * np.pi / nb * 1.6),
                    arb(float(R * np.sin(th)), R * np.pi / nb * 1.6))
            Sz, _ = self.sigma(z, piece)
            for i in range(d):
                for k in range(d):
                    x = abs(Sz[i][k] * E[i] * E[k])
                    u = float(x.mid() + x.rad())
                    if not np.isfinite(u):
                        return False, 'tail infinite'
                    Mx[i, k] = max(Mx[i, k], u)
        q = h / R
        tail = np.sqrt((Mx ** 2).sum()) * q ** (KORD + 1) / (1 - q)
        okS = float(sig.lower()) > (poly + tail) * (1 + 1e-9)   # RELEASE FIX 2026-11-28: slack for the float sum poly + tail
        # P > 0 on the panel
        ball = acb(arb(float((lo + hi) / 2), h * 1.000001))
        if self.pdiag:
            Pb = [rf_eval(self.V.H.Kv[d + i][d + i], ball) for i in range(d)]
            okP = all(p.real > 0 for p in Pb)
        else:
            # P(mid) - sig I PD (equilibrated, arb Cholesky) and Lipschitz bound of P on the panel
            Pm = [[rf_eval(self.V.H.Kv[d + i][d + k], acb(m)) for k in range(d)] for i in range(d)]
            Pdd = [[self.V.H.Kv[d + i][d + k].deriv(ball) if not self.V.H.Kv[d + i][d + k].zero else acb(0)
                    for k in range(d)] for i in range(d)]
            Ep = [arb(float(1 / np.sqrt(float(Pm[i][i].real.mid())))) for i in range(d)]
            Pf = np.array([[complex(float((Pm[i][k] * Ep[i] * Ep[k]).real.mid()), float((Pm[i][k] * Ep[i] * Ep[k]).imag.mid()))
                            for k in range(d)] for i in range(d)])
            lp = np.linalg.eigvalsh((Pf + Pf.conj().T) / 2).min()
            sp_ = arb(float(0.9 * lp))
            okP = bool(lp > 0) and chol_pd([[Pm[i][k] * Ep[i] * Ep[k] - (sp_ if i == k else 0) for k in range(d)]
                                            for i in range(d)], d)
            if okP:
                nrm = 0.0
                for i in range(d):
                    for k in range(d):
                        x = abs(Pdd[i][k] * Ep[i] * Ep[k]); u = float(x.mid() + x.rad()); nrm += u * u
                okP = float(sp_.lower()) > h * np.sqrt(nrm)
        return bool(okS and okP), ('sig %.3e poly %.3e tail %.3e' % (float(sig.mid()), poly, tail))


def verify_run3(D, mu, segs, jumps, endpanel_half, endSS, s0, direction, width, m, stats, maxdepth=16, exact_end=None):
    d = D['d']
    V0 = Verifier(D, endpanel_half, mu)
    S0f, S2f = endSS
    S0 = [ex(S0f[A, A]) if V0.e[A] == 1 else acb(0) for A in range(d)]
    S2h = herm_exact(S2f)
    S2 = [[S2h[A][B] if (V0.e[A] != 1 and V0.e[B] != 1) else acb(0) for B in range(d)] for A in range(d)]
    ok = True
    for k in range(8):
        ok &= check_panel(V0, s0 * k / 8, s0 * (k + 1) / 8, endpanel=(S0, S2), stats=stats)
    sb = arb(s0)
    Scur = [[(S0[A] if A == B else acb(0)) + S2[A][B] * sb * sb for B in range(d)] for A in range(d)]
    TCs = {h: TaylorCheck(D, h, mu) for h in (0, 1)}
    jm = {j['seg']: j for j in jumps}
    nj = 0
    xs = np.cos(np.pi * np.arange(m + 1) / m)
    pos, cur_half = s0, endpanel_half      # RELEASE FIX 2026-11-28: coverage bookkeeping (end panel covers [0, s0])
    for si, sg in enumerate(segs):
        TC = TCs[sg['half']]
        sa, sbb, sol = sg['sa'], sg['sb'], sg['sol']
        # coverage: the segments of this run must tile its part of (0, pi) without a gap; s = 1 is chi = pi/2 on both halves
        if sg['half'] != cur_half:
            assert pos == 1.0 and sa == 1.0, ('coverage gap at the change of half', pos, sa)
            cur_half = sg['half']
        assert sa == pos, ('coverage gap between segments', si, pos, sa)
        pos = sbb

        def do_panel(pa, pb, Scur, depth):
            lo, hi = min(pa, pb), max(pa, pb)
            vals = [None] * (m + 1)
            first = m if pb > pa else 0
            for j in range(m + 1):
                if j == first:
                    vals[j] = Scur
                else:
                    sj = (lo + hi) / 2 + (hi - lo) / 2 * xs[j]
                    vals[j] = herm_exact(unpack(sol(sj), d))
            A_ = arb(lo); B_ = arb(hi)
            if exact_end is not None and is_last[0] and abs(hi - float(exact_end)) < 1e-12:
                B_ = arb(exact_end.numerator) / exact_end.denominator      # exact rational run end (junction)
            piece = Piece(A_, B_, vals, d)
            okp, msg = TC.check(lo, hi, piece)
            if okp:
                stats['panels'] += 1
                return True, vals[m - first]
            hopeless = depth >= 8 and msg in ('Sigma_0 not PD', 'Sigma_0 diag not positive', 'cholesky')
            if depth >= maxdepth or hopeless or len(stats['fail']) > 10:
                stats['fail'].append((lo, hi, msg))
                return False, vals[m - first]
            mid_ = (pa + pb) / 2
            ok1, S1 = do_panel(pa, mid_, Scur, depth + 1)
            ok2, S2_ = do_panel(mid_, pb, S1, depth + 1)
            return ok1 and ok2, S2_

        npan = max(1, int(np.ceil(abs(sbb - sa) / width)))
        edges = np.linspace(sa, sbb, npan + 1)
        is_last = [si == len(segs) - 1]
        for pa, pb in zip(edges[:-1], edges[1:]):
            okp, Scur = do_panel(pa, pb, Scur, 0)
            ok &= okp
            if len(stats['fail']) > 10:
                return False, Scur, nj
        if si in jm:
            j = jm[si]
            ve = [ex(x) for x in j['v']]
            al = arb(float(j['alpha']))
            assert j['alpha'] > 0
            Scur = [[Scur[i][k] + direction * al * ve[i] * ve[k].conjugate() for k in range(d)] for i in range(d)]
            nj += 1
    stats.setdefault('run_end', []).append((cur_half, pos))
    return ok, Scur, nj


def certify(D, mu, mup, sJ=0.3, s0=0.05, theta=0.6, margin=0.3, width=0.02, m=12, Smax=3000.0, verbose=True,
            legs=None, R=None, Rf=None):
    """legs: optional ([left legs], [right legs]) with exact Fraction end points; R: exact acb basis change at the
    junction (A-coordinates = R x B-coordinates), Rf its float version; then J = S_L - R^{-*} S_R R^{-1}."""
    t0 = time.time()
    ric2.SMAX[0] = Smax
    B = ric2.build(D, mu, mup, sJ, s0, theta, margin, verbose, legs=legs, Rmat=Rf)
    d = D['d']
    st = dict(panels=0, fail=[])
    eL = legs[0][-1][2] if legs is not None else None
    eR = legs[1][-1][2] if legs is not None else None
    okL, SL, njL = verify_run3(D, mu, B['left'][0], B['left'][1], 0, B['ends'][0], s0, +1, width, m, st, exact_end=eL)
    okR, SR, njR = verify_run3(D, mu, B['right'][0], B['right'][1], 1, B['ends'][1], s0, -1, width, m, st, exact_end=eR)
    if okL and okR:      # RELEASE FIX 2026-11-28: the two runs must meet, so that the panels cover all of (0, pi)
        (hL, pL), (hR, pR) = st['run_end']
        if legs is None:
            assert hL == hR == 1 and pL == pR == sJ, ('coverage: the runs do not meet at the junction', hL, pL, hR, pR, sJ)
        else:
            assert pL == float(eL) and pR == float(eR), ('coverage: a run does not end at its exact end point', pL, pR)
    if R is not None:
        from flint import acb_mat
        Rm = acb_mat(R); Ri = Rm.inv(); RiH = Ri.transpose().conjugate()
        SRm = acb_mat(SR)
        T_ = RiH * SRm * Ri
        SR = [[T_[i, k] for k in range(d)] for i in range(d)]
    J = [[SL[i][k] - SR[i][k] for k in range(d)] for i in range(d)]
    Jf = np.array([[complex(float(J[i][k].real.mid()), float(J[i][k].imag.mid())) for k in range(d)] for i in range(d)])
    wJ, VJ = np.linalg.eigh((Jf + Jf.conj().T) / 2)
    Ve = [[ex(VJ[i, k]) for k in range(d)] for i in range(d)]
    R = [[sum((Ve[a][i].conjugate() * J[a][b] * Ve[b][k] for a in range(d) for b in range(d)), acb(0)) for k in range(d)]
         for i in range(d)]
    nneg = 0; certain = True
    for i in range(d):
        rad = sum(float(abs(R[i][k]).upper()) for k in range(d) if k != i)
        c_ = R[i][i].real
        if c_ - rad > 0:
            pass
        elif c_ + rad < 0:
            nneg += 1
        else:
            certain = False
    G = [[sum((Ve[a][i].conjugate() * Ve[a][k] for a in range(d)), acb(0)) for k in range(d)] for i in range(d)]
    for i in range(d):
        rad = sum(float(abs(G[i][k]).upper()) for k in range(d) if k != i)
        certain &= bool(G[i][i].real - rad > 0)
    r = njL + njR + nneg
    verified = bool(okL and okR and certain)
    rep = dict(mu=mu, mup=mup, sJ=sJ, s0=s0, theta=theta, margin=margin, width=width, m=m, Smax=Smax, korder=KORD,
               restarts_left=njL, restarts_right=njR, junction_eigs=[float(x) for x in wJ], junction_neg=nneg,
               junction_certain=certain, r=r, verified=verified, panels=st['panels'],
               fails=[str(f) for f in st['fail'][:5]], seconds=time.time() - t0)
    if verbose:
        print('  panels %d, fails %s' % (st['panels'], st['fail'][:3]))
        print('  %s: lambda_%d >= %g   (restarts %d+%d, junction neg %d, %.1fs)' % (
            'CERTIFIED' if verified else 'NOT CERTIFIED', r + 1, mu, njL, njR, nneg, time.time() - t0), flush=True)
    return rep


if __name__ == '__main__':
    pf = sys.argv[1]; mu = float(sys.argv[2]); mup = float(sys.argv[3])
    kw = {}
    for a in sys.argv[4:]:
        k, v = a.split('=')
        kw[k] = int(v) if k == 'm' else float(v)
    D = pickle.load(open(pf, 'rb'))
    rep = certify(D, mu, mup, **kw)
    print(json.dumps(rep))
