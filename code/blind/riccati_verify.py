"""Rigorous verification of the Riccati index certificate (see riccati.py for the statement and derivation)."""
import numpy as np, pickle, sys, time, json
from flint import arb, acb, ctx
from riccati import construct, unpack, Verifier, ex, herm_exact, chol_pd, cheb_coeffs, cheb_eval

ctx.prec = 128


def lam_lower(Wm, n):
    """returns (sigma, E) with E Wm E - sigma I certified PD (E constant positive diagonal), or (None, None)."""
    dg = [abs(float(Wm[i][i].real.mid())) for i in range(n)]
    if min(dg) <= 0:
        return None, None
    E = [arb(float(1 / np.sqrt(x))) for x in dg]
    Wf = np.array([[complex(float((Wm[i][k] * E[i] * E[k]).real.mid()), float((Wm[i][k] * E[i] * E[k]).imag.mid()))
                    for k in range(n)] for i in range(n)])
    lm = np.linalg.eigvalsh((Wf + Wf.conj().T) / 2).min()
    if lm <= 0:
        return None, None
    sig = arb(float(0.8 * lm))
    Mx = [[Wm[i][k] * E[i] * E[k] - (sig if i == k else 0) for k in range(n)] for i in range(n)]
    if not chol_pd(Mx, n):
        return None, None
    return sig, E


def frob_upper(Wd, E, n):
    tot = 0.0
    for i in range(n):
        for k in range(n):
            x = abs(Wd[i][k] * E[i] * E[k])
            u = float(x.mid() + x.rad())
            tot += u * u
    return np.sqrt(tot) * (1 + 1e-12)


class Piece:
    """S on [A,B]: Chebyshev-Lobatto interpolant of exact node values (list of d x d acb lists)."""
    def __init__(self, A, B, vals, d):
        self.A, self.B, self.d = A, B, d
        self.cs = [[cheb_coeffs([vals[j][i][k] for j in range(len(vals))]) for k in range(d)] for i in range(d)]

    def at(self, s):
        x = (2 * s - (self.A + self.B)) / (self.B - self.A)
        fac = arb(2) / (self.B - self.A)
        d = self.d
        S = [[None] * d for _ in range(d)]; Ss = [[None] * d for _ in range(d)]; Sss = [[None] * d for _ in range(d)]
        for i in range(d):
            for k in range(d):
                v, dv, ddv = cheb_eval(self.cs[i][k], x)
                S[i][k] = v; Ss[i][k] = dv * fac; Sss[i][k] = ddv * fac * fac
        return S, Ss, Sss


def check_panel(V, a, b, piece=None, endpanel=None, depth=0, maxdepth=14, stats=None):
    n = 2 * V.d
    mid = acb((arb(a) + arb(b)) / 2)
    ball = acb(arb((a + b) / 2, (b - a) / 2 * (1 + 1e-12)))
    if piece is not None:
        Wm = V.W(mid, piece.at(mid))
        Wd = V.W(ball, piece.at(ball), deriv=True)
    else:
        Wm = V.W(mid, None, endpanel=endpanel)
        Wd = V.W(ball, None, deriv=True, endpanel=endpanel)
    sig, E = lam_lower(Wm, n)
    ok = False
    if sig is None:                       # not PD at the panel midpoint: bisection cannot help
        stats['fail'].append((a, b))
        return False
    if len(stats['fail']) > 20:
        return False
    if sig is not None:
        nb = frob_upper(Wd, E, n)
        ok = float(sig.lower()) > (b - a) / 2 * nb
    if ok:
        stats['panels'] += 1
        return True
    if depth >= maxdepth:
        stats['fail'].append((a, b))
        return False
    m = (a + b) / 2
    r1 = check_panel(V, a, m, piece, endpanel, depth + 1, maxdepth, stats)
    r2 = check_panel(V, m, b, piece, endpanel, depth + 1, maxdepth, stats)
    return r1 and r2


def verify(D, mu, mup, s0=0.05, theta=0.6, margin=0.3, width=0.02, m=10, verbose=True):
    d = D['d']
    t0 = time.time()
    cons, r_pred = construct(D, mu, mup, s0, theta, margin, verbose)
    Send_exact = []
    total_neg = 0
    report = dict(mu=mu, mup=mup, s0=s0, theta=theta, margin=margin, width=width, m=m, halves=[])
    for half in (0, 1):
        V = Verifier(D, half, mu)
        c = cons[half]
        S0 = [ex(c['S0'][A, A]) for A in range(d)]
        S2 = [ex(c['S2'][A, A]) for A in range(d)]
        for A in range(d):
            if V.e[A] == 1:
                S2[A] = acb(0)
            else:
                S0[A] = acb(0)
        stats = dict(panels=0, fail=[])
        okE = True
        nsub = 8
        for k in range(nsub):
            okE &= check_panel(V, s0 * k / nsub, s0 * (k + 1) / nsub, endpanel=(S0, S2), stats=stats)
        sb = arb(s0)
        Scur = [[(S0[A] + S2[A] * sb * sb) if A == B else acb(0) for B in range(d)] for A in range(d)]
        njumps = 0
        okI = True
        for si, (sa, sbb, sol) in enumerate(c['segs']):
            npan = max(1, int(np.ceil((sbb - sa) / width)))
            edges = np.linspace(sa, sbb, npan + 1)
            for pa, pb in zip(edges[:-1], edges[1:]):
                xs = np.cos(np.pi * np.arange(m + 1) / m)
                vals = [None] * (m + 1)
                for j in range(m + 1):
                    if j == m:
                        vals[j] = Scur
                    else:
                        sj = (pa + pb) / 2 + (pb - pa) / 2 * xs[j]
                        vals[j] = herm_exact(unpack(sol(sj), d))
                piece = Piece(arb(pa), arb(pb), vals, d)
                okI &= check_panel(V, pa, pb, piece=piece, stats=stats)
                Scur = vals[0]
            if si < len(c['jumps']):
                sx, Sold, Snew = c['jumps'][si]
                w, Vv = np.linalg.eigh(V.sgn * Sold)
                v = Vv[:, 0]
                alpha = float(np.real(np.vdot(v, (V.sgn * (Snew - Sold)) @ v)))
                assert alpha > 0
                ve = [ex(x) for x in v]
                Scur = [[Scur[i][k] + V.sgn * arb(alpha) * ve[i] * ve[k].conjugate() for k in range(d)] for i in range(d)]
                njumps += 1          # jump J = -alpha v v^* : negative inertia exactly 1
        Send_exact.append(Scur)
        total_neg += njumps
        report['halves'].append(dict(half=half, panels=stats['panels'], fails=stats['fail'][:5], end_ok=okE,
                                     interior_ok=okI, restarts=njumps))
        if verbose:
            print('  half %d: end panel ok %s, interior ok %s, panels %d, restarts %d, %.1fs' % (
                half, okE, okI, stats['panels'], njumps, time.time() - t0), flush=True)
            if stats['fail']:
                print('     failing panels (first 5):', stats['fail'][:5], flush=True)
    J = [[Send_exact[0][i][k] - Send_exact[1][i][k] for k in range(d)] for i in range(d)]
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
    allok = all(h['end_ok'] and h['interior_ok'] for h in report['halves']) and certain
    r = total_neg + nneg
    report.update(junction_eigs=[float(x) for x in wJ], junction_neg=nneg, junction_certain=certain, r=r,
                  verified=allok, predicted_r=r_pred, seconds=time.time() - t0)
    if verbose:
        print('  junction eigenvalues', np.array2string(wJ, precision=4), 'neg', nneg, 'certain', certain)
        print('  CERTIFIED' if allok else '  NOT CERTIFIED', ': lambda_{%d} >= %g' % (r + 1, mu), flush=True)
    return report


if __name__ == '__main__':
    pf = sys.argv[1]; mu = float(sys.argv[2]); mup = float(sys.argv[3])
    kw = {}
    for a in sys.argv[4:]:
        k, v = a.split('=')
        kw[k] = float(v) if k != 'm' else int(v)
    D = pickle.load(open(pf, 'rb'))
    rep = verify(D, mu, mup, **kw)
    print(json.dumps({k: v for k, v in rep.items() if k != 'halves'}, default=str))
