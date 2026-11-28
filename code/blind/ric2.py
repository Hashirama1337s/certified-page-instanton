"""Riccati index certificate, version 2: one long 'left' run from the bolt chi = 0 past chi = pi/2 to a junction
chi_J close to the other bolt, and one short 'right' run from the bolt chi = pi to chi_J.  (The symmetric two-halves
junction over-counts: each half then has its own conjugate point.)  Statement and proof: riccati.py header.

Certificate output: r = (# rank-one restarts, each a jump J = -alpha v v^*) + (negative inertia of the junction jump
S_left(chi_J) - S_right(chi_J));  then lambda_{r+1} >= mu, provided every panel check passes."""
import numpy as np, pickle, sys, time, json
from scipy.integrate import solve_ivp
from flint import arb, acb, ctx
from riccati import FHalf, pack, unpack, end_panel, Verifier, ex, herm_exact
from riccati_verify import Piece, check_panel

ctx.prec = 128
SMAX = [3000.0]


def chi_of(half, s):
    return 2 * np.arctan(s) if half == 0 else np.pi - 2 * np.arctan(s)


def run(D, legs, S_start, mup, direction, Smax=SMAX[0], verbose=True):
    """legs: [(half, s_from, s_to)].  direction = +1 if chi increases along the run.  Returns segments, jumps."""
    d = D['d']
    fhs = {h: FHalf(D['halves'][h], d, h, D.get('jacfac', 2)) for h in (0, 1)}
    S = S_start.copy()
    segs = []; jumps = []
    for (h, sf, st) in legs:
        fh = fhs[h]
        s = float(sf); st = float(st)
        while abs(st - s) > 1e-14:
            def f(x, y):
                return pack(fh.rhs(x, unpack(y, d), mup))
            def ev(x, y):
                Sx = unpack(y, d); Sx = (Sx + Sx.conj().T) / 2
                return np.linalg.eigvalsh(direction * Sx).min() + Smax
            ev.terminal = True; ev.direction = -1
            sol = solve_ivp(f, (s, st), pack(S), method='DOP853', rtol=1e-12, atol=1e-12, dense_output=True, events=ev)
            segs.append(dict(half=h, sa=s, sb=sol.t[-1], sol=sol.sol))
            if sol.status == 1:
                sx = sol.t[-1]
                Sx = unpack(sol.y[:, -1], d); Sx = (Sx + Sx.conj().T) / 2
                w, V = np.linalg.eigh(direction * Sx)
                v = V[:, 0]; alpha = Smax - 2.0 * w[0]
                Snew = Sx + direction * alpha * np.outer(v, v.conj())
                jumps.append(dict(seg=len(segs) - 1, half=h, s=sx, v=v, alpha=alpha))
                if verbose: print('     restart at half %d s=%.6f (chi=%.6f)' % (h, sx, chi_of(h, sx)), flush=True)
                s = sx; S = Snew
            else:
                s = st; S = unpack(sol.y[:, -1], d)
    return segs, jumps, (S + S.conj().T) / 2


def build(D, mu, mup, sJ=0.3, s0=0.05, theta=0.6, margin=0.3, verbose=True, legs=None, Rmat=None):
    S0l, S2l = end_panel(D, 0, mu, theta, margin)
    S0r, S2r = end_panel(D, 1, mu, theta, margin)
    if legs is None:
        legs = ([(0, s0, 1.0), (1, 1.0, sJ)], [(1, s0, sJ)])
    left = run(D, legs[0], S0l + S2l * s0**2, mup, +1, verbose=verbose)
    right = run(D, legs[1], S0r + S2r * s0**2, mup, -1, verbose=verbose)
    SRa = right[2] if Rmat is None else np.linalg.inv(Rmat).conj().T @ right[2] @ np.linalg.inv(Rmat)
    J = left[2] - SRa
    wJ = np.linalg.eigvalsh((J + J.conj().T) / 2)
    r = len(left[1]) + len(right[1]) + int((wJ < 0).sum())
    if verbose:
        print('  restarts left %d right %d; junction eigenvalues %s => predicted r = %d' % (
            len(left[1]), len(right[1]), np.array2string(wJ, precision=4), r), flush=True)
    return dict(left=left, right=right, ends=((S0l, S2l), (S0r, S2r)), r=r, wJ=wJ)


def verify_run(D, mu, segs, jumps, endpanel_half, endSS, s0, direction, width, m, stats):
    d = D['d']
    V0 = Verifier(D, endpanel_half, mu)
    S0f, S2f = endSS
    S0 = [ex(S0f[A, A]) if V0.e[A] == 1 else acb(0) for A in range(d)]
    S2 = [ex(S2f[A, A]) if V0.e[A] != 1 else acb(0) for A in range(d)]
    ok = True
    nsub = 8
    for k in range(nsub):
        ok &= check_panel(V0, s0 * k / nsub, s0 * (k + 1) / nsub, endpanel=(S0, S2), stats=stats)
    sb = arb(s0)
    Scur = [[(S0[A] + S2[A] * sb * sb) if A == B else acb(0) for B in range(d)] for A in range(d)]
    Vs = {h: Verifier(D, h, mu) for h in (0, 1)}
    jm = {j['seg']: j for j in jumps}
    nj = 0
    for si, sg in enumerate(segs):
        V = Vs[sg['half']]
        sa, sbb, sol = sg['sa'], sg['sb'], sg['sol']
        npan = max(1, int(np.ceil(abs(sbb - sa) / width)))
        edges = np.linspace(sa, sbb, npan + 1)       # in run order (may be decreasing)
        xs = np.cos(np.pi * np.arange(m + 1) / m)    # x_0 = +1 ... x_m = -1
        def do_panel(pa, pb, Scur, depth):
            lo, hi = min(pa, pb), max(pa, pb)
            vals = [None] * (m + 1)
            first = m if pb > pa else 0             # node index of the run-start end of this panel
            for j in range(m + 1):
                if j == first:
                    vals[j] = Scur
                else:
                    sj = (lo + hi) / 2 + (hi - lo) / 2 * xs[j]
                    vals[j] = herm_exact(unpack(sol(sj), d))
            piece = Piece(arb(lo), arb(hi), vals, d)
            tmp = dict(panels=0, fail=[])
            okp = check_panel(V, lo, hi, piece=piece, stats=tmp, maxdepth=(4 if depth < 12 else 14))
            if okp or depth >= 12:
                stats['panels'] += tmp['panels']; stats['fail'] += tmp['fail']
                return okp, vals[m - first]
            mid_ = (pa + pb) / 2                    # re-interpolate on two sub-panels (S continuous: shared node)
            ok1, S1 = do_panel(pa, mid_, Scur, depth + 1)
            ok2, S2_ = do_panel(mid_, pb, S1, depth + 1)
            return ok1 and ok2, S2_
        for pa, pb in zip(edges[:-1], edges[1:]):
            okp, Scur = do_panel(pa, pb, Scur, 0)
            ok &= okp
        if si in jm:
            j = jm[si]
            ve = [ex(x) for x in j['v']]
            al = arb(float(j['alpha']))
            assert j['alpha'] > 0
            Scur = [[Scur[i][k] + direction * al * ve[i] * ve[k].conjugate() for k in range(d)] for i in range(d)]
            nj += 1
    return ok, Scur, nj


def certify(D, mu, mup, sJ=0.3, s0=0.05, theta=0.6, margin=0.3, width=0.02, m=10, verbose=True):
    t0 = time.time()
    B = build(D, mu, mup, sJ, s0, theta, margin, verbose)
    d = D['d']
    st = dict(panels=0, fail=[])
    okL, SL, njL = verify_run(D, mu, B['left'][0], B['left'][1], 0, B['ends'][0], s0, +1, width, m, st)
    okR, SR, njR = verify_run(D, mu, B['right'][0], B['right'][1], 1, B['ends'][1], s0, -1, width, m, st)
    # junction J = S_left - S_right, inertia certified by congruence with float eigenvectors + Gershgorin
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
    rep = dict(mu=mu, mup=mup, sJ=sJ, s0=s0, theta=theta, margin=margin, width=width, m=m, restarts_left=njL,
               restarts_right=njR, junction_eigs=[float(x) for x in wJ], junction_neg=nneg, junction_certain=certain,
               r=r, verified=verified, panels=st['panels'], fails=[(float(a), float(b)) for a, b in st['fail'][:5]],
               seconds=time.time() - t0)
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
