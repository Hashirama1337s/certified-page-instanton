# BAR-L seat: rigorous Rayleigh-Ritz (upper bounds = lower bounds on the count) for the Page cell (0,0), trace-free.
# Trial vectors Y^(m)(chi), m = 1..n, with components Y_a = g_a(chi) sum_k v_ak P_k(t), t = 2chi/pi - 1,
#   g_a = sin^2(chi)/4 for the two components with bolt exponent 2 (W1 = +-2i), g_a = 1 for the diag component (W1 = 0).
# These are H^1 tensors (form domain).  K_mn = int [p Y^m'^* Y^n' + w Y^m^* A Y^n] dchi, M_mn = int w Y^m^* Y^n dchi, enclosed
# by summing (piece width) x (Arb enclosure of the integrand over the piece) over a cover of [0, pi].
# Certified: K - b M negative definite  =>  the cell has >= n eigenvalues < b (min-max).
import sys, json, time
import numpy as np
from flint import arb, acb, fmpq, ctx
import cellop as co
from fl import PageCell, galerkin
from cert_core import xball_from_chi, to_acb, PI

ctx.prec = 128


def leg_arb(t, N):
    P = [arb(1), t]; dP = [arb(0), arb(1)]
    for k in range(1, N - 1):
        P.append(((2*k + 1)*t*P[k] - k*P[k - 1])/(k + 1))
        dP.append(dP[k - 1] + (2*k + 1)*P[k])
    return P[:N], dP[:N]


def run(bs, nvec, N=12, npieces=8000, tag=''):
    cell = PageCell(0, 0)
    assert list(cell.e0) == [2, 2, 0] and list(cell.ep) == [2, 2, 0]
    ev, V, info = galerkin(cell, N)
    vecs = [V[:, m].reshape(cell.d, N) for m in range(nvec)]
    vecs = [np.round(v*2**40)/2**40 for v in vecs]               # dyadic coefficients (exact in Arb)
    vv = [[[to_acb(v[a, k]) for k in range(N)] for a in range(cell.d)] for v in vecs]
    K = [[acb(0)]*nvec for _ in range(nvec)]; Mm = [[acb(0)]*nvec for _ in range(nvec)]
    knots = [arb(0)] + [arb(fmpq(int(round(np.pi*i/npieces*2**40)), 2**40)) for i in range(1, npieces)] + [PI]
    t0 = time.time()
    for i in range(npieces):
        c1, c2 = knots[i], knots[i + 1]
        chi = c1.union(c2); width = c2 - c1
        xl, xu = xball_from_chi(c1, c2)
        pt = co.Pt(xl=xl, xu=xu)
        idx, W1, Ap = co.cell_parts(pt, 0, 0)
        assert W1[2] == 0 or abs(W1[2]) < 1e-30
        X = pt.X
        KU = co.RF_KU(X); B2 = co.RF_B2(X); Kc = (3 + 3*co.NUB**2)/(3 + co.NUB**2)
        U = KU/Kc
        s = chi.sin(); c = chi.cos()
        w = Kc*B2*s; p = U*B2*s
        t = 2*chi/PI - 1
        P, dP = leg_arb(t, N)
        dP = [v*2/PI for v in dP]
        g = [s*s/4, s*s/4, arb(1)]; dg = [s*c/2, s*c/2, arb(0)]
        Ys = []; dYs = []; Zs = []      # Z_a = Y_a / a1 for the singular components (= sin chi P / (4 sqrt(KU)))
        for m in range(nvec):
            Y = []; dY = []; Z = []
            for a in range(cell.d):
                S0 = sum((vv[m][a][k]*P[k] for k in range(N)), acb(0))
                S1 = sum((vv[m][a][k]*dP[k] for k in range(N)), acb(0))
                Y.append(g[a]*S0); dY.append(dg[a]*S0 + g[a]*S1)
                Z.append(s*S0/(4*KU.sqrt()) if a < 2 else acb(0))
            Ys.append(Y); dYs.append(dY); Zs.append(Z)
        for m in range(nvec):
            for n in range(m, nvec):
                f = acb(0); fm = acb(0)
                for a in range(cell.d):
                    f += p*dYs[m][a].conjugate()*dYs[n][a]
                    fm += w*Ys[m][a].conjugate()*Ys[n][a]
                    for b in range(cell.d):
                        f += w*Ys[m][a].conjugate()*acb(Ap[a][b])*Ys[n][b]
                    if a < 2:
                        ww = W1[a].real**2 + W1[a].imag**2
                        f += w*ww*Zs[m][a].conjugate()*Zs[n][a]
                K[m][n] += width*f; Mm[m][n] += width*fm
    for m in range(nvec):
        for n in range(m):
            K[m][n] = K[n][m].conjugate(); Mm[m][n] = Mm[n][m].conjugate()
    out = dict(nvec=nvec, N=N, npieces=npieces, galerkin_ev=ev[:nvec].tolist(), time=time.time() - t0)
    out['K'] = [[[float(K[m][n].real.mid()), float(K[m][n].real.rad())] for n in range(nvec)] for m in range(nvec)]
    out['M'] = [[[float(Mm[m][n].real.mid()), float(Mm[m][n].real.rad())] for n in range(nvec)] for m in range(nvec)]
    res = []
    for b in bs:
        Bm = [[-(K[m][n] - b*Mm[m][n]) for n in range(nvec)] for m in range(nvec)]
        for m in range(nvec):
            Bm[m][m] = acb(Bm[m][m].real)
        ok = co.chol_pd(Bm)
        res.append(dict(b=b, certified_at_least=nvec if ok else None, ok=ok))
        print(tag, 'b =', b, ': K - b M negative definite:', ok, ' => #eig < b >=', nvec if ok else '?', flush=True)
    out['tests'] = res
    return out


if __name__ == '__main__':
    import sys
    if len(sys.argv) > 1:   # probe
        o = run([-1.60], 1, npieces=int(sys.argv[1]), tag='[probe]'); print(o['K'], o['M'], o['galerkin_ev'], o['time']); raise SystemExit
    o1 = run([-1.60, -1.62, -1.625], 1, tag='[1 vec]')
    o2 = run([-0.08, -0.10, -0.11], 2, tag='[2 vec]')
    json.dump(dict(one=o1, two=o2), open('rr_00.json', 'w'), indent=1)
    print('rr done', o1['time'], o2['time'])
