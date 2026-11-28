# Positive controls for cellop.py against the copied v5 seat-A engine (geom.py, spec.py).
import numpy as np
from geom import Geometry
import spec
import cellop as co
from flint import fmpq

g = Geometry('PAGE')
xs = np.array([-0.97, -0.6, -0.13, 0.31, 0.77, 0.995])
d = g.at(xs)
err = {'G1': 0, 'G23': 0, 'R': 0}
for n, xv in enumerate(xs):
    a1 = d['a'][0][n]
    for (A, B, D), f in co.RF_G1.items():
        err['G1'] = max(err['G1'], abs(f(xv) - a1*d['G'][A, B, D, n]))
    for (A, B, D), f in co.RF_G23.items():
        err['G23'] = max(err['G23'], abs(f(xv)*a1 - d['G'][A, B, D, n]))
    for k, f in co.RF_R.items():
        err['R'] = max(err['R'], abs(f(xv) - d['R'][k + (n,)]))
    # entries absent from the symbolic tables must vanish numerically
    for A in range(4):
        for B in range(4):
            for D in range(4):
                if A > 0 and (A, B, D) not in co.RF_G1 and (A, B, D) not in co.RF_G23:
                    err['G23'] = max(err['G23'], abs(d['G'][A, B, D, n]))
print('frame data vs geom.py:', {k: '%.1e' % v for k, v in err.items()})
print('helicities s_tau:', co.S_TAU)

# A(x) in each cell: mine vs spec's T_A, P restricted to spec's own cell basis (basis-independent: compare spectra)
def A_spec(j, q, xv):
    sp_ = spec.Space(j)
    cl = dict(spec.cells(sp_))
    S = cl.get(float(q))
    if S is None:
        return None
    gg = g.at(np.array([xv]))
    G, R, Ric, a = gg['G'][..., 0], gg['R'][..., 0], gg['Ric'][..., 0], gg['a'][:, 0]
    n = sp_.n; dd = S.shape[1]
    Wv = S.T.reshape(dd, 4, 4, n)
    tot = np.zeros((dd, dd), complex)
    for A in (1, 2, 3):
        T = -np.einsum('bd,sdck->sbck', G[A], Wv) - np.einsum('cd,sbdk->sbck', G[A], Wv)
        T = T + np.einsum('kl,sbcl->sbck', sp_.rho[A - 1], Wv)/a[A - 1]
        T = T.reshape(dd, -1)
        tot += T.conj() @ T.T
    Pv = (-2*np.einsum('bdec,sdek->sbck', R, Wv) + np.einsum('bd,sdck->sbck', Ric, Wv)
          + np.einsum('sbdk,dc->sbck', Wv, Ric) - 2*Wv).reshape(dd, -1)
    tot += S.T.conj().reshape(dd, -1) @ Pv.T if False else Wv.reshape(dd, -1).conj() @ Pv.T
    return (tot + tot.conj().T)/2

worst = 0
for j in (0, 0.5, 1, 1.5, 2, 3):
    for q in np.arange(-j - 2, j + 2.01, 1.0):
        for xv in (-0.9, -0.2, 0.45, 0.93):
            As = A_spec(j, q, xv)
            Am = co.A_float(co.Pt(xv=xv), j, q)
            if As is None and Am is None:
                continue
            e1 = np.linalg.eigvalsh(As); e2 = np.linalg.eigvalsh((Am + Am.conj().T)/2)
            herm = np.abs(Am - Am.conj().T).max()
            worst = max(worst, np.abs(e1 - e2).max()/max(1, np.abs(e1).max()), herm)
print('A_cell spectra mine vs spec-engine: max rel diff %.2e' % worst)

# congruence form M (float) vs A at interior points: lambda_min(A) >= lam  <=>  M(lam) >= 0
bad = 0
for (j, q) in ((0, 0), (0.5, 0.5), (1, 0), (2, 1), (3, -2)):
    for xv, xe in ((0.3, 1), (0.999, 1), (-0.5, -1), (-0.9999, -1)):
        pt = co.Pt(xv=xv)
        A = co.A_float(pt, j, q)
        lm = np.linalg.eigvalsh(A).min()
        for lam in (lm - 1e-6, lm + 1e-6):
            M = np.array(co.M_cong(pt, j, q, xe, lam), complex)
            pd = np.linalg.eigvalsh((M + M.conj().T)/2).min() > 0
            if pd != (lam < lm):
                bad += 1
print('congruence form agrees with lambda_min(A):', bad == 0)

# arb ball contains the float value
pt_a = co.Pt(xl=fmpq(29, 100), xu=fmpq(31, 100)); pt_f = co.Pt(xv=0.3)
ok = all(pt_a.P[t][s].real.contains(pt_f.P[t][s].real) and pt_a.P[t][s].imag.contains(pt_f.P[t][s].imag) for t in range(9) for s in range(9))
print('arb P ball contains float P:', ok)
print('Ric - g at x = 0.3 (arb, max abs):', max(float(abs(pt_a.ric[a][b] - (1 if a == b else 0)).upper()) for a in range(4) for b in range(4)))
