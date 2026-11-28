# REFEREE-L independent spot check: cell (j,q) Riccati/Picone certificate with referee-written construction and certifier.
# Shares with the seat ONLY cellop.py (cell matrix data; independently re-derived in REFEREE-T) and the symbolic G1/B2.
# Differences from the seat: own Riccati integration (Phi, Psi linear system), own Chebyshev fit, own Hardy part (derived
# symbolically here), plain interval Clenshaw (no mean-value form), own interval LDL test, own jump, own cover.
# Usage: ref_indep_10.py j q mu_prime mu0 [deg]
# Identity used (derived in REFEREE-L.md):  S = S_H + sin^2(chi) M(chi),  S_H = -diag(s_a x ImW_a(x) b^2(x)) on charged comps,
#   G/w = Ap + diag r - mu0 + c3 [diag(s_a h_a') + 2 x M + sin(chi) M_chi] - c2 [S_H M + M S_H + sin^2 M^2],
#   r_a = c1 ImW_a^2 (charged), r_a = |W1_a|^2/a1^2 via the exact remainder (uncharged), c1 = 1/KU, c2 = 1/(KU b^4), c3 = 1/(K b^2).
import sys, os, time, json
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
SEAT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'seat')
sys.path.insert(0, SEAT)
from flint import arb, acb, fmpq, ctx
import cellop as co
ctx.prec = 128
j, q, mup, mu0 = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
DEG = int(sys.argv[5]) if len(sys.argv) > 5 else 28
T0 = time.time()
idx = co.cell_index(j, q); d = len(idx)
X, NU = co.X_, co.NU_
nuf = co.NUF; Kf = (3 + 3*nuf**2)/(3 + nuf**2)

# ---------- symbolic charges and Hardy part (referee's own) ----------
imw = [2*sp.nsimplify(k) - (co.G1[(1, 0, 1)]*co.N01[t] + co.G1[(1, 2, 3)]*co.S_TAU[t]) for (t, k) in idx]
charge = {e: [int(sp.cancel(v.subs(X, e))) for v in imw] for e in (1, -1)}
hexpr = [X*v*co.B2s for v in imw]
H_RF = [co.RF(sp.cancel(h)) for h in hexpr]
DH_RF = [co.RF(sp.cancel(sp.diff(h, X))) for h in hexpr]
KS = (3 + 3*NU**2)/(3 + NU**2)
C1 = co.RF(sp.cancel(1/co.KU)); C2 = co.RF(sp.cancel(1/(co.KU*co.B2s**2))); C3 = co.RF(sp.cancel(1/(KS*co.B2s)))


def half_of(chi):
    return 1 if chi <= np.pi/2 else -1


def SH_float(chi):
    e = half_of(chi); x = np.cos(chi)
    return np.diag([-np.sign(charge[e][a])*H_RF[a](x) if charge[e][a] else 0.0 for a in range(d)])


def A_float(chi):
    A = co.A_float(co.Pt(xv=np.cos(chi)), j, q); return (A + A.conj().T)/2


def pw(chi):
    x = np.cos(chi); b2 = co.RF_B2(x); KU = co.RF_KU(x)
    return KU/Kf*b2*np.sin(chi), Kf*b2*np.sin(chi)


# ---------- float construction (not part of the proof) ----------
def riccati_half(e, delta=1e-4, n=900):
    c0 = delta if e == 1 else np.pi - delta
    nexp = np.abs(charge[e]).astype(float)
    Phi = np.diag(delta**nexp).astype(complex)
    sg = 1.0 if e == 1 else -1.0
    dPhi = np.diag([sg*m*delta**(m - 1) if m else 0.0 for m in nexp]).astype(complex)
    Psi = pw(c0)[0]*dPhi

    def rhs(c, y):
        P = y[:d*d].reshape(d, d); Q = y[d*d:].reshape(d, d)
        p, w = pw(c)
        return np.concatenate([(Q/p).ravel(), (w*(A_float(c) - mup*np.eye(d)) @ P).ravel()])
    grid = np.linspace(c0, np.pi/2, n)
    sol = solve_ivp(rhs, (c0, np.pi/2), np.concatenate([Phi.ravel(), Psi.ravel()]), method='DOP853', t_eval=grid,
                    rtol=1e-11, atol=1e-14)
    S = []
    for k in range(sol.t.size):
        P = sol.y[:d*d, k].reshape(d, d); Q = sol.y[d*d:, k].reshape(d, d)
        s = -Q @ np.linalg.inv(P); S.append((s + s.conj().T)/2)
    return sol.t, np.array(S)


C = np.polynomial.chebyshev
pieces = {}
for e in (1, -1):
    chis, Ss = riccati_half(e)
    lo, hi = (0.0, np.pi/2) if e == 1 else (np.pi/2, np.pi)
    mid, hw = (lo + hi)/2, (hi - lo)/2
    sel = np.abs(chis - (0.0 if e == 1 else np.pi)) > 0.02
    Mt = np.array([(Ss[k] - SH_float(chis[k]))/np.sin(chis[k])**2 for k in range(chis.size)])[sel]
    u = (chis[sel] - mid)/hw
    V = C.chebvander(u, DEG)
    coef = np.linalg.lstsq(V, Mt.reshape(len(u), -1), rcond=None)[0].reshape(DEG + 1, d, d)
    coef = (coef + coef.conj().transpose(0, 2, 1))/2
    coef = np.round(coef.real*2**36)/2**36 + 1j*np.round(coef.imag*2**36)/2**36     # dyadic
    for k in range(DEG + 1):                                                            # exactly Hermitian
        for a in range(d):
            coef[k, a, a] = coef[k, a, a].real
            for b in range(a + 1, d):
                coef[k, b, a] = np.conj(coef[k, a, b])
    pieces[e] = (mid, hw, coef)
    print('half %+d fitted, resid %.2e' % (e, np.abs(np.einsum('qk,kab->qab', V, coef) - Mt).max()), flush=True)

# ---------- Arb certifier ----------
def acb_of(z):
    return acb(arb(float(z.real)), arb(float(z.imag)))


ARBC = {}
for e in (1, -1):
    mid, hw, coef = pieces[e]
    cA = [[[acb_of(coef[k, a, b]) for b in range(d)] for a in range(d)] for k in range(DEG + 1)]
    # derivative coefficients in u (exact ball recurrence)
    n = DEG; dc = [[[acb(0)]*d for _ in range(d)] for _ in range(n + 2)]
    for k in range(n, 0, -1):
        dc[k - 1] = [[dc[k + 1][a][b] + 2*k*cA[k][a][b] for b in range(d)] for a in range(d)]
    dc[0] = [[v/2 for v in row] for row in dc[0]]
    ARBC[e] = (arb(mid), arb(hw), cA, dc[:n])


def clenshaw(cs, u):
    d_ = len(cs[0]); b1 = [[acb(0)]*d_ for _ in range(d_)]; b2 = [[acb(0)]*d_ for _ in range(d_)]
    for k in range(len(cs) - 1, 0, -1):
        b0 = [[cs[k][a][b] + 2*u*b1[a][b] - b2[a][b] for b in range(d_)] for a in range(d_)]
        b2, b1 = b1, b0
    return [[cs[0][a][b] + u*b1[a][b] - b2[a][b] for b in range(d_)] for a in range(d_)]


def _derc(cs):
    n = len(cs) - 1; dd_ = len(cs[0]); out = [[[acb(0)]*dd_ for _ in range(dd_)] for _ in range(n + 2)]
    for k in range(n, 0, -1):
        out[k - 1] = [[out[k + 1][a][b] + 2*k*cs[k][a][b] for b in range(dd_)] for a in range(dd_)]
    out[0] = [[v/2 for v in row] for row in out[0]]
    return out[:max(n, 1)]


def M_dM(e, chi):
    mid, hw, cA, dc = ARBC[e]
    if (e, 'd2') not in ARBC:
        ARBC[(e, 'd2')] = _derc(dc)
    d2 = ARBC[(e, 'd2')]
    # mean-value form about the ball midpoint m
    m = arb(chi.mid()); dl = chi - m
    um = (m - mid)/hw; ub = (chi - mid)/hw
    M0 = clenshaw(cA, um); D0 = clenshaw(dc, um); D1 = clenshaw(dc, ub); D2 = clenshaw(d2, ub)
    M = [[M0[a][b] + dl*D1[a][b]/hw for b in range(d)] for a in range(d)]
    dM = [[D0[a][b]/hw + dl*D2[a][b]/(hw*hw) for b in range(d)] for a in range(d)]
    return M, dM


def fq_lo(v):
    m, ex = v.mid().man_exp(); r = arb(v.rad())
    lo = arb(v.mid()) - r
    a = lo.mid(); m2, e2 = a.man_exp(); m2, e2 = int(m2), int(e2)
    val = fmpq(m2*2**e2) if e2 >= 0 else fmpq(m2, 2**(-e2))
    return val - fmpq(1, 2**90)


def x_interval(c1, c2):
    lo = fq_lo(c2.cos()); hi = -fq_lo(-(c1.cos()))
    lo = max(lo, fmpq(-1)); hi = min(hi, fmpq(1))
    return lo, hi


KB = (3 + 3*co.NUB**2)/(3 + co.NUB**2)


def Ghat(e, c1, c2, mu):
    chi = c1.union(c2)
    xl, xu = x_interval(c1, c2)
    pt = co.Pt(xl=xl, xu=xu)
    _, W1, Ap = co.cell_parts(pt, j, q)
    Xb = pt.X; s = chi.sin(); x = chi.cos()
    c1_, c2_, c3_ = C1(Xb), C2(Xb), C3(Xb)
    M, dM = M_dM(e, chi)
    SH = []; DH = []; r = []
    for a in range(d):
        if charge[e][a]:
            sg = int(np.sign(charge[e][a]))
            SH.append(-sg*H_RF[a](Xb)); DH.append(sg*DH_RF[a](Xb))
            r.append(W1[a].imag**2*c1_)                         # |W1|^2 = ImW^2 (W1 purely imaginary, checked)
        else:
            SH.append(arb(0)); DH.append(arb(0))
            y = pt.yd[e][(idx[a][0])]
            r.append((y.real**2 + y.imag**2)*(pt.sq[e]/pt.sKU1[e])**2)
    G = [[None]*d for _ in range(d)]
    for a in range(d):
        for b in range(d):
            v = acb(Ap[a][b]) + c3_*(2*x*M[a][b] + s*dM[a][b]) - c2_*((SH[a] + SH[b])*M[a][b]
                                                                     + s*s*sum((M[a][k]*M[k][b] for k in range(d)), acb(0)))
            if a == b:
                v += c3_*DH[a] + r[a] - mu
            G[a][b] = v
    for a in range(d):
        G[a][a] = acb(G[a][a].real)
        for b in range(a + 1, d):
            m = (G[a][b] + G[b][a].conjugate())/2; G[a][b] = m; G[b][a] = m.conjugate()
    return G, W1


def pd(G):
    """interval LDL*: True only if every Hermitian matrix in the enclosure is positive definite."""
    n = len(G); A = [row[:] for row in G]
    for k in range(n):
        piv = A[k][k].real
        if not piv > 0:
            return False
        for i in range(k + 1, n):
            f = A[i][k]/piv
            for jj in range(k + 1, n):
                A[i][jj] = A[i][jj] - f*A[k][jj]
            A[i][i] = acb(A[i][i].real)
    return True


PI = arb.pi()
# float look at the certificate before the Arb cover (midpoints of tiny balls)
for e in (1, -1):
    worst = 1e9
    for ch in (np.linspace(1e-6, np.pi/2 - 1e-6, 120) if e == 1 else np.linspace(np.pi/2 + 1e-6, np.pi - 1e-6, 120)):
        c = arb(fmpq(int(ch*2**50), 2**50)); G, _ = Ghat(e, c, c + arb(fmpq(1, 2**50)), mu0)
        Gf = np.array([[complex(float(v.real.mid()), float(v.imag.mid())) for v in row] for row in G])
        ev = np.linalg.eigvalsh((Gf + Gf.conj().T)/2)[0]
        if ev < worst:
            worst, wc = ev, ch
    print('half %+d: float min eig of G/w - mu0 = %.5f at chi %.4f  (%.0fs)' % (e, worst, wc, time.time() - T0), flush=True)
if len(sys.argv) > 6 and sys.argv[6] == 'probe':
    raise SystemExit
res = {}
for e in (1, -1):
    lo, hi = (arb(0), PI/2) if e == 1 else (PI/2, PI)
    N0 = 48
    kn = [lo] + [arb(fmpq(int(round((float(lo.mid()) + (float(hi.mid()) - float(lo.mid()))*i/N0)*2**32)), 2**32))
                 for i in range(1, N0)] + [hi]
    stack = [(kn[i], kn[i + 1], 0) for i in range(N0)]
    leaves = 0; ok = True; checkedW = False
    while stack:
        a, b, dd = stack.pop()
        G, W1 = Ghat(e, a, b, mu0)
        if not checkedW:
            assert all(abs(w.real) < 1e-25 for w in W1); checkedW = True
        if pd(G):
            leaves += 1
            if leaves % 100 == 0:
                print("   ... %d leaves, chi %.4f, depth %d, %.0fs" % (leaves, float(a.mid()), dd, time.time() - T0), flush=True)
            continue
        if dd >= 30:
            ok = False; print('  FAIL near chi = %.6f' % float(a.mid()), flush=True); break
        m = arb(fmpq(int(round(float(((a + b)/2).mid())*2**60)), 2**60))
        stack += [(a, m, dd + 1), (m, b, dd + 1)]
    res[e] = (ok, leaves)
    print('half %+d: G/w - mu0 PD on cover: %s (%d leaves) %.0fs' % (e, ok, leaves, time.time() - T0), flush=True)
# jump at pi/2: J = S(pi/2+) - S(pi/2-) = M_{-}(pi/2) - M_{+}(pi/2) (S_H = 0 at x = 0 exactly since h has the factor x; sin = 1)
c = PI/2
Mp, _ = M_dM(1, c); Mm, _ = M_dM(-1, c)
J = [[Mm[a][b] - Mp[a][b] for b in range(d)] for a in range(d)]
for a in range(d):
    J[a][a] = acb(J[a][a].real)
Jf = np.array([[complex(float(v.real.mid()), float(v.imag.mid())) for v in row] for row in J])
wJ, UJ = np.linalg.eigh((Jf + Jf.conj().T)/2)
k = int(np.sum(wJ <= 0))
Up = UJ[:, k:]
R = [[sum((acb_of(np.conj(Up[a, kk]))*J[a][b]*acb_of(Up[b, ll]) for a in range(d) for b in range(d)), acb(0))
      for ll in range(Up.shape[1])] for kk in range(Up.shape[1])]
for a in range(len(R)):
    R[a][a] = acb(R[a][a].real)
    for b in range(a + 1, len(R)):
        m = (R[a][b] + R[b][a].conjugate())/2; R[a][b] = m; R[b][a] = m.conjugate()
okJ = pd(R) if R else True
allok = res[1][0] and res[-1][0] and okJ
print('jump at pi/2: float eig', np.round(wJ, 4), '=> at most', k, 'eigenvalues <= 0, certified:', okJ)
print('RESULT cell (%g,%g): %s  #eig(L|trace-free) <= %r is at most %d   (mu_prime %g, deg %d, %.0fs)'
      % (j, q, 'CERTIFIED' if allok else 'NOT CERTIFIED', mu0, k, mup, DEG, time.time() - T0))
