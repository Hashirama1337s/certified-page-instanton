# BAR-L null: S^2 x S^2, cell j = 0 (all 9 trace-free components), through the same Riccati builder (build.py) and the same
# Arb certifier (cert_core.py: ghat_arb / cert_piece / inertia_le).  Plus the exact eigenvector check (h = g1 - g2 is parallel,
# so its frame components are constant: verify A(theta) Y0 = -2 Y0 symbolically for a constant Y0 found numerically).
import sys, json, time, pickle
import numpy as np
import sympy as sp
from flint import arb, acb, fmpq
import s2s2
from s2s2 import S2Half, load, change_of_basis, ev_arb, th
from build import build_half, check_float
from cert_core import ArbPiece, cert_piece, inertia_le, PI
import cellop as co

T0 = time.time()
mu0 = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
mup = float(sys.argv[2]) if len(sys.argv) > 2 else 1.5
log = open('logs/s2_run_%g.log' % mu0, 'w')


def say(*a):
    s = ' '.join(str(t) for t in a)
    print(s, flush=True); log.write(s + '\n'); log.flush()


D = load()
say('symbolic data loaded %.0fs' % (time.time() - T0))
# the cleaned expressions must equal the raw derivation (numeric check at random interior points, 30 digits)
Draw = load(raw=True)
import random
worst = 0
for i in (1, 2):
    for key in ('Areg', 'Afull'):
        for _ in range(4):
            t0 = sp.Rational(random.randint(5, 150), 200)
            diff = (D[i][key] - Draw[i][key]).subs(th, t0)
            worst = max(worst, max(abs(complex(sp.N(v, 30))) for v in diff))
    for key in ('h', 'dh'):
        for a in range(9):
            t0 = sp.Rational(random.randint(5, 150), 200)
            worst = max(worst, abs(complex(sp.N((D[i][key][a] - Draw[i][key][a]).subs(th, t0), 30))))
say('  clean vs raw symbolic data: max |diff| at random points = %.1e' % worst)
assert worst < 1e-20
for i in (1, 2):
    say(' half i=%d ker %s exps %s c2 %s c3 %s ptil %s wtil %s' % (i, D[i]['ker'], D[i]['exps'], D[i]['c2'], D[i]['c3'],
                                                                    D[i]['ptil'], D[i]['wtil']))
# ---- exact eigenvector at -2 (basis of half 1) ----------------------------------------------------------------
H1 = S2Half(0, D)
Am = np.array([H1.A(c) for c in (0.3, 0.9, 1.7, 2.6)])
null = None
for c, A in zip((0.3, 0.9, 1.7, 2.6), Am):
    w, U = np.linalg.eigh(A + 2*np.eye(9))
    say('  A+2 smallest |eig| at chi=%.1f:' % c, np.round(w[np.argsort(np.abs(w))[:2]], 12))
w, U = np.linalg.eigh(sum((A + 2*np.eye(9)).conj().T @ (A + 2*np.eye(9)) for A in Am))
Y0 = U[:, 0]; say('  common null vector residual', w[0], 'Y0', np.round(Y0, 6))
# rationalize Y0 (phase-fixed) and verify exactly
k = np.argmax(np.abs(Y0)); Y0 = Y0/Y0[k]
Ys = sp.Matrix([sp.nsimplify(complex(np.round(v.real, 10) + 1j*np.round(v.imag, 10)), [sp.sqrt(2)]) for v in Y0])
res = sp.simplify(D[1]['Afull']*Ys + 2*Ys)
exact = all(sp.simplify(sp.expand_trig(r)) == 0 for r in res)
say('  exact check A(theta) Y0 + 2 Y0 == 0 symbolically:', exact, ' Y0 =', list(Ys))
# Y0 must be admissible at both bolts: components outside each bolt kernel vanish (Y0 constant -> must be zero there)
C21 = change_of_basis(D[1], D[2])          # coordinates in basis 2 = C21 * coordinates in basis 1
Y2 = sp.simplify(C21*Ys)
adm1 = all(Ys[t] == 0 for t in range(9) if t not in D[1]['ker'])
adm2 = all(sp.simplify(Y2[t]) == 0 for t in range(9) if t not in D[2]['ker'])
say('  Y0 supported on the bolt kernels (end x=+1: %s, end x=-1: %s)' % (adm1, adm2))
# ---- Riccati certificate: #eig(L|tf, j=0) <= mu0 is at most k --------------------------------------------------
halves = {}
for end in (0, 1):
    h = S2Half(end, D)
    half, pieces, jumps = build_half(h, 0, 0, end, mup, deg=24, half=h, Tblow=float(sys.argv[3]) if len(sys.argv) > 3 else 40.0)
    for (lo, hi, r, worst, wch) in check_float(pieces, mu0):
        say('  float end %d piece [%.4f, %.4f] fit %.1e min eig Ghat %.5f at %.4f' % (end, lo, hi, r, worst, wch))
    for (cc, J) in jumps:
        say('   float jump at %.4f eig' % cc, np.round(np.linalg.eigvalsh(J), 4))
    halves[end] = (h, pieces, jumps)
ok_all = True; kt = 0
APs = {}
for end in (0, 1):
    h, pieces, jumps = halves[end]
    APs[end] = []
    for p, r in pieces:
        ap = ArbPiece(p.coef, arb(p.lo), arb(p.hi))
        def fix(v):
            if abs(v) < 1e-15:
                return arb(0)
            if abs(v - np.pi/2) < 1e-12:
                return PI/2
            if abs(v - np.pi) < 1e-12:
                return PI
            return arb(v)
        t = time.time()
        ok, leaves, info = cert_piece(h, ap, fix(p.lo), fix(p.hi), mu0, 0.0)
        say('  ARB end %d piece [%.6f, %.6f] %s leaves %d info %s %.0fs' % (end, p.lo, p.hi, 'PD' if ok else 'FAILED', leaves, info, time.time() - t))
        ok_all &= ok
        APs[end].append((ap, p.lo, p.hi))


def S_at(h, ap, chi):
    env = {'theta': acb(chi/2)}
    M, _ = ap.MdM(chi)
    s2 = chi.sin()**2
    out = [[s2*M[a][b] for b in range(9)] for a in range(9)]
    for a in range(9):
        if a not in h.ker:
            out[a][a] = out[a][a] - h.s[a]*ev_arb(h.Dd['h'][a], env).real
    return out


def jump_check(J, label):
    global ok_all, kt
    Jf = np.array([[complex(float(v.real.mid()), float(v.imag.mid())) for v in row] for row in J]); Jf = (Jf + Jf.conj().T)/2
    w, U = np.linalg.eigh(Jf); k = int(np.sum(w < 0))
    ok = inertia_le(J, U[:, k:])
    say('  ARB jump %s float eig %s => at most %d eigs <= 0: %s' % (label, np.round(w, 4), k, 'CERT' if ok else 'FAILED'))
    ok_all &= ok; kt += k


for end in (0, 1):
    h, pieces, jumps = halves[end]
    for (cc, Jf) in jumps:
        c = arb(cc)
        left = [p for p in APs[end] if abs(p[2] - cc) < 1e-14][0]; right = [p for p in APs[end] if abs(p[1] - cc) < 1e-14][0]
        Sr = S_at(h, right[0], c); Sl = S_at(h, left[0], c)
        jump_check([[Sr[a][b] - Sl[a][b] for b in range(9)] for a in range(9)], 'end %d at %.5f' % (end, cc))
# mid jump in the global basis of half 1:  J = C12 S_pi C12^* - S_0,  C12 = coordinates-in-basis-1 from basis 2
C12 = change_of_basis(D[2], D[1])
Ca = [[ev_arb(sp.nsimplify(C12[a, b]), {}) for b in range(9)] for a in range(9)]
h0 = halves[0][0]; hp = halves[1][0]
l0 = [p for p in APs[0] if abs(p[2] - np.pi/2) < 1e-12][0]; fp = [p for p in APs[1] if abs(p[1] - np.pi/2) < 1e-12][0]
c = PI/2
S0 = S_at(h0, l0[0], c); Sp = S_at(hp, fp[0], c)
Spg = [[sum((Ca[a][k_]*Sp[k_][l_]*Ca[b][l_].conjugate() for k_ in range(9) for l_ in range(9)), acb(0)) for b in range(9)] for a in range(9)]
jump_check([[Spg[a][b] - S0[a][b] for b in range(9)] for a in range(9)], 'pi/2')
say('RESULT S2xS2 j=0: certified #eig(L|trace-free) <= %g is at most %d %s; exact eigenvalue -2 (eigenvector verified: %s, admissible: %s) time %.0fs'
    % (mu0, kt, '' if ok_all else '(NOT CERTIFIED)', exact, adm1 and adm2, time.time() - T0))
json.dump(dict(mu0=mu0, mup=mup, ok=bool(ok_all), count_le=kt, exact_m2=bool(exact), admissible=bool(adm1 and adm2),
               Y0=[str(v) for v in Ys]), open('s2_result.json', 'w'), indent=1)
