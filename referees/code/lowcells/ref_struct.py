# REFEREE-L structural checks (referee seat; reads seat files, writes nothing there).
# 1. every stored certificate tiles [0, pi/2] and [pi/2, pi] exactly, bolt ends are exactly 0 / pi,
#    and every interior piece boundary carries a listed jump (an unlisted cut = an uncounted jump).
# 2. exact (sympy) bolt charges ImW_a(+-1): integers, nu-independent; kernel sets equal the float ones used by the seat.
import sys, glob, pickle, os
import numpy as np
import sympy as sp
SEAT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'seat')
sys.path.insert(0, SEAT)
import cellop as co

bad = 0
for fn in sorted(glob.glob(os.path.join(SEAT, 'S_*.pkl'))):
    if 's2s2' in fn:
        continue
    D = pickle.load(open(fn, 'rb'))
    msg = []
    for end, (A, B) in ((0, (0.0, np.pi/2)), (1, (np.pi/2, np.pi))):
        P = sorted([(float(lo), float(hi)) for lo, hi, c in D['halves'][end]])
        ok = P[0][0] == A and P[-1][1] == B and all(P[i][1] == P[i + 1][0] for i in range(len(P) - 1))
        interior = {P[i][1] for i in range(len(P) - 1)}
        jumps = {float(c) for c, J in D['jumps'][end]}
        ok2 = interior == jumps
        msg.append('half %d: %d pieces, tiles=%s, interior cuts %s, listed jumps %s, match=%s'
                   % (end, len(P), ok, sorted(round(v, 6) for v in interior), sorted(round(v, 6) for v in jumps), ok2))
        bad += (not ok) + (not ok2)
    print(os.path.basename(fn), '(j,q)=(%g,%g) mu0=%g' % (D['j'], D['q'], D['mu0']))
    for m in msg:
        print('   ', m)

X, NU = co.X_, co.NU_
G01 = co.G1[(1, 0, 1)]; G23 = co.G1[(1, 2, 3)]
for (j, q) in ((0, 0), (0.5, 0.5), (0.5, -0.5), (1, 0)):
    idx = co.cell_index(j, q)
    for xe in (1, -1):
        ch = []
        for (t, k) in idx:
            e = sp.nsimplify(2*sp.Rational(k).limit_denominator(4)) - (G01*co.N01[t] + G23*co.S_TAU[t])
            v = sp.simplify(sp.cancel(e.subs(X, xe)))
            ch.append(v)
        exact_int = all(v.is_Integer for v in ch)
        ker_exact = [a for a, v in enumerate(ch) if v == 0]
        ker_seat = co.bolt_kernel(j, q, xe)
        print('cell (%g,%g) bolt x=%+d: ImW = %s, all integer & nu-free: %s, kernel exact %s == seat %s: %s'
              % (j, q, xe, ch, exact_int, ker_exact, ker_seat, ker_exact == ker_seat))
        bad += (not exact_int) + (ker_exact != ker_seat)
print('STRUCT', 'OK' if bad == 0 else 'PROBLEMS %d' % bad)
