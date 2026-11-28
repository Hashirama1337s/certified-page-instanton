"""generic_M.py - step 1 of BAR-M in GENERIC cohomogeneity-one form (geom.py frame engine, copied from seatA):
  g = Ag^2 dx^2 + Cg^2 (s1^2+s2^2) + Bg^2 s3^2,  h = diag(a, c, c, b) in the orthonormal frame.
Prints (div h)_0 and L00 = (L h)_00, L11, L33 in terms of log-derivatives, and saves them (logs/generic_M.pkl)."""
import pickle, sys, time
import sympy as sp
here = __file__.replace('\\', '/').rsplit('/', 1)[0]
sys.path.insert(0, here)
from geom import x, Af, Bf, Cf, structure, connection, riemann, lich, div, ricci

t0 = time.time()
a, b, c = [sp.Function(n)(x) for n in ('a', 'b', 'c')]
h = sp.diag(a, c, c, b)
Cs = structure(); G = connection(Cs); R = riemann(Cs, G, Af)
Lh = lich(h, G, R, Af)
dv = div(h, G, Af)
Ric = ricci(R)
out = {'L': [[sp.expand(Lh[i, j]) for j in range(4)] for i in range(4)], 'div': [sp.expand(v) for v in dv],
       'Ric': [[sp.expand(Ric[i, j]) for j in range(4)] for i in range(4)]}
pickle.dump(out, open(here + '/logs/generic_M.pkl', 'wb'))
print('built', round(time.time() - t0, 2))
print('div0 =', sp.collect(sp.expand(dv[0] * Af), [a, b, c, sp.diff(a, x)]))
print('div123 =', [sp.simplify(v) for v in dv[1:]])
print('offdiag L zero:', all(sp.simplify(Lh[i, j]) == 0 for i in range(4) for j in range(4) if i != j))
L00 = sp.expand(Lh[0, 0])
print('L00 contains b\',c\',b\'\',c\'\':', [L00.has(sp.diff(f, x, k)) for f in (b, c) for k in (1, 2)])
print('L00 =', sp.collect(L00, [sp.diff(a, x, 2), sp.diff(a, x), a, b, c]))
print('time', round(time.time() - t0, 2))
