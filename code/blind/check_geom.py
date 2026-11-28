"""Positive controls for the symbolic coordinate geometry: Einstein condition Ric = g (Lambda = 1) EXACTLY in t and nu
(numerator reduced modulo Page's quartic), S4 constant curvature, volume identity, null (perturbed nu violates Einstein)."""
import sympy as sp, time
from cellbuild import geo
from metrics import subs_dict, profile, vol, t, n

t0 = time.time()
QUART = sp.Poly(n**4 + 4*n**3 - 6*n**2 + 12*n - 3, n)
for u1 in (True, False):
    gm = geo(u1)
    Ric = gm.ricci_frame()
    Rf = gm.Rf
    print('u1', u1, 'riemann built %.1fs' % (time.time() - t0), flush=True)
    names = ['Page', 'S4', 'CP2'] if u1 else ['S2S2', 'Page']
    for name in names:
        rep, G = subs_dict(name)
        gf = {(0, 0): G[0], (1, 1): G[1], (2, 3): 2 * G[2], (3, 2): 2 * G[2]} if u1 else {(i, i): G[i] for i in range(4)}
        worst = 0
        for A in range(4):
            for B in range(4):
                r = sp.cancel(sp.together(Ric[(A, B)].subs(rep) - gf.get((A, B), 0)))
                if name == 'Page' and r != 0:
                    num, den = sp.fraction(r)
                    num = sp.rem(sp.Poly(sp.expand(num), n), QUART).as_expr()
                    r = sp.cancel(num)
                if r != 0:
                    worst += 1
                    print('   Ric mismatch', name, A, B, r)
        vv = sp.cancel(vol(name)**2 - G[0] * G[1] * G[2] * G[3])
        print(name, 'Ric - g exact zero:', worst == 0, ' vol^2 identity:', vv == 0, flush=True)
        if name == 'S4':
            bad = 0
            for (A, C, B, Dd), val in Rf.items():
                ex = (gf.get((A, B), 0) * gf.get((C, Dd), 0) - gf.get((A, Dd), 0) * gf.get((C, B), 0)) / 3
                if sp.cancel(sp.together(val.subs(rep) - ex)) != 0:
                    bad += 1
            print('S4 constant curvature R = (g g - g g)/3 in frame: mismatches', bad, flush=True)
    if u1:
        rep, G = subs_dict('Page')
        gf = {(0, 0): G[0], (1, 1): G[1], (2, 3): 2 * G[2], (3, 2): 2 * G[2]}
        nuv = sp.Float('0.28170155790877400592', 30)
        for fac in (1, sp.Float('1.01', 30)):
            mx = 0
            for A in range(4):
                for B in range(4):
                    e = Ric[(A, B)].subs(rep) - gf.get((A, B), 0)
                    for tv in ('0.3', '0.7', '1.4'):
                        val = abs(sp.N(e.subs({n: nuv * fac, t: sp.Float(tv, 30)}), 20))
                        mx = max(mx, val)
            print('null test max|Ric - g| over frame comps, t in {0.3,0.7,1.4}, nu x', fac, ':', sp.N(mx, 5), flush=True)
print('done %.1fs' % (time.time() - t0))
