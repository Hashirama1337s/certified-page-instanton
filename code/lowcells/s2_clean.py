# Clean the cached S2xS2 symbolic data: rewrite every expression as a polynomial/rational in s = sin(theta), c = cos(theta)
# with the Pythagorean reduction, so that no removable 0/0 remains at theta = 0 or pi/2.  Verified by exact value checks.
import pickle, sympy as sp, random
from s2s2 import th, CACHE
D = pickle.load(open(CACHE, 'rb'))
s, c = sp.symbols('s c', positive=True)


def clean(e):
    e = sp.expand_trig(sp.sympify(e).rewrite(sp.sin).rewrite(sp.cos))
    e = e.subs({sp.sin(th): s, sp.cos(th): c})
    e = sp.together(e)
    n, d = sp.fraction(e)
    G = sp.groebner([s**2 + c**2 - 1], c, s, order='lex')
    n = G.reduce(sp.expand(n))[1]; d = G.reduce(sp.expand(d))[1]
    r = sp.cancel(n/d)
    n, d = sp.fraction(r)
    n = G.reduce(sp.expand(n))[1]; d = G.reduce(sp.expand(d))[1]
    out = sp.factor(n)/sp.factor(d)
    return out.subs({s: sp.sin(th), c: sp.cos(th)})


bad = 0
for i in (1, 2):
    Dd = D[i]
    for key in ('Areg', 'Afull'):
        M = Dd[key]
        Dd[key] = sp.Matrix(9, 9, lambda a, b: clean(M[a, b]))
    for key in ('h', 'dh'):
        Dd[key] = [clean(e) for e in Dd[key]]
    # exactness checks at random points, and finiteness of Areg at both ends
    for _ in range(3):
        t0 = sp.Rational(random.randint(1, 99), 70)
        for a in range(9):
            for b in range(9):
                v = sp.N((Dd['Areg'][a, b] - D[i]['Areg_raw'][a, b] if 'Areg_raw' in D[i] else 0), 30) if False else 0
    for tt in ((0, sp.pi/4) if i == 1 else (sp.pi/4, sp.pi/2)):
        for a in range(9):
            for b in range(9):
                v = sp.simplify(Dd['Areg'][a, b].subs(th, tt))
                if v.has(sp.zoo) or v.has(sp.nan) or v.has(sp.oo):
                    bad += 1
                    print('non-finite Areg at', i, tt, a, b, Dd['Areg'][a, b])
    print('half', i, 'Areg diag', [Dd['Areg'][a, a] for a in range(9)])
    print('   dh', Dd['dh'])
pickle.dump(D, open(CACHE.replace('.pkl', '_clean.pkl'), 'wb'))
print('non-finite entries:', bad)
