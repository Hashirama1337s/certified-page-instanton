# Referee B3c: independent coordinate-basis derivation of the U(2)-invariant TT master equation.
# Own code; does not use seat geom.py. Coordinates (x, th, psi, phi); A(x), B(x) generic.
import sympy as sp, pickle, time, sys
t0 = time.time()
x, th = sp.symbols('x th', real=True)
S, al, mu = sp.symbols('S alpha mu', positive=True)
A = sp.Function('A')(x); B = sp.Function('B')(x)
X = [x, th, sp.Symbol('psi'), sp.Symbol('phi')]
K = 4*al**2*S*A
cth, sth = sp.cos(th), sp.sin(th)
g = sp.zeros(4)
g[0,0] = S/A; g[1,1] = S*B
g[2,2] = K; g[2,3] = g[3,2] = K*cth/2; g[3,3] = K*cth**2/4 + S*B*sth**2
gi = sp.simplify(g.inv())
p, q, r = [sp.Function(n)(x) for n in ('p','q','r')]
h = sp.zeros(4)
h[0,0] = p; h[1,1] = r
h[2,2] = q; h[2,3] = h[3,2] = q*cth/2; h[3,3] = q*cth**2/4 + r*sth**2
n = 4
def d(e, i): return sp.diff(e, X[i])
Gam = [[[sp.simplify(sum(gi[a,e]*(d(g[e,b],c)+d(g[e,c],b)-d(g[b,c],e)) for e in range(n))/2)
         for c in range(n)] for b in range(n)] for a in range(n)]
print('Gamma done', time.time()-t0, flush=True)
# Riemann R^a_{bcd}
def Riem(a,b,c,dd):
    e_ = d(Gam[a][dd][b], c) - d(Gam[a][c][b], dd)
    e_ += sum(Gam[a][c][e]*Gam[e][dd][b] - Gam[a][dd][e]*Gam[e][c][b] for e in range(n))
    return e_
R = [[[[sp.simplify(Riem(a,b,c,dd)) for dd in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]
Ric = sp.Matrix(n, n, lambda b, dd: sp.simplify(sum(R[a][b][a][dd] for a in range(n))))
print('Riemann done', time.time()-t0, flush=True)
Rl = [[[[sum(g[a,e]*R[e][b][c][dd] for e in range(n)) for dd in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]
hu = gi*h*gi
# nabla h
T = [[[d(h[a,b],c) - sum(Gam[e][c][a]*h[e,b] + Gam[e][c][b]*h[a,e] for e in range(n))
       for b in range(n)] for a in range(n)] for c in range(n)]  # T[c][a][b]
def DDh(dd, c, a, b):
    e_ = d(T[c][a][b], dd)
    e_ -= sum(Gam[e][dd][c]*T[e][a][b] + Gam[e][dd][a]*T[c][e][b] + Gam[e][dd][b]*T[c][a][e] for e in range(n))
    return e_
Lh = sp.zeros(4)
for a in range(n):
    for b in range(a, n):
        lap = sum(gi[dd,c]*DDh(dd,c,a,b) for dd in range(n) for c in range(n) if gi[dd,c] != 0)
        rh = sum(Rl[a][c][b][dd]*hu[c,dd] for c in range(n) for dd in range(n))
        Lh[a,b] = Lh[b,a] = sp.simplify(-lap - 2*rh)
print('Lh done', time.time()-t0, flush=True)
div = [sp.simplify(sum(gi[a,c]*T[c][a][b] for a in range(n) for c in range(n))) for b in range(n)]
tr = sp.simplify(sum(gi[a,b]*h[a,b] for a in range(n) for b in range(n)))
print('div:', div)
print('trace:', tr)
pickle.dump(dict(g=g, Ric=Ric, Lh=Lh, div=div, tr=tr), open(sys.argv[1], 'wb'))
print('saved', time.time()-t0)
