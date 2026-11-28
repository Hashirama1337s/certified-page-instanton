# Referee B3c: (a) mu = lt/S; (b) full-tensor check: build (p,q,r) from the master-eq eigenfunction via TT,
# then test the theta-theta and psi-psi eigen-equations (not used in the reduction). Null: printed-eq eigenfunction.
import sympy as sp, mpmath as mp, numpy as np, pickle
mp.mp.dps = 40
dat = pickle.load(open('derive_R.pkl', 'rb'))
x, th = sp.symbols('x th', real=True)
S, al, mu = sp.symbols('S alpha mu', positive=True)
nu = sp.Symbol('nu', positive=True)
Af_, Bf_ = sp.Function('A')(x), sp.Function('B')(x)
p, q, r = [sp.Function(n)(x) for n in ('p', 'q', 'r')]
Lh, div, tr, g = dat['Lh'], dat['div'], dat['tr'], dat['g']
nuv = [r_ for r_ in sp.Poly(nu**4+4*nu**3-6*nu**2+12*nu-3, nu).nroots(n=50) if r_.is_real and r_ > 0][0]
De = 3 + 6*nu**2 - nu**4
Ax = ((3 - nu**2 - nu**2*(1+nu**2)*x**2)*(1-x**2)/(1-nu**2*x**2)).subs(nu, nuv)
Bx = ((1 - nu**2*x**2)/De).subs(nu, nuv)
Sv = 3*(1+nuv**2); alv = 1/(2*(3+nuv**2))
print('S =', sp.N(Sv, 20))
for name, lt in [('both', '-5.2777288695952'), ('F_fixed', '-5.747354784568'), ('D_fixed', '-6.00097041201'), ('printed', '-6.44142027579817')]:
    print(name, 'mu = lt/S =', sp.N(sp.Float(lt, 30)/Sv, 15))
qs = sp.solve(sp.Eq(tr, 0), q)[0]
rs = sp.solve(sp.Eq(div[0].subs(q, qs), 0), r)[0]
qs2 = qs.subs(r, rs)
import importlib.util
spec = importlib.util.spec_from_file_location('s', 'solver_R.py'); s_ = importlib.util.module_from_spec(spec); spec.loader.exec_module(s_)
for variant, muref in [('both_fixed', None), ('printed', None)]:
    lt, coef, s = s_.solve(variant, 32)
    muv = lt/float(Sv)
    U = sum(sp.Float(c, 17)*sp.chebyshevt(k, x) for k, c in enumerate(coef))
    pe = U*(1 - x**2)**sp.Float(s, 20)
    sub = {Af_: Ax, Bf_: Bx}
    rex = rs.subs(p, pe).subs(sub).doit().subs({S: Sv, al: alv})
    qex = qs2.subs(p, pe).subs(sub).doit().subs({S: Sv, al: alv})
    for comp in [(1, 1), (2, 2)]:
        hcomp = {(1, 1): r, (2, 2): q}[comp]
        expr = (Lh[comp] - mu*hcomp)
        expr = expr.subs(sub).subs({S: Sv, al: alv, mu: muv})
        expr = expr.subs({q: qex, r: rex, p: pe}).doit()
        scale = (Lh[comp]).subs(sub).subs({S: Sv, al: alv}).subs({q: qex, r: rex, p: pe}).doit()
        vals = []
        for xv in [-0.7, -0.31, 0.13, 0.55]:
            v = sp.N(expr.subs({x: xv, th: 0.6}), 25); sc = sp.N(scale.subs({x: xv, th: 0.6}), 25)
            vals.append(float(abs(v)/abs(sc)))
        print(variant, 'lt=%.13f mu=%.12f' % (lt, muv), 'component', comp, 'relative residual', ['%.1e' % v for v in vals], flush=True)
