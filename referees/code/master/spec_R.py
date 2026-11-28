# Referee B3c: own Chebyshev-Gauss collocation for the four variants of the printed master equation.
# y'' + C y' + D y = -(lt/A) y ; y = (1-x^2)^s u, s = less-singular bolt exponent, u polynomial.
import sympy as sp, mpmath as mp, numpy as np, sys, json
mp.mp.dps = 50
x, nu = sp.symbols('x nu')
nuv = [r_ for r_ in sp.Poly(nu**4+4*nu**3-6*nu**2+12*nu-3, nu).nroots(n=60) if r_.is_real and r_ > 0][0]
De = 3 + 6*nu**2 - nu**4
A = (3 - nu**2 - nu**2*(1+nu**2)*x**2)*(1-x**2)/(1-nu**2*x**2)
B = (1 - nu**2*x**2)/De
d_ = (3-nu**2)/De; b_ = -(3+nu**4)/De; c_ = nu**2*(1+nu**2)/De
W = c_*x**4 + b_*x**2 + d_
E = 2*x*(b_ + 2*c_*x**2)/W
Wpp = (2*b_ + 12*c_*x**2)/W
Bp = sp.diff(B, x)/B; Bpp = sp.diff(B, x, 2)/B
pref = (-1 + 2*nu**2 - nu**4)/De**2
F_pr = 2*x*(3 + nu**2 + x**2)/(B*W)*pref
F_co = 2*x*(3 + nu**2*x**2)/(B*W)*pref
def CD(F, dfac):
    om = (4*Bpp + E**2 - 2*Wpp)/F
    return 3*E + Bp + om, E**2/2 + dfac*E*Bp - Bp**2 + Wpp + sp.Rational(3, 2)*E*om
variants = {'printed': (F_pr, sp.Rational(3, 2)), 'F_fixed': (F_co, sp.Rational(3, 2)),
            'D_fixed': (F_pr, 3), 'both_fixed': (F_co, 3)}
out = {}
for name, (F, dfac) in variants.items():
    C, D = CD(F, dfac)
    Cf = sp.lambdify(x, C.subs(nu, nuv), 'mpmath'); Df = sp.lambdify(x, D.subs(nu, nuv), 'mpmath')
    Af = sp.lambdify(x, A.subs(nu, nuv), 'mpmath')
    # indicial exponents for y at x=-1 (t = 1+x) and at x=0
    tt = mp.mpf('1e-30')
    c0 = tt*Cf(-1 + tt); d0 = tt**2*Df(-1 + tt)
    sb = sorted([(1 - c0 + s*mp.sqrt((1 - c0)**2 - 4*d0))/2 for s in (1, -1)])
    c0z = tt*Cf(tt); d0z = tt**2*Df(tt)
    sz = sorted([(1 - c0z + s*mp.sqrt((1 - c0z)**2 - 4*d0z))/2 for s in (1, -1)])
    c0p = tt*Cf(1 - tt); d0p = tt**2*Df(1 - tt)
    sbp = sorted([(1 + c0p + s*mp.sqrt((1 + c0p)**2 - 4*d0p))/2 for s in (1, -1)])  # t = 1-x: C -> -C
    s = sb[1]
    res = {'bolt_m1': [mp.nstr(v, 18) for v in sb], 'bolt_p1': [mp.nstr(v, 18) for v in sbp],
           'x0': [mp.nstr(v, 18) for v in sz]}
    print(name, 'exponents y at x=-1:', res['bolt_m1'], ' x=+1:', res['bolt_p1'], ' x=0:', res['x0'], flush=True)
    for N in [int(a) for a in sys.argv[1:]]:
        th = [mp.pi*(2*j + 1)/(2*N) for j in range(N)]
        L = np.zeros((N, N))
        for i, tj in enumerate(th):
            xi = mp.cos(tj)
            a, Cc, Dd = Af(xi), Cf(xi), Df(xi)
            wp = -2*s*xi/(1 - xi**2)
            wpp = -2*s*(1 + xi**2)/(1 - xi**2)**2 + 4*s**2*xi**2/(1 - xi**2)**2
            k1 = a*(Cc + 2*wp); k0 = a*(Dd + wpp + Cc*wp)
            for k in range(N):
                T = mp.cos(k*tj); Tp = k*mp.sin(k*tj)/mp.sin(tj); Tpp = (xi*Tp - k**2*T)/(1 - xi**2)
                L[i, k] = float(-(a*Tpp + k1*Tp + k0*T))
        Tm = np.array([[np.cos(k*float(tj)) for k in range(N)] for tj in th])
        ev, V = np.linalg.eig(np.linalg.solve(Tm, L))
        idx = [i for i in np.argsort(ev.real) if abs(ev[i].imag) < 1e-8]
        rows = []
        for i in idx[:8]:
            co = V[:, i].real
            par = 'even' if np.linalg.norm(co[1::2]) < 1e-6*np.linalg.norm(co) else ('odd' if np.linalg.norm(co[0::2]) < 1e-6*np.linalg.norm(co) else 'mixed')
            rows.append((float(ev[i].real), par))
        print('  N=%d' % N, ['%.13f %s' % rw for rw in rows], flush=True)
        res['N%d' % N] = rows
    out[name] = res
json.dump(out, open('spec_R.json', 'w'), indent=1)
