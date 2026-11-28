# Referee B3c solver module (same discretisation as spec_R.py); returns lowest even eigenvalue, Chebyshev coeffs of u, s.
import sympy as sp, mpmath as mp, numpy as np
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
VAR = {'printed': (F_pr, sp.Rational(3, 2)), 'F_fixed': (F_co, sp.Rational(3, 2)),
       'D_fixed': (F_pr, 3), 'both_fixed': (F_co, 3)}
def solve(name, N):
    F, dfac = VAR[name]
    om = (4*Bpp + E**2 - 2*Wpp)/F
    C, D = 3*E + Bp + om, E**2/2 + dfac*E*Bp - Bp**2 + Wpp + sp.Rational(3, 2)*E*om
    Cf = sp.lambdify(x, C.subs(nu, nuv), 'mpmath'); Df = sp.lambdify(x, D.subs(nu, nuv), 'mpmath')
    Af = sp.lambdify(x, A.subs(nu, nuv), 'mpmath')
    tt = mp.mpf('1e-30'); c0 = tt*Cf(-1+tt); d0 = tt**2*Df(-1+tt)
    s = (1 - c0 + mp.sqrt((1 - c0)**2 - 4*d0))/2
    thn = [mp.pi*(2*j+1)/(2*N) for j in range(N)]
    L = np.zeros((N, N)); Tm = np.zeros((N, N))
    for i, tj in enumerate(thn):
        xi = mp.cos(tj); a, Cc, Dd = Af(xi), Cf(xi), Df(xi)
        wp = -2*s*xi/(1-xi**2); wpp = (-2*s*(1+xi**2) + 4*s**2*xi**2)/(1-xi**2)**2
        k1 = a*(Cc + 2*wp); k0 = a*(Dd + wpp + Cc*wp)
        for k in range(N):
            T = mp.cos(k*tj); Tp = k*mp.sin(k*tj)/mp.sin(tj); Tpp = (xi*Tp - k**2*T)/(1-xi**2)
            L[i, k] = float(-(a*Tpp + k1*Tp + k0*T)); Tm[i, k] = float(T)
    ev, V = np.linalg.eig(np.linalg.solve(Tm, L))
    i = [j for j in np.argsort(ev.real) if abs(ev[j].imag) < 1e-8][0]
    co = V[:, i].real; co = co/co[0]
    return float(ev[i].real), [float(c) for c in co], float(s)
