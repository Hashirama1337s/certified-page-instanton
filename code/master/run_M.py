"""run_M.py - BAR-M numerics (M1, M2, M3 variants).
Equations (all: f'' + C f' + D f = -(lambda~/A) f, lambda~ = S mu, S = 3(1+nu^2), Lambda = 1):
  OURS_a : f = frame a,           C = B'/B - 2F'/F,            D = (A'/A)' - (B'/B)^2 - E(2F'/F + A'/A)     [derive: verify_M.py]
  OURS_y : f = h_xx = (S/A) a,    C = 2A'/A + B'/B - 2F'/F,    D = 2(A'/A)' - (B'/B)^2 - 2(A'/A + E)F'/F
  PRINTED: HKSW (3.6)-(3.10) verbatim;  variants: Ffix ((3+nu^2+x^2) -> (3+nu^2 x^2) in (3.9)),
           Dfix (3E B'/(2B) -> 3E B'/B in (3.6)), both.
For each: indicial exponents at x = -1 and x = 0 from the residues; f = (1-x^2)^(-p) u with s = -p the less singular bolt
exponent; u by Chebyshev collocation (analytic branch at x = 0 selected automatically, as in HKSW App. A).
"""
import json, sys
import numpy as np
import sympy as sp
import mpmath as mp
here = __file__.replace('\\', '/').rsplit('/', 1)[0]
sys.path.insert(0, here)
from spectrum_M import polys_from, stable, spectrum, NU, S_num
x = sp.Symbol('x', real=True); nu = sp.Symbol('nu', positive=True)
kq = 3 + 6*nu**2 - nu**4
A = (3 - nu**2 - nu**2*(1 + nu**2)*x**2)*(1 - x**2)/(1 - nu**2*x**2)
B = (1 - nu**2*x**2)/kq
la = sp.diff(A, x)/A; be = sp.diff(B, x)/B
Ft = la - be; E = la + be; dF = sp.diff(Ft, x)/Ft
bb = -(3 + nu**4)/kq; cc = nu**2*(1 + nu**2)/kq; dd = (3 - nu**2)/kq
W = cc*x**4 + bb*x**2 + dd
EW = 2*x*(bb + 2*cc*x**2)/W
Bpp = sp.diff(B, x, 2)


def printed(Ffix=False, Dfix=False):
    poly = (3 + nu**2*x**2) if Ffix else (3 + nu**2 + x**2)
    F = 2*x*poly/(B*W)*((-1 + 2*nu**2 - nu**4)/kq**2)
    om = (4*Bpp/B + EW**2 - 2*(2*bb + 12*cc*x**2)/W)/F
    C = 3*EW + be + om
    D = EW**2/2 + (3 if Dfix else sp.Rational(3, 2))*EW*be - be**2 + (2*bb + 12*cc*x**2)/W + 3*EW*om/2
    return C, D

eqs = {
    'OURS_a': (be - 2*dF, sp.diff(la, x) - be**2 - E*(2*dF + la)),
    'OURS_y': (2*la + be - 2*dF, 2*sp.diff(la, x) - be**2 - 2*(la + E)*dF),
    'PRINTED': printed(),
    'PRINTED_Ffix': printed(Ffix=True),
    'PRINTED_Dfix': printed(Dfix=True),
    'PRINTED_Ffix_Dfix': printed(Ffix=True, Dfix=True),
}
NUf = sp.Float(str(NU), 45)



def exponents(C, D, x0):
    """indicial exponents at x0 from residues evaluated at x0 + 1e-40 (mpmath dps 90)"""
    old = mp.mp.dps; mp.mp.dps = 90
    nuh = sp.Float(str(mp.findroot(lambda t: t**4 + 4*t**3 - 6*t**2 + 12*t - 3, mp.mpf('0.2817'))), 90)
    fC = sp.lambdify(x, C.subs(nu, nuh), 'mpmath'); fD = sp.lambdify(x, D.subs(nu, nuh), 'mpmath')
    e = mp.mpf('1e-40'); xx = x0 + e
    c1 = fC(xx)*e; d2 = fD(xx)*e**2
    r = sorted([z.real for z in mp.polyroots([1, c1 - 1, d2], extraprec=200)])
    mp.mp.dps = old
    r = [mp.mpf(round(z)) if abs(z - round(z)) < 1e-30 else z for z in r]
    return r

if __name__ == '__main__':
    from spectrum_M import spectrum_even
    res = {}
    for name, (C, D) in eqs.items():
        em = exponents(C, D, -1); ep = exponents(C, D, 1); e0 = exponents(C, D, 0)
        p = -em[-1]
        p = None if p == 0 else p
        pf = polys_from(C, D, 1/A, prefactor_p=p)
        row = {'exp_bolt_m1': [mp.nstr(z, 18) for z in em], 'exp_bolt_p1': [mp.nstr(z, 18) for z in ep],
               'exp_x0': [mp.nstr(z, 18) for z in e0], 'p_used': None if p is None else mp.nstr(p, 25)}
        print(name, '| exps x=-1', row['exp_bolt_m1'], '| x=+1', row['exp_bolt_p1'], '| x=0', row['exp_x0'], flush=True)
        evs = {M: spectrum_even(pf, M, 6) for M in (20, 25, 30)}
        print('   even, double, M=20/25/30 lowest:', [round(float(evs[M][0]), 12) for M in (20, 25, 30)], flush=True)
        if name in ('OURS_a', 'OURS_y', 'PRINTED_Ffix', 'PRINTED_Ffix_Dfix'):
            full = [spectrum(pf, N, 8) for N in (41, 49)]
            row['full_double_N49'] = [float(v) for v in full[1]]
            row['full_double_N41'] = [float(v) for v in full[0]]
            print('   full (both parities) N=49 lambda~:', [round(float(v), 10) for v in full[1][:6]], flush=True)
            print('   full (both parities) N=49 mu     :', [round(float(v)/float(S_num), 12) for v in full[1][:6]], flush=True)
        hp = {}
        for M in (25, 30):
            ev = spectrum_even(pf, M, 4, dps=30)
            hp[M] = [mp.nstr(v, 20) for v in ev]
            print('   even, mp dps30, M=%d lambda~:' % M, hp[M], flush=True)
            print('   even, mp dps30, M=%d mu     :' % M, [mp.nstr(v/S_num, 17) for v in ev], flush=True)
        row['even_mp'] = hp
        res[name] = row
    json.dump(res, open(here + '/logs/run_M.json', 'w'), indent=1)
    print('DONE')
