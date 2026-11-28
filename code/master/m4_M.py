"""m4_M.py - BAR-M M4 (descriptive): HKSW's p- eigenfunction as a tensor, and its status under the TRUE operator.
Map (exact, verify_M.py): any even function a(x) defines a trace-free, divergence-free U(2)-invariant diagonal tensor
    h[a] = a e0e0 + c (e1e1 + e2e2) + b e3e3,   c = -(a' + E a)/F,  b = -a - 2c     (F = A'/A - B'/B, E = (AB)'/(AB)),
and on this family (L h)_00 = -(A/S)(a'' + Ca a' + Da a) (Ca, Da of the true a-equation); L h is again TT (Einstein: div L = L_1 div),
so L h = h[a_L] with a_L = (L h)_00.  Rayleigh quotient  R[a] = <h[a], h[a_L]> / <h[a], h[a]>,  <h,k> = int (a a_k + b b_k + 2 c c_k) B dx
(volume form of HKSW (2.1) is prop. to B(x) dx sig123).
Inputs: a_HKSW = (A/S) y_HKSW, y_HKSW = (1-x^2)^(-p-) u(x), u = collocation eigenvector of the PRINTED (3.4) at lambda~0 (N = 41).
Control: the same code on our own lowest eigenfunction (OURS_a, N = 41) must return mu0 = -1.6299009178730.
Also: norms near the bolt (finite L2 / finite energy) via the local exponents.
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp
here = __file__.replace('\\', '/').rsplit('/', 1)[0]
sys.path.insert(0, here)
exec(open(here + '/run_M.py').read().split("if __name__ == '__main__':")[0])
from spectrum_M import cheb_mats
mp.mp.dps = 30
NUf = sp.Float(str(NU), 45)
Ca_s, Da_s = eqs['OURS_a']


def eigvec(name, p, M=25, which=0):
    """even-basis collocation (as spectrum_M.spectrum_even), mpmath eig with right vectors; returns lambda~, coefs of T_0..T_2M"""
    C, D = eqs[name]
    pf = polys_from(C, D, 1/A, prefactor_p=p)
    P2, P1, P0, Pm = pf
    xs, V, V1, V2 = cheb_mats(2*M + 1)
    cols = list(range(0, 2*M + 1, 2))
    Aop = mp.matrix(M + 1, M + 1); Bop = mp.matrix(M + 1, M + 1)
    for i in range(M + 1):
        xi = xs[i]
        a2, a1, a0, am = P2(xi), P1(xi), P0(xi), Pm(xi)
        for kk, k in enumerate(cols):
            Aop[i, kk] = a2*V2[i, k] + a1*V1[i, k] + a0*V[i, k]
            Bop[i, kk] = -am*V[i, k]
    ev, er = mp.eig(mp.inverse(Bop)*Aop)
    idx = sorted([i for i in range(len(ev)) if abs(ev[i].imag) < 1e-10], key=lambda i: ev[i].real)[which]
    coef = [mp.mpf(0)]*(2*M + 1)
    for kk, k in enumerate(cols):
        coef[k] = er[kk, idx].real
    return ev[idx].real, coef

S_sym = 3*(1 + nu**2)


def lam(e):
    return sp.lambdify(x, sp.cancel(sp.together(e)).subs(nu, NUf), "mpmath")   # exact cancel first (float cancel is unreliable)

Sx = S_sym.subs(nu, NUf)
f_E, f_F, f_B = lam(E), lam(Ft), lam(B)
f_AS = [lam(sp.diff(A/S_sym, x, k)) for k in (0, 1)]
f_Ca = [lam(sp.diff(Ca_s, x, k)) for k in (0, 1)]
f_Da = [lam(sp.diff(Da_s, x, k)) for k in (0, 1)]


def cheb_derivs(coef, t, kmax=3):
    """sum_k coef_k T_k^(j)(t), j = 0..kmax, by the recurrence T_k^(j) = 2j T_(k-1)^(j-1) + 2t T_(k-1)^(j) - T_(k-2)^(j)"""
    n = len(coef)
    T = [[mp.mpf(0)]*n for _ in range(kmax + 1)]
    T[0][0] = mp.mpf(1)
    if n > 1:
        T[0][1] = t; T[1][1] = mp.mpf(1)
    for k in range(2, n):
        for j in range(kmax + 1):
            T[j][k] = (2*j*T[j - 1][k - 1] if j > 0 else 0) + 2*t*T[j][k - 1] - T[j][k - 2]
    return [mp.fsum(coef[k]*T[j][k] for k in range(n)) for j in range(kmax + 1)]


def make_a(coef, p):
    """returns t -> (a, a', a'', a''') with a = u (p None) or a = g u, g = (A/S)(1-x^2)^(-p)"""
    if p is None:
        return lambda t: cheb_derivs(coef, t)
    g = (A/S_sym).subs(nu, NUf)*(1 - x**2)**(-sp.Float(str(p), 40))
    fg = [sp.lambdify(x, sp.diff(g, x, k), 'mpmath') for k in range(4)]
    def f(t):
        u = cheb_derivs(coef, t); G = [h(t) for h in fg]
        return [mp.fsum(mp.binomial(k, j)*G[j]*u[k - j] for j in range(k + 1)) for k in range(4)]
    return f


def densities(fa, t):
    a0, a1, a2, a3 = fa(t)
    Ev, Fv, Bv = f_E(t), f_F(t), f_B(t)
    AS, ASp = f_AS[0](t), f_AS[1](t)
    Ca, Cap = f_Ca[0](t), f_Ca[1](t); Da, Dap = f_Da[0](t), f_Da[1](t)
    inner = a2 + Ca*a1 + Da*a0
    aL = -AS*inner
    aLp = -ASp*inner - AS*(a3 + Cap*a1 + Ca*a2 + Dap*a0 + Da*a1)
    c = -(a1 + Ev*a0)/Fv; b = -a0 - 2*c
    cL = -(aLp + Ev*aL)/Fv; bL = -aL - 2*cL
    return (a0*aL + b*bL + 2*c*cL)*Bv, (a0**2 + b**2 + 2*c**2)*Bv, AS*a1**2*Bv


def rayleigh(fa):
    with mp.workdps(60):
        return _rayleigh(fa)


def _rayleigh(fa):
    # integrands are even in x: 2 * int_{-1}^{0}. Near the bolt substitute x = -1 + s^4 (dx = 4 s^3 ds) so that the
    # t^-0.73 endpoint behaviour of the HKSW function becomes smooth; Gauss-Legendre (nodes never on x = -1 or x = 0).
    s1 = mp.mpf('0.5')**mp.mpf('0.25')
    def I(j):
        bolt = mp.quad(lambda s: densities(fa, -1 + s**4)[j]*4*s**3, [0, s1/2, s1], method='gauss-legendre')
        mid = mp.quad(lambda t: densities(fa, t)[j], [-0.5, -0.1, 0], method='gauss-legendre')
        return 2*(bolt + mid)
    num, den, en = I(0), I(1), I(2)
    return num/den, den, en


if __name__ == '__main__':
    mp.mp.dps = 30
    lt0, cf = eigvec('OURS_a', None)
    fa = make_a(cf, None)
    for t in (mp.mpf('-0.9'), mp.mpf('-0.3'), mp.mpf('0.05')):
        n_, d_, _ = densities(fa, t)
        print('  pointwise control  x=%s  num/den = %s' % (mp.nstr(t, 3), mp.nstr(n_/d_, 15)), flush=True)
    R, n2, e2 = rayleigh(fa)
    print("pointwise done", flush=True)
    print('CONTROL ours: lambda~0 =', mp.nstr(lt0, 15), ' mu0 =', mp.nstr(lt0/S_num, 15), ' R =', mp.nstr(R, 15), flush=True)
    pminus = (11 + 3*NU**2 - mp.sqrt(17 + 8*NU**2 + NU**4))/(2*(4 + NU**2))   # HKSW (3.13)
    ltH, cfH = eigvec('PRINTED', pminus)
    faH = make_a(cfH, pminus)
    RH, n2H, e2H = rayleigh(faH)
    print('HKSW eigenfunction: lambda~0(printed) =', mp.nstr(ltH, 15), ' as mu:', mp.nstr(ltH/S_num, 12), flush=True)
    print('   true-operator Rayleigh quotient R =', mp.nstr(RH, 12), '  L2 norm^2 =', mp.nstr(n2H, 10), ' radial energy =', mp.nstr(e2H, 10))
    ltY, cfY = eigvec('PRINTED_Ffix', 1)
    RY, n2Y, e2Y = rayleigh(make_a(cfY, 1))
    print('Young-form (F fixed, D as printed) eigenfunction: lambda~0 =', mp.nstr(ltY, 15), ' true-operator R =', mp.nstr(RY, 12))
    print('   bolt behaviour (HKSW branch): a ~ (1+x)^%s, c ~ (1+x)^%s, |e0 a|^2 vol ~ (1+x)^%s' % (
        mp.nstr(1 - pminus, 10), mp.nstr(1 - pminus, 10), mp.nstr(1 - 2*pminus, 10)))
    print('DONE')
