"""spectrum_M.py - M1/M3 numerics. Polynomial collocation (Chebyshev-Gauss-Lobatto, rows at ALL nodes incl. the bolts,
where the ODE itself imposes the analytic branch) for an ODE written as
    P2 a'' + P1 a' + P0 a = -lt * Pm a        (polynomial coefficients after clearing denominators; lt = lambda~ = S mu)
Unknown polynomial of degree N. Eigenvalues: generalized eig, keep finite real ones that are stable under N -> N+8.
Used for: (i) our derived a-equation and y-equation (M1), (ii) HKSW printed (3.4) for y = u/(1-x^2)^p- [Y1 instrument redone
here via the u-form], (iii) printed with single-term corrections (M3).
mpmath (dps 40) generalized eig via inverse iteration refinement is in refine().
"""
import pickle, sys
import numpy as np
import sympy as sp
import mpmath as mp
here = __file__.replace('\\', '/').rsplit('/', 1)[0]
x = sp.Symbol('x', real=True); nu = sp.Symbol('nu', positive=True)
mp.mp.dps = 40
NU = mp.findroot(lambda t: t**4 + 4*t**3 - 6*t**2 + 12*t - 3, mp.mpf('0.2817'))
S_num = 3*(1 + NU**2)


def polys_from(Cexpr, Dexpr, Mexpr, prefactor_p=None):
    """ODE  f'' + C f' + D f = -lt * M f. If prefactor_p is given, f = (1-x^2)^(-p) u and the ODE is rewritten for u.
    Returns numerical polynomial coefficient arrays (mpmath) callable at points."""
    pp = sp.Symbol('pp')
    C = sp.cancel(sp.together(Cexpr)); D = sp.cancel(sp.together(Dexpr)); M = sp.cancel(sp.together(Mexpr))
    if prefactor_p is not None:
        # f = g u, g = (1-x^2)^-p : g'/g = 2 p x/(1-x^2), g''/g = (g'/g)' + (g'/g)^2   (p kept symbolic, exact algebra)
        r1 = 2*pp*x/(1 - x**2); r2 = sp.diff(r1, x) + r1**2
        C, D = sp.cancel(C + 2*r1), sp.cancel(D + C*r1 + r2)
    dens = [sp.fraction(e)[1] for e in (C, D, M)]
    den = sp.lcm(sp.lcm(dens[0], dens[1]), dens[2])
    P2 = sp.expand(den); P1 = sp.expand(sp.cancel(C*den)); P0 = sp.expand(sp.cancel(D*den)); Pm = sp.expand(sp.cancel(M*den))
    for q in (P1, P0, Pm):
        assert sp.fraction(sp.together(q))[1].free_symbols <= {nu}, 'not polynomial in x'
    vals = {nu: sp.Float(str(NU), 45), pp: sp.Float(str(prefactor_p if prefactor_p is not None else 0), 45)}
    Ps = [sp.Poly(sp.expand(q.subs(vals)), x) for q in (P2, P1, P0, Pm)]
    # deflate common factors (x -+ 1) shared by all four coefficients (numerically at the 1e-30 level): otherwise the bolt
    # collocation rows read 0 = 0
    for root in (1, -1):
        for _ in range(4):
            scale = max(max(abs(float(cf)) for cf in P.all_coeffs()) for P in Ps)
            if all(abs(float(P.eval(root))) < 1e-28*scale for P in Ps):
                Ps = [sp.div(P, sp.Poly(x - root, x))[0] for P in Ps]
            else:
                break
    return [sp.lambdify(x, P.as_expr(), 'mpmath') for P in Ps]


def cheb_mats(N):
    """values of T_k, T_k', T_k'' at CGL nodes (mpmath)"""
    xs = [mp.cos(mp.pi*j/N) for j in range(N + 1)]
    V = mp.matrix(N + 1, N + 1); V1 = mp.matrix(N + 1, N + 1); V2 = mp.matrix(N + 1, N + 1)
    for i, xi in enumerate(xs):
        T = [mp.mpf(1), xi]; T1 = [mp.mpf(0), mp.mpf(1)]; T2 = [mp.mpf(0), mp.mpf(0)]
        for k in range(2, N + 1):
            T.append(2*xi*T[-1] - T[-2]); T1.append(2*T[-2] + 2*xi*T1[-1] - T1[-2]); T2.append(4*T1[-2] + 2*xi*T2[-1] - T2[-2])
        for k in range(N + 1):
            V[i, k] = T[k]; V1[i, k] = T1[k]; V2[i, k] = T2[k]
    return xs, V, V1, V2


def spectrum(pf, N, nkeep=8, parity=None):
    P2, P1, P0, Pm = pf
    xs, V, V1, V2 = cheb_mats(N)
    Aop = mp.matrix(N + 1, N + 1); Bop = mp.matrix(N + 1, N + 1)
    for i, xi in enumerate(xs):
        a2, a1, a0, am = P2(xi), P1(xi), P0(xi), Pm(xi)
        for k in range(N + 1):
            Aop[i, k] = a2*V2[i, k] + a1*V1[i, k] + a0*V[i, k]
            Bop[i, k] = -am*V[i, k]
    import scipy.linalg as sl
    An = np.array(Aop.tolist(), dtype=float); Bn = np.array(Bop.tolist(), dtype=float)
    w = sl.eig(An, Bn, right=False)
    w = w[np.isfinite(w)]
    w = w[np.abs(w.imag) < 1e-6*np.maximum(1, np.abs(w.real))].real
    return np.sort(w)[:nkeep]


def stable(pf, Ns=(41, 49, 57), nkeep=10, tol=1e-7):
    sp_ = [spectrum(pf, N, 40) for N in Ns]
    out = []
    for v in sp_[-1]:
        if all(np.min(np.abs(s - v)) < tol*max(1, abs(v)) for s in sp_[:-1]):
            out.append(v)
    return out[:nkeep], sp_


def spectrum_mp(pf, N, nkeep=8, dps=30):
    """mpmath (dps) eigenvalues of Bop^-1 Aop, N odd (no node at x = 0, where the a- and y-equations have P2 = Pm = 0)."""
    assert N % 2 == 1
    old = mp.mp.dps; mp.mp.dps = dps
    P2, P1, P0, Pm = pf
    xs, V, V1, V2 = cheb_mats(N)
    Aop = mp.matrix(N + 1, N + 1); Bop = mp.matrix(N + 1, N + 1)
    for i, xi in enumerate(xs):
        a2, a1, a0, am = P2(xi), P1(xi), P0(xi), Pm(xi)
        for k in range(N + 1):
            Aop[i, k] = a2*V2[i, k] + a1*V1[i, k] + a0*V[i, k]
            Bop[i, k] = -am*V[i, k]
    ev = mp.eig(mp.inverse(Bop)*Aop, left=False, right=False)
    ev = sorted([e.real for e in ev if abs(e.imag) < mp.mpf(10)**(-dps//2)])
    mp.mp.dps = old
    return ev[:nkeep]


def spectrum_even(pf, M, nkeep=8, dps=None):
    """EVEN eigenfunctions only: basis T_0, T_2, ..., T_2M; collocation at the M+1 nodes cos(pi j/(2M+1)), j = 0..M (all in
    (0, 1], x = 0 excluded). Evenness + analyticity at x = 0 select the analytic even branch there (needed for the printed
    equation, whose x = 0 exponents are 0 and 2.948, and harmless for ours, 0 and 3). dps=None: double eig; else mpmath."""
    if dps:
        old = mp.mp.dps; mp.mp.dps = dps
    P2, P1, P0, Pm = pf
    N = 2*M + 1
    xs_all, V, V1, V2 = cheb_mats(2*M + 1)
    rows = list(range(M + 1))           # nodes j = 0..M: cos(pi j/N) > 0
    cols = list(range(0, 2*M + 1, 2))   # T_0, T_2, ..., T_2M
    Aop = mp.matrix(M + 1, M + 1); Bop = mp.matrix(M + 1, M + 1)
    for ii, i in enumerate(rows):
        xi = xs_all[i]
        a2, a1, a0, am = P2(xi), P1(xi), P0(xi), Pm(xi)
        for kk, k in enumerate(cols):
            Aop[ii, kk] = a2*V2[i, k] + a1*V1[i, k] + a0*V[i, k]
            Bop[ii, kk] = -am*V[i, k]
    if dps:
        ev = mp.eig(mp.inverse(Bop)*Aop, left=False, right=False)
        ev = sorted([e.real for e in ev if abs(e.imag) < mp.mpf(10)**(-dps//3)])
        mp.mp.dps = old
        return ev[:nkeep]
    import scipy.linalg as sl
    w = sl.eig(np.array(Aop.tolist(), dtype=float), np.array(Bop.tolist(), dtype=float), right=False)
    w = w[np.isfinite(w)]
    w = w[np.abs(w.imag) < 1e-6*np.maximum(1, np.abs(w.real))].real
    return np.sort(w)[:nkeep]
