"""Metric profiles as exact rational functions of t = tan(chi/2) (and of nu, symbol n), Lambda = 1.
Page (0912.4922 eq. 12/26 with eq. 13):  G0 = K/U, G1 = K U sin^2 chi, G2 = G3 = K (1/nu - nu cos^2 chi),
   K = (3+3nu^2)/(3+nu^2),  U = 1 - 2 nu^2 sin^2 chi / ((3+nu^2)(1 - nu^2 cos^2 chi)).
   [eq. 12 writes (1/4) U sin^2chi (dpsi + cos th dphi)^2 = U sin^2 chi w1^2 and (1/4)(...)(dth^2 + sin^2 th dphi^2) = (...)(w2^2+w3^2)]
S2xS2 (eq. 25):  1/2 [1, 16 sin^2(chi/2), 16 cos^2(chi/2), 16].
S4 (eq. 23): 3[1, sin^2, sin^2, sin^2];  CP2 (eq. 24): 3/2 [1, sin^2 chi, 4 sin^2(chi/2), 4 sin^2(chi/2)].
"""
import sympy as sp
from cellsym import gs, dgs, ddgs, igs, rr

t = sp.symbols('t', positive=True)
n = sp.symbols('n', positive=True)
c = (1 - t**2) / (1 + t**2)
s = 2 * t / (1 + t**2)
s2h = t**2 / (1 + t**2)      # sin^2(chi/2)
c2h = 1 / (1 + t**2)         # cos^2(chi/2)


def dchi(e):
    return sp.cancel((1 + t**2) / 2 * sp.diff(e, t))


def profile(name):
    if name == 'Page':
        K = (3 + 3 * n**2) / (3 + n**2)
        U = 1 - 2 * n**2 * s**2 / ((3 + n**2) * (1 - n**2 * c**2))
        G = [K / U, K * U * s**2, K * (1 / n - n * c**2), K * (1 / n - n * c**2)]
    elif name == 'S2S2':
        h = sp.Rational(1, 2)
        G = [h, 8 * s2h, 8 * c2h, 8 + 0 * t]
    elif name == 'S4':
        G = [3 + 0 * t, 3 * s**2, 3 * s**2, 3 * s**2]
    elif name == 'CP2':
        h = sp.Rational(3, 2)
        G = [h + 0 * t, h * s**2, 6 * s2h, 6 * s2h]
    else:
        raise ValueError(name)
    G = [sp.cancel(sp.together(x)) for x in G]
    return G


def subs_dict(name):
    G = profile(name)
    rep = {}
    for i in range(4):
        rep[gs[i]] = G[i]
        rep[igs[i]] = sp.cancel(1 / G[i])
        d1 = dchi(G[i])
        rep[dgs[i]] = d1
        rep[ddgs[i]] = dchi(d1)
    if name == 'Page':
        K = (3 + 3 * n**2) / (3 + n**2)
        U = 1 - 2 * n**2 * s**2 / ((3 + n**2) * (1 - n**2 * c**2))
        rep[rr] = sp.cancel(U * s)
    elif name in ('S4', 'CP2'):
        rep[rr] = s
    assert name not in ('Page', 'S4', 'CP2') or sp.cancel(rep[rr]**2 - G[1] / G[0]) == 0
    return rep, G


def vol(name):
    """sqrt(G0 G1 G2 G3) as an explicit expression (positive on (0, pi))."""
    G = profile(name)
    if name == 'Page':
        K = (3 + 3 * n**2) / (3 + n**2)
        return sp.cancel(K**2 * s * (1 / n - n * c**2))      # G0 G1 = K^2 sin^2
    if name == 'S2S2':
        return sp.cancel(16 * t / (1 + t**2))  # sqrt(256 sin^2(chi/2) cos^2(chi/2)) = 8 sin chi
    if name == 'S4':
        return sp.cancel(9 * s**3)
    if name == 'CP2':
        return sp.cancel(sp.Rational(9, 4) * s * 4 * s2h)
    raise ValueError(name)
