"""Evaluators for RatData (ratfun.py): float (numpy complex) and rigorous (python-flint acb; nu = certified ball).
RatData: f(s) = s^shift * (sum_k (re_k(nu) + i im_k(nu)) s^k) / (sum_k den_k(nu) s^k), coefficient polys in nu given as
ascending lists of (p, q) rationals."""
import numpy as np
from fractions import Fraction
from flint import arb, acb, ctx
from nu import nu_ball

NUF = 0.28170155790877400592
_NUB = {}


def nu_arb():
    p = ctx.prec
    if p not in _NUB:
        _NUB[p] = nu_ball(max(p + 64, 192))
    return _NUB[p]


def _poly_n_float(L):
    v = 0.0
    for (p, q) in reversed(L):
        v = v * NUF + p / q
    return v


def _poly_n_arb(L):
    nu = nu_arb()
    v = arb(0)
    for (p, q) in reversed(L):
        v = v * nu + arb(p) / q
    return v


class RF:
    def __init__(self, rd, mode):
        self.mode = mode
        self.zero = rd['zero']
        if self.zero:
            return
        self.shift = int(rd["shift"])
        if mode == 'f':
            self.num = np.array([_poly_n_float(a) + 1j * _poly_n_float(b) for a, b in zip(rd['num_re'], rd['num_im'])])
            self.den = np.array([_poly_n_float(a) for a in rd['den']])
            self.dnum = np.array([k * c for k, c in enumerate(self.num)][1:] or [0j])
            self.dden = np.array([k * c for k, c in enumerate(self.den)][1:] or [0.0])
        else:
            self.num = [acb(_poly_n_arb(a), _poly_n_arb(b)) for a, b in zip(rd['num_re'], rd['num_im'])]
            self.den = [acb(_poly_n_arb(a)) for a in rd['den']]
            self.dnum = [c * k for k, c in enumerate(self.num)][1:] or [acb(0)]
            self.dden = [c * k for k, c in enumerate(self.den)][1:] or [acb(0)]
            self.realcoef = all(len(b) == 0 or all(x[0] == 0 for x in b) for b in rd['num_im'])

    @staticmethod
    def _horner(c, s):
        v = 0
        for x in reversed(c):
            v = v * s + x
        return v

    def __call__(self, s, extra_shift=0):
        """value of s^extra_shift * f(s)."""
        if self.zero:
            return 0.0 if self.mode == 'f' else acb(0)
        k = self.shift + extra_shift
        if self.mode == 'f':
            return s ** k * np.polyval(self.num[::-1], s) / np.polyval(self.den[::-1], s)
        a = self._horner(self.num, s); b = self._horner(self.den, s)
        sk = s ** k if k >= 0 else 1 / (s ** (-k))
        return sk * a / b

    def deriv(self, s, extra_shift=0):
        """d/ds of s^(shift+extra) num/den."""
        if self.zero:
            return 0.0 if self.mode == 'f' else acb(0)
        k = self.shift + extra_shift
        if self.mode == 'f':
            a = np.polyval(self.num[::-1], s); b = np.polyval(self.den[::-1], s)
            da = np.polyval(self.dnum[::-1], s); db = np.polyval(self.dden[::-1], s)
        else:
            a = self._horner(self.num, s); b = self._horner(self.den, s)
            da = self._horner(self.dnum, s); db = self._horner(self.dden, s)
        # (s^k a/b)' = s^(k-1) (k a b + s (a' b - a b')) / b^2 ;  k = 0: (a' b - a b')/b^2 (no division by s)
        assert k >= 0, 'derivative of a function singular at s = 0'
        if k == 0:
            return (da * b - a * db) / (b * b)
        inner = k * a * b + s * (da * b - a * db)
        if self.mode == 'f':
            return s ** (k - 1) * inner / b**2
        return s ** (k - 1) * inner / (b * b)


class HalfData:
    def __init__(self, H, d, mode, galerkin=True):
        self.d = d
        mk = lambda x: RF(x, mode)
        self.vol = mk(H['vol']); self.cosx = mk(H['cosx'])
        self.Mh = [[mk(H['Mh'][i][k]) for k in range(d)] for i in range(d)]
        self.Kv = [[mk(H['Kv'][i][k]) for k in range(2 * d)] for i in range(2 * d)]
        self.M = [[mk(H['M'][i][k]) for k in range(d)] for i in range(d)]
        if galerkin and 'p' in H:
            self.p = [mk(x) for x in H['p']]
            self.g = [[[mk(H['g'][A][m][r]) for r in range(d)] for m in range(3)] for A in range(d)]

    def jac(self, s):
        return 2 / (1 + s * s)
